"""A second Maxwell formulation for a finite, possibly nonuniform substrate.

Apply the inverse of the empty Yee box by a transverse transform and axial
tridiagonal solves. Eliminate metal currents in air. Iterate on the polarization
in the material volume. No dielectric trace, cavity modes or projected matrix
from the surface formulation are inputs.
"""

from dataclasses import dataclass

import numpy as np
from scipy import linalg as la
from scipy.sparse.linalg import LinearOperator, gmres

from .check_maxwell import EPS, ETA, MU, check, grid


def _gradient(steps, stretch):
    dual, edge = [np.sqrt(a * b) for a, b in zip(steps, stretch)]
    D = np.zeros((len(edge), len(dual)), complex)
    j = np.arange(len(dual))
    D[j, j] = 1 / (edge[:-1] * dual)
    D[j + 1, j] = -1 / (edge[1:] * dual)
    return D


def _weights(size, sign):
    count = (size + sign) // 2 if size % 2 else size // 2
    return np.sqrt(np.where(2 * np.arange(count) == size - 1, 1.0, 2.0))


class _Transverse:
    def __init__(self, gradient, parity, pad, width):
        n = gradient.shape[0]
        h = n // 2
        folded = (gradient[:, :h] + parity * gradient[:, ::-1][:, :h]) / np.sqrt(2.0)
        values, V = np.linalg.eig(folded.T @ folded)
        V /= np.sqrt(np.sum(V * V, axis=0))
        p = np.sqrt(values)
        U = (folded @ V) / p
        V = np.vstack((V, parity * V[::-1])) / np.sqrt(2.0)
        if parity < 0:
            # Nullspace of D^T from a local recurrence.
            z = np.ones(n, complex)
            for i in range(n - 1):
                z[i + 1] = -z[i] * gradient[i, i] / gradient[i + 1, i]
            U = np.column_stack((U, z / np.sqrt(z @ z)))
            V = np.column_stack((V, np.zeros(n - 1)))
            p = np.append(p, 0.0)
        defects = [
            la.norm(gradient @ V - U * p, ord=np.inf),
            la.norm(gradient.T @ U - V * p, ord=np.inf),
            la.norm(U.T @ U - np.eye(len(p)), ord=np.inf),
        ]
        if not np.isfinite(defects).all() or max(defects) > 1e-6:
            raise ArithmeticError("transverse basis lost orthogonality")
        self.defect = max(defects)
        self.p = p
        self.full = (V, U)
        self.weights = [_weights(width + 1 - k, parity * (-1) ** k) for k in range(2)]
        self.local = [
            U0[pad - 1 + k : pad - 1 + k + len(w)] * w[:, None]
            for k, (U0, w) in enumerate(zip(self.full, self.weights))
        ]


class _Lines:
    """LDL^T factors of all shifted axial lines, including exact tail elimination."""

    def __init__(self, A, shift, lo, hi):
        diag = A.diagonal()[:, None, None] + shift
        off = A.diagonal(1)
        for i in range(lo):
            diag[i + 1] -= off[i] ** 2 / diag[i]
        for i in range(len(A) - 1, hi - 1, -1):
            diag[i - 1] -= off[i - 1] ** 2 / diag[i]
        self.inv = np.empty_like(diag[lo:hi])
        self.sub = np.empty_like(self.inv[:-1])
        for j in range(lo, hi):
            i = j - lo
            self.inv[i] = 1 / diag[j]
            if j + 1 < hi:
                self.sub[i] = off[j] * self.inv[i]
                diag[j + 1] -= off[j] * self.sub[i]
        if not np.isfinite(self.inv).all():
            raise ArithmeticError("axial factorization breakdown")

    def solve(self, b):
        a = b.copy()
        for i, w in enumerate(self.sub):
            a[i + 1] -= w * a[i]
        a *= self.inv
        for i in range(len(self.sub) - 1, -1, -1):
            a[i] -= self.sub[i] * a[i + 1]
        return a


def _zapply(matrix, x):
    return (matrix @ x.reshape(len(x), -1)).reshape((len(matrix), *x.shape[1:]))


def _source(mask, box, pitch):
    """Keep a fixed physical port while changing either in-plane spacing."""
    nx, ny, _ = box.cells
    a, b = pitch
    if (
        mask.shape != (ny // b, nx // a)
        or mask.dtype != bool
        or not np.array_equal(mask, mask[::-1])
        or not np.array_equal(mask, mask[:, ::-1])
    ):
        raise ValueError("expected a doubly mirrored tile mask")
    occupied = [np.zeros((nx, ny + 1), bool), np.zeros((nx + 1, ny), bool)]
    for j, i in np.argwhere(mask):
        occupied[0][a * i : a * (i + 1), b * j : b * (j + 1) + 1] = True
        occupied[1][a * i : a * (i + 1) + 1, b * j : b * (j + 1)] = True
    # Original port has constant current on the two transverse dual cells
    # [-1,0] and [0,1]. Integrate that same sheet profile on a finer grid.
    y = (np.arange(ny + 1) - ny / 2) * box.step[1]
    half = box.step[1] * 0.5
    weights = np.maximum(0.0, np.minimum(1.0, y + half) - np.maximum(-1.0, y - half))
    weights[weights < 1e-14] = 0
    if not np.isclose(weights.sum(), 2.0, rtol=0.0, atol=1e-13):
        raise ArithmeticError("feed width changed")
    port = [np.zeros_like(x, dtype=float) for x in occupied]
    port[0][(nx - a) // 2 : (nx + a) // 2, :] = weights
    if (occupied[0] & port[0].astype(bool)).any():
        raise ValueError("metal overlaps feed")
    return occupied, port


def _pair(B, C, K):
    # Contract each pair of transverse coordinates without lifting a volume.
    x, y = B
    u, v = C
    xx = (x[:, None] * u[None, :]).reshape(-1, x.shape[1])
    yy = (y[:, None] * v[None, :]).reshape(-1, y.shape[1])
    a = xx @ K @ yy.T
    return (
        a.reshape(len(x), len(u), len(y), len(v)).transpose(0, 2, 1, 3).reshape(len(x) * len(y), -1)
    )


@dataclass
class VolumeResult:
    metrics: dict
    checks: dict
    iterations: int
    residual: float
    state: np.ndarray
    fields: list
    impedance_gradient: np.ndarray
    _owner: object
    _contrast: np.ndarray

    @property
    def power_gradient(self):
        """Partial derivatives of reflected power with respect to individual cell permittivities."""
        z = complex(*self.metrics["impedance_ohm"])
        s = (z - 50) / (z + 50)
        return (200 * s.conjugate() / (z + 50) ** 2 * self.impedance_gradient).real


class VolumeSolver:
    """Air resolvent with conductor constraints, reusable across dielectric edits."""

    def __init__(self, box, ghz, mask, *, cells_per_tile=(3, 3)):
        if (
            box.parity != (-1, 1, 0)
            or type(cells_per_tile) not in (list, tuple)
            or len(cells_per_tile) != 2
            or any(
                type(q) is not int
                or q < 3
                or q % 2 == 0
                or n % q
                or not np.isclose(q * h, 3.0, atol=1e-13, rtol=0.0)
                for q, n, h in zip(cells_per_tile, box.cells, box.step)
            )
            or box.cells[0] // cells_per_tile[0] != box.cells[1] // cells_per_tile[1]
            or not np.isfinite(ghz)
            or ghz <= 0
        ):
            raise ValueError("requires a square tile board with x-port symmetry")
        self.pitch = tuple(cells_per_tile)
        self._owner = object()
        self.ghz = float(ghz)
        self.box = box
        self.omega = 2 * np.pi * self.ghz * 1e9
        self.k2 = EPS * MU * (box.dx * self.omega) ** 2
        self.scale = -1j * self.omega * MU * box.dx**2
        _, self.steps, self.stretch = grid(box)
        d = [_gradient(a, s) for a, s in zip(self.steps, self.stretch)]
        X, Y = [_Transverse(d[j], box.parity[j], box.padding[j], box.cells[j]) for j in (0, 1)]
        self.p = (X.p[:, None], Y.p[None, :])
        self.defect = float(max(X.defect, Y.defect))
        self.bases = [(X.local[c == 0], Y.local[c == 1]) for c in range(3)]
        self.full = [(X.full[c == 0], Y.full[c == 1]) for c in range(3)]
        self.weights = [
            x[:, None] * y[None, :]
            for x, y in [(X.weights[c == 0], Y.weights[c == 1]) for c in range(3)]
        ]
        self.sizes = [x.size for x in self.weights[:2]]
        self.N = sum(self.sizes)
        self.D = d[2]
        m = box.cells[2]
        a = box.padding[2]
        self.slices = [slice(a - 1, a + m), slice(a, a + m)]
        self.shapes = [(m + int(c != 2), *w.shape) for c, w in enumerate(self.weights)]
        self.cuts = np.cumsum([np.prod(s) for s in self.shapes])
        self.size = int(self.cuts[-1])
        self.shift = self.p[0] ** 2 + self.p[1] ** 2 - self.k2
        self.regular = (self.D.T @ self.D, self.D @ self.D.T)
        self.lines = [
            _Lines(H, self.shift, s.start, s.stop) for H, s in zip(self.regular, self.slices)
        ]
        self.local_D = self.D[self.slices[1], self.slices[0]].copy()
        pulse = np.zeros_like(self.lines[0].inv)
        pulse[0] = 1.0
        self.plane = self.lines[0].solve(pulse)
        occupied, feed = _source(np.asarray(mask), box, self.pitch)
        self.feed = feed[0]
        self.support = occupied
        self.port = self._flatten(
            [v[: len(w), : w.shape[1]] * w for v, w in zip(feed, self.weights)]
        )
        if abs(self.port @ self.port - np.sum(self.feed**2)) > 1e-10:
            raise ArithmeticError("port normalization")
        face = self._flatten([v[: len(w), : w.shape[1]] for v, w in zip(occupied, self.weights)])
        self.top = np.flatnonzero(face)
        self.metal = np.r_[
            np.arange(self.N) if box.ground else np.array([], dtype=int), self.N + self.top
        ]
        self._metal_factor()

    @staticmethod
    def _flatten(arrays):
        return np.concatenate([a.ravel() for a in arrays])

    def _unpack(self, x):
        return [
            part.reshape(shape) for part, shape in zip(np.split(x, self.cuts[:-1]), self.shapes)
        ]

    def _trace(self, g):
        out = np.empty((self.N, self.N), complex)
        slices = [slice(0, self.sizes[0]), slice(self.sizes[0], None)]
        for i in range(2):
            for j in range(i + 1):
                block = _pair(
                    self.bases[i], self.bases[j], g * ((i == j) - self.p[i] * self.p[j] / self.k2)
                )
                out[slices[i], slices[j]] = block
                if i != j:
                    out[slices[j], slices[i]] = block.T
        return out

    def _metal_factor(self):
        if not len(self.metal):
            self.factor = None
            return
        size = len(self.metal)
        S = np.empty((size, size), dtype=complex, order="F")
        co = self._trace(self.plane[0])
        n = self.N if self.box.ground else 0
        S[n:, n:] = co[np.ix_(self.top, self.top)]
        if n:
            S[:n, :n] = co
            j = np.arange(n)
            S[j, j] += 1 / (1j * self.k2 * 1e12)
            del co
            if len(self.top):
                S[:n, n:] = self._trace(self.plane[-1])[:, self.top]
                S[n:, :n] = S[:n, n:].T
        self.factor = la.lu_factor(S, overwrite_a=True, check_finite=False)

    def _project(self, arrays):
        return [X.T @ a @ Y for a, (X, Y) in zip(arrays, self.bases)]

    def _air(self, b, full=False):
        lines = self.lines
        D = self.local_D
        if full:
            lines = [_Lines(H, self.shift, 0, len(H)) for H in self.regular]
            D = self.D
            padded = []
            for c, x in enumerate(b):
                a = np.zeros_like(lines[c == 2].inv)
                a[self.slices[c == 2]] = x
                padded.append(a)
            b = padded
        x, y, z = b
        px, py = self.p
        div = px * x + py * y + _zapply(D.T, z)
        phi = lines[0].solve(div) / self.k2
        return [
            lines[0].solve(x) - px * phi,
            lines[0].solve(y) - py * phi,
            lines[1].solve(z) - _zapply(D, phi),
        ]

    def _planes(self, j):
        f = np.array([j[: self.N], j[self.N :]])
        return [
            a.reshape(2, *w.shape)
            for a, w in zip(np.split(f, self.sizes[:1], axis=1), self.weights)
        ]

    def _constrained(self, b, return_j=False):
        a = self._air(self._project(b))
        j = np.zeros(2 * self.N, complex)
        if self.factor is not None:
            faces = [X @ f[[0, -1]] @ Y.T for (X, Y), f in zip(self.bases[:2], a[:2])]
            g = np.concatenate([f.reshape(2, -1) for f in faces], axis=1).ravel()
            j[self.metal] = la.lu_solve(self.factor, -g[self.metal], check_finite=False)
        if return_j:
            return j
        # Only two boundary Green columns are required for the reaction field.
        if self.factor is not None:
            x, y = self._project(self._planes(j))
            px, py = self.p
            g = self.plane

            def spread(u):
                return u[0] * g + u[1] * g[::-1]

            phi = spread((px * x + py * y) / self.k2)
            a[0] += spread(x) - px * phi
            a[1] += spread(y) - py * phi
            a[2] -= _zapply(self.local_D, phi)
        return self._flatten([X @ f @ Y.T for (X, Y), f in zip(self.bases, a)])

    def _base(self):
        source = [np.zeros(s, complex) for s in self.shapes]
        for u, v in zip(source, self._planes(np.r_[np.zeros(self.N), self.port])):
            u[-1] = v[1] * self.scale
        return source

    def contrast(self, cell_eps=None):
        if cell_eps is None:
            cell_eps = np.full(self.box.cells, self.box.eps)
        if (
            cell_eps.shape != self.box.cells
            or cell_eps.dtype.kind not in "fiu"
            or not np.isfinite(cell_eps).all()
            or cell_eps.min() <= 0
            or not np.array_equal(cell_eps, cell_eps[::-1])
            or not np.array_equal(cell_eps, cell_eps[:, ::-1])
        ):
            raise ValueError("positive real cell permittivities must respect both lateral mirrors")
        material = []
        for c, shape in enumerate(self.shapes):
            # Gather the cells touching an edge. Outside the block, contrast is zero.
            rho = cell_eps - 1.0
            for d in range(3):
                if d == c:
                    continue
                x = np.moveaxis(rho, d, 0)
                y = np.zeros((len(x) + 1, *x.shape[1:]))
                y[1:] = x
                y[:-1] += x
                rho = np.moveaxis(y, 0, d) * 0.5
            rho = rho[: shape[1], : shape[2]].transpose(2, 0, 1)
            if c != 2:
                if self.box.ground:
                    rho[0] = 0
                rho[-1][self.support[c][: shape[1], : shape[2]]] = 0
            material.append(rho)
        return self._flatten(material)

    def _derivative(self, E):
        # Reciprocity pairs an unconjugated electric field with itself.
        # At a fixed conductor the derivative of the material law is zero.
        d = np.zeros(self.box.cells, complex)
        dx = self.box.dx
        current = 2 * dx**2 * self.box.step[1] * self.box.step[2]
        for c in range(3):
            bounds = tuple(
                slice(p - int(c != j), p + n)
                for j, (p, n) in enumerate(zip(self.box.padding, self.box.cells))
            )
            v = E[c][bounds] ** 2
            if c != 2:
                if self.box.ground:
                    v[:, :, 0] = 0
                v[:, :, -1][self.support[c]] = 0
            for axis in range(3):
                if axis != c:
                    x = np.moveaxis(v, axis, 0)
                    v = np.moveaxis(x[1:] + x[:-1], 0, axis)
            d += v
        return d * (-dx * self.box.step[0] / (2 * current) * self.k2 / (4 * self.scale))

    def _expand(self, full_b):
        modal = self._air(self._project(full_b), True)
        fields = []
        for c, (m, (x, y)) in enumerate(zip(modal, self.full)):
            E = (x @ m @ y.T).transpose(1, 2, 0).copy()
            for i in range(3):
                index = int(c == i)
                h = self.steps[i][index]
                s = self.stretch[i][index]
                weight = np.sqrt(self.box.step[i] / (h * s))
                if index:
                    weight *= s
                E *= weight.reshape(tuple(-1 if j == i else 1 for j in range(3)))
            fields.append(E)
        return fields

    def _jobs(self, induced):
        px, py, pz = self.box.padding
        nx, ny, nz = self.box.cells
        j = induced.copy()
        j[self.N :] += self.port
        out = []
        for c, (v, w) in enumerate(zip(self._planes(j), self.weights)):
            for x, y in np.argwhere(v[1] != 0):
                a = v[1, x, y] / w[x, y]
                mx = nx - int(c == 0) - x
                my = ny - int(c == 1) - y
                for i in {x, mx}:
                    for h in {y, my}:
                        sign = (-1 if c == 1 and i != x else 1) * (-1 if c == 1 and h != y else 1)
                        out.append(((c, px + i, py + h, pz + nz), sign * a))
        return out

    def _measure(self, state, material, far, cell_eps):
        forcing = self._unpack(self.k2 * material * state)
        for a, b in zip(forcing, self._base()):
            a += b
        j = self._constrained(forcing, True)
        for a, b in zip(forcing, self._planes(j)):
            a[0] += b[0]
            a[-1] += b[1]
        fields = self._expand(forcing)
        jobs = self._jobs(j / self.scale)
        info = check(self.box, self.ghz, fields, jobs, far, cell_eps=cell_eps)
        px, py, pz = self.box.padding
        nx, ny, nz = self.box.cells
        z = pz + nz - 1
        if self.pitch == (3, 3):
            x = px + nx // 2
            y = py + ny // 2
            port = fields[0][x - 1 : x + 2, y - 1 : y + 1, z].sum()
        else:
            port = np.sum(fields[0][px : px + nx, py - 1 : py + ny, z] * self.feed)
        maxpec = 0.0
        for c, mask in enumerate(self.support):
            u = fields[c][px - int(c != 0) : px + nx, py - int(c != 1) : py + ny, z]
            maxpec = max(maxpec, np.max(np.abs(u[mask]), initial=0.0))
        info["pec_max_over_port"] = float(maxpec / abs(port))
        dx = self.box.dx
        current = 2 * dx**2 * self.box.step[1] * self.box.step[2]
        V = -port * dx * self.box.step[0] / 2
        Z = V / current
        reflection = (Z - 50) / (Z + 50)
        metrics = dict(
            ghz=self.ghz,
            impedance_ohm=[float(Z.real), float(Z.imag)],
            s11=[float(reflection.real), float(reflection.imag)],
            reflection_db=float(20 * np.log10(abs(reflection))),
        )
        if far:
            co, cross = info.pop("far")
            info["cross_relative"] = float(abs(cross / co))
            k = self.omega / 2.997924579998211e8
            gain = k * k * abs(co) ** 2 / (4 * np.pi * ETA * current * V.real)
            metrics.update(
                directivity=float(gain),
                objective=float(200 * abs(reflection) ** 2 + (15 - gain) ** 2),
            )
        return fields, metrics, info

    def solve(
        self,
        cell_eps=None,
        *,
        tol=1e-10,
        restart=80,
        cycles=8,
        far=True,
        progress=None,
        initial=None,
    ):
        """Check a new material with the same board and frequency, optionally starting from a trial state."""
        if (
            type(tol) not in (float, int)
            or not 0 < tol <= 1e-7
            or type(restart) is not int
            or not 1 <= restart <= 128
            or type(cycles) is not int
            or not 1 <= cycles <= 100
        ):
            raise ValueError("require tolerance in (0,1e-7], restart 1..128 and cycles 1..100")
        if initial is not None:
            initial = np.asarray(initial, dtype=complex)
            if initial.shape != (self.size,) or not np.isfinite(initial).all():
                raise ValueError("invalid warm start")
        if cell_eps is not None:
            cell_eps = np.asarray(cell_eps)
        material = self.contrast(cell_eps)

        state, count, ratio = self._iterate(
            material, self._base(), tol, restart, cycles, progress, initial
        )
        fields, metrics, info = self._measure(state, material, far, cell_eps)
        if not all(0 <= v <= 1e-7 for v in info.values()):
            raise ArithmeticError(f"failed full-grid Maxwell checks {info}")
        if not np.isfinite(metrics["reflection_db"]) or (
            far and not 0 < metrics["directivity"] < np.inf
        ):
            raise ArithmeticError("nonfinite or nonpassive response")
        return VolumeResult(
            metrics,
            info,
            count,
            ratio,
            state,
            fields,
            self._derivative(fields),
            self._owner,
            material,
        )

    def _iterate(self, material, source, tol, restart, cycles, progress=None, initial=None):
        def action(u):
            return u - self._constrained(self._unpack((self.k2 * material) * u))

        rhs = self._constrained(source)
        matrix = LinearOperator((self.size, self.size), action, dtype=complex)
        count = 0

        def observe(value):
            nonlocal count
            count += 1
            if progress:
                progress(count, float(value))

        state, failed = gmres(
            matrix,
            rhs,
            x0=initial,
            rtol=tol,
            atol=0.0,
            restart=restart,
            maxiter=cycles,
            callback=observe,
            callback_type="pr_norm",
        )
        ratio = float(la.norm(action(state) - rhs) / la.norm(rhs))
        if failed or not np.isfinite(ratio) or ratio > tol:
            raise ArithmeticError(
                f"GMRES did not resolve the volume after {count} steps ({ratio:g})"
            )
        return state, count, ratio
