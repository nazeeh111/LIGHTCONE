"""Surface compiler for rectangular inclusions on stretched Yee grids.

Coordinates are in units of one in-plane cell. Arrays use (x, y, z).
Transposes in this file are deliberately *bilinear* (reciprocity with PML).
"""

from dataclasses import dataclass
from math import prod
from time import perf_counter

import numpy as np
from scipy import linalg as la

EPS0 = 8.8541878188e-12
MU0 = 1.25663706127e-6
ETA0 = 376.7303134118051
C0 = 2.997924579998211e8
XYZ = range(3)


@dataclass(frozen=True)
class Box:
    cells: tuple = (63, 63, 25)
    padding: tuple = (24, 24, 38)
    step: tuple = (1.0, 1.0, 1 / 3)
    pml: int = 10
    dx: float = 0.01 / 60
    eps: float = 3.5
    ground: bool = True
    # Scalar potential parity. The component normal to a mirror changes sign.
    parity: tuple = (-1, 1, 0)

    def __post_init__(self):
        if (
            len(self.cells) != 3
            or any(type(n) is not int or n < 3 or n % 2 == 0 for n in self.cells)
            or len(self.padding) != 3
            or type(self.pml) is not int
            or self.pml < 0
            or any(type(n) is not int or n < self.pml + 2 for n in self.padding)
            or len(self.step) != 3
            or not all(np.isfinite(d) and d > 0 for d in (*self.step, self.dx, self.eps))
            or len(self.parity) != 3
            or (self.ground and self.parity[2])
            or any(p not in (-1, 0, 1) for p in self.parity)
        ):
            raise ValueError(
                "expected three odd box dimensions, positive lengths and dielectric, exterior padding and no thickness parity with a ground"
            )

    @property
    def shape(self):
        return tuple(n + 2 * p for n, p in zip(self.cells, self.padding))

    @property
    def unknowns(self):
        a, b, c = self.shape
        return a * (b - 1) * (c - 1) + b * (a - 1) * (c - 1) + c * (a - 1) * (b - 1)

    def axis(self, i, interior=False):
        n, step = self.cells[i], self.step[i]
        if interior:
            return Axis(np.full(n, step), 0, self.parity[i])
        N = self.shape[i]
        t = np.maximum(0, abs(np.arange(N) - N // 2) - (n + 3) // 2)
        return Axis(np.minimum(max(3.0, step), step * 1.2**t), self.pml, self.parity[i])


class Axis:
    """A complex-orthogonal pair of nodal and edge bases linked by D."""

    def __init__(self, widths, pml, parity):
        n = len(widths)
        nodes = widths.cumsum() - widths.sum() / 2
        self.points = (np.r_[-widths.sum() / 2, nodes], nodes - widths / 2)

        def stretch(z):
            if not pml:
                return 1.0
            return 1 - 100j * np.maximum(0, 1 - np.minimum(z, n - z) / pml) ** 3.5

        h = widths * stretch(np.arange(n) + 0.5)
        d = 0.5 * (widths[:-1] + widths[1:]) * stretch(np.arange(1, n))
        self.lengths = (np.r_[1.0, d, 1.0], h)
        D = np.diff(np.eye(n + 1), axis=0)[:, 1:-1] / np.sqrt(h[:, None]) / np.sqrt(d)
        fold = np.eye(n - 1)
        if parity:
            fold = (fold + parity * fold[::-1])[:, : n // 2] / np.sqrt(2)
        A = D @ fold
        if pml:
            w, V = la.eig(A.T @ A)
            V /= np.sqrt(np.sum(V * V, axis=0))
        else:
            w, V = la.eigh(A.T @ A)
        p = np.sqrt(w)
        U = (A @ V) / p
        V = fold @ V
        if parity != 1:  # The edge constant has no nodal partner.
            p = np.r_[p, 0.0]
            U = np.column_stack([U, np.sqrt(h) / np.sqrt(h.sum())])
            V = np.pad(V, ((0, 0), (0, 1)))
        self.p = p
        self.basis = (np.pad(V, ((1, 1), (0, 0))), U)
        self.defect = float(np.max(abs(U.T @ U - np.eye(len(p)))))
        if not np.isfinite(self.defect) or self.defect > 1e-6:
            raise ArithmeticError(f"ill-conditioned longitudinal modes, defect {self.defect:g}")


def along(matrix, field, dim):
    """Apply one axis of a Kronecker product without forming the product."""
    moved = np.moveaxis(field, dim, 0)
    value = matrix @ moved.reshape(moved.shape[0], -1)
    return np.moveaxis(value.reshape((matrix.shape[0],) + moved.shape[1:]), 0, dim)


def tensor(mats, field, order=XYZ):
    for i in order:
        field = along(mats[i], field, i)
    return field


def outer(v):
    return v[0][:, None, None] * v[1][None, :, None] * v[2][None, None, :]


def momenta(axes):
    return [a.p.reshape(tuple(-1 if j == i else 1 for j in XYZ)) for i, a in enumerate(axes)]


@dataclass
class Face:
    normal: int
    high: bool
    component: int
    indices: tuple
    span: slice
    weights: np.ndarray
    fraction: np.ndarray

    @property
    def shape(self):
        return tuple(map(len, self.indices))

    def traces(self, axes, box, magnetic=False):
        """Sample an air E trace, or its signed coupling to an interior curl."""
        c, n = self.component, self.normal
        comp = 3 - n - c if magnetic else c
        factors = []
        for j, axis in enumerate(axes):
            edge = (j == comp) != magnetic
            pos = self.indices[j]
            if magnetic and j == n:
                pos = pos - int(self.high)
            if not magnetic:
                pos = pos + box.padding[j]
            m = axis.basis[int(edge)][pos] * self.weights[j][:, None]
            if j == n and magnetic:
                sign = 1 if (n + 1) % 3 == c else -1
                m = m * (sign * (1 if self.high else -1) / box.step[n])
            factors.append(m)
        return comp, factors


def faces(box):
    # Assign each ridge once. Top and ground both stay contiguous.
    start = 0
    for rank, n in enumerate((2, 0, 1)):
        for high in (True, False):
            if high and box.parity[n]:
                continue
            for c in XYZ:
                if n == c:
                    continue
                pos, weights, fraction = [], [], []
                for j, size in enumerate(box.cells):
                    edge = j == c
                    if j == n:
                        x = np.array([size if high else 0])
                    else:
                        ridge = j in (2, 0, 1)[:rank] and not edge
                        x = np.arange(int(ridge), size + int(not edge) - int(ridge))
                    p = box.parity[j] * (-1 if edge else 1)
                    mid = size - int(edge)
                    if p:
                        x = x[2 * x <= mid] if p > 0 else x[2 * x < mid]
                    pos.append(x)
                    weights.append(np.where((2 * x != mid) & bool(p), np.sqrt(2.0), 1.0))
                    fraction.append(np.where(((x == 0) | (x == size)) & (not edge), 0.5, 1.0))
                stop = start + prod(map(len, pos))
                yield Face(
                    n, high, c, tuple(pos), slice(start, stop), weights, outer(fraction).ravel()
                )
                start = stop


def pair(left, right, symbol, i, j):
    # Contract the two shortest output axes first, leaving the long common
    # tangent for the last matrix multiply. Never construct a volume x face map.
    blocks = [(a[:, None, :] * b[None, :, :]).reshape(-1, a.shape[1]) for a, b in zip(left, right)]
    order = sorted(XYZ, key=lambda d: blocks[d].shape[0])
    g = tensor(blocks, symbol, order)
    shape = tuple(len(m) for ab in zip(left, right) for m in ab)
    return g.reshape(shape).transpose(0, 2, 4, 1, 3, 5).reshape(prod(shape[::2]), -1)


def surface_matrix(box, trace, axes, k2, interior):
    """Air Green trace, or change of the interior Dirichlet-to-Neumann map."""
    P = momenta(axes)
    s = sum(p * p for p in P)
    if interior:
        scalar = (k2 * (box.eps - 1)) / ((s - k2 * box.eps) * (s - k2))
    else:
        scalar = 1 / (s - k2)
    count = trace[-1].span.stop
    result = np.empty((count, count), dtype=scalar.dtype)
    tables = [f.traces(axes, box, interior) for f in trace]
    for a, f in enumerate(trace):
        u, left = tables[a]
        for b in range(a + 1):
            g = trace[b]
            v, right = tables[b]
            if interior:
                symbol = (P[u] * P[v] - (s if u == v else 0)) * scalar
            else:
                symbol = (int(u == v) - P[u] * P[v] / k2) * scalar
            sub = pair(left, right, symbol, f.normal, g.normal)
            result[f.span, g.span] = sub
            if a != b:
                result[g.span, f.span] = sub.T
        if interior:
            diag = np.arange(f.span.start, f.span.stop)
            result[diag, diag] -= k2 * (box.eps - 1) * f.fraction
    if not np.isfinite(result).all():
        raise ArithmeticError("singular modal denominator")
    return result


def far_row(box, axes, trace, omega):
    """Broadside L_phi + eta N_theta. The orthogonal polarization is odd."""
    if box.parity[:2] != (-1, 1):
        raise ValueError("the co-polarized probe requires the x-port sector")
    P = momenta(axes)
    k2 = (omega * box.dx) ** 2 * MU0 * EPS0
    k = omega * box.dx / C0
    s = sum(p * p for p in P)
    E = [np.zeros(s.shape, complex) for _ in XYZ]
    H = [np.zeros_like(a) for a in E]
    # ACME 73 x 73 x 73 Huygens box. Trilinear interpolation and composite
    # Simpson integration commute with the tensor products.
    radius = (box.cells[0] + 9) // 2
    for normal, c, mag, weight in (
        (0, 2, False, 1),
        (1, 2, True, ETA0),
        (2, 1, True, -ETA0),
        (2, 0, False, -1),
    ):
        for sign in (-1, 1):
            vectors = []
            for i, axis in enumerate(axes):
                edge = int((i == c) != mag)
                loc = axis.points[edge]
                m = axis.basis[edge] / np.sqrt(axis.lengths[edge][:, None] / box.step[i])
                if i == normal:
                    x = np.array([sign * radius])
                    w = np.ones(1)
                else:
                    x = np.arange(-radius, radius + 1)
                    w = np.where(np.arange(len(x)) % 2, 4.0, 2.0)
                    w[[0, -1]] = 1.0
                    w *= box.dx / 3
                if i == 2:
                    w = w * np.exp(1j * k * x)
                a = loc.searchsorted(x) - 1
                if np.min(a) < 0 or np.max(a) + 1 >= len(loc):
                    raise ValueError("Huygens box extends beyond computational grid")
                t = (x - loc[a]) / (loc[a + 1] - loc[a])
                vectors.append(w @ ((1 - t[:, None]) * m[a] + t[:, None] * m[a + 1]))
            (H if mag else E)[c] += (sign * weight) * outer(vectors)
    for i in XYZ:
        j, other_axis = (i + 1) % 3, (i + 2) % 3
        E[i] += (1j / (omega * MU0 * box.dx)) * (P[other_axis] * H[j] - P[j] * H[other_axis])
    dot = sum(p * e for p, e in zip(P, E)) / k2
    R = [(e - p * dot) / (s - k2) for e, p in zip(E, P)]
    row = np.empty(trace[-1].span.stop, complex)
    for f in trace:
        c, b = f.traces(axes, box)
        row[f.span] = tensor(b, R[c], sorted(XYZ, key=lambda i: f.shape[i])).ravel()
    return row


class Compiler:
    def __init__(self, box=Box()):
        self.box = box
        self.faces = list(faces(box))
        self.air = [box.axis(i) for i in XYZ]
        self.cavity = [box.axis(i, True) for i in XYZ]
        self.top = self.faces[1].span.stop
        self.size = self.faces[-1].span.stop

    def compile(self, ghz, far=True, retain=False, log=None):
        """Compile a projected Green matrix. Optional factors enable field lifting."""
        if not np.isfinite(ghz) or ghz <= 0:
            raise ValueError("expected GHz > 0")
        box = self.box
        start = perf_counter()
        stats = {}

        def mark(key):
            nonlocal start
            stats[key] = perf_counter() - start
            if log:
                log(key, stats[key])
            start = perf_counter()

        w = 2 * np.pi * ghz * 1e9
        k2 = (w * box.dx) ** 2 * MU0 * EPS0
        c = -1j * w * MU0 * box.dx**2
        green = surface_matrix(box, self.faces, self.air, k2, False)
        mark("air")
        delta = surface_matrix(box, self.faces, self.cavity, k2, True)
        mark("interior")
        probe = far_row(box, self.air, self.faces, w) if far else None
        mark("probe")
        # q + delta G q = impressed current. The very conductive ground
        # is row-scaled so no matrix entry grows like its permittivity.
        N, T = self.size, self.top
        system = np.empty((N, N), complex, order="F")
        # Real delta and complex G. Row tiles bound conversion workspace.
        for i in range(0, N, 512):
            sl = slice(i, min(N, i + 512))
            system[sl] = (delta[sl] @ green.view(float)).view(complex)
        system.ravel(order="F")[:: N + 1] += 1
        if box.ground:
            for f in self.faces[2:4]:
                sl = f.span
                system[sl] /= 1j * k2 * 1e12
                system[sl] += (1 + f.fraction[:, None] * (box.eps - 1) / (1j * 1e12)) * green[sl]
        del delta
        mark("couple")
        factors = la.lu_factor(system, overwrite_a=True, check_finite=False)
        mark("factor")
        rhs = np.zeros((N, T), complex, order="F")
        np.fill_diagonal(rhs, c)
        q = la.lu_solve(factors, rhs, overwrite_b=True, check_finite=False)
        mark("solve")
        G = green[:T] @ q
        L = probe @ q if far else None
        reciprocity = float(la.norm(G - G.T) / la.norm(G))
        if not np.isfinite(reciprocity) or reciprocity > 1e-7 or (far and not np.isfinite(L).all()):
            raise ArithmeticError(f"failed reciprocity or probe check ({reciprocity:.3g})")
        mark("project")
        return dict(
            G=G,
            L=L,
            ghz=ghz,
            seconds=stats,
            reciprocity=reciprocity,
            equivalent=q if retain else None,
        )
