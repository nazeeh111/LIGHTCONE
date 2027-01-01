"""A reciprocal frequency and material model compiled from streamed fields.

Only the support of the material change is retained across samples. A
single diagonal mass contraction per solve supplies the missing derivative.
Distinct frequencies let the port data recover the other mass entries.
"""

from dataclasses import dataclass

import numpy as np

from .check_maxwell import EPS, MU, grid, material, vec

REFERENCE = 30.0


def _mass(box, first, second):
    """Bilinear Yee mass with the physical cell weights and stretched exterior."""
    coords, steps, stretch = grid(box)
    total = 0j
    for c, (u, v) in enumerate(zip(first, second, strict=True)):
        w = material(box, coords, stretch, c)
        for d in range(3):
            w *= vec(steps[d][int(d == c)] / box.step[d], d)
        total += np.sum(w * u * v)
    return total


def _scale(box):
    omega = REFERENCE * 2 * np.pi * 1e9
    excitation = -1j * omega * MU * box.dx**2
    port = -box.dx * box.step[0] / (4 * box.dx**2 * box.step[1] * box.step[2])
    return port * (EPS * MU * (omega * box.dx) ** 2) / excitation


def _encode(a):
    a = np.asarray(a, dtype=complex)
    return np.stack((a.real, a.imag), axis=-1).tolist()


def _decode(items, shape):
    a = np.asarray(items)
    if a.shape != (*shape, 2) or a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError("invalid complex coefficients")
    return a[..., 0] + 1j * a[..., 1]


@dataclass(frozen=True)
class PortPencil:
    """Small complex symmetric system for a port on one patterned medium."""

    source: np.ndarray
    stiffness: np.ndarray
    mass: np.ndarray
    change: np.ndarray
    band: tuple

    @property
    def rank(self):
        return len(self.source)

    def impedance(self, ghz, strength, *, slopes=False):
        """Broadcast paired queries. Slopes are per GHz and per unit edit."""
        frequencies, t = np.broadcast_arrays(ghz, strength)
        for v, (low, high) in ((frequencies, self.band), (t, (0, 1))):
            if (
                v.dtype.kind not in "fiu"
                or not v.size
                or not np.isfinite(v).all()
                or v.min() < low
                or v.max() > high
            ):
                raise ValueError("queries must be inside the fitted band and material path")
        batch = max(1, 262144 // self.rank**2)
        if t.size > batch:
            shape = t.shape
            chunks = [
                self.impedance(x, y, slopes=slopes)
                for x, y in zip(
                    np.array_split(frequencies.ravel(), (t.size + batch - 1) // batch),
                    np.array_split(t.ravel(), (t.size + batch - 1) // batch),
                )
            ]
            if slopes:
                return tuple(np.concatenate(arr).reshape(shape) for arr in zip(*chunks))
            return np.concatenate(chunks).reshape(shape)
        r = frequencies.astype(float, copy=False) / REFERENCE
        x = r**2
        B = self.mass + t[..., None, None] * self.change
        A = self.stiffness - x[..., None, None] * B
        rhs = np.broadcast_to(self.source, (*t.shape, self.rank))
        y = np.linalg.solve(A, rhs[..., None])[..., 0]
        f = y @ self.source
        z = r * f
        if not np.isfinite(z).all() or np.max(abs((A @ y[..., None])[..., 0] - rhs)) > 1e-8 * max(
            np.linalg.norm(self.source), 1e-300
        ):
            raise ArithmeticError("unresolved joint projection")
        if not slopes:
            return z
        freq = (f + 2 * x * np.sum(y * (B @ y[..., None])[..., 0], axis=-1)) / REFERENCE
        edit = r * x * np.sum((y @ self.change) * y, axis=-1)
        if not np.isfinite(freq).all() or not np.isfinite(edit).all():
            raise ArithmeticError("unresolved projected derivative")
        return z, freq, edit

    def power(self, ghz, strength):
        z = self.impedance(ghz, strength)
        p = abs((z - 50) / (z + 50)) ** 2
        if not np.isfinite(p).all():
            raise ArithmeticError("unresolved scattering denominator")
        return p

    def describe(self):
        return dict(
            schema="lightcone.port-pencil/1",
            status="estimate",
            band=list(self.band),
            reference_ghz=REFERENCE,
            **{
                name: _encode(getattr(self, name))
                for name in ("source", "stiffness", "mass", "change")
            },
        )

    @classmethod
    def read(cls, doc):
        if (
            type(doc) is not dict
            or set(doc)
            != {
                "schema",
                "status",
                "band",
                "reference_ghz",
                "source",
                "stiffness",
                "mass",
                "change",
            }
            or doc["schema"] != "lightcone.port-pencil/1"
            or doc["status"] != "estimate"
            or doc["reference_ghz"] != REFERENCE
        ):
            raise ValueError("expected stored port pencil")
        band = doc["band"]
        n = len(doc["source"])
        if not (
            1 <= n <= 96
            and type(band) is list
            and len(band) == 2
            and all(type(v) in (float, int) for v in band)
            and 0 < band[0] <= band[1] < np.inf
        ):
            raise ValueError("invalid rank or frequency range")
        mats = [_decode(doc[k], (n, n)) for k in ("stiffness", "mass", "change")]
        if any(not np.array_equal(m, m.T) for m in mats):
            raise ValueError("reciprocity violated")
        return cls(_decode(doc["source"], (n,)), *mats, tuple(band))


class PortBuilder:
    """Stream one fresh frequency at a time, keeping just the changed edge traces."""

    def __init__(self, box, mask, end, *, cells_per_tile=(3, 3)):
        self.box = box
        self.pitch = tuple(cells_per_tile)
        self.mask = np.array(mask, copy=True)
        self.end = np.array(end, copy=True)
        if (
            self.end.shape != box.cells
            or self.mask.dtype != bool
            or self.end.dtype.kind not in "fiu"
            or not np.isfinite(self.end).all()
            or self.end.min() <= 0
            or np.all(self.end == box.eps)
        ):
            raise ValueError("provide a nonempty material direction and a Boolean conductor mask")
        for a in (self.end, self.mask):
            a.flags.writeable = False
        self.samples = []
        self.traces = []

    def medium(self, strength):
        if type(strength) not in (float, int) or not 0 <= strength <= 1:
            raise ValueError("expected one material strength in [0,1]")
        return self.box.eps + strength * (self.end - self.box.eps)

    def add(self, ghz, strength, *, tol=2e-11, far=True):
        """Return the full field to the caller. Drop it before starting another solve."""
        from .volume import VolumeSolver

        self._validate(ghz, strength)
        cells = self.medium(strength)
        solver = VolumeSolver(self.box, ghz, self.mask, cells_per_tile=self.pitch)
        field = solver.solve(cells, tol=tol, far=far)
        self._retain(solver, field, strength)
        return field

    def _validate(self, ghz, strength):
        if (
            len(self.samples) >= 96
            or type(ghz) not in (float, int)
            or not 0 < ghz < np.inf
            or any(abs(ghz - g) < 1e-7 * max(ghz, g) for g, *_ in self.samples)
        ):
            raise ValueError("use up to 96 distinct separated positive frequencies")
        if type(strength) not in (float, int) or not 0 <= strength <= 1:
            raise ValueError("expected one material strength in [0,1]")

    def _retain(self, solver, field, strength):
        relative = solver.ghz / REFERENCE
        factor = _scale(self.box)
        z = complex(*field.metrics["impedance_ohm"])
        mass = _mass(self.box, field.fields, field.fields) * factor / relative**2
        delta = solver.contrast(self.end) - solver.contrast()
        ids = np.flatnonzero(delta)
        if not len(ids):
            raise ValueError("no excited material edges")
        h = np.sqrt(factor * delta[ids]) * field.state[ids] / relative
        # A real-space cell contraction gives an independent diagonal check.
        dz = np.sum((self.end - self.box.eps) * field.impedance_gradient)
        if (
            not np.isfinite(mass)
            or not np.isfinite(h).all()
            or abs(relative**3 * (h @ h) - dz) > 1e-7 * max(1, abs(dz))
        ):
            raise ArithmeticError("inconsistent edit derivative")
        self.samples.append((solver.ghz, strength, z / relative, mass))
        self.traces.append(h)

    def finish(self, count=None):
        size = len(self.samples) if count is None else count
        if type(size) is not int or not 1 <= size <= len(self.samples):
            raise ValueError("invalid sample prefix")
        g, t, h, d = zip(*self.samples[:size])
        x = (np.array(g) / REFERENCE) ** 2
        y = x * np.array(t)
        b = np.array(h)
        D = np.empty((size, size), complex)
        for i, u in enumerate(self.traces[:size]):
            for j in range(i + 1):
                D[i, j] = D[j, i] = u @ self.traces[j]
        M = np.diag(d)
        for i in range(size):
            for j in range(i):
                M[i, j] = M[j, i] = (b[j] - b[i] - (y[j] - y[i]) * D[i, j]) / (x[j] - x[i])
        K = b[:, None] + M * x[None, :] + D * y[None, :]
        K = (K + K.T) * 0.5
        return PortPencil(b, K, M, D, (min(g), max(g)))
