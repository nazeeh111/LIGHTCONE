"""Construct and test fixed-point Yee equations independently of the modal solver.

The matrix entries here define the finite experiment. Linear differences
and masses are rounded to multiples of 2^-56. No eigenvectors, eliminated
currents or volume propagation code enter this calculation.
"""

import ctypes as ct
import hashlib
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

FRAC = 56
UNIT = 1 << FRAC
SOURCE_BITS = 40


def integers(array, bits):
    a = np.ascontiguousarray(array, dtype=np.complex128).view(np.float64).reshape(-1, 2)
    if not np.isfinite(a).all() or np.max(abs(a), initial=0.0) > 2.0 ** (60 - bits):
        raise ValueError("fixed point range")
    return np.rint(a * (1 << bits)).astype(np.int64)


def digest(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        b = np.ascontiguousarray(a, dtype="<i8")
        h.update(len(b.shape).to_bytes(2, "little"))
        for d in b.shape:
            h.update(d.to_bytes(8, "little"))
        h.update(b)
    return h.hexdigest()


def split(shape):
    x, y, z = shape
    return x // 2, y // 2, z - 1


def derivatives(box):
    weights = []
    for j, (n, m, h) in enumerate(zip(box.shape, box.cells, box.step, strict=True)):
        t = np.maximum(0, abs(np.arange(n) - n // 2) - (m + 3) // 2)
        edge = np.minimum(max(h, 3.0), h * 1.2**t)
        dual = (edge[1:] + edge[:-1]) / 2

        def length(a, offset, n=n):
            if not box.pml:
                return np.sqrt(a.astype(complex))
            w = np.arange(len(a)) + offset
            active = np.maximum(0, 1 - np.minimum(w, n - w) / box.pml)
            return np.sqrt(a * (1 - 100j * active**3.5))

        e, v = length(edge, 0.5), length(dual, 1)
        D = np.zeros((n, 2), complex)
        D[1:, 0] = -1 / (e[1:] * v)
        D[:-1, 1] = 1 / (e[:-1] * v)
        if j == 0:
            D = D[: n // 2 + 1].copy()
            D[-1] = [D[-1, 0] * np.sqrt(2), 0]
        if j == 1:
            D = D[: n // 2]
        weights.append(integers(D, FRAC).reshape(len(D), 2, 2))
    return tuple(weights)


def occupied(mask, pitch):
    plane = np.repeat(np.repeat(mask.T, pitch[0], axis=0), pitch[1], axis=1)
    out = []
    for c in (0, 1):
        pad = [(0, 0), (0, 0)]
        pad[1 - c] = (1, 1)
        v = np.moveaxis(np.pad(plane, pad), 1 - c, 0)
        out.append(np.moveaxis(v[1:] | v[:-1], 0, 1 - c))
    return out


def port_vector(box, pitch, shape):
    x, y, _ = box.cells
    # Integral of a sheet of width two in reference Yee units.
    h = box.step[1]
    low = (np.arange(shape[1]) - y / 2 - 0.5) * h
    amount = np.clip(np.minimum(1, low + h) - np.maximum(-1, low), 0, h)
    amount[amount < 1e-13] = 0
    rows = np.arange(shape[0])
    weight = np.where(rows == x // 2, np.sqrt(2.0), 2.0)
    return np.where(rows >= (x - pitch[0]) // 2, weight, 0)[:, None] * amount[None, :]


def measure(n):
    return (
        int(n[0])
        + (int(n[1]) << 64)
        + ((int(n[2]) - (1 << 64 if int(n[2]) >= 1 << 63 else 0)) << 128)
    )


@dataclass
class Stencil:
    dimensions: tuple
    weights: np.ndarray
    mass: np.ndarray
    metal: np.ndarray
    diag: np.ndarray
    port: np.ndarray
    zscale: float

    @property
    def size(self):
        return len(self.mass) + len(self.metal)

    @property
    def binding(self):
        return digest(
            self.dimensions,
            self.weights,
            self.mass,
            self.metal,
            self.diag,
            integers(self.port, SOURCE_BITS),
            np.array([self.zscale], dtype=np.float64).view(np.int64),
        )

    def evaluate(self, trial, source, *, bits=None, residual=False):
        """Return raw integer sums for a trial, never an accuracy decision."""
        if np.shape(trial) != (self.size,) or np.shape(source) != (self.size,):
            raise ValueError("trial length")
        if bits is None:
            peak = float(np.max(abs(trial)))
            if not np.isfinite(peak):
                raise ValueError("nonfinite proposal")
            bits = max(SOURCE_BITS, min(56, 55 - math.frexp(peak)[1]))
        if type(bits) is not int or not SOURCE_BITS <= bits <= 56:
            raise ValueError("field scale")
        f = integers(source, bits)
        if np.any(f % (1 << (bits - SOURCE_BITS))):
            raise ValueError("input source quantization")
        if not np.array_equal(f.astype(float).view(np.complex128).ravel() / (1 << bits), source):
            raise ValueError("inexact source representation")
        u = integers(trial, bits)
        out = np.zeros(13, np.uint64)
        raw = np.empty_like(u) if residual else None
        status = _call(self, u, f, out, raw)
        if status:
            raise ArithmeticError(f"fixed point curl failed ({status})")
        values = [measure(out[j : j + 3]) for j in range(0, 12, 3)]
        data = dict(
            bits=bits,
            trial=digest(u),
            forcing=digest(f >> (bits - SOURCE_BITS)),
            field_sq=str(values[0]),
            residual_sq=str(values[1]),
            corrected=[str(a) for a in values[2:]],
            derivative_max=str(int(out[12])),
        )
        return (data, raw) if residual else data


def _call(st, u, f, out, raw):
    """Guard native pointer extents even if a caller edits a Stencil in memory."""
    nx, ny, nz = st.dimensions
    n = (nx + 1) * ny * nz + nx * ny * nz + nx * ny * (nz + 1)
    nc = len(st.metal)
    arrays = [st.weights, st.mass, st.metal, st.diag, u, f]
    expected = [(nx + ny + nz + 2, 2, 2), (n,), (nc,), (nc,), (n + nc, 2), (n + nc, 2)]
    if any(
        v.shape != s or v.dtype != np.int64 or not v.flags.c_contiguous or not v.flags.aligned
        for v, s in zip(arrays, expected, strict=True)
    ):
        raise ValueError("fixed point storage")
    where = Path(__file__).resolve().parent
    path = where / "_yee.so"
    if not path.exists():
        path = where.parent / "build" / "yee.so"
    lib = ct.CDLL(str(path))
    action = lib.lc_yee
    action.argtypes = [ct.c_int64] * 5 + [ct.c_void_p] * 8
    action.restype = ct.c_int
    return action(
        nx,
        ny,
        nz,
        n + nc,
        nc,
        *(a.ctypes.data for a in arrays),
        out.ctypes.data,
        None if raw is None else raw.ctypes.data,
    )


def assemble(box, ghz, mask, cells, pitch):
    """Build the augmented quarter-box operator with explicit metal constraints."""
    nx, ny, nz = split(box.shape)
    if (
        box.parity != (-1, 1, 0)
        or not np.isfinite(ghz)
        or ghz <= 0
        or mask.dtype != bool
        or mask.shape != (box.cells[1] // pitch[1], box.cells[0] // pitch[0])
        or cells.shape != box.cells
        or cells.dtype.kind not in "fiu"
        or not np.isfinite(cells).all()
        or cells.min() <= 0
        or any(
            not np.array_equal(m, m[::-1]) or not np.array_equal(m, m[:, ::-1])
            for m in (mask, cells)
        )
    ):
        raise ValueError("inconsistent Yee experiment")
    face = occupied(mask, pitch)
    shapes = [(nz, nx + 1, ny), (nz, nx, ny), (nz + 1, nx, ny)]
    omega = ghz * 2 * math.pi * 1e9
    k2 = 1.25663706127e-6 * 8.8541878188e-12 * (omega * box.dx) ** 2
    mass = []
    bottom, top = [], []
    drive = []
    offset = 0
    for c, shape in enumerate(shapes):
        v = np.zeros(shape, dtype=float)
        start = np.asarray(box.padding) - np.array([int(c != j) for j in range(3)])
        block = np.zeros(tuple(m + int(j != c) for j, m in enumerate(box.cells)), dtype=float)
        # Scatter each cell to its four parallel edges.
        for a in (0, 1):
            for b in (0, 1):
                d = [0, 0, 0]
                d[(c + 1) % 3] = a
                d[(c + 2) % 3] = b
                subset = tuple(slice(i, i + m) for i, m in zip(d, box.cells, strict=True))
                block[subset] += (cells - 1.0) / 4
        sx = (block.shape[0] + int(c == 0)) // 2
        sy = block.shape[1] // 2
        corner = block[:sx, :sy].copy()
        if c != 2:
            if box.ground:
                corner[:, :, 0] = 0
            active = face[c][:sx, :sy]
            corner[:, :, -1][active] = 0
            ix = start[0] + np.arange(sx)[:, None]
            iy = start[1] + np.arange(sy)[None, :]
            ids = offset + (start[2] * shape[1] + ix) * shape[2] + iy
            if box.ground:
                bottom.extend(ids.ravel())
            ids = ids + box.cells[2] * shape[1] * shape[2]
            top.extend(ids[active])
            if c == 0:
                values = port_vector(box, pitch, (sx, sy))
                if np.any(values[active]):
                    raise ValueError("port overlaps conductor")
                drive.append((ids[values > 0], values[values > 0]))
        x, y, z = start
        v[z : z + corner.shape[2], x : x + sx, y : y + sy] = corner.transpose(2, 0, 1)
        v += 1.0
        v *= k2 * UNIT
        if np.max(abs(v)) > 1 << 60:
            raise ValueError("mass range")
        mass.append(np.rint(v.ravel()).astype(np.int64))
        offset += v.size
    metal = np.asarray(bottom + top, dtype=np.int64)
    diag = np.zeros(len(metal), np.int64)
    diag[: len(bottom)] = round(UNIT / (k2 * 1e12))
    base = np.zeros(offset + len(metal), complex)
    for indices, values in drive:
        base[indices] = np.rint(values * (1 << SOURCE_BITS)) / (1 << SOURCE_BITS)
    scale = omega * 1.25663706127e-6 * box.dx * box.step[0] / (4 * box.step[1] * box.step[2])
    return Stencil(
        (nx, ny, nz),
        np.concatenate(derivatives(box)),
        np.concatenate(mass),
        metal,
        diag,
        base,
        float(scale),
    )
