"""Eliminate fixed material before evaluating a family of related futures."""

import ctypes as ct
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy import linalg as la

from .search import library


def _native():
    native = library()
    i, p = ct.c_int, ct.c_void_p
    native.lc_sweep.argtypes = [i, p, i, p, p, i, p]
    native.lc_family.argtypes = [i, p, p, i, p]
    native.lc_plan.argtypes = [i, p, p, i, p, p]
    return native


def sweep(M, edits, workers=1):
    M = np.require(M, dtype=np.complex128, requirements=["C", "A"])
    if M.ndim != 2 or M.shape[0] != M.shape[1] or not edits or not 1 <= workers <= 64:
        raise ValueError("expected square matrix, edits and 1..64 workers")
    idx = np.concatenate(edits)
    if idx.ndim != 1 or (
        idx.size and (idx.dtype.kind not in "ui" or idx.min() < 0 or idx.max() >= len(M) - 2)
    ):
        raise ValueError("expected valid 1D index sets")
    if idx.size > 2**31 - 1:
        raise ValueError("split this ensemble into batches")
    idx = np.ascontiguousarray(idx, dtype=np.int32)
    ptr = np.cumsum([0] + list(map(len, edits)), dtype=np.int32)
    out = np.empty((len(edits), 2), complex)
    lib = _native()
    if (
        lib.lc_sweep(
            len(M),
            M.ctypes.data,
            len(edits),
            ptr.ctypes.data,
            idx.ctypes.data,
            workers,
            out.ctypes.data,
        )
        or not np.isfinite(out).all()
    ):
        raise ArithmeticError(lib.lc_error().decode() or "unresolved batch")
    return out


def reduced(r, port, metal, keep, mixed=False):
    """Eliminate permanent conductor edges. Optionally expose them as removable."""
    ids = np.flatnonzero(metal)
    remain = np.flatnonzero(~metal & keep)
    order = np.r_[ids, remain]
    G = r["G"]
    k = len(ids)
    m = len(order) + 2
    drive = np.flatnonzero(port)
    p = port[drive]
    M = np.empty((m, m), complex)
    M[:-2, :-2] = G[np.ix_(order, order)]
    M[-2, :-2] = p @ G[np.ix_(drive, order)]
    M[:-2, -2] = G[np.ix_(order, drive)] @ p
    M[-1, :-2] = M[:-2, -1] = r["L"][order]
    M[-2, -2] = p @ G[np.ix_(drive, drive)] @ p
    M[-2, -1] = M[-1, -2] = r["L"][drive] @ p
    M[-1, -1] = 0.0
    if k:
        lu = la.lu_factor(M[:k, :k])
        Y = la.lu_solve(lu, M[:k, k:])
        M[k:, k:] -= M[k:, :k] @ Y
        if mixed:
            M[k:, :k] = -0.01 * la.lu_solve(lu, M[k:, :k].T, trans=1).T
            M[:k, k:] = -0.01 * Y
            M[:k, :k] = -0.0001 * la.lu_solve(lu, np.eye(k))
    if mixed:
        return M, np.argsort(order)
    return np.ascontiguousarray(M[k:, k:]), remain


def measurements(board, ghz, values):
    # Vectorized version of Board.metrics for batched branch evaluation.
    dx = board.box.dx
    current = 2 * dx**2 * board.box.step[2]
    Z = -values[:, 0] * 0.5 * dx / current
    s = (Z - 50) / (Z + 50)
    from .box import C0, ETA0

    k = 2 * np.pi * ghz * 1e9 / C0
    D = k * k * abs(values[:, 1]) ** 2 / (4 * np.pi * ETA0 * current**2 * Z.real)
    if not (np.all(Z.real > 0) and np.isfinite(D).all()):
        raise ArithmeticError("non-passive family response")
    return np.column_stack((s.real, s.imag, D, 200 * abs(s) ** 2 + (15 - D) ** 2))


def variables(b):
    m = b.mid
    return [
        (x, y) for y in range(m + 1) for x in range(m + 1) if (x, y) not in ((m, m), (m - 1, m))
    ]


def paired(b, tiles):
    """All independent single and unordered pair toggles on a symmetric board."""
    locations = variables(b)
    specs = [(x,) for x in locations] + list(combinations(locations, 2))
    mask = b.mask(tiles)
    delta = {p: b.mask(b.flip(tiles, *p)) ^ mask for p in locations}
    edits = [np.flatnonzero(d) for d in delta.values()]
    for u, v in specs[len(locations) :]:
        if abs(u[0] - v[0]) + abs(u[1] - v[1]) == 1:
            # Only neighbours can share a Yee edge. Recompute their union.
            diff = b.mask(b.flip(b.flip(tiles, *u), *v)) ^ mask
        else:
            diff = delta[u] ^ delta[v]
        edits.append(np.flatnonzero(diff))
    return specs, edits


def pair_response(b, tiles, edits, r, workers):
    M, inv = reduced(r, b.port, b.mask(tiles), np.ones(len(b.port), bool), True)
    relabeled = [np.sort(inv[a]) for a in edits]
    return measurements(b, r["ghz"], sweep(M, relabeled, workers))


@dataclass
class Family:
    """Every on/off assignment over a chosen set of mirrored tile groups."""

    board: object
    tiles: np.ndarray
    locations: list

    def __post_init__(self):
        b = self.board
        if not (
            1 <= len(self.locations) <= 20
            and len(set(self.locations)) == len(self.locations)
            and set(self.locations) <= set(variables(b))
        ):
            raise ValueError("expected 1..20 distinct independent tile locations")
        self.tiles = self.tiles.copy()
        b.validate(self.tiles)
        self.initial_code = 0
        for i, (x, y) in enumerate(self.locations):
            if self.tiles[y, x]:
                self.initial_code |= 1 << i
                self.tiles = b.flip(self.tiles, x, y)
        self.fixed = b.mask(self.tiles)
        self.bits = np.zeros(len(b.port), np.uint32)
        for i, (x, y) in enumerate(self.locations):
            self.bits[b.mask(b.flip(self.tiles, x, y)) & ~self.fixed] |= 1 << i

    def map(self, code):
        if not 0 <= code < (1 << len(self.locations)):
            raise ValueError("assignment out of bounds")
        a = self.tiles.copy()
        for i, (x, y) in enumerate(self.locations):
            if (code >> i) & 1:
                a = self.board.flip(a, x, y)
        return a

    def compile(self, r):
        M, idx = reduced(r, self.board.port, self.fixed, self.bits != 0)
        return M, self.bits[idx]

    def evaluate(self, r, compiled=None, program=None):
        M, controls = self.compile(r) if compiled is None else compiled
        M = np.require(M, dtype=np.complex128, requirements=["C", "A"])
        controls = np.require(controls, dtype=np.uint32, requirements=["C", "A"])
        if M.shape != (len(controls) + 2,) * 2 or controls.ndim != 1:
            raise ValueError("inconsistent trace and edge controllers")
        lib = _native()
        n = len(self.locations)
        out = np.empty((1 << n, 2), complex)
        address = None
        if program is not None:
            program = np.asarray(program)
            if (
                program.shape != ((1 << n) - 1,)
                or program.dtype.kind not in "iu"
                or np.min(program) < 0
                or np.max(program) >= n
            ):
                raise ValueError("invalid program shape")
            program = np.ascontiguousarray(program, dtype=np.uint8)
            address = program.ctypes.data
        if lib.lc_plan(len(M), M.ctypes.data, controls.ctypes.data, n, address, out.ctypes.data):
            raise ArithmeticError(lib.lc_error().decode())
        return measurements(self.board, r["ghz"], out)


class CompiledFamily:
    """Reopen the compact multi-frequency projected Maxwell world.

    The fixed background and twelve permitted tile groups are part of the
    file. New layouts are solved numerically. The operators store no scores.
    """

    def __init__(self, path):
        from .antenna import Board

        self.board = Board()
        with np.load(path, allow_pickle=False) as data:
            if set(data.files) != {"operators", "controls", "frequencies", "tiles", "locations"}:
                raise ValueError("unexpected family data")
            self.frequencies = data["frequencies"].astype(float)
            self.matrices = np.ascontiguousarray(data["operators"], dtype=complex)
            self.family = Family(
                self.board,
                self.board.parse(data["tiles"].tolist()),
                list(map(tuple, data["locations"].tolist())),
            )
            self.controls = np.array(data["controls"], copy=True)
        d = len(self.controls) + 2
        if (
            self.controls.ndim != 1
            or self.controls.dtype.kind not in "iu"
            or self.frequencies.ndim != 1
            or len(self.frequencies) == 0
            or not np.all(np.diff(self.frequencies) > 0)
            or not np.all(np.isfinite(self.frequencies))
            or np.any(self.frequencies <= 0)
            or self.matrices.shape != (len(self.frequencies), d, d)
            or not np.isfinite(self.matrices).all()
            or not np.array_equal(self.controls, self.family.bits[self.family.bits > 0])
        ):
            raise ValueError("inconsistent family coordinates")
        for a in (self.frequencies, self.matrices, self.controls):
            a.flags.writeable = False

    def solve(self, code, sheet=0.0, indices=None):
        """Sheet impedance changes are limited to the editable, nonpermanent edges."""
        if type(code) is not int or not 0 <= code < 1 << len(self.family.locations):
            raise ValueError("layout outside the family")
        if (
            isinstance(sheet, (bool, np.bool_))
            or not np.isscalar(sheet)
            or not np.isfinite(sheet)
            or not 0 <= sheet <= 100
        ):
            raise ValueError("sheet resistance outside 0..100 ohms per square")
        result = []
        ids = np.flatnonzero(self.controls & code)
        if indices is not None and (
            not isinstance(indices, (list, tuple, range, np.ndarray)) or not len(indices)
        ):
            raise ValueError("select at least one frequency")
        for i in range(len(self.frequencies)) if indices is None else indices:
            if (
                isinstance(i, (bool, np.bool_))
                or not isinstance(i, (int, np.integer))
                or not 0 <= i < len(self.frequencies)
            ):
                raise ValueError("expected valid frequency indices")
            g, M = self.frequencies[i], self.matrices[i]
            v = M[-2:, -2].copy()
            err = 0.0
            if len(ids):
                K = M[np.ix_(ids, ids)]
                K.ravel()[:: len(ids) + 1] -= sheet / 18000
                b = -M[ids, -2]
                j = la.solve(K, b, assume_a="gen")
                err = float(np.max(abs(K @ j - b)) / max(1e-30, np.max(abs(b))))
                if not err < 1e-8:
                    raise ArithmeticError("unresolved loaded edge equations")
                v += M[-2:, ids] @ j
            result.append(dict(**self.board.metrics(g, *v), residual=err))
        return result

    def optimize(self, weight=200.0, target=15.0, ceiling_db=None, adaptive=True):
        """Minimize the mean score on the stored band, with an optional worst-dB limit."""
        if type(adaptive) is not bool or any(
            isinstance(x, (bool, np.bool_)) for x in (weight, target, ceiling_db)
        ):
            raise ValueError("expected numeric weights and a Boolean adaptive flag")
        if not (
            np.isfinite(weight)
            and weight >= 0
            and np.isfinite(target)
            and target >= 0
            and (ceiling_db is None or np.isfinite(ceiling_db))
        ):
            raise ValueError("expected finite, nonnegative score weights and finite ceiling")
        from .planner import synthesize

        n = len(self.family.locations)
        count = 1 << n
        objective = np.zeros(count)
        peak = np.full(count, -np.inf)
        program = synthesize(self.controls, n)[0] if adaptive else None
        for g, M in zip(self.frequencies, self.matrices):
            v = self.family.evaluate(dict(ghz=g), (M, self.controls), program)
            power = v[:, 0] ** 2 + v[:, 1] ** 2
            objective += weight * power + (target - v[:, 2]) ** 2
            peak = np.maximum(peak, 10 * np.log10(np.maximum(power, np.finfo(float).tiny)))
        valid = np.ones(count, dtype=bool) if ceiling_db is None else peak <= ceiling_db
        if not valid.any():
            return dict(
                status="unresolved", reason="No layout meets the sampled ceiling.", eligible=0
            )
        code = int(np.argmin(np.where(valid, objective, np.inf)))
        fresh = self.solve(code)
        cost = sum(
            weight * sum(z * z for z in m["s11"]) + (target - m["directivity"]) ** 2 for m in fresh
        )
        if abs(cost - objective[code]) >= 1e-7 or (
            ceiling_db is not None and max(m["reflection_db"] for m in fresh) > ceiling_db
        ):
            raise ArithmeticError("selected assignment failed the independent check")
        return dict(
            status="checked",
            code=code,
            eligible=int(valid.sum()),
            layouts=count,
            samples=len(self.frequencies),
            objective=float(cost / len(fresh)),
            worst_db=float(peak[code]),
            frequency_ghz=float(self.frequencies[np.argmax([m["reflection_db"] for m in fresh])]),
            tiles=self.board.rows(self.family.map(code)),
            observations=fresh,
        )
