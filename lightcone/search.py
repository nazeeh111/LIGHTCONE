"""Speculative edits over a persistent Green operator. No solver calls on misses."""

import ctypes as ct
import time
import weakref
from functools import lru_cache
from pathlib import Path

import numpy as np

from .antenna import SEED, Board
from .compile import peak_bytes


@lru_cache(maxsize=1)
def library():
    here = Path(__file__).resolve().parent
    paths = list(here.glob("_engine*.so")) + [here.parent / "build" / "liblightcone.so"]
    try:
        lib = ct.CDLL(str(next(p for p in paths if p.is_file())))
    except StopIteration as ex:
        raise RuntimeError("Run make or install the LIGHTCONE package first") from ex
    p, i = ct.c_void_p, ct.c_int
    lib.lc_create.argtypes = [i, p, p, p, i, ct.c_double]
    lib.lc_create.restype = p
    lib.lc_destroy.argtypes = [p]
    lib.lc_destroy.restype = None
    lib.lc_edit.argtypes = [p, i, p, i, p]
    lib.lc_edit.restype = i
    lib.lc_error.restype = ct.c_char_p
    return lib


class Pivots:
    """Solve many principal constraints on a reciprocal matrix.

    For an index set A the solution is j = drive + scatter, where scatter is
    supported on A and (G j)[A] = 0. Observations are drive.T G j and probe.T j.
    edit(ids) is speculative unless accept=True. Instances are thread-confined.
    """

    def __init__(self, G, drive, probe, depth=512, scale=0.0):
        lib = library()
        a, b, c = [
            np.require(v, dtype=np.complex128, requirements=["C", "A"]) for v in (G, drive, probe)
        ]
        n = len(b)
        if (
            b.shape != (n,)
            or c.shape != (n,)
            or a.shape != (n, n)
            or not n
            or not all(np.isfinite(x).all() for x in (a, b, c))
        ):
            raise ValueError("finite square matrix and matching vectors required")
        if np.linalg.norm(a - a.T) > 1e-8 * np.linalg.norm(a):
            raise ValueError("response must be complex symmetric")
        self.n = n
        self.ptr = lib.lc_create(n, a.ctypes.data, b.ctypes.data, c.ctypes.data, depth, scale)
        if not self.ptr:
            raise ValueError(lib.lc_error().decode())
        self.release = weakref.finalize(self, lib.lc_destroy, self.ptr)
        self.stats = {}
        self.edit()

    def edit(self, ids=(), accept=False):
        if not self.release.alive:
            raise RuntimeError("closed response")
        a = np.asarray(ids)
        if a.ndim != 1 or (
            a.size and (a.dtype.kind not in "iu" or a.min() < 0 or a.max() >= self.n)
        ):
            raise ValueError("expected 1D edge indices")
        i = np.ascontiguousarray(a, dtype=np.int32)
        out = np.empty(8)
        lib = library()
        if lib.lc_edit(self.ptr, len(i), i.ctypes.data, accept, out.ctypes.data):
            raise ArithmeticError(lib.lc_error().decode())
        self.stats = dict(
            pivot_ratio=float(out[4]), revision=int(out[5]), pending=int(out[6]), folds=int(out[7])
        )
        return complex(*out[:2]), complex(*out[2:4])


class Experiment:
    def __init__(self, responses, board=None, tiles=None, depth=512):
        self.board = board or Board()
        self.data = list(responses)
        if not self.data or depth < 24:
            raise ValueError("expected at least one response and a depth of 24 or more")
        self.tiles = self.board.initial() if tiles is None else tiles.copy()
        self.mask = self.board.mask(self.tiles)
        self.depth = depth
        self._reset()

    def _reset(self):
        self.pivots = []
        active = np.flatnonzero(self.mask)
        width = min(self.depth, 64)
        for r in self.data:
            p = Pivots(r["G"], self.board.port, r["L"], depth=self.depth, scale=0.01)
            for a in range(0, len(active), width):
                p.edit(active[a : a + width], True)
            self.pivots.append(p)
        self.metrics = self._measure((), False)

    def _measure(self, ids, accept):
        return [
            self.board.metrics(r["ghz"], *p.edit(ids, accept))
            for r, p in zip(self.data, self.pivots)
        ]

    def trial(self, tiles, accept=False):
        mask = self.board.mask(tiles)
        ids = np.flatnonzero(mask ^ self.mask)
        if not len(ids):
            return self.metrics
        if len(ids) > self.depth:
            raise ValueError("branch too wide, reinitialize with the new map")
        try:
            result = self._measure(ids, accept)
        except Exception:
            if accept:
                self._reset()
            raise
        if accept:
            self.mask = mask
            self.tiles = tiles.copy()
            self.metrics = result
        return result

    def check(self, tol=1e-7):
        fresh = [self.board.solve(r, self.tiles)[0] for r in self.data]
        error = discrepancy(self.metrics, fresh)
        if not (error <= tol):
            raise ArithmeticError(f"fresh solve differs by {error:g}")
        return error


def discrepancy(a, b):
    if len(a) != len(b) or not a:
        raise ValueError("unmatched band")
    return float(
        max(
            max(
                np.linalg.norm(np.subtract(x["s11"], y["s11"])),
                abs(x["directivity"] - y["directivity"]),
            )
            for x, y in zip(a, b)
        )
    )


def score(band):
    return sum(m["objective"] for m in band)


def draws(seed=SEED):
    """32-bit MT19937 followed by unbiased multiply-high range reduction."""
    gen = np.random.RandomState(seed & 0xFFFFFFFF)
    while True:
        yield from map(int, gen.randint(0, 2**32, size=4096, dtype=np.uint32))


def search(responses, board=None, seed=SEED, depth=512, limit=10000, check_every=0, report=None):
    start, cpu = time.perf_counter(), time.process_time()
    b = board or Board()
    rng = draws(seed)
    ex = Experiment(responses, b, depth=depth)
    init = time.perf_counter() - start
    original = ex.metrics
    best = score(ex.metrics)
    m = b.mid
    size = (m + 1) ** 2 - 1
    pending = list(range(size))
    history = []
    last = -1
    checked = []
    accepted = 0
    probe_time = commit_time = 0.0
    while pending and len(history) < limit:
        remaining = len(pending)
        while True:
            product = next(rng) * remaining
            if (product & 0xFFFFFFFF) >= 2**32 % remaining:
                break
        slot = product >> 32
        pick = pending[slot]
        pending[slot] = pending[-1]
        pending.pop()
        y, x = divmod(pick, m + 1)
        if last == pick or (x == m - 1 and y == m):
            continue
        last = pick
        t = time.perf_counter()
        tile = b.flip(ex.tiles, x, y)
        band = ex.trial(tile)
        objective = score(band)
        probe_time += time.perf_counter() - t
        accept = objective < best
        history.append([x, y, objective, accept])
        if accept:
            t = time.perf_counter()
            updated = ex.trial(tile, True)
            commit_time += time.perf_counter() - t
            if discrepancy(updated, band) > 1e-7:
                raise ArithmeticError("stale branch at commit")
            best = score(updated)
            accepted += 1
            pending = list(range(size))
            if report:
                report(len(history), accepted, best)
            if check_every and accepted % check_every == 0:
                checked.append(ex.check())
    checked.append(ex.check())
    return dict(
        seed=seed,
        depth=depth,
        initial=original,
        final=ex.metrics,
        initial_score=score(original),
        score=best,
        tiles=b.rows(ex.tiles),
        trials=len(history),
        accepted=accepted,
        exhausted=not pending,
        history=history,
        max_fresh_error=max(checked),
        fresh_checks=len(checked),
        init_s=init,
        probes_s=probe_time,
        commits_s=commit_time,
        cpu_s=time.process_time() - cpu,
        wall_s=time.perf_counter() - start,
        peak_bytes=peak_bytes(),
        folds=ex.pivots[0].stats["folds"],
    )
