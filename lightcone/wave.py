"""Finite-speed time-domain compiler with reusable nonlinear port histories."""

import ctypes as ct
import hashlib
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np


@lru_cache(maxsize=1)
def _lib():
    path = Path(__file__).resolve().parents[1] / "build" / "wave.so"
    if not path.exists():
        path = next(Path(__file__).parent.glob("_wave*.so"), None)
        if path is None:
            raise RuntimeError("build the wave library with make")
    lib = ct.CDLL(str(path))
    i, p = ct.c_int, ct.c_void_p
    lib.lc_propagate.argtypes = [i] * 5 + [p] * 3 + [i, i] + [p] * 6
    lib.lc_propagate.restype = ct.c_longlong
    lib.lc_futures.argtypes = [i] * 4 + [p] * 6
    lib.lc_futures.restype = i
    return lib


def _as(x, shape):
    a = np.require(np.broadcast_to(x, shape), dtype=np.float64, requirements=["C", "A"])
    if not np.isfinite(a).all():
        raise ValueError("wave inputs must be finite")
    return a


@dataclass(frozen=True)
class WaveTrace:
    G: np.ndarray
    updates: int
    dense_updates: int
    columns: tuple
    fingerprint: str
    baseline: np.ndarray
    initial_updates: int

    def __post_init__(self):
        a = np.array(self.G, order="C", dtype=float, copy=True)
        if a.ndim != 3 or a.shape[1] != a.shape[2] or not np.isfinite(a).all():
            raise ValueError("invalid impulse response")
        a.flags.writeable = False
        object.__setattr__(self, "G", a)
        initial = _as(self.baseline, (len(a) + 1, a.shape[1])).copy()
        initial.flags.writeable = False
        object.__setattr__(self, "baseline", initial)

    def solve(self, drive, stiffness=0.0, cubic=0.0, workers=1):
        """Arrays broadcast to (time, ports, experiments) or (time, ports)."""
        T, P, _ = self.G.shape
        inputs = [np.asarray(x) for x in (drive, stiffness, cubic)]
        if any(x.ndim == 3 for x in inputs):
            inputs = [x[..., None] if x.ndim in (1, 2) else x for x in inputs]
            shape = np.broadcast_shapes((T, P, 1), *(v.shape for v in inputs))
        else:
            shape = np.broadcast_shapes((T, P), *(v.shape for v in inputs))
        if shape[:2] != (T, P) or len(shape) not in (2, 3):
            raise ValueError("expected time by ports, optionally by batch")
        if math.prod(shape) > 2**27:
            raise ValueError("split experiments into smaller batches")
        block = [_as(x, shape) for x in inputs]
        out = np.empty(shape)
        B = shape[2] if len(shape) == 3 else 1
        if _lib().lc_futures(
            T,
            P,
            B,
            workers,
            self.G.ctypes.data,
            *(x.ctypes.data for x in block),
            out.ctypes.data,
            self.baseline.ctypes.data,
        ):
            raise ValueError("invalid ensemble shape, worker count or memory")
        if not np.isfinite(out).all():
            raise ArithmeticError("unstable feedback program")
        return out

    def program(self, controller):
        """Causal Python controller. It receives a copy of prior port measurements."""
        T, P, _ = self.G.shape
        y = np.zeros((T, P))
        force = np.zeros_like(y)
        for t in range(T):
            force[t] = controller(t, y[:t].copy())
            y[t] = self.baseline[t + 1] + np.einsum("ts,tsr->r", force[: t + 1], self.G[t::-1])
        if not np.isfinite(y).all():
            raise ArithmeticError("nonfinite controller trajectory")
        return y

    def backward(self, drive, stiffness, cubic, cotangent):
        """Reverse sweep for one scalar loss. Returns derivatives for every time and port."""
        y = self.solve(drive, stiffness, cubic)
        if y.ndim != 2:
            raise ValueError("differentiate one experiment at a time")
        grad = _as(cotangent, y.shape).copy()
        w = np.zeros_like(grad)
        prev = np.vstack((self.baseline[:1], y[:-1]))
        local = _as(stiffness, y.shape) + 3 * _as(cubic, y.shape) * prev**2
        for t in reversed(range(len(y))):
            w[t] = np.einsum("tr,tsr->s", grad[t:], self.G[: len(y) - t])
            if t:
                grad[t - 1] -= w[t] * local[t]
        return w, -w * prev, -w * prev**3


class WaveWorld:
    """Unit-grid wave with zero exterior ghosts. Velocity is the initial backward difference."""

    def __init__(
        self, shape, ports, steps, speed2=0.25, damping=0.015, displacement=None, velocity=None
    ):
        self.shape = tuple(shape)
        if (
            len(self.shape) != 3
            or any(type(n) is not int or not 0 < n <= 10000 for n in self.shape)
            or math.prod(self.shape) > 2**28
            or type(steps) is not int
            or not 1 <= steps <= 20000
        ):
            raise ValueError("invalid wave volume or horizon")
        sites = np.asarray(ports)
        if (
            sites.ndim != 2
            or sites.shape[1] != 3
            or not 1 <= len(sites) <= 256
            or sites.dtype.kind not in "iu"
            or np.any(sites < 0)
            or np.any(sites >= self.shape)
            or len(np.unique(sites, axis=0)) != len(sites)
        ):
            raise ValueError("expected distinct grid ports")
        self.ports = np.array(sites, dtype=np.int32, order="C", copy=True)
        self.steps = steps
        self.speed2 = _as(speed2, self.shape).copy()
        self.damping = _as(damping, self.shape).copy()
        if (
            np.any(self.speed2 < 0)
            or np.any(self.damping < 0)
            or np.any(self.damping > 1)
            or np.any(12 * self.speed2 + 2 * self.damping > 4)
        ):
            raise ValueError("base stencil exceeds stability range")
        self.initial = self.prior = None
        if displacement is not None or velocity is not None:
            self.initial = _as(0 if displacement is None else displacement, self.shape).copy()
            self.prior = self.initial - _as(0 if velocity is None else velocity, self.shape)
            if not np.isfinite(self.prior).all():
                raise ValueError("nonfinite initial condition")
            self.initial.flags.writeable = self.prior.flags.writeable = False
        for a in (self.speed2, self.damping, self.ports):
            a.flags.writeable = False

    def fingerprint(self):
        h = hashlib.sha256(repr((self.shape, self.steps)).encode())
        for a in (self.ports, self.speed2, self.damping):
            h.update(a)
        return h.hexdigest()

    def _propagate(self, source, prune, inputs):
        y = np.empty((self.steps, len(self.ports)))
        n = _lib().lc_propagate(
            *self.shape,
            self.steps,
            len(self.ports),
            self.speed2.ctypes.data,
            self.damping.ctypes.data,
            self.ports.ctypes.data,
            source,
            prune,
            *(x.ctypes.data if x is not None else None for x in inputs),
            y.ctypes.data,
            self.initial.ctypes.data if self.initial is not None else None,
            self.prior.ctypes.data if self.prior is not None else None,
        )
        if n < 0 or not np.isfinite(y).all():
            raise ArithmeticError("unresolved propagation")
        return y, n

    def direct(self, drive, stiffness=0.0, cubic=0.0):
        inputs = [_as(a, (self.steps, len(self.ports))) for a in (drive, stiffness, cubic)]
        return self._propagate(-1, False, inputs)[0]

    def compile(self, prune=True, previous=None):
        T, P = self.steps, len(self.ports)
        dense = math.prod(self.shape) * T * P
        selected = list(range(P))
        if T * P * P > 2**27:
            raise ValueError("reduce the number of ports or time horizon")
        G = np.empty((T, P, P))
        if previous is not None:
            other, model = previous
            if (
                other.shape == self.shape
                and T == other.steps
                and np.array_equal(other.ports, self.ports)
                and model.G.shape == (T, P, P)
                and model.fingerprint == other.fingerprint()
            ):
                changed = (self.speed2 != other.speed2) | (self.damping != other.damping)
                G[:] = model.G
                selected = []
                # A modified update row must be reachable from the input AND
                # able to reach an observation. Bound temporary storage by slab.
                for x in range(self.shape[0]):
                    yz = np.argwhere(changed[x])
                    if len(yz) == 0:
                        continue
                    distances = [abs(int(p[0]) - x) + abs(yz - p[1:]).sum(1) for p in self.ports]
                    to_sensor = np.minimum.reduce(distances)
                    selected.extend(
                        i
                        for i, d in enumerate(distances)
                        if i not in selected and np.any(d + to_sensor < T)
                    )
                    if len(selected) == P:
                        break
                selected.sort()
        count = 0
        for j in selected:
            G[:, j, :], n = self._propagate(j, prune, (None,) * 3)
            count += n
        baseline = np.zeros((T + 1, P))
        if self.initial is not None:
            baseline[0] = self.initial[tuple(self.ports.T)]
            baseline[1:] = self.direct(0.0)
        extra = math.prod(self.shape) * T if self.initial is not None else 0
        return WaveTrace(G, count, dense, tuple(selected), self.fingerprint(), baseline, extra)
