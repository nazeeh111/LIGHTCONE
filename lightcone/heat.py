"""Observation-directed, certified steady heat diffusion on a Dirichlet grid.

The discrete equation has unit face conductance and integer reaction and source
values. A reusable adjoint patch is a proposal until its residual is checked.
All Python array coordinates are in (x,y,z) order.
"""

import ctypes as ct
import math
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.fft import dstn
from scipy.sparse.linalg import LinearOperator, cg

DEFAULT_BITS = 40
ROOT = Path(__file__).resolve().parents[1]


def _array(a, shape, kind):
    x = np.asarray(a)
    if x.dtype.kind not in "iu" or x.size == 0 or x.ndim not in (0, 3):
        raise ValueError(f"{kind} must have integer entries")
    low, high = (0, 4096) if kind == "mass" else (-(1 << 24), 1 << 24)
    if int(x.min()) < low or int(x.max()) > high:
        raise ValueError(f"{kind} outside [{low},{high}]")
    x = np.broadcast_to(x, shape).astype(np.int64, copy=True)
    x.flags.writeable = False
    return x


def _stencil(x, mass):
    out = (mass + 6) * x
    for d in range(3):
        a, b = [slice(None)] * 3, [slice(None)] * 3
        a[d] = slice(1, None)
        b[d] = slice(None, -1)
        out[tuple(a)] -= x[tuple(b)]
        out[tuple(b)] -= x[tuple(a)]
    return out


def _exact_sum(arr):
    # Avoid even intermediate signed 64-bit overflow. Bound every reduction chunk.
    a = arr.ravel()
    if not a.size:
        return 0
    largest = max(abs(int(a.max())), abs(int(a.min())), 1)
    stride = max(1, (2**62 - 1) // largest)
    return sum(int(a[k : k + stride].sum(dtype=np.int64)) for k in range(0, len(a), stride))


def _dot(a, b):
    if int(abs(a).max()) * int(abs(b).max()) < 2**62:
        return _exact_sum(a * b)
    return int(np.dot(a.ravel().astype(object), b.ravel().astype(object)))


def direct(mass, b):
    """Separable constant-coefficient solve, or a variable-coefficient reference."""
    shape = b.shape
    if mass.min() == mass.max():
        d = float(mass.flat[0])
        for i, n in enumerate(shape):
            d = d + (4 * np.sin(np.arange(1, n + 1) * np.pi / (2 * (n + 1))) ** 2).reshape(
                tuple(-1 if k == i else 1 for k in range(3))
            )
        return dstn(dstn(b, type=1, norm="ortho") / d, type=1, norm="ortho")
    N = b.size
    A = LinearOperator(
        (N, N), matvec=lambda x: _stencil(x.reshape(shape), mass).ravel(), dtype=float
    )
    inv = 1 / (6.0 + mass.ravel())
    P = LinearOperator((N, N), matvec=lambda x: x * inv, dtype=float)
    y, info = cg(A, b.astype(float).ravel(), M=P, rtol=1e-13, atol=0, maxiter=2000)
    if info:
        raise ArithmeticError(f"unresolved conjugate gradient solve ({info})")
    return y.reshape(shape)


@lru_cache(maxsize=2)
def _kernel(backend):
    name = "metal.dylib" if backend == "metal" else "relax.so"
    path = ROOT / "build" / name
    if not path.is_file():
        installed = list(Path(__file__).parent.glob("_" + backend + "*.so"))
        if not installed:
            raise RuntimeError(f"missing {backend} kernel, run make")
        path = installed[0]
    lib = ct.CDLL(str(path))
    f = lib.lc_metal if backend == "metal" else lib.lc_relax
    f.argtypes = (
        [ct.c_int] * 4
        + [ct.c_void_p] * 4
        + ([ct.c_void_p, ct.c_size_t, ct.c_void_p] if backend == "metal" else [])
    )
    f.restype = ct.c_int
    return f


def relax(mass, b, schedule, backend="cpu"):
    if backend not in ("cpu", "metal"):
        raise ValueError("unknown relaxation backend")
    dtype = np.float32 if backend == "metal" else np.float64
    weights, m, rhs = [
        np.require(v, dtype=dtype, requirements=["C", "A"]) for v in (schedule, mass, b)
    ]
    if (
        m.shape != rhs.shape
        or m.ndim != 3
        or weights.ndim != 1
        or not 1 <= len(weights) <= 100000
        or min(m.shape) < 1
        or max(m.shape) > 16384
        or m.size > 2**29
    ):
        raise ValueError("invalid schedule or volume")
    out = np.empty_like(rhs)
    params = (
        *m.shape[::-1],
        len(weights),
        weights.ctypes.data,
        m.ctypes.data,
        rhs.ctypes.data,
        out.ctypes.data,
    )
    details = {"backend": backend, "iterations": len(weights)}
    if backend == "metal":
        text = ct.create_string_buffer(1024)
        t = ct.c_double()
        if _kernel(backend)(*params, text, len(text), ct.byref(t)):
            raise RuntimeError(text.value.decode())
        details.update(device=text.value.decode(), gpu_s=t.value)
    elif _kernel(backend)(*params):
        raise RuntimeError("native relaxation failed")
    return out, details


def schedule(mass, degree, order, cycles):
    """Synthesize Richardson weights from the box spectrum and bounded mass."""
    if degree not in (1, 2, 4, 8, 16, 32) or not 1 <= cycles <= 2048:
        raise ValueError("unsupported polynomial order")
    gap = sum(4 * math.sin(math.pi / (2 * (n + 1))) ** 2 for n in mass.shape)
    a, b = gap + float(mass.min()), 12.0 - gap + float(mass.max())
    roots = np.cos((np.arange(degree) + 0.5) * np.pi / degree)
    points = (a + b) / 2 + (b - a) / 2 * roots
    if order == "bit_reverse":
        width = degree.bit_length() - 1
        idx = [int(format(j, f"0{width}b")[::-1], 2) for j in range(degree)]
    elif order == "paired":
        idx = [i // 2 if i % 2 == 0 else degree - 1 - i // 2 for i in range(degree)]
    elif order == "ascending":
        idx = list(range(degree))
    else:
        raise ValueError("unknown root order")
    return np.tile(1 / points[idx], cycles)


@dataclass(frozen=True)
class Answer:
    value: Fraction
    numerical: Fraction
    truncation: Fraction
    tolerance: Fraction
    cells: int
    total: int

    @property
    def radius(self):
        return self.numerical + self.truncation

    @property
    def resolved(self):
        return self.radius <= self.tolerance

    def report(self):
        return dict(
            status="certified" if self.resolved else "unresolved",
            value=float(self.value),
            interval=[
                math.nextafter(float(self.value - self.radius), -math.inf),
                math.nextafter(float(self.value + self.radius), math.inf),
            ],
            numerical_bound=str(self.numerical),
            truncation_bound=str(self.truncation),
            tolerance=str(self.tolerance),
            support=self.cells,
            world_cells=self.total,
            model="unspecified",
            measurement="unspecified",
            discretization="unbounded",
        )


@dataclass(frozen=True)
class Patch:
    origin: tuple
    z: np.ndarray
    probe: tuple
    shape: tuple
    bits: int = DEFAULT_BITS

    @property
    def region(self):
        return tuple(slice(i, i + n) for i, n in zip(self.origin, self.z.shape))

    def validate(self):
        if (
            self.z.dtype != np.int64
            or self.z.ndim != 3
            or len(self.origin) != 3
            or len(self.probe) != 3
            or type(self.bits) is not int
            or not 1 <= self.bits <= 58
            or any(
                not 0 <= i <= p < i + n <= N
                for i, p, n, N in zip(self.origin, self.probe, self.z.shape, self.shape)
            )
            or int(self.z.max()) > 2**58
            or int(self.z.min()) < -(2**58)
        ):
            raise ValueError("invalid adjoint support or integer range")

    def residual(self, mass):
        self.validate()
        if int(abs(self.z).max()) * (12 + int(mass[self.region].max())) + (1 << self.bits) >= 2**63:
            raise ArithmeticError("adjoint certificate exceeds exact int64 range")
        residual = _stencil(self.z, mass[self.region])
        residual[tuple(p - i for p, i in zip(self.probe, self.origin))] -= 1 << self.bits
        inside = _exact_sum(abs(residual))
        outside = 0
        for d, (i, n, N) in enumerate(zip(self.origin, self.z.shape, self.shape)):
            if i > 0:
                outside += _exact_sum(abs(self.z.take(0, axis=d)))
            if i + n < N:
                outside += _exact_sum(abs(self.z.take(-1, axis=d)))
        return inside, outside


class Heat:
    """A screened 3D Poisson system with zero exterior temperature."""

    def __init__(self, shape, mass, source):
        self.shape = tuple(shape)
        if (
            len(self.shape) != 3
            or any(type(n) is not int or n < 1 for n in self.shape)
            or math.prod(self.shape) > 2**28
        ):
            raise ValueError("expected a nonempty three-dimensional integer grid")
        self.mass = _array(mass, self.shape, "mass")
        self.source = _array(source, self.shape, "source")
        self.maximum = int(abs(self.source).max())
        floor = int(self.mass.min())
        # Positive reaction gives 1/min(m). For zero screening the 1D quadratic
        # barrier along the shortest dimension still bounds the inverse.
        barrier = Fraction((min(self.shape) + 1) ** 2, 8)
        self.gain = min(Fraction(1, floor), barrier) if floor else barrier

    def check(self, patch, tolerance):
        if patch.shape != self.shape:
            raise ValueError("stale geometry")
        tol = Fraction(str(tolerance))
        if tol < 0:
            raise ValueError("negative tolerance")
        inside, outside = patch.residual(self.mass)
        value = Fraction(_dot(patch.z, self.source[patch.region]), 1 << patch.bits)
        gain = self.gain * self.maximum / (1 << patch.bits)
        return Answer(value, inside * gain, outside * gain, tol, patch.z.size, self.source.size)

    def solve(self, probe, tolerance=1e-6, prior=None, backend="auto", max_cells=None, refine=True):
        probe = tuple(probe)
        if len(probe) != 3 or any(
            type(p) is not int or not 0 <= p < n for p, n in zip(probe, self.shape)
        ):
            raise ValueError("invalid probe")
        if backend not in ("auto", "cpu", "metal", "direct"):
            raise ValueError("invalid backend")
        steps = []
        best = None
        if prior is not None and prior.shape == self.shape and prior.probe == probe:
            previous = self.check(prior, tolerance)
            steps.append(dict(action="reuse", **previous.report()))
            if previous.resolved:
                return previous, prior, steps
            best = previous, prior
        r = 2
        while True:
            origin = tuple(max(0, p - r) for p in probe)
            extent = tuple(min(n, p + r + 1) - o for p, n, o in zip(probe, self.shape, origin))
            if max_cells is not None and math.prod(extent) > max_cells:
                break
            region = tuple(slice(i, i + n) for i, n in zip(origin, extent))
            mass = self.mass[region]
            b = np.zeros(extent)
            b[tuple(p - i for p, i in zip(probe, origin))] = 1
            methods = ["direct"] if backend in ("direct", "auto") else [backend, "direct"]
            for method in methods:
                start = perf_counter()
                try:
                    if method == "direct":
                        z = direct(mass, b)
                        info = dict(backend="sine" if mass.min() == mass.max() else "pcg")
                    else:
                        z, info = relax(mass, b, schedule(mass, 8, "bit_reverse", 8), method)
                    patch = quantize(z, origin, probe, self.shape)
                    answer = self.check(patch, tolerance)
                except (RuntimeError, OSError, ArithmeticError) as ex:
                    steps.append(dict(action="decline", backend=method, reason=str(ex)))
                    continue
                steps.append(
                    dict(
                        action="solve",
                        seconds=perf_counter() - start,
                        bits=patch.bits,
                        **info,
                        **answer.report(),
                    )
                )
                if (
                    refine
                    and not answer.resolved
                    and method == "direct"
                    and answer.truncation <= answer.tolerance
                    and answer.numerical > 0
                ):
                    for bits in (54, 48):
                        try:
                            precise = quantize(z, origin, probe, self.shape, bits)
                            refined = self.check(precise, tolerance)
                        except ArithmeticError:
                            continue
                        steps.append(
                            dict(action="increase precision", bits=bits, **refined.report())
                        )
                        if refined.radius < answer.radius:
                            patch, answer = precise, refined
                        break
                if answer.resolved:
                    return answer, patch, steps
                if best is None or answer.radius < best[0].radius:
                    best = answer, patch
                # Local truncation dominates. There is little to gain by re-solving
                # the same patch at higher precision before enlarging the support.
                if answer.truncation > answer.tolerance and answer.numerical < answer.truncation:
                    break
            if extent == self.shape:
                break
            r *= 2
        if best is None:
            raise ArithmeticError("unresolved within the requested compute budget")
        return *best, steps


def quantize(z, origin, probe, shape, bits=DEFAULT_BITS):
    if not np.isfinite(z).all() or np.max(abs(z)) > 2 ** (58 - bits):
        raise ArithmeticError("adjoint out of dyadic range")
    nums = np.rint(z.astype(float) * (1 << bits)).astype(np.int64)
    nums.flags.writeable = False
    return Patch(origin, nums, probe, shape, bits)
