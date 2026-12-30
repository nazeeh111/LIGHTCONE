"""Certified sparse experiments on finite, unscreened 3-D cubic lattices.

The background is never materialized. Only the points driven by sources or
sinks enter a solve. Off-patch nonnegative diagonal losses may vary arbitrarily
inside declared regions. Images can enforce grounded faces exactly.

The mathematical contract, including the two tail estimates, is in
papers/03-lattice.md. The standard-library verifier shares no runtime code.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod

import numpy as np

SPLIT = 64
TERMS = 640
ORDER = 18
LIMIT = 32
DEN = 1 << 72
PI_LO = Q(314159265358979323846264338327950288419716939937510, 10**50)
PI_HI = PI_LO + Q(1, 10**50)


def _mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def _weights():
    """Poisson uniformization weights in common integer units."""
    n = TERMS
    lam = 6 * SPLIT
    w = [factorial(n)]
    for j in range(1, n + 1):
        w.append(w[-1] * lam // j)
    delta = (lam * w[-1] + n - lam) // (n + 1 - lam)
    out = [0] * n
    s = 0
    b = 1
    for k in reversed(range(n)):
        s += w[k + 1]
        out[k] = s * b
        b *= 6
    return out, b * (s + w[0]), b * delta, b * (w[-1] + delta) * SPLIT


@lru_cache(1)
def weights():
    return _weights()


def walks(r, n):
    """Number of walks from the origin, at k = 0,...,n-1. Eight Euler states."""
    d = sum(r)
    if d >= n:
        return [0] * n
    c = [sum(-(x + 1) if s >> i & 1 else x for i, x in enumerate(r)) for s in range(8)]
    current = [factorial(d) // prod(factorial(x) for x in r)] + [0] * 7
    out = [0] * d + [current[0]]
    for k in range(d + 1, n):
        v = [0] * 8
        # Only one parity of states is live at each step.
        for s in (1, 2, 4, 7) if (k - d) % 2 else (0, 3, 5, 6):
            numerator = 2 * k * (current[s ^ 1] + current[s ^ 2] + current[s ^ 4])
            v[s], remainder = divmod(numerator, k - c[s])
            if remainder:
                raise ArithmeticError("nonintegral walk recurrence")
        current = v
        out.append(v[0])
    return out


def _short(r):
    a, den, excess, last = weights()
    val = sum(x * y for x, y in zip(walks(r, TERMS), a, strict=True))
    return Q(val, den + excess), Q(val + last, den)


@lru_cache(LIMIT + 1)
def _axis(n):
    """Integer coefficients of the normalized heat expansion at t=SPLIT/u."""
    a, b = [1], [1, -2]
    for _ in range(n):
        z = _mul([2, -4], b)
        for i, v in enumerate(a):
            z[i] -= v
        a, b = b, z
    # All series denominators are powers of two. Use one denominator
    # for every coefficient to keep products and convolutions exact.
    base = [comb(2 * k, k) * 4 ** (ORDER - 1 - k) for k in range(ORDER)]
    coeff = _mul(a, base)
    scale = 8 * SPLIT
    den = 4 ** (ORDER - 1) * scale ** (len(coeff) - 1)
    moment = 1
    for k in range(len(coeff)):
        coeff[k] *= moment * scale ** (len(coeff) - 1 - k)
        moment *= 2 * k + 1
    # Bound the polynomial where s^2 > 1/2 via a second Gaussian.
    size = Q(sum(abs(x) << k for k, x in enumerate(coeff)), den)
    decay = Q(3, 8) ** SPLIT
    err = (
        2 * Q(prod(range(1, 2 * ORDER, 2)), scale**ORDER)
        + 4 * isqrt(SPLIT) * decay**2
        + 2 * size * decay
    )
    return coeff, den, err


def _sqrt_bounds(q):
    scale = 1 << 180
    a = isqrt(q.numerator * scale * scale // q.denominator)
    return Q(a, scale), Q(a + 1, scale)


def _long(r):
    p = [1]
    den = 1
    size = Q(1)
    for n in r:
        c, d, e = _axis(n)
        p = _mul(p, c)
        den *= d
        size *= 2 + e
    # Integral in u = sqrt(SPLIT/t) on [0,1].
    integral = sum(Q(x, 2 * k + 1) for k, x in enumerate(p)) / den
    remainder = size - 8
    a = _sqrt_bounds(16 * SPLIT * PI_LO**3)[0]
    b = _sqrt_bounds(16 * SPLIT * PI_HI**3)[1]
    return max(Q(0), integral - remainder) / b, (integral + remainder) / a


@lru_cache(4096)
def _kernel(r):
    lo, hi = _short(r)
    a, b = _long(r)
    return int((lo + a) * DEN), -int((-(hi + b) * DEN) // 1)


def green(displacement):
    """Proved lower and upper endpoints of the infinite-space unit Green entry."""
    if len(displacement) != 3 or any(type(v) is not int for v in displacement):
        raise ValueError("expected three integer offsets")
    r = tuple(sorted(map(abs, displacement)))
    if r[2] > LIMIT:
        return Q(0), Q(7, 12 * r[2])
    a, b = _kernel(r)
    return Q(a, DEN), Q(b, DEN)


def _point(x, shape=None):
    if type(x) not in (tuple, list) or len(x) != 3 or any(type(z) is not int for z in x):
        raise ValueError("expected three integer coordinates")
    if shape and any(not 0 <= i < n for i, n in zip(x, shape)):
        raise ValueError("coordinate outside the grid")
    return tuple(x)


def _ports(rows, shape, sink):
    if type(rows) is not list or len(rows) > 64:
        raise ValueError("use at most 64 sparse sites per field")
    out = {}
    for row in rows:
        if set(row) != {"at", "value"} or type(row["value"]) is not int:
            raise ValueError("expected an integer coefficient at a point")
        x = _point(row["at"], shape)
        val = row["value"]
        if x in out or abs(val) > 2**24 or (sink and val < 0):
            raise ValueError("expected distinct sites with admissible values")
        out[x] = val
    return {x: v for x, v in out.items() if v}


def _gap(a, b, c, d):
    """Chebyshev separation of two closed integer cuboids."""
    return max(0, *[max(x - w, z - y) for x, y, z, w in zip(a, b, c, d)])


def _potential(points, x):
    v = near = far = Q(0)
    for p, q in points.items():
        offset = tuple(i - j for i, j in zip(p, x))
        lo, hi = green(offset)
        v += q * (lo + hi) / 2
        if max(map(abs, offset)) > LIMIT:
            far += abs(q) * (hi - lo) / 2
        else:
            near += abs(q) * (hi - lo) / 2
    return v, near, far


def _envelope(points, region):
    """Compare a monopole sum to a first-moment estimate at the same wall."""
    if not points:
        return Q(0), Q(0)
    left, h = region
    low = tuple(map(min, zip(*points)))
    high = tuple(map(max, zip(*points)))
    r = _gap(low, high, left, h)
    simple = Q(0)
    for p, q in points.items():
        d = _gap(p, p, left, h)
        simple += abs(q) * (Q(7, 12 * d) if d else Q(5, 4))
    if not r:
        return simple, simple
    anchor = tuple((a + b) // 2 for a, b in zip(low, high))
    moment = sum(abs(q) * sum(abs(u - v) for u, v in zip(p, anchor)) for p, q in points.items())
    bound = abs(sum(points.values())) * Q(7, 12 * r) + moment * Q(4 + 2 * r.bit_length(), r * r)
    return min(simple, bound), simple


@dataclass(frozen=True)
class Lattice:
    """Finite grounded box, sparse exact sources, optional exterior passive zones."""

    shape: tuple
    sources: dict
    sinks: dict
    probe: tuple
    zones: tuple
    tolerance: Q

    @classmethod
    def parse(cls, doc):
        keys = {"schema", "law", "shape", "sources", "sinks", "probe", "boundary", "tolerance"}
        if (
            not keys <= set(doc)
            or set(doc) - keys - {"passive_zones"}
            or doc["schema"] != "lightcone/1"
            or doc["law"] != "sparse_heat"
            or doc["boundary"] != "dirichlet_zero"
        ):
            raise ValueError("invalid sparse_heat program")
        shape = _point(doc["shape"])
        if not all(1 <= n <= 2**52 for n in shape):
            raise ValueError("expected positive grid extents at most 2^52")
        zones = []
        for zone in doc.get("passive_zones", []):
            if set(zone) != {"lo", "hi"}:
                raise ValueError("a zone needs lo and hi")
            lo, hi = _point(zone["lo"], shape), _point(zone["hi"])
            if any(not a < b <= n for a, b, n in zip(lo, hi, shape)):
                raise ValueError("invalid passive-loss region")
            zones.append((lo, tuple(v - 1 for v in hi)))
        if type(doc["tolerance"]) not in (str, int):
            raise ValueError("exact tolerance requires an integer or quoted rational")
        tol = Q(str(doc["tolerance"]))
        if tol < 0:
            raise ValueError("nonnegative tolerance required")
        return cls(
            shape,
            _ports(doc["sources"], shape, False),
            _ports(doc["sinks"], shape, True),
            _point(doc["probe"], shape),
            tuple(zones),
            tol,
        )

    def _images(self, point, faces):
        opts = []
        for x, n, s in zip(point, self.shape, faces):
            opts.append([(x, 1)] + ([((-2 - x if s == -1 else 2 * n - x), -1)] if s else []))
        for a, b, c in product(*opts):
            yield (a[0], b[0], c[0]), a[1] * b[1] * c[1]

    def propose(self, faces):
        """Untrusted LAPACK solution of a system on just the modified points."""
        coords = list(self.sinks)
        if not coords:
            return []

        def entry(x, y):
            return float(
                sum(
                    sign * sum(green(tuple(a - b for a, b in zip(x, p)))) / 2
                    for p, sign in self._images(y, faces)
                )
            )

        rhs = np.array(
            [sum((q * entry(x, p) for p, q in self.sources.items()), 0.0) for x in coords]
        )
        K = np.array([[self.sinks[y] * entry(x, y) for y in coords] for x in coords])
        v = np.linalg.solve(np.eye(len(K)) + K, rhs)
        return [int(round(float(x) * 2**56)) for x in v]

    def check(self, faces, nums):
        if len(faces) != 3 or any(type(x) is not int or abs(x) > 1 for x in faces):
            raise ValueError("choose zero or one grounded face on each axis")
        if len(nums) != len(self.sinks) or any(type(v) is not int for v in nums):
            raise ValueError("one dyadic witness per sink")
        trial = {p: Q(n, 2**56) for p, n in zip(self.sinks, nums)}
        drives = dict(self.sources)
        for p, m in self.sinks.items():
            drives[p] = drives.get(p, 0) - m * trial[p]
        pts = {x: q * sign for p, q in drives.items() if q for x, sign in self._images(p, faces)}
        regions = list(self.zones)
        for i, (n, s) in enumerate(zip(self.shape, faces)):
            for side in (-1, 1):
                if s != side:
                    edge = -1 if side < 0 else n
                    lo = tuple(edge if j == i else 0 for j in range(3))
                    hi = tuple(edge if j == i else x - 1 for j, x in enumerate(self.shape))
                    regions.append((lo, hi))
        walls = [_envelope(pts, reg) for reg in regions]
        outside = max(q for q, _ in walls)
        naive = max(q for _, q in walls)
        mismatch = near = far = Q(0)
        for p, w in trial.items():
            v, e, f = _potential(pts, p)
            mismatch = max(mismatch, abs(w - v))
            near = max(near, e)
            far = max(far, f)
        value, rounding, distant = _potential(pts, self.probe)
        radius = rounding + distant + max(mismatch + near + far, outside)
        parts = dict(
            kernel_at_probe=rounding,
            remote_at_probe=distant,
            sink_defect=mismatch,
            kernel_at_sinks=near,
            remote_at_sinks=far,
            boundary_and_zones=outside,
            without_cancellation=naive,
        )
        return dict(
            status="certified" if radius <= self.tolerance else "unresolved",
            scope="discrete",
            center=str(value),
            radius=str(radius),
            parts={k: str(v) for k, v in parts.items()},
        )

    def solve(self):
        sites = set(self.sources) | set(self.sinks)
        if not sites:
            sites = {self.probe}
        nearest = []
        for d, n in enumerate(self.shape):
            a = min(p[d] + 1 for p in sites)
            b = min(n - p[d] for p in sites)
            nearest.append((-1 if a <= b else 1) if min(a, b) <= LIMIT // 2 else 0)
        choices = [[0, 0, 0]]
        if any(nearest):
            choices.append(nearest)
        best = None
        steps = []
        for faces in choices:
            try:
                nums = self.propose(faces)
            except np.linalg.LinAlgError:
                nums = [0] * len(self.sinks)
            result = self.check(faces, nums)
            steps.append(dict(faces=faces, radius=result["radius"], status=result["status"]))
            if best is None or Q(result["radius"]) < Q(best[0]["radius"]):
                best = (result, dict(faces=faces, dyadic_sink_values=nums))
            if result["status"] == "certified":
                break
        return best[0], best[1], steps


def solve_lattice(doc):
    w = Lattice.parse(doc)
    claim, witness, steps = w.solve()
    return dict(
        schema="lightcone.sparse-heat-evidence/1",
        world=doc,
        claim=claim,
        witness=witness,
        steps=steps,
        grid_points=str(prod(w.shape)),
    )
