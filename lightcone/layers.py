"""Power comparisons for entire families of discontinuous binary dielectrics.

The input contains slab balances and an upper bound on cross-sectional
mixing. A Schur complement at the source wave replaces both unknown
three-dimensional functions by two small exact solves and an error bound.
"""

from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt

from .periodic import NAMES, _number

PRECISION = 10**36
SCOPE = "normalized power in the continuous binary periodic Maxwell family and a prefix of cubic Galerkin spaces"


def _uproot(x):
    return F(1 + isqrt((x.numerator * PRECISION**2 - 1) // x.denominator), PRECISION) if x else F(0)


@dataclass(frozen=True)
class _Complex:
    x: F
    y: F = F(0)

    @property
    def norm(self):
        return self.x * self.x + self.y * self.y

    def __add__(self, b):
        return _Complex(self.x + b.x, self.y + b.y)

    def __sub__(self, b):
        return _Complex(self.x - b.x, self.y - b.y)

    def __mul__(self, b):
        return _Complex(self.x * b.x - self.y * b.y, self.x * b.y + self.y * b.x)

    def __truediv__(self, b):
        p = self * _Complex(b.x, -b.y)
        return _Complex(p.x / b.norm, p.y / b.norm)

    def pack(self):
        return [str(self.x), str(self.y)]


def validate_binary(doc):
    if (
        type(doc) is not dict
        or set(doc)
        != {
            "schema",
            "law",
            "wave",
            "polarization",
            "loss",
            "slabs",
            "mixing",
            "margin",
            "left",
            "right",
        }
        or doc["schema"] != "lightcone/1"
        or doc["law"] != "binary_maxwell"
    ):
        raise ValueError("expected a binary_maxwell program")
    if (
        type(doc["slabs"]) is not int
        or not 1 <= doc["slabs"] <= 10**100
        or type(doc["wave"]) is not list
        or len(doc["wave"]) != 3
        or any(type(i) is not int or abs(i) > 10**8 for i in doc["wave"])
        or type(doc["polarization"]) is not list
        or len(doc["polarization"]) != 3
    ):
        raise ValueError("expected a 3D drive and positive slab count")
    if (
        not any(list(map(_number, doc["polarization"])))
        or _number(doc["loss"]) <= 0
        or _number(doc["margin"]) < 0
        or not 0 <= _number(doc["mixing"]) <= 1
    ):
        raise ValueError("invalid drive, loss or tolerance")
    media = []
    for key in NAMES:
        d = doc[key]
        if (
            type(d) is not dict
            or set(d) != {"axis", "low", "high", "fraction"}
            or d["axis"] not in ("x", "y", "z")
        ):
            raise ValueError("expected a binary medium and its axis")
        lo, hi, f = map(_number, (d["low"], d["high"], d["fraction"]))
        if not 0 < lo < hi or not 0 < f < 1:
            raise ValueError("invalid binary phase parameters")
        media.append(("xyz".index(d["axis"]), lo, hi, f))
    return media


def _field(wave, b, loss, mean, other, variance, axis):
    """Invert the isotropic symbol, then apply one rank-one update."""
    shift = _Complex(-mean, loss)
    scale = shift + _Complex(sum(k * k for k in wave))

    def isotropic(z):
        projection = _Complex(sum(k * x for k, x in zip(wave, z, strict=True))) / shift
        return [
            (_Complex(x) + _Complex(k) * projection) / scale for k, x in zip(wave, z, strict=True)
        ]

    coarse = isotropic(b)
    column = isotropic([int(i == axis) for i in range(3)])
    k = _Complex(variance) / _Complex(other, -loss)
    correction = coarse[axis] * k / (_Complex(F(1)) + column[axis] * k)
    return coarse, [x - y * correction for x, y in zip(coarse, column, strict=True)]


def _error(alpha, loss, high, rho, other, mixing, primitive, s, variance):
    # T is the compression of the longitudinal projection. Its distance
    # to the axial projector and its failure to be idempotent control the
    # correction from all unresolved longitudinal interactions.
    angle = min(F(1), mixing + s * primitive)
    defect = min(F(1, 4), angle)
    root = _uproot(defect)
    energy = mixing / alpha + (1 + s / alpha) * primitive
    magnitude = _uproot(energy / alpha)
    coeff = _uproot((alpha + high) ** 2 + loss**2)
    residual = rho * root / other + coeff * magnitude
    correction = rho * defect / other**2 + 2 * rho * root * magnitude / other + coeff * magnitude**2
    return variance * (angle / other + energy + correction + residual**2 / loss)


def _medium(medium, q, b, g, mixing, primitive):
    axis, lo, hi, f = medium
    mean = lo + f * (hi - lo)
    other = hi + lo - mean
    variance = f * (1 - f) * (hi - lo) ** 2
    rho = max(f, 1 - f) * (hi - lo)
    coarse, continuum = _field(q, b, g, mean, other, variance, axis)

    def power(v):
        return -sum(x * y.y for x, y in zip(b, v, strict=True))

    def square(v):
        return sum(z.norm for z in v)

    def penalty(a):
        return _error(a, g, hi, rho, other, mixing, primitive, sum(k * k for k in q), variance)

    # This is a free parameter of the proof, not a material parameter.
    candidates = [F(2) ** i for i in range(-5, 18)]
    alpha = min(candidates, key=penalty)
    error = penalty(alpha)
    u = power(continuum)
    radius = square(continuum) * error * (1 + error / g)
    v = power(coarse)
    factor = variance * square(coarse) / g
    return dict(
        alpha=str(alpha),
        coarse=[y.pack() for y in coarse],
        effective=[y.pack() for y in continuum],
        operator_error=str(error),
        power_center=str(u),
        power_radius=str(radius),
        grid_center=str(v),
        grid_factor=str(factor),
    ), (u, radius, v, factor, abs(q[axis]))


def _win(low, high, margin):
    return "right" if low > margin else "left" if high < -margin else "unresolved"


def compare_layers(doc):
    """Certify a material decision without meshing or specifying the internal interfaces."""
    media = validate_binary(doc)
    q = doc["wave"]
    b = tuple(map(_number, doc["polarization"]))
    g, w, margin = map(_number, (doc["loss"], doc["mixing"], doc["margin"]))
    primitive = F(4, doc["slabs"] ** 2)
    terms, stats = {}, []
    for label, m in zip(NAMES, media, strict=True):
        item, numbers = _medium(m, q, b, g, w, primitive)
        terms[label] = item
        stats.append(numbers)
    a, c = stats
    d = c[0] - a[0]
    rad = a[1] + c[1]
    fine = _win(d - rad, d + rad, margin)
    direction = c[2] - a[2]

    def bound(n):
        return sum(t[3] * (w + (n + t[4]) ** 2 * primitive) for t in stats)

    start = max(map(abs, q))
    if abs(direction) - bound(start) > margin:
        lo, hi = start, 1 + 2 * start
        while abs(direction) - bound(hi) > margin:
            hi = 2 * hi
        while hi > lo + 1:
            mid = (lo + hi) // 2
            if abs(direction) - bound(mid) > margin:
                lo = mid
            else:
                hi = mid
        n = lo
        coarse = "right" if direction > 0 else "left"
        prefix = [start, n]
        floor = abs(direction) - bound(n)
    else:
        prefix = None
        floor = None
        coarse = "unresolved"
    answered = "unresolved" not in (coarse, fine)
    claim = dict(
        status="certified" if answered else "unresolved",
        scope=SCOPE,
        continuous_gap=[str(d - rad), str(d + rad)],
        continuous_winner=fine,
        grid_prefix=prefix,
        grid_winner=coarse,
        grid_lead=str(floor) if floor is not None else None,
        reversal=(fine != coarse) if answered else None,
    )
    return dict(schema="lightcone.binary-power/1", world=deepcopy(doc), witness=terms, claim=claim)
