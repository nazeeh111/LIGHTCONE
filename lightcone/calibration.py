"""Use one matched triplet to estimate a transfer between mesh levels.

The direction and size of a discretization change are empirical. A disk
automorphism keeps passive one-port launches inside the reflection disk.
The acceptance test is exact conditional on an amplitude error radius.
"""

from fractions import Fraction as F
from math import isfinite


def _inside(z):
    z = complex(z)
    if not abs(z) < 1:
        raise ValueError("need a finite reflection inside the unit disk")
    return z


def relative(y, z):
    """The complex position of z in a reflection disk centered on y."""
    y, z = map(_inside, (y, z))
    return (z - y) / (1 - y.conjugate() * z)


def calibrate(coarse, middle, target):
    """Return the ratio of forward to backward displacement at the middle response."""
    step = -relative(middle, coarse)
    if abs(step) < 0.01:
        raise ValueError("the calibration change is too small")
    return _inside(relative(middle, target) / step)


def transfer(coarse, middle, ratio):
    """Extrapolate a complex reflection in normalized port coordinates."""
    m = _inside(middle)
    v = -_inside(ratio) * relative(m, coarse)
    return _inside((v + m) / (1 + m.conjugate() * v))


def guard(amplitude, radius, power_limit="0.1"):
    """All values in the closed amplitude disk strictly satisfy or violate the target."""
    z = _inside(amplitude)
    if type(radius) not in (float, int, F) or not isfinite(radius) or radius < 0:
        raise ValueError("specify a nonnegative radius")
    if type(power_limit) not in (int, str, F) or not 0 < F(power_limit) < 1:
        raise ValueError("expected a fractional power limit")
    P = F(z.real) ** 2 + F(z.imag) ** 2
    r, T = F(radius), F(power_limit)
    # (sqrt(P)+r)^2 < T or sqrt(P) > sqrt(T)+r.
    if T > P + r * r and (T - P - r * r) ** 2 > 4 * P * r * r:
        return "pass"
    if P > T + r * r and (P - T - r * r) ** 2 > 4 * T * r * r:
        return "fail"
    return "unresolved"


def independent_order(left, right, r, s):
    """Exact strict leader over two separate complex error disks."""
    if any(type(q) not in (int, float, F) or not isfinite(q) or q < 0 for q in (r, s)):
        raise ValueError("invalid amplitude uncertainty")
    x, y = map(_inside, (left, right))
    a, b = (F(z.real) ** 2 + F(z.imag) ** 2 for z in (x, y))
    d = (F(r) + F(s)) ** 2
    if abs(a - b) > d and (abs(a - b) - d) ** 2 > 4 * min(a, b) * d:
        return "left" if a < b else "right"
    return "unresolved"
