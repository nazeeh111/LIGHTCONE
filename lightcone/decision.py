"""When is a comparison immune to shared and differential complex error?

The proposed error budgets are external assumptions. The strict inequality
is exact for the numbers supplied and needs no field reconstruction.
"""

import re
from fractions import Fraction as F
from math import isqrt


def _scalar(x):
    if type(x) not in (int, float, str, F) or len(str(x)) > 500:
        raise ValueError("use finite real components")
    if type(x) is str and not re.fullmatch(
        r"[+-]?(?:[0-9]+/[0-9]+|[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", x
    ):
        raise ValueError("use decimal or fraction strings")
    try:
        return F(x)
    except (OverflowError, ValueError, ZeroDivisionError) as e:
        raise ValueError("invalid number") from e


def _point(z):
    if type(z) is complex:
        return _scalar(z.real), _scalar(z.imag)
    if type(z) in (list, tuple) and len(z) == 2:
        return tuple(map(_scalar, z))
    raise ValueError("supply a complex number or its two coordinates")


def _norm2(z):
    return sum(x * x for x in z)


def _floor_sqrt(q, digits=8):
    scale = 10**digits
    return F(isqrt((q.numerator * scale**2) // q.denominator), scale)


def compare_reflection(left, right, *, shared, differential):
    """Certify |left| versus |right| under a bounded *pair* of complex shifts.

    Exact binary values are used for float inputs. True amplitudes are assumed
    to be (left+c-h, right+c+h), |c| <= shared, |h| <= differential.
    'unresolved' means the allowed perturbations include a tie.
    """
    a, b = _point(left), _point(right)
    r, s = map(_scalar, (shared, differential))
    if r < 0 or s < 0:
        raise ValueError("radii must be nonnegative")
    u = tuple((x + y) / 2 for x, y in zip(a, b))
    v = tuple((y - x) / 2 for x, y in zip(a, b))
    dot = sum(x * y for x, y in zip(u, v))
    cross = abs(u[0] * v[1] - u[1] * v[0])
    risk = r * r * _norm2(v) + s * s * _norm2(u) + 2 * r * s * cross
    claim = "left" if dot > 0 else "right" if dot < 0 else "tie"
    return dict(
        schema="lightcone.pair/1",
        left=list(map(str, a)),
        right=list(map(str, b)),
        shared=str(r),
        differential=str(s),
        smaller=claim,
        decision=claim if dot**2 > risk else "unresolved",
        condition="bounded mean and half-difference errors in complex reflection",
        squared_margin=str(dot**2 - risk),
        tie_scale_floor=str(_floor_sqrt(dot**2 / risk)) if risk else ("0" if not dot else None),
    )
