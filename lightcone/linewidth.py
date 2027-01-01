"""Choose the narrowest Lorentzian linewidth supported by a moment uncertainty budget.

The decision concerns the width of one moment-disk bound. A tighter
description of the spectral measure can sometimes do better.
"""

from copy import deepcopy
from fractions import Fraction as Q
from math import sqrt

import numpy as np
from scipy.optimize import minimize_scalar

from .spin import RADIUS
from .spin_spectrum import Spectroscopy, _chart, _curve, _eval, _grow, _halves, parse, rational

SCOPE = "infimum linewidth for the stated uniform moment-disk width"


def _norms(mu, scale):
    m = [Q(x, scale ** (2 * i)) for i, x in enumerate(mu)]
    h = [Q(1)]
    a, b = [], [Q(1)]
    for k in range(1, len(mu)):
        a, b = b, _grow(b, a, h[-1] / h[-2] if len(h) > 1 else Q(0))
        v = sum(c * m[(i + k) // 2] for i, c in enumerate(b) if c)
        if v < 0:
            raise ArithmeticError("nonpositive moment matrix")
        h.append(v)
        if not v:
            break
    return h


def _worst(norms, band):
    """Floating proposal. A possible narrow frequency feature still needs a global check."""
    lo, hi = map(float, band)
    points = np.linspace(lo, hi, 1025)
    b = [0.0] + [sqrt(float(x / y)) for x, y in zip(norms[1:], norms)]

    def metric(x, eta):
        z = x + 1j * eta
        prev, p = 0.0, 1.0
        A = 1.0
        for j in range(1, len(b)):
            prev, p = p, (z * p - b[j - 1] * prev) / b[j]
            A += abs(p) ** 2
        return A

    def search(eta):
        values = metric(points, eta)
        if not np.isfinite(values).all():
            raise ArithmeticError("unresolved linewidth search")
        choices = [(float(values[0]), lo), (float(values[-1]), hi)]
        for j in np.flatnonzero((values[:-2] >= values[1:-1]) & (values[2:] > values[1:-1])) + 1:
            optimum = minimize_scalar(
                metric,
                bounds=(points[j - 1], points[j + 1]),
                args=(eta,),
                method="bounded",
                options={"xatol": 1e-13},
            )
            if not optimum.success:
                raise ArithmeticError("unresolved spectral minimum")
            choices.append((float(optimum.fun), float(optimum.x)))
        return min(choices)

    return search


def _strict(coeff, depth):
    if min(coeff) > 0:
        return 1
    if depth <= 0 or coeff[0] <= 0 or coeff[-1] <= 0:
        raise ArithmeticError("linewidth not established uniformly")
    a, b = _halves(coeff)
    return _strict(a, depth - 1) + _strict(b, depth - 1)


def _threshold(mu, scale, band, tol, precision, norms):
    if not norms[-1]:
        return dict(status="certified", kind="finite closure", interval=["0", "0"]), 0
    if len(mu) < 2:
        return dict(status="unresolved", kind="insufficient moments", interval=None), 0
    search = _worst(norms, band)
    low, high = 0.0, sqrt(float(norms[1] / tol))
    if high > 1e10:
        raise ArithmeticError("instrument scale too large")
    for _ in range(80):
        if high - low < float(precision) / 32:
            break
        mid = (low + high) / 2
        A, _ = search(mid)
        if A * float(tol) > 1:
            high = mid
        else:
            low = mid
    # Reserve slack on each side of the requested bracket.
    step = precision / 4
    k = Q(str((low + high) / 2)) // step
    a, b = max(Q(0), (k - 1) * step), (k + 2) * step
    witness = None
    if a:
        _, freq = search(float(a))
        f = max(band[0], min(band[1], Q(round(freq * 10**12), 10**12)))
        _, D, gap = _curve(mu, scale, a)
        value, base = _eval(D, f)
        # A(f,eta) is increasing in eta>0. For each monic orthogonal
        # polynomial its real roots give a product of positive quadratics.
        if gap * base <= tol * value:
            raise ArithmeticError("no witness at the lower linewidth")
        witness = str(f)
    _, D, gap = _curve(mu, scale, b)
    polynomial = [tol.numerator * x for x in D]
    polynomial[0] -= tol.denominator * gap
    leaves = _strict(_chart(polynomial, *band), 32)
    return dict(
        status="certified", kind="moment disk", interval=[str(a), str(b)], adverse_frequency=witness
    ), leaves


def resolve_linewidth(doc, session=None):
    if (
        type(doc) is not dict
        or set(doc) != {"schema", "law", "chain", "band", "tolerance", "precision"}
        or doc["law"] != "spin_resolution"
    ):
        raise ValueError("expected a spin_resolution request")
    temp = dict(doc)
    precision = rational(temp.pop("precision"))
    if not Q(1, 10**12) <= precision < 1:
        raise ValueError("use absolute linewidth precision from 1e-12 through values below 1")
    width = rational(doc["band"][1]) - rational(doc["band"][0])
    temp.update(law="spin_spectrum", linewidth=1, peak_width=str(width))
    spec, scale, band, _, tol, _ = parse(temp)
    engine = session if session else Spectroscopy()
    (mu, counts, used, stop, profile), cached = engine.moments(spec)
    norms = _norms(mu, scale)
    claim, leaves = _threshold(mu, scale, band, tol, precision, norms)
    probe = doc["chain"]["probe"]["site"]
    protected = [int(i) + probe - RADIUS for i in np.flatnonzero(used[:, :3].any(axis=1))]
    return dict(
        schema="lightcone.spin-resolution/1",
        world=deepcopy(doc),
        steps=dict(reused_moments=cached, stop=stop, upper_cover=leaves, **profile),
        witness=dict(moments=list(map(str, mu)), words=counts),
        claim=dict(**claim, scope=SCOPE, protected_sites=protected, order=len(mu) - 1),
    )
