"""Local moment bounds for an entire broadened quantum spectral line.

All polynomials and decisions use rational arithmetic. A finite prefix
of the commutator sequence constrains an integral over arbitrarily long
times. No continuation of the time signal is fitted.
"""

import ctypes as ct
import re
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, gcd, lcm

import numpy as np

from .spin import RADIUS, TERMS, _library, _problem


def _orbits(coeff, axis, order, budget, *, fold=True):
    factor = gcd(*map(int, coeff.ravel())) or 1
    scaled = np.ascontiguousarray(coeff // factor, dtype=np.int32)
    if scaled.shape != (2 * RADIUS + 1, len(TERMS)) or not 1 <= order <= RADIUS:
        raise ValueError("invalid commutator dimensions")
    f = _library().lc_spin_orbits
    p, i = ct.c_void_p, ct.c_int
    f.argtypes = [p, i, i, i, i, p, p, ct.POINTER(i), ct.POINTER(i)]
    f.restype = i
    rows = np.zeros((order + 1, 6), np.uint64)
    touched = np.zeros(len(coeff), np.uint32)
    reason, folded = i(), i()
    count = f(
        scaled.ctypes.data,
        axis,
        order,
        budget,
        int(fold),
        rows.ctypes.data,
        touched.ctypes.data,
        ct.byref(reason),
        ct.byref(folded),
    )
    if not 1 <= count <= order + 1:
        raise ArithmeticError("native orbit expansion failed")
    used = (touched[:, None] & (1 << np.arange(len(TERMS)))) != 0
    raw = [
        sum(int(x) << (64 * j) for j, x in enumerate(row[:4])) * factor ** (2 * k)
        for k, row in enumerate(rows[:count])
    ]
    profile = dict(reflection=bool(folded.value), representatives=rows[:count, 5].tolist())
    return (
        raw,
        rows[:count, 4].tolist(),
        used,
        ["order", "word budget", "integer range"][reason.value],
        profile,
    )


def rational(x):
    if (
        type(x) not in (str, int)
        or len(str(x)) > 70
        or not re.fullmatch(r"(?:[0-9]+/[0-9]+|[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", str(x))
    ):
        raise ValueError("use an integer, a quoted nonnegative decimal or a fraction")
    return Q(x)


def parse(doc):
    if (
        type(doc) is not dict
        or doc.get("schema") != "lightcone/1"
        or doc.get("law") != "spin_spectrum"
        or set(doc) != {"schema", "law", "chain", "band", "linewidth", "tolerance", "peak_width"}
        or type(doc["band"]) is not list
        or len(doc["band"]) != 2
        or type(doc["chain"]) is not dict
        or set(doc["chain"])
        != {"sites", "probe", "scale", "couplings", "edits", "max_order", "max_words"}
    ):
        raise ValueError("expected a spin_spectrum question and static chain")
    world = dict(doc["chain"], schema="lightcone/1", law="spin_chain", horizon=1, tolerance="1/2")
    a, b = map(rational, doc["band"])
    eta, tol, width = map(rational, (doc["linewidth"], doc["tolerance"], doc["peak_width"]))
    if not 0 <= a < b <= 10**6 or not 0 < eta <= 10**6 or not 0 < tol < 1 or not 0 < width <= b - a:
        raise ValueError(
            "use an increasing nonnegative band and positive linewidth, tolerance and peak width"
        )
    coeff, axis, order, budget, _, _, scale = _problem(world)
    return (coeff, axis, order, budget), scale, (a, b), eta, tol, width


def _times(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def _shift(poly, eta):
    # p(w+i eta) as real and imaginary polynomials in w.
    parts = [[Q(0)] * len(poly) for _ in range(2)]
    for k, v in enumerate(poly):
        if not v:
            continue
        a = v
        for j in range(k + 1):
            parts[j % 2][k - j] += (-1 if j % 4 > 1 else 1) * a * comb(k, j)
            a *= eta
    return parts


def _grow(current, previous, beta):
    result = [Q(0), *current]
    for i, x in enumerate(previous):
        result[i] -= beta * x
    return result


def _curve(mu, scale, eta):
    """Monic orthogonal polynomials and their second-kind companions."""
    moments = [Q(x, scale ** (2 * k)) for k, x in enumerate(mu)]
    p0, p = [], [Q(1)]
    q0, q = [], [Q(0)]
    beta = Q(0)
    previous_norm = Q(1)
    denominator = [Q(0)] * len(mu)
    lower = [Q(0)] * len(mu)
    gap = 1
    for k in range(len(mu)):
        norm = sum(x * moments[(i + k) // 2] for i, x in enumerate(p) if x)
        if norm < 0:
            raise ArithmeticError("negative orthogonal polynomial norm")
        if not norm:
            # p vanishes on the spectral support, so p(z)G(z)+q(z)=0.
            gap = 0
            denominator = [Q(0)] * (k + 1)
            lower = [Q(0)] * (k + 1)
        a, b = _shift(p, eta)
        c, d = _shift(q, eta)
        for j, (u, v, w, s) in enumerate(
            zip(_times(a, a), _times(b, b), _times(b, c), _times(a, d), strict=True)
        ):
            if j % 2:
                if u + v or w - s:
                    raise ArithmeticError("lost even spectral symmetry")
                continue
            denominator[j // 2] += (u + v) / (norm or 1)
            lower[j // 2] += eta * (w - s) / (norm or 1)
        if not norm:
            break
        beta = norm / previous_norm if k else Q(0)
        previous_norm = norm
        p0, p = p, _grow(p, p0, beta)
        q0, q = q, _grow(q, q0, beta)
        if k == 0:
            q[0] = Q(1)
    scale_up = lcm(*(x.denominator for x in denominator + lower))
    P, D = [[int(x * scale_up) for x in row] for row in (lower, denominator)]
    G = gap * scale_up
    common = gcd(*P, *D, G) or 1
    return tuple(x // common for x in P), tuple(x // common for x in D), G // common


def _eval(v, x):
    a, b = x.numerator**2, x.denominator**2
    n, t = 0, 1
    for c in reversed(v):
        n = n * a + c * t
        t *= b
    return n, t // b


@dataclass(frozen=True)
class Spectrum:
    """Exact lower and upper response functions in even powers of angular frequency."""

    low: tuple
    denominator: tuple
    gap: int

    def at(self, omega):
        w = omega if type(omega) is Q else rational(omega)
        u, v = _eval(self.low, w)
        d, _ = _eval(self.denominator, w)
        if d <= 0:
            raise ArithmeticError("invalid frequency denominator")
        return Q(u, d), Q(u + self.gap * v, d)

    def coefficients(self):
        return dict(
            low=list(map(str, self.low)),
            denominator=list(map(str, self.denominator)),
            gap=str(self.gap),
        )


def _chart(coeff, first, last):
    # Substitute w=(first+last*u)/(1+u) in descending Horner form.
    n = 2 * (len(coeff) - 1)
    d = lcm(first.denominator, last.denominator)
    a, b = int(d * first), int(d * last)
    p = [coeff[-1]]
    for j in range(1, n + 1):
        p = [a * x + b * y for x, y in zip(p + [0], [0] + p)]
        if j % 2 == 0:
            inc = coeff[(n - j) // 2] * d**j
            p = [v + inc * comb(j, i) for i, v in enumerate(p)]
    return p


def _halves(p):
    n = len(p) - 1
    left = [0] * (n + 1)
    right = left.copy()
    for i, x in enumerate(p):
        for j in range(i + 1):
            right[j] += x * comb(i, j) * (1 << j)
        for j in range(i, n + 1):
            left[j] += x * comb(n - i, j - i) * (1 << (n - j))
    return left, right


def _outline(spectrum, band, tol, width):
    a, b = band

    # Locate a high lower value. This only proposes a frequency, not an extremum.
    def score(x):
        return spectrum.at(x)[0]

    samples = [a + (b - a) * j / 128 for j in range(129)]
    i = max(range(len(samples)), key=lambda j: score(samples[j]))
    left, right = samples[max(0, i - 1)], samples[min(128, i + 1)]
    for _ in range(16):
        x, y = (3 * left + right) / 4, (left + 3 * right) / 4
        if score(x) > score(y):
            right = y
        else:
            left = x
    best = max((samples[i], (left + right) / 2), key=score)
    denominator = 10**15
    lb = Q((score(best) * denominator) // 1 - 1, denominator)
    upper = list(spectrum.low)
    upper[0] += spectrum.gap
    D = _chart(spectrum.denominator, a, b)
    U = _chart(upper, a, b)
    W = _chart([spectrum.gap] + [0] * (len(spectrum.denominator) - 1), a, b)
    possible = []
    cap, uncertainty = lb, Q(0)
    leaves = 0

    def visit(left, right, d, u, w, level):
        nonlocal cap, uncertainty, leaves
        if min(d) > 0:
            hi = max(Q(x, y) for x, y in zip(u, d))
            risk = max(Q(x, y) for x, y in zip(w, d))
            uncertain_peak = hi >= lb and right - left > width / 8
            unresolved_width = risk >= tol
            # A Bernstein control value can exceed the tolerance even when
            # the response itself stays below it. Split unless an actual
            # endpoint already disproves this target for the retained moments.
            failed_edge = any(w[k] * tol.denominator >= d[k] * tol.numerator for k in (0, -1))
            if (
                level >= 20
                or (level >= 5 and failed_edge)
                or (not unresolved_width and not uncertain_peak)
            ):
                if hi >= lb:
                    possible.append((left, right))
                cap = max(cap, hi)
                uncertainty = max(uncertainty, risk)
                leaves += 1
                return
        if level >= 20:
            raise ArithmeticError("unable to separate spectral denominator")
        dd, uu, ww = _halves(d), _halves(u), _halves(w)
        mid = (left + right) / 2
        visit(left, mid, dd[0], uu[0], ww[0], level + 1)
        visit(mid, right, dd[1], uu[1], ww[1], level + 1)

    visit(a, b, D, U, W, 0)

    def outward(x):
        return Q(x.numerator * denominator // x.denominator + 1, denominator)

    lo, hi = possible[0][0], possible[-1][1]
    error = outward(uncertainty) if spectrum.gap else Q(0)
    cap = outward(cap)
    return dict(
        status="certified"
        if error <= tol and cap - lb <= tol and hi - lo <= width
        else "unresolved",
        scope="unit-height Lorentzian response of the normalized infinite-temperature Pauli spectrum",
        uniform_width=str(error),
        peak_band=[str(lo), str(hi)],
        peak_response=[str(lb), str(cap)],
        witness_frequency=str(best),
    ), leaves


class Spectroscopy:
    """A reusable exact local moment prefix, independent of the instrument bandwidth."""

    def __init__(self):
        self._last = None
        self.response = None

    def moments(self, spec):
        coeff, axis, order, budget = spec
        cached = False
        if self._last:
            prev, options, data = self._last
            cached = (axis, order, budget) == options and (
                np.array_equal(prev, coeff)
                if data[3] != "order"
                else not np.any((prev != coeff) & data[2])
            )
        if not cached:
            data = _orbits(*spec)
            self._last = coeff, (axis, order, budget), data
        return data, cached

    def run(self, doc):
        spec, scale, band, eta, tol, width = parse(doc)
        (mu, counts, used, stop, profile), cached = self.moments(spec)
        self.response = Spectrum(*_curve(mu, scale, eta))
        claim, leaves = _outline(self.response, band, tol, width)
        probe = doc["chain"]["probe"]["site"]
        claim["protected_sites"] = [
            int(i) + probe - RADIUS for i in np.flatnonzero(used[:, :3].any(axis=1))
        ]
        return dict(
            schema="lightcone.spin-spectrum/1",
            world=deepcopy(doc),
            steps=dict(reused_moments=cached, stop=stop, leaves=leaves, **profile),
            witness=dict(
                moments=list(map(str, mu)), words=counts, curve=self.response.coefficients()
            ),
            claim=claim,
        )


def spin_spectrum(doc):
    return Spectroscopy().run(doc)
