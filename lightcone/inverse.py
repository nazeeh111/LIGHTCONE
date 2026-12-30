"""Uniformly validated response for an unknown reaction amplitude on a whole interval.

For P(t) a trial vector polynomial, the residual (A+tC)P(t)-f is finite,
even for the exact continuum problem. This includes the first degree omitted
by P. Enclose it and its derivative over the entire parameter interval, then
use strict monotonicity to decide a measurement inversion.
"""

import json
from collections import defaultdict
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from .spectral import SineLaw, _add, _index, _probe, _q, _upper


def _observation(spec):
    if type(spec) is not dict or set(spec) != {"reading", "measurement", "model"}:
        raise ValueError("give reading, measurement error and model error separately")
    value, m, b = (_q(spec[k]) for k in ("reading", "measurement", "model"))
    if min(m, b) < 0:
        raise ValueError("negative observation error")
    return value, m + b


def _problem(doc):
    keys = {
        "schema",
        "law",
        "world",
        "harmonic",
        "half_range",
        "observation",
        "tolerance",
        "max_degree",
    }
    if (
        type(doc) is not dict
        or set(doc) != keys
        or doc["schema"] != "lightcone/1"
        or doc["law"] != "identify_reaction"
    ):
        raise ValueError("expected an identify_reaction world")
    problem = SineLaw.parse(doc["world"])
    if problem.tangent is not None or problem.uncertainty or problem.scope != "continuum":
        raise ValueError("the fixed PDE must use continuum scope without uncertainty or a tangent")
    h = _index(doc["harmonic"])
    domain = _q(doc["half_range"])
    D = doc["max_degree"]
    if type(D) is not int or not 1 <= D <= 16 or _q(doc["tolerance"]) <= 0:
        raise ValueError("use a positive interval width and degree in 1..16")
    if not 0 < domain < problem.margin:
        raise ArithmeticError("parameter range too wide for the uniform inverse bound")
    _observation(doc["observation"])
    return problem, h, domain, D


def _basis_operator(keys, problem, direction):
    ids = {k: i for i, k in enumerate(keys)}

    def matrix(terms, diag=False):
        rows = []
        cols = []
        values = []
        for k, i in ids.items():
            v = defaultdict(Q)
            if diag:
                v[k] = problem.diagonal(k)[0]
            _add(v, k, Q(1), terms)
            for j, q in v.items():
                if q and j in ids:
                    rows.append(ids[j])
                    cols.append(i)
                    values.append(float(q))
        return sparse.csc_matrix((values, (rows, cols)), shape=(len(keys),) * 2, dtype=float)

    A = matrix(problem.modes, True)
    C = matrix({direction: Q(1)})
    lu = splu(A)
    return lu, C


def _trial(active, problem, h, degree):
    keys = sorted(active)
    if not keys:
        return [{} for _ in range(degree + 1)]
    solver, C = _basis_operator(keys, problem, h)
    b = np.array([float(problem.drives.get(k, 0)) for k in keys])
    out = []
    for j in range(degree + 1):
        v = solver.solve(b)
        if not np.isfinite(v).all():
            raise ArithmeticError("trial polynomial is nonfinite")
        out.append(dict(zip(keys, map(Q.from_float, v.tolist()), strict=True)))
        b = -(C @ v)
    return out


def _certify(series, law, h, R):
    """A preconditioned l1 residual majorant also drives joint hp refinement."""
    coefs = []
    frontier = defaultdict(Q)
    amp = law.minimum / (law.margin - R)
    parts = defaultdict(Q)
    derivative = Q(0)
    for j in range(len(series) + 1):
        rhs = defaultdict(Q)
        if j == 0:
            rhs.update(law.drives)
        else:
            for k, x in series[j - 1].items():
                _add(rhs, k, -x, {h: Q(1)})
        if j == len(series):
            bound = _upper(amp * sum(_upper(abs(v) / law.diagonal(k)[0]) for k, v in rhs.items()))
            parts["degree"] += bound * R**j
        else:
            u = series[j]
            value, obs = _probe(u, law.point)
            coefs.append(value)
            inside, outer, missing = law._residual(u, rhs)
            # _residual uses the fixed-operator margin. Adjust the multiplier.
            inside = _upper(inside * law.margin / (law.margin - R))
            outer = _upper(outer * law.margin / (law.margin - R))
            for k, q in missing.items():
                frontier[k] += q * R**j
            parts["algebra"] += inside * R**j
            parts["spatial"] += outer * R**j
            parts["probe"] += obs * R**j
            bound = inside + outer + obs
        if j:
            derivative += j * R ** (j - 1) * bound
    terms = {k: _upper(parts[k]) for k in ("algebra", "spatial", "probe", "degree")}
    radius = sum(terms.values())
    derivative = _upper(derivative + radius / (law.margin - R))
    return Curve(tuple(coefs), radius, derivative, R, terms, law.tol), frontier


def _evaluate(c, t):
    v = Q(0)
    for a in reversed(c):
        v = v * t + a
    return v


@lru_cache(maxsize=64)
def _dyadic_grid(coefs, R, steps):
    """Clear denominators once for all queries on the grid t=k R / 2**steps."""
    grid = [x * R**j for j, x in enumerate(coefs)]
    den = lcm(*(c.denominator for c in grid))
    scale = 1 << steps
    numerators = tuple(int(x * den) * scale ** (len(grid) - 1 - j) for j, x in enumerate(grid))
    return numerators, den * scale ** (len(grid) - 1)


@dataclass(frozen=True)
class Curve:
    """An exact rational polynomial and a *uniform* value and slope enclosure."""

    coefficients: tuple
    radius: Q
    slope_error: Q
    half_range: Q
    contributions: dict
    forward_tolerance: Q

    def at(self, t):
        t = t if type(t) is Q else _q(t)
        if abs(t) > self.half_range:
            raise ValueError("parameter lies outside the proved band")
        mid = _evaluate(self.coefficients, t)
        return mid - self.radius, mid + self.radius

    @property
    def slope_floor(self):
        R = self.half_range
        return (
            abs(self.coefficients[1])
            - self.slope_error
            - sum(j * abs(c) * R ** (j - 1) for j, c in enumerate(self.coefficients) if j >= 2)
        )

    def describe(self):
        return dict(
            coefficients=list(map(str, self.coefficients)),
            radius=str(self.radius),
            half_range=str(self.half_range),
            slope_error=str(self.slope_error),
            slope_floor=str(self.slope_floor),
            parts={k: str(v) for k, v in self.contributions.items()},
        )

    def locate(self, observation, width):
        """Every root for every admissible reading is bracketed, or no claim."""
        target, r = _observation(observation)
        width = width if type(width) is Q else _q(width)
        if width <= 0:
            raise ValueError("expected positive width")
        box = self.half_range

        def result(status, reason, lo=-box, hi=box):
            return dict(
                status=status, conclusion=reason, interval=[str(lo), str(hi)], width=str(hi - lo)
            )

        if self.radius > self.forward_tolerance:
            return result("unresolved", "forward tolerance not met")
        if self.slope_floor <= 0:
            return result("unresolved", "strict monotonicity unproved")
        direction = 1 if self.coefficients[1] > 0 else -1
        target *= direction

        def increasing(t):
            return direction * _evaluate(self.coefficients, t)

        left, right = increasing(-box), increasing(box)
        buffer = r + self.radius
        if left > target + buffer or right < target - buffer:
            return dict(
                status="certified", conclusion="incompatible reading", interval=None, width=None
            )
        if left > target - buffer or right < target + buffer:
            return result("unresolved", "the range does not enclose every admissible reading")
        bits = max(63, min(256, (box // width).bit_length() + 10))
        numerators, den = _dyadic_grid(self.coefficients, box, bits)

        def cut(level, lower):
            # For an integral z, z < level*den iff z < ceil(level*den).
            threshold = -((-level.numerator * den) // level.denominator)
            a, b = -(1 << bits), 1 << bits
            while b - a > 1:
                m = (a + b) // 2
                y = 0
                for x in reversed(numerators):
                    y = y * m + x
                if direction * y < threshold:
                    a = m
                else:
                    b = m
            return box * (a if lower else b) / (1 << bits)

        a, b = cut(target - buffer, True), cut(target + buffer, False)
        if b - a > width:
            return result("unresolved", "parameter interval exceeds requested width", a, b)
        return result("certified", "unique root for each admissible reading", a, b)


def _telemetry(value):
    try:
        return float(value)
    except OverflowError:
        return None


def compile_inverse(doc):
    law, h, R, degree = _problem(doc)
    k = 1
    active = set(
        sorted(law.drives, key=lambda t: -abs(law.drives[t]) / law.diagonal(t)[0])[: law.budget]
    )
    history = []
    while True:
        try:
            series = _trial(active, law, h, k)
        except (ArithmeticError, RuntimeError):
            # An unrepresentable or failed sparse proposal is not evidence.
            # The zero field has a checkable residual for this exact input.
            series = [{}, {}]
            response, _ = _certify(series, law, h, R)
            history.append(dict(action="zero trial after numerical failure", modes=0, degree=1))
            break
        response, missing = _certify(series, law, h, R)
        history.append(
            dict(
                modes=len(active),
                degree=k,
                radius=_telemetry(response.radius),
                slope_floor=_telemetry(response.slope_floor),
            )
        )
        if response.radius <= law.tol and (
            response.slope_floor > 0 or response.coefficients[1] == 0
        ):
            break
        grow = k < degree and (
            response.contributions["degree"] >= response.contributions["spatial"]
            or not missing
            or len(active) >= law.budget
        )
        if grow:
            k = min(degree, max(k + 1, 2 * k))
        elif missing and len(active) < law.budget:
            target = sum(missing.values()) * Q(4, 5)
            marked = Q(0)
            limit = min(max(12, len(active)), law.budget - len(active))
            for t in sorted(missing, key=lambda t: (-missing[t], t))[:limit]:
                active.add(t)
                marked += missing[t]
                if marked >= target:
                    break
        else:
            break
    return (
        response,
        dict(
            modes=[list(t) for t in series[0]],
            columns=[[float(v).hex() for v in column.values()] for column in series],
        ),
        history,
    )


class InverseSession:
    """Reuse an enclosure only across changes to the meter or requested width."""

    def __init__(self):
        self._base = self._curve = self._witness = None

    def run(self, doc):
        if type(doc) is not dict:
            raise ValueError("expected an identify_reaction world")
        base = {k: v for k, v in doc.items() if k not in ("observation", "tolerance")}
        if base != self._base:
            curve, proof, history = compile_inverse(doc)
            self._base = deepcopy(base)
            self._curve, self._witness = curve, proof
        else:
            _problem(doc)
            curve, proof = self._curve, self._witness
            history = [
                dict(
                    action="reuse uniform enclosure",
                    modes=len(proof["modes"]),
                    degree=len(curve.coefficients) - 1,
                )
            ]
        return dict(
            schema="lightcone.inverse-evidence/1",
            world=deepcopy(doc),
            steps=history,
            curve=curve.describe(),
            witness=deepcopy(proof),
            claim=curve.locate(doc["observation"], doc["tolerance"]),
        )


def readings(doc, stream):
    """Yield the proof once, then one small answer for each input line."""
    session = InverseSession()
    yield session.run(doc)
    for line in stream:
        query = json.loads(line)
        if type(query) is not dict or set(query) != {"observation", "tolerance"}:
            raise ValueError("each input line requires observation and tolerance")
        yield dict(**query, claim=session._curve.locate(query["observation"], query["tolerance"]))


def solve_inverse(doc):
    """Return portable evidence even when no decision is possible."""
    return InverseSession().run(doc)
