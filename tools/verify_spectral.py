"""Verify an infinite sine-series residual without NumPy or a solver.

The supplied series is arbitrary finite binary64 data. All decisive arithmetic
uses fractions. Every signed image of every mode is enumerated separately.
"""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, factorial, prod
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("invalid continuum evidence or mismatched problem")


def rational(x):
    require(type(x) in (str, int))
    return F(str(x))


def row(x, entry):
    require(type(x) is list and len(x) == 3)
    return tuple(entry(z) for z in x)


def integer(x):
    require(type(x) is int and x >= 0)
    return x


def index(x, sine):
    key = row(x, integer)
    require(not sine or min(key) > 0)
    return key


def series(doc, sine):
    require(type(doc) is list and len(doc) <= 256)
    values = defaultdict(F)
    for item in doc:
        require(set(item) == {"mode", "amplitude"})
        values[index(item["mode"], sine)] += rational(item["amplitude"])
    return {k: v for k, v in values.items() if v}


def multiply(v, a):
    result = defaultdict(F)
    for k, value in v.items():
        for h, coef in a.items():
            for signs in product([-1, 1], repeat=3):
                u = [k[j] + signs[j] * h[j] for j in range(3)]
                if 0 in u:
                    continue
                sign = prod(-1 if x < 0 else 1 for x in u)
                result[tuple(map(abs, u))] += sign * value * coef / 8
    return result


def up(bound):
    return F(ceil(bound * 10**28), 10**28)


def pi_lower():
    def arctan(q):
        lo = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(40))
        return lo, lo + F(1, 81 * q**81)

    a, b = arctan(5)
    x, y = arctan(239)
    p = 10**36
    lo, hi = ((16 * a - 4 * y) * p) // 1, ceil((16 * b - 4 * x) * p)
    require(lo + 1 == hi)
    return F(lo, p)


PI = pi_lower()
SCALE = 10**25


@lru_cache(4096)
def evaluation(arg):
    r = arg % 2
    sign = 1
    if r > 1:
        r = 2 - r
        sign = -1
    t = PI * min(r, 1 - r)
    if r == F(1, 2):
        return F(sign)
    y = sum((-1) ** i * t ** (2 * i + 1) / factorial(2 * i + 1) for i in range(20))
    require(t**41 / factorial(41) + F(1, 10**36) < F(1, SCALE))
    return sign * max(F(0), min(F(1), F((y * SCALE) // 1, SCALE)))


def verify(doc, r):
    require(
        r["schema"] == "lightcone.spectral-evidence/1"
        and json.dumps(doc, sort_keys=True) == json.dumps(r["world"], sort_keys=True)
    )
    require(
        set(doc) - {"wrt", "max_modes", "uncertainty", "scope"}
        == {
            "schema",
            "law",
            "lengths",
            "conductivity",
            "boundary",
            "reaction",
            "source",
            "probe",
            "tolerance",
        }
    )
    require(
        doc["schema"] == "lightcone/1"
        and doc["law"] == "sine_diffusion"
        and doc["boundary"] == "dirichlet_zero"
    )
    require(set(doc["reaction"]) == {"constant", "cosines"})
    a = series(doc["reaction"]["cosines"], False)
    c = rational(doc["reaction"]["constant"]) + a.pop((0, 0, 0), 0)
    source = series(doc["source"], True)
    tangent = index(doc["wrt"], False) if "wrt" in doc else None
    length = row(doc["lengths"], rational)
    kappa = row(doc["conductivity"], rational)
    p = row(doc["probe"], rational)
    require(min(length) > 0 and min(kappa) > 0 and min(p) >= 0 and max(p) <= 1)
    budget = integer(doc.get("max_modes", 1024))
    require(1 <= budget <= 8192)

    def eigen(k, pi):
        return c + sum(kappa[j] * (pi * k[j] / length[j]) ** 2 for j in range(3))

    minimum = eigen((1, 1, 1), PI)
    gap = minimum - sum(abs(x) for x in a.values())
    require(gap > 0)

    def vanishes(k):
        for j, z in enumerate(p):
            if (
                (z * k[j]).denominator == 1
                and all((z * h[j]).denominator == 1 for h in a)
                and (tangent is None or (z * tangent[j]).denominator == 1)
            ):
                return True
        return False

    live = {k: v for k, v in source.items() if not vanishes(k)}
    require(
        [index(h, True) for h in r["omitted_source_modes"]] == [k for k in source if k not in live]
    )
    proof = r["witness"]
    keys = [index(h, True) for h in proof["modes"]]
    require(len(keys) == len(set(keys)) and len(keys) <= budget)

    def read(vals):
        require(type(vals) is list and all(type(v) is str for v in vals))
        return {k: F(float.fromhex(x)) for k, x in zip(keys, vals, strict=True)}

    def residual(v, b):
        terms = multiply(v, a)
        for k, y in b.items():
            terms[k] -= y
        norms = [F(0), F(0)]
        for k in terms.keys() | v.keys():
            d = eigen(k, PI)
            d1 = eigen(k, PI + F(1, 10**36))
            radius = max(abs(terms[k] + v.get(k, 0) * z) for z in (d, d1))
            norms[int(k not in v)] += up(radius / d)
        return [up(q * minimum / gap) for q in norms]

    state = read(proof["values"])
    errors = residual(state, live)
    if tangent is not None:
        signal = read(proof["tangent"])
        b = multiply(state, {tangent: F(-1)})
        de = residual(signal, b)
        errors = [y + up(x / gap) for x, y in zip(errors, de)]
    else:
        require(proof["tangent"] is None)
        signal = state
    value = observation = F(0)
    for k, q in signal.items():
        angles = [x * y for x, y in zip(p, k)]
        value += q * prod(evaluation(t) for t in angles)
        if not all((2 * t).denominator == 1 for t in angles):
            observation += abs(q) * F(6, SCALE)
    uncertainty = {k: rational(v) for k, v in doc.get("uncertainty", {}).items()}
    require(
        set(uncertainty) <= {"measurement", "model", "drive", "reaction"}
        and all(v >= 0 for v in uncertainty.values())
    )
    dm, df = uncertainty.get("reaction"), uncertainty.get("drive")
    coefficient = drive = None
    if dm is not None and dm < gap:
        F0 = sum(map(abs, source.values()))
        coefficient = F0 * dm / (gap * (gap - dm))
        drive = df / (gap - dm) if df is not None else None
        if tangent is not None:
            coefficient = (coefficient + dm * F0 / (gap * gap)) / (gap - dm)
            if drive is not None:
                drive /= gap - dm
    terms = dict(
        numerical=errors[0],
        discretization=errors[1],
        observation=observation,
        drive=drive,
        coefficient=coefficient,
        measurement=uncertainty.get("measurement"),
        model=uncertainty.get("model"),
    )
    scope = doc.get("scope", "continuum")
    tol = rational(doc["tolerance"])
    require(scope in ("continuum", "physical") and tol >= 0)
    rad = sum(errors) + observation
    if scope == "physical":
        rad = None if None in terms.values() else sum(terms.values())
    result = dict(
        center=str(value),
        radius=str(rad) if rad is not None else None,
        quantity="point" if tangent is None else "derivative",
        scope=scope,
        status="certified" if rad is not None and rad <= tol else "unresolved",
        parts={k: str(v) if v is not None else None for k, v in terms.items()},
    )
    require(r["claim"] == result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("evidence", type=Path)
    opts = p.parse_args()
    c = verify(json.loads(opts.world.read_text()), json.loads(opts.evidence.read_text()))
    print(json.dumps(c, indent=2))
    raise SystemExit(0 if c["status"] == "certified" else 2)
