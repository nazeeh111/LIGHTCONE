"""Check binary-material power enclosures with exact rational arithmetic.

This checker applies the full three-component symbols to proposed solutions.
It does not run the inverse formula or repeat the parameter search.
"""

import argparse
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

if __package__:
    from .verify_periodic import LABELS, dot, identical, need, number
else:
    from verify_periodic import LABELS, dot, identical, need, number


def read(file):
    return json.loads(Path(file).read_text())


def root(square):
    den = 10**36
    floor = isqrt(square.numerator * den * den // square.denominator)
    return Q(floor + int((floor * floor) * square.denominator < square.numerator * den**2), den)


def rational(q):
    need(type(q) is str and len(q) < 4096 and str(Q(q)) == q, "canonical fraction")
    return Q(q)


def inputs(doc):
    need(
        set(doc)
        == {"law", "schema", "wave", "polarization", "loss", "mixing", "margin", "slabs", *LABELS}
        and doc["schema"] == "lightcone/1"
        and doc["law"] == "binary_maxwell",
        "binary problem",
    )
    k = doc["wave"]
    need(
        type(k) is list
        and len(k) == 3
        and all(type(i) is int and abs(i) <= 10**8 for i in k)
        and type(doc["polarization"]) is list
        and len(doc["polarization"]) == 3,
        "plane wave",
    )
    b = tuple(map(number, doc["polarization"]))
    m = doc["slabs"]
    g, w, t = map(number, (doc["loss"], doc["mixing"], doc["margin"]))
    need(
        g > 0 and any(b) and 0 <= w <= 1 and t >= 0 and type(m) is int and 1 <= m <= 10**100,
        "loss and geometry",
    )
    return k, b, m, g, w, t


def action(k, b, g, mat, a, row, effective):
    """Direct complex matrix check, with the harmonic average formed from reciprocal phases."""
    lo, hi, f = mat
    mean = lo * (1 - f) + hi * f
    need(
        type(row) is list
        and len(row) == 3
        and all(type(pair) is list and len(pair) == 2 for pair in row),
        "solution length",
    )
    x, y = zip(*[tuple(map(rational, p)) for p in row], strict=True)
    # f / (high-ig) + (1-f) / (low-ig), then invert it.
    r = f * hi / (hi * hi + g * g) + (1 - f) * lo / (lo * lo + g * g)
    s = f * g / (hi * hi + g * g) + (1 - f) * g / (lo * lo + g * g)
    for i in range(3):
        real, loss = (
            (r / (r * r + s * s), s / (r * r + s * s)) if effective and i == a else (mean, g)
        )
        u = dot(k, k) - real
        need(
            u * x[i] - loss * y[i] - k[i] * dot(k, x) == b[i]
            and u * y[i] + loss * x[i] - k[i] * dot(k, y) == 0,
            "three-component symbol",
        )
    return -dot(b, y), dot(x, x) + dot(y, y)


def bound(inputs, law, witness):
    k, b, m, g, w, t = inputs
    need(
        type(law) is dict
        and set(law) == {"axis", "low", "high", "fraction"}
        and law["axis"] in ("x", "y", "z"),
        "binary geometry",
    )
    axis = "xyz".index(law["axis"])
    lo, hi, f = mat = tuple(map(number, (law["low"], law["high"], law["fraction"])))
    need(0 < lo < hi and 0 < f < 1, "phase range")
    need(
        set(witness)
        == {
            "coarse",
            "effective",
            "grid_center",
            "grid_factor",
            "alpha",
            "power_radius",
            "power_center",
            "operator_error",
        },
        "elimination evidence",
    )
    z, v = action(k, b, g, mat, axis, witness["coarse"], False)
    p, u = action(k, b, g, mat, axis, witness["effective"], True)
    alpha = rational(witness["alpha"])
    need(alpha > 0, "invalid transverse shift")
    r = hi * (1 - f) + lo * f
    var = (hi - lo) ** 2 * f * (1 - f)
    contrast = max(hi - r, r - lo)
    maxcoef = root((alpha + hi) ** 2 + g * g)
    distortion = min(Q(1), w + 4 * Q(dot(k, k), m * m))
    miss = min(distortion, Q(1, 4))
    # Bound the high transverse inverse and the cross Gram terms separately.
    energy = (w + 4 * (alpha + dot(k, k)) / (m * m)) / alpha
    norm = root(energy / alpha)
    d = contrast * root(miss) / r
    cost = (
        distortion / r
        + energy
        + contrast * miss / (r * r)
        + norm * (2 * d + maxcoef * norm)
        + (d + maxcoef * norm) ** 2 / g
    )
    delta = cost * var
    radius = u * (delta + delta * delta / g)
    factor = var * v / g
    for name, value in (
        ("grid_center", z),
        ("grid_factor", factor),
        ("operator_error", delta),
        ("power_center", p),
        ("power_radius", radius),
    ):
        need(value == rational(witness[name]), "wrong " + name)
    return p, radius, z, factor, abs(k[axis])


def verify(doc, receipt):
    need(receipt["schema"] == "lightcone.binary-power/1", "material evidence")
    identical(doc, receipt["world"], "different drive or material")
    problem = inputs(doc)
    k, _, m, _, w, margin = problem
    need(set(receipt["witness"]) == set(LABELS), "medium labels")
    x, y = [bound(problem, doc[label], receipt["witness"][label]) for label in LABELS]
    d = y[0] - x[0]
    lower = d - x[1] - y[1]
    upper = d + x[1] + y[1]
    winner = "left" if upper < -margin else "right" if lower > margin else "unresolved"
    base = y[2] - x[2]

    def advantage(n):
        loss = sum(v[3] * (w + Q(4 * (v[4] + n) ** 2, m * m)) for v in (x, y))
        return abs(base) - loss

    floor = max(map(abs, k))
    prefix = receipt["claim"]["grid_prefix"]
    if prefix is None:
        need(advantage(floor) <= margin, "unsupported abstention")
        initial = "unresolved"
        signed = None
    else:
        need(
            type(prefix) is list
            and len(prefix) == 2
            and type(prefix[1]) is int
            and prefix[0] == floor <= prefix[1]
            and advantage(prefix[1]) > margin >= advantage(prefix[1] + 1),
            "invalid prefix endpoint",
        )
        initial = "right" if base > 0 else "left"
        signed = str(advantage(prefix[1]))
    answered = "unresolved" not in (initial, winner)
    claim = dict(
        status="certified" if answered else "unresolved",
        scope="normalized power in the continuous binary periodic Maxwell family and a prefix of cubic Galerkin spaces",
        grid_lead=signed,
        grid_prefix=prefix,
        grid_winner=initial,
        continuous_winner=winner,
        continuous_gap=[str(lower), str(upper)],
        reversal=winner != initial if answered else None,
    )
    identical(claim, receipt["claim"], "wrong decision")
    return claim


def display(claim):
    def down(v):
        return Q((Q(v) * 10**12) // 1, 10**12)

    lo, hi = claim["continuous_gap"]
    return dict(
        status=claim["status"],
        grids=claim["grid_prefix"],
        grid_choice=claim["grid_winner"],
        minimum_lead=str(down(claim["grid_lead"])) if claim["grid_lead"] else None,
        continuous_choice=claim["continuous_winner"],
        right_minus_left=[str(down(lo)), str(-down(-Q(hi)))],
        reversal=claim["reversal"],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("program", type=Path)
    p.add_argument("receipt", type=Path)
    args = p.parse_args()
    record = read(args.receipt)
    result = verify(read(args.program), record.get("evidence", record))
    print(json.dumps(display(result), indent=2))
    raise SystemExit(2 if result["status"] == "unresolved" else 0)
