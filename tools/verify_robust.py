"""Prove a worst-case interval bound on a set of reduced material paths.

This checker needs only Python integer arithmetic. It derives continuous
power ratios again from the matrix coefficients. A successful upper bound
covers all applied strengths in the chosen window. A successful lower bound
rules out any substantially better nominal center on the domain.
"""

import argparse
import hashlib
import json
import math
import re
from fractions import Fraction as Q
from math import comb, gcd, lcm
from pathlib import Path

if __package__:
    from .levelset import length, partition, windows
    from .verify_path import (
        check_input,
        halves,
        interpolate,
        positive,
        primitive,
        projected,
        require,
        root_cap,
        value,
    )
else:
    from levelset import length, partition, windows
    from verify_path import (
        check_input,
        halves,
        interpolate,
        positive,
        primitive,
        projected,
        require,
        root_cap,
        value,
    )


def ratios(model):
    sample, n = projected(model)
    table = [sample(t) for t in range(n + 1)]
    P, D, det = [interpolate(col) for col in zip(*table)]
    require(
        tuple(value(v, n + 1) for v in (P, D, det))
        == tuple(x * math.factorial(n) for x in sample(n + 1)),
        "invalid interpolation",
    )
    require(positive(det) and positive(D), "possible singularity in the projected problem")
    return primitive(P, D)


def segment(poly, left, right):
    """Ascending coefficients of (1+u)^n p((left+u*right)/(1+u)), up to positive scale."""
    n = len(poly) - 1
    d = lcm(left.denominator, right.denominator)
    a, b = int(d * left), int(d * right)
    # Expand the shifted powers into the same degree homogeneous basis.
    out = [0] * (n + 1)
    for j, v in enumerate(poly):
        for i in range(j + 1):
            first = comb(j, i) * a ** (j - i) * b**i * v * d ** (n - j)
            for k in range(n - j + 1):
                out[i + k] += first * comb(n - j, k)
    g = gcd(*out) or 1
    return [x // g for x in out]


def strictly_positive(terms):
    return terms[0] > 0 and terms[-1] > 0 and root_cap(terms) == 0


def combine(P, D, tau):
    return [x * tau.denominator - y * tau.numerator for x, y in zip(P, D, strict=True)]


def cover(polys, limit=64):
    """Prove that every possible center is defeated by at least one endpoint.

    At each leaf a single polynomial has strictly positive coefficients.
    All children use the same dyadic split of the nominal-center domain.
    """
    if any(min(row) > 0 for row in polys):
        return 1
    if limit <= 0 or all(max(row) <= 0 for row in polys):
        raise ArithmeticError("unable to rule out a better center")
    left, right = zip(*(halves(row) for row in polys))
    return cover(left, limit - 1) + cover(right, limit - 1)


def fraction(x):
    require(
        type(x) in (int, str)
        and len(str(x)) <= 96
        and re.fullmatch(r"(?:[0-9]+/[0-9]+|[0-9]+(?:[.][0-9]*)?|[.][0-9]+)", str(x)),
        "expected an integer, decimal or fraction",
    )
    q = Q(x)
    require(max(abs(q.numerator), q.denominator).bit_length() <= 512, "oversized fraction")
    return q


def packed(x):
    return json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def digest(x):
    return hashlib.sha256(packed(x)).hexdigest()


def proof(models, center, allowance, lower, upper):
    """Test one claimed minimax interval. No optimizer, samples or numerical roots."""
    c, e, L, U = map(fraction, (center, allowance, lower, upper))
    require(0 < e < Q(1, 2) and e <= c <= 1 - e and 0 <= L < U <= 1, "bad decision domain")
    require(type(models) is list and 1 <= len(models) <= 32, "specify at least one projection")
    constraints = []
    pairs = []
    for model in models:
        P, D = ratios(model)
        pairs.append((P, D))
        viable = segment([-x for x in combine(P, D, U)], c - e, c + e)
        require(strictly_positive(viable), "a proposed strength window is not enclosed")
        p = combine(P, D, L)
        for offset in (-e, e):
            constraints.append(segment(p, e + offset, 1 - e + offset))
    try:
        coverage = dict(center_coverage_leaves=cover(constraints))
    except ArithmeticError:
        # Endpoints may miss a peak inside every admissible interval.
        # Exclude all full-width windows at L, even those straddling a peak.
        bits = 56
        runs, count = partition(pairs, L, bits)
        bound = length(windows(runs)[1], bits)
        require(bound < 2 * e, "unable to rule out a better center")
        coverage = dict(level_coverage_leaves=count, max_feasible_width=str(bound))
    return dict(
        schema="lightcone.robust-proof/1",
        scope="stored bilinear projections, common edit and bounded error",
        models_sha256=digest(models),
        center=str(c),
        allowance=str(e),
        worst_power=[str(L), str(U)],
        **coverage,
        optimality_gap_below=str(U - L),
    )


def propose_bounds(models, proposal, places=9):
    """Round the estimate outwards, then require an exact check on both sides."""
    p = Q(str(proposal["predicted_worst"]))
    scale = 10**places
    return proof(
        models,
        proposal["strength"],
        proposal["allowance"],
        str(Q((p * scale) // 1 - 1, scale)),
        str(Q((p * scale) // 1 + 2, scale)),
    )


def verify(models, record):
    result = proof(models, record["center"], record["allowance"], *record["worst_power"])
    require(
        json.dumps(result, sort_keys=True) == json.dumps(record, sort_keys=True),
        "stale minimax proof",
    )
    return result


# The checks below join the exact projection proof to the experiment files.
# Numerical assertions about saved fields are consistency checks only.
PRESETS = {
    "nominal": [3, 3, 25, 0],
    "outward": [3, 3, 25, 8],
    "depth": [3, 3, 49, 0],
    "along": [5, 3, 25, 0],
    "across": [3, 5, 25, 0],
    "plane": [5, 5, 25, 0],
    "all": [5, 5, 41, 0],
}


def same(x, y, name):
    require(packed(x) == packed(y), f"stale {name}")


def numerical(x):
    return type(x) in (float, int) and math.isfinite(x)


def near(x, y, name, tolerance=1e-11):
    require(numerical(x) and numerical(y) and abs(x - y) <= tolerance, f"inconsistent {name}")


def check_pair(question, base, fine):
    check_input(base)
    require(numerical(base["chosen"]) and 0 <= base["chosen"] <= 1, "missing reference strength")
    expected = dict(
        schema="lightcone/1",
        law="patterned_substrate",
        layout=base["tiles"],
        ghz=base["ghz"],
        pattern=base["boxes"],
        start_eps=base["base_eps"],
        end_eps=base["end_eps"],
        strength=base["chosen"],
        tolerance=1e-7,
    )
    same(question, expected, "question")
    same(fine["question"], expected, "refined experiment")
    name = fine["grid"]
    require(
        fine["schema"] == "lightcone.mesh-projection/1"
        and fine["complete"] is True
        and name in PRESETS
        and name != "nominal"
        and fine["model"]["ghz"] == expected["ghz"],
        "wrong projection",
    )
    same(fine["grid_parameters"], PRESETS[name], "grid parameters")
    data = {k: fine[k] for k in ("question", "grid", "grid_parameters", "model")}
    require(fine["binding"] == digest(data), "mesh inputs changed")
    steps = fine["steps"]
    require(
        len(steps) == len(fine["model"]["linear"])
        and all(
            type(step["rank"]) is int
            and step["rank"] == i + 1
            and numerical(step["relative"])
            and 0 <= step["relative"] <= 2e-11
            for i, step in enumerate(steps)
        ),
        "incomplete reduced basis",
    )
    return [base["model"], fine["model"]]


def projected_power(pair, t):
    P, D = pair
    return float(Q(value(P, t.numerator, t.denominator), value(D, t.numerator, t.denominator)))


def check_proposal(proposal, record, pairs):
    require(
        proposal.get("schema") == "lightcone.robust-proposal/1"
        and proposal.get("status") == "estimate"
        and proposal["strength"] == record["center"]
        and proposal["allowance"] == record["allowance"],
        "proposal and proof disagree",
    )
    lower, upper = map(Q, record["worst_power"])
    c, e = map(Q, (record["center"], record["allowance"]))
    require(
        numerical(proposal["predicted_worst"]) and lower < Q(proposal["predicted_worst"]) < upper,
        "proposal estimate out of bounds",
    )
    for pair, samples in zip(pairs, proposal["endpoint_samples"], strict=True):
        for t, x in zip((c - e, c, c + e), samples, strict=True):
            near(x, projected_power(pair, t), "projected sample")
    return c, e


def check_field(row, ghz, label="measurements"):
    checks = row["checks"]
    require(
        set(checks) == {"relative_rhs", "relative_field", "pec_max_over_port", "cross_relative"}
        and all(numerical(x) and 0 <= x <= 1e-7 for x in checks.values())
        and numerical(row["relative"])
        and 0 <= row["relative"] <= 2e-11
        and type(row["iterations"]) is int
        and row["iterations"] > 0,
        "residual check failed",
    )
    m = row[label]
    require(
        m["ghz"] == ghz
        and all(numerical(x) for x in (*m["impedance_ohm"], *m["s11"]))
        and len(m["impedance_ohm"]) == len(m["s11"]) == 2,
        "wrong field input",
    )
    z = complex(*m["impedance_ohm"])
    s = (z - 50) / (z + 50)
    require(abs(s - complex(*m["s11"])) <= 1e-12, "inconsistent reflection coefficient")
    power = abs(s) ** 2
    near(m["reflection_db"], 10 * math.log10(power), "dB")
    require(numerical(m["directivity"]) and m["directivity"] > 0, "invalid directivity")
    near(m["objective"], 200 * power + (15 - m["directivity"]) ** 2, "objective", 1e-9)
    return power


def check_grid(r, grid):
    a, b, m, extra = PRESETS[grid]
    cells = [21 * a, 21 * b, m]
    spacings = [3 / a, 3 / b, 25 / (3 * m)]
    pad = [
        p + extra + math.ceil(math.log(x, 1.2) - 1e-9)
        for p, x in zip((24, 24, 38), (a / 3, b / 3, m / 25))
    ]
    same(r["cells"], cells, "cells")
    same(r["padding"], pad, "padding")
    for x, y in zip(r["spacing"], spacings, strict=True):
        near(x, y, "spacing", 1e-15)
    x, y, z = [c + 2 * p for c, p in zip(cells, pad)]
    require(
        r["unknowns"] == x * (y - 1) * (z - 1) + y * (x - 1) * (z - 1) + z * (x - 1) * (y - 1),
        "wrong grid size",
    )


def verify_study(doc, question, base, fine, table, *, partial=False):
    """Re-derive the decision and validate the provenance and numerical diagnostics."""
    models = check_pair(question, base, fine)
    name = fine["grid"]
    require(
        doc["schema"] == "lightcone.robust-study/1"
        and doc["grid"] == name
        and type(doc["complete"]) is bool
        and (partial or doc["complete"])
        and table["schema"] == "lightcone.mesh-study/1",
        "incomplete or incompatible study",
    )
    same(doc["question"], question, "study question")
    same(table["question"], question, "mesh study")
    same(doc["models"], models, "models")
    decision = verify(models, doc["proof"])
    pairs = [ratios(m) for m in models]
    c, e = check_proposal(doc["proposal"], decision, pairs)
    old = Q(str(question["strength"]))
    tests = list(dict.fromkeys((c, c - e, c + e, old - e, old + e)))
    require(min(tests) >= 0 and max(tests) <= 1, "unsupported comparison domain")
    saved = doc["checks"]
    names = ("nominal", name)
    require(set(saved) <= set(names), "unrequested grid")
    study = {r["grid"]: r for r in table["rows"]}
    require(
        len(study) == len(table["rows"]) and set(names) <= set(study), "missing or duplicated grid"
    )
    result = {}
    for grid, pair, model in zip(names, pairs, models):
        reference = study[grid]
        check_grid(reference, grid)
        for k in ("original", "edited"):
            check_field(reference[k], question["ghz"], "metrics")
        require(
            abs(
                complex(*reference["original"]["metrics"]["impedance_ohm"])
                - complex(*model["impedance"])
            )
            <= 1e-6,
            "incompatible starting impedance",
        )
        original = reference["edited"]["metrics"]["reflection_db"]
        estimate = 10 * math.log10(projected_power(pair, old))
        near(estimate, original, "frozen edit", 0.001)
        if grid == name:
            near(estimate, fine["steps"][-1]["frozen_db"], "projection history", 1e-8)
        rows = saved.get(grid, [])
        require(
            len(rows) <= len(tests)
            and ((partial and not doc["complete"]) or len(rows) == len(tests)),
            "missing or excess full solves",
        )
        powers = {old: 10 ** (original / 10)}
        errors = []
        for t, row in zip(tests, rows):
            require(row["strength"] == str(t), "wrong full solve parameters")
            prediction = projected_power(pair, t)
            power = check_field(row, question["ghz"])
            near(row["predicted_power"], prediction, "prediction", 2e-14)
            near(row["actual_power"], power, "measured power", 2e-15)
            near(row["discrepancy"], abs(prediction - power), "comparison", 2e-14)
            near(
                row["discrepancy"],
                abs(row["predicted_power"] - row["actual_power"]),
                "stored comparison",
                2e-16,
            )
            errors.append(abs(prediction - power))
            powers[t] = power
        if len(rows) == len(tests):
            result[grid] = dict(
                count=len(rows),
                previous_max=max(powers[old + d] for d in (-e, 0, e)),
                proposed_max=max(powers[c + d] for d in (-e, 0, e)),
                largest_discrepancy=max(errors),
            )
    return dict(
        exact_projected_decision=decision,
        saved_field_consistency=result,
    )


def certify_design(design, question, base, fine, places=9):
    """Independently certify the proposed center in a portable CLI response."""
    models = check_pair(question, base, fine)
    p = design["proposal"]
    record = propose_bounds(models, p, places)
    c, e = check_proposal(p, record, [ratios(m) for m in models])
    w = dict(question, strength=float(c))
    same(design["experiments"], [w, dict(w, grid=fine["grid"])], "nominal experiments")
    require(
        design["schema"] == "lightcone.robust-design/1"
        and design["status"] == "estimate"
        and design["bindings"] == [base["binding"], fine["binding"]]
        and design["ghz"] == w["ghz"]
        and design["grid"] == fine["grid"],
        "wrong experiment bindings",
    )
    a, b = map(Q, (w["start_eps"], w["end_eps"]))
    near(design["nominal_eps"], float(a + c * (b - a)), "nominal permittivity")
    near(design["tolerance_eps"], float(e * abs(b - a)), "permittivity allowance")
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    for arg, filename in [
        ("experiment", "examples/patterned.json"),
        ("nominal", "results/material.json"),
        ("refined", "results/refined.json"),
        ("table", "results/mesh.json"),
    ]:
        p.add_argument(
            "--" + arg, type=Path, default=Path(__file__).resolve().parents[1] / filename
        )
    args = p.parse_args()

    def read(path):
        return json.loads(path.read_text())

    doc = read(args.record)
    sources = [read(path) for path in (args.experiment, args.nominal, args.refined)]
    if doc.get("schema") == "lightcone.robust-design/1":
        result = certify_design(doc, *sources)
    else:
        result = verify_study(doc, *sources, read(args.table))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
