"""Audit a continuous frequency and material decision with integer arithmetic.

Only the stored reciprocal pencils are certified. Reconstructing a pencil
from Maxwell fields or bounding its approximation error are separate tasks.
"""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .joint_polynomial import coefficient_count, polynomial_sum, powers
    from .rectangle import rectangle
    from .verify_path import require
    from .verify_robust import PRESETS, check_field, cover, digest, fraction, packed, same, segment
else:
    from joint_polynomial import coefficient_count, polynomial_sum, powers
    from rectangle import rectangle
    from verify_path import require
    from verify_robust import PRESETS, check_field, cover, digest, fraction, packed, same, segment


def validate(doc, question):
    require(
        doc["schema"] == "lightcone.pencil-study/1" and doc["complete"] is True,
        "need a complete pencil study",
    )
    same(doc["question"], question, "design input")
    require(
        question["schema"] == "lightcone/1"
        and question["law"] == "patterned_substrate"
        and question["start_eps"] == 3.5
        and question["end_eps"] == 1.0,
        "invalid physical problem",
    )
    for key in ("layout", "pattern"):
        rows = question[key]
        require(
            type(rows) is list
            and len(rows) == 21
            and rows == rows[::-1]
            and all(
                type(row) is str and len(row) == 21 and row == row[::-1] and set(row) <= set("x.")
                for row in rows
            ),
            "invalid material or metal mask",
        )
    require(
        question["layout"][10][9:12] == "x.x" and any("x" in row for row in question["pattern"]),
        "invalid masks",
    )
    expected = {k: doc[k] for k in ("question", "grid", "grid_parameters", "nodes", "model")}
    require(doc["binding"] == digest(expected), "pencil inputs changed")
    same(doc["grid_parameters"], PRESETS[doc["grid"]], "mesh parameters")
    model = doc["model"]
    n = coefficient_count(model)
    nodes = doc["nodes"]
    require(len(nodes) == n and n >= 2, "wrong snapshot count")
    gs = [r["ghz"] for r in nodes]
    require(
        all(type(x) in (int, float) and 0 < x < math.inf for x in gs)
        and len(set(gs)) == n
        and model["band"] == [min(gs), max(gs)],
        "invalid sample range",
    )
    for j, row in enumerate(nodes):
        g, t = row["ghz"], row["strength"]
        require(type(t) in (float, int) and 0 <= t <= 1, "invalid input strength")
        check_field(row, g)
        b = complex(*row["source"])
        require(
            abs(b * (g / 30) - complex(*row["measurements"]["impedance_ohm"])) <= 1e-10,
            "drive mismatch",
        )
        same(model["source"][j], row["source"], "drive")
        same(model["mass"][j][j], row["mass"], "mass diagonal")
        for i, entry in enumerate(model["source"]):
            k, m, d = [complex(*model[name][i][j]) for name in ("stiffness", "mass", "change")]
            require(
                abs(k - (g / 30) ** 2 * (m + t * d) - complex(*entry)) < 1e-8,
                "inconsistent port identity",
            )
    return model


def specialize(poly, x, degree_x, degree_y):
    """Evaluate one physical frequency. Keep the same positive degree scale."""
    factors = [x.numerator**i * x.denominator ** (degree_x - i) for i in range(degree_x + 1)]
    out = [0] * (degree_y + 1)
    for (i, j), v in poly.items():
        out[j] += factors[i] * v
    return out


def prove_ratio(P, D, band, center, allowance, upper):
    """An upper bound below one excludes singular and scattering poles.

    If det(A)=0, P=D=|border|^2. If the scattering denominator vanishes,
    D=0. Both contradict strictly positive upper*D-P.
    """
    lo, hi = band
    poly = polynomial_sum((upper.numerator, D), (-upper.denominator, P))
    if allowance == 0:
        require(poly, "identically zero margin")
        fixed = specialize(
            {(j, i): v for (i, j), v in poly.items()},
            center,
            max(j for i, j in poly),
            max(i for i, j in poly),
        )
        return rectangle({(i, 0): v for i, v in enumerate(fixed)}, lo / 30, hi / 30, Q(0), Q(1))
    return rectangle(poly, lo / 30, hi / 30, center - allowance, center + allowance)


def exclude_better(pairs, band, allowance, lower, observations):
    """A finite set of adverse frequencies and offsets can exclude every other center."""
    lo, hi = band
    e = allowance
    rows = []
    require(type(observations) is list and 1 <= len(observations) <= 64, "bad lower witness count")
    for witness in observations:
        grid = witness["grid"]
        f, d = map(fraction, (witness["ghz"], witness["offset_magnitude"]))
        s = witness["sign"]
        require(
            set(witness) == {"grid", "ghz", "sign", "offset_magnitude"}
            and type(s) is int
            and s in (-1, 1)
            and 0 <= d <= e
            and lo <= f <= hi
            and grid in pairs,
            "invalid lower witness",
        )
        P, D = pairs[grid]
        poly = polynomial_sum((lower.denominator, P), (-lower.numerator, D))
        require(poly, "identically zero lower constraint")
        q = specialize(poly, f / 30, max(i for i, j in poly), max(j for i, j in poly))
        rows.append(segment(q, e + s * d, 1 - e + s * d))
    return cover(rows)


def prove(studies, question, request):
    require(
        type(studies) is list
        and 1 <= len(studies) <= 7
        and len({s["grid"] for s in studies}) == len(studies),
        "supply one pencil per mesh",
    )
    models = {s["grid"]: validate(s, question) for s in studies}
    band = tuple(map(fraction, request["band_ghz"]))
    lo, hi = band
    c, e, U = map(fraction, (request["center"], request["allowance"], request["upper"]))
    require(
        0 < lo < hi and 0 <= e < Q(1, 2) and e <= c <= 1 - e and 0 < U <= 1,
        "invalid decision window",
    )
    require(
        all(m["band"][0] <= lo and hi <= m["band"][1] for m in models.values()),
        "outside training band",
    )
    lower = "lower" in request
    keys = {"band_ghz", "center", "allowance", "upper"}
    require(set(request) == (keys | {"lower", "witnesses"} if lower else keys), "unknown statement")
    pieces = {}
    pairs = {}
    for grid, model in models.items():
        P, D, _ = powers(model)
        pieces[grid] = prove_ratio(P, D, band, c, e, U)
        pairs[grid] = (P, D)
    details = {}
    if lower:
        L = fraction(request["lower"])
        require(0 <= L < U, "invalid lower bound")
        leaves = exclude_better(pairs, band, e, L, request["witnesses"])
        details = dict(lower_coverage_leaves=leaves, optimality_gap_below=str(U - L))
    return dict(
        schema="lightcone.band-proof/1",
        scope="stored reciprocal projections only",
        bindings={s["grid"]: s["binding"] for s in studies},
        request=request,
        rectangles=pieces,
        **details,
    )


def verify(studies, question, record):
    checked = prove(studies, question, record["request"])
    require(packed(checked) == packed(record), "stale frequency proof")
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--models", type=Path, nargs="+", required=True)
    parser.add_argument(
        "--question",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "examples/patterned.json",
    )
    parser.add_argument(
        "--save",
        type=Path,
        help="treat record as a new request and write a proof at an unused path",
    )
    args = parser.parse_args()
    data = json.loads(args.record.read_text())
    q = json.loads(args.question.read_text())
    studies = [json.loads(path.read_text()) for path in args.models]
    if args.save:
        if args.save.exists():
            parser.error("choose a new proof path")
        if data.get("schema") == "lightcone.band-design/1":
            same(data["bindings"], {s["grid"]: s["binding"] for s in studies}, "design inputs")
            require(
                data["status"] == "estimate"
                and data["nominal_strength"] == float(fraction(data["request"]["center"])),
                "invalid proposal",
            )
            data = data["request"]
        result = prove(studies, q, data)
        with args.save.open("x") as out:
            out.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        result = verify(studies, q, data)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
