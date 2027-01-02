"""Verify the specification calls and score both preregistered groups without the optimizer."""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path
from statistics import fmean

if __package__:
    from .score_pairs import point, power, read, validate, validate_fields
    from .verify_pair import verify
    from .verify_robust import check_field, digest, require, same
else:
    from score_pairs import point, power, read, validate, validate_fields
    from verify_pair import verify
    from verify_robust import check_field, digest, require, same

METHODS = ("first_order", "second_order", "translation", "secant", "disk")
TARGET = Q(1, 10)


def amplitude(p):
    return complex(*map(float, p))


def decision(p, r):
    a = power(point(p))
    # The test below compares squared gaps to avoid computing radicals.
    if r * r < abs(a - TARGET) and (a + TARGET - r * r) ** 2 > 4 * a * TARGET:
        return "pass" if a < TARGET else "fail"
    return "unresolved"


def fresh_cases(original, forecast):
    data = forecast["fresh"]
    layouts = data["layouts"]
    require(
        len(layouts) == 4 and len({r["index"] for r in layouts}) == 4, "expected four new layouts"
    )
    tests = [dict(left=layouts[0], right=layouts[1]), dict(left=layouts[2], right=layouts[3])]
    body = dict(
        schema="lightcone.blind-pairs/1",
        transfer=forecast["binding"],
        input=data["input"],
        grids=original["grids"],
        tests=tests,
    )
    return dict(**body, binding=digest(body))


def check_input(original, anchor, forecast):
    validate(original)
    require(
        forecast["schema"] == "lightcone.mesh-transfer/1"
        and digest({k: v for k, v in forecast.items() if k not in ("binding", "cost")})
        == forecast["binding"]
        and forecast["original"] == anchor["prediction"] == original["binding"]
        and forecast["anchor"]
        == anchor["binding"]
        == digest({k: v for k, v in anchor.items() if k != "binding"}),
        "transfer inputs changed",
    )
    first = original["tests"][0]
    source = anchor["rows"][0]
    require(
        anchor["grid"] == "seven"
        and len(anchor["rows"]) == 1
        and source["index"] == 0
        and source["question_sha256"]
        == digest(dict(original["input"], grid="seven", pattern=first["left"]["pattern"])),
        "wrong calibration layout",
    )
    check_field(source, original["input"]["ghz"])
    known = []
    for case in original["tests"]:
        for name in ("left", "right"):
            known.append(
                (
                    case[name]["index"],
                    case[name]["pattern"],
                    [
                        amplitude(point(case["forecasts"][k][name]))
                        for k in ("nominal", "all", "seven")
                    ],
                )
            )
    same([r["index"] for r in forecast["test"]], [k[0] for k in known[1:]], "transfer list")
    a, b, _ = known[0][2]
    c = amplitude(source["measurements"]["s11"])
    alpha = (c - b) * (1 - b.conjugate() * a) / ((b - a) * (1 - b.conjugate() * c))
    require(
        abs(alpha - amplitude(forecast["ratio"])) < 2e-12 and abs(alpha) < 1, "invalid calibration"
    )
    data = forecast["fresh"]
    same(data["input"], dict(original["input"], strength=0.63), "new material")
    masks = {tuple(row[1]) for row in known}
    for r in data["layouts"]:
        pattern = r["pattern"]
        require(
            tuple(pattern) not in masks
            and len(pattern) == 21
            and pattern == pattern[::-1]
            and all(
                len(row) == 21 and row == row[::-1] and set(row) <= set("x.") for row in pattern
            )
            and sum(v.count("x") for v in pattern) == 48,
            "repeated or malformed new material",
        )
        masks.add(tuple(pattern))
    for i, r in enumerate(forecast["test"] + data["layouts"]):
        x, y = map(amplitude, (r["nominal"], r["middle"]))
        first_order = y + (3 / 7) * (y - x)
        if i < 15:
            require(
                all(abs(p - q) < 1e-9 for p, q in zip([x, y, first_order], known[i + 1][2])),
                "wrong training projection",
            )
        loc = alpha * (y - x) / (1 - y.conjugate() * x)
        expected = [
            first_order,
            y + (27 / 98) * (y - x),
            first_order + c - b - 3 / 7 * (b - a),
            y + (y - x) * (c - b) / (b - a),
            (loc + y) / (1 + y.conjugate() * loc),
        ]
        require(
            set(r["estimates"]) == set(METHODS)
            and all(
                abs(amplitude(r["estimates"][k]) - z) < 1e-12 for k, z in zip(METHODS, expected)
            ),
            "incorrect port update",
        )
        require(
            type(r["radius_millionths"]) is int and r["radius_millionths"] >= 4000, "bad radius"
        )
        radius = Q(r["radius_millionths"], 10**6)
        same(decision(r["estimates"]["disk"], radius), r["decision"], "specification decision")
    pair = data["pair"]
    verify(pair)
    for label, r in zip(("left", "right"), data["layouts"][:2]):
        require(point(r["estimates"]["disk"]) == point(pair[label]), "new pair inputs")
    eps = Q(sum(x["radius_millionths"] for x in data["layouts"][:2]), 10**6)
    require(Q(pair["shared"]) == Q(pair["differential"]) == eps / 2, "pair error")
    p, q = [power(point(pair[k])) for k in ("left", "right")]
    require(q > p + eps**2 and (p + q - eps**2) ** 2 > 4 * p * q, "independent leader unresolved")
    return fresh_cases(original, forecast)


def _scores(predictions, measurements):
    records = []
    for p, r in zip(predictions, measurements, strict=True):
        same(p["index"], r["index"], "field position")
        measured = r["measurements"]
        value = point(measured["s11"])
        yes = "pass" if power(value) < TARGET else "fail" if power(value) > TARGET else "tie"
        radius = Q(p["radius_millionths"], 10**6)
        scores = {}
        inside = None
        for k in METHODS:
            forecast = point(p["estimates"][k])
            delta = power(tuple(v - w for v, w in zip(forecast, value)))
            db = 10 * math.log10(float(power(forecast)))
            sign = "pass" if power(forecast) < TARGET else "fail"
            scores[k] = dict(
                amplitude_error=math.sqrt(float(delta)),
                db_error=abs(db - measured["reflection_db"]),
                raw_correct=sign == yes,
            )
            if k == "disk":
                inside = delta <= radius * radius
        require(
            not inside or p["decision"] in ("unresolved", yes), "violated conditional inequality"
        )
        records.append(
            dict(
                index=p["index"],
                measured_db=measured["reflection_db"],
                observed=yes,
                decision=p["decision"],
                inside=inside,
                metrics=scores,
            )
        )
    summary = {}
    for k in METHODS:
        entries = [r["metrics"][k] for r in records]
        summary[k] = dict(
            mean_amplitude=fmean(r["amplitude_error"] for r in entries),
            max_amplitude=max(r["amplitude_error"] for r in entries),
            mean_db=fmean(r["db_error"] for r in entries),
            correct=sum(r["raw_correct"] for r in entries),
        )
    calls = [r for r in records if r["decision"] != "unresolved"]
    return dict(
        records=records,
        summary=summary,
        inside=sum(r["inside"] for r in records),
        calls=len(calls),
        correct=sum(r["observed"] == r["decision"] for r in calls),
    )


def score(original, anchor, forecast, seen, reference, new):
    plan = check_input(original, anchor, forecast)
    validate_fields(original, seen)
    same(seen["rows"][0], anchor["rows"][0], "first observation")
    validate_fields(plan, reference)
    validate_fields(plan, new)
    require(
        seen["grid"] == new["grid"] == "seven" and reference["grid"] == "nominal",
        "wrong comparison meshes",
    )

    def lead(study):
        a, b = (power(point(r["measurements"]["s11"])) for r in study["rows"][:2])
        return "22" if a < b else "189" if b < a else "tie"

    return dict(
        schema="lightcone.mesh-score/1",
        binding=forecast["binding"],
        pending=_scores(forecast["test"], seen["rows"][1:]),
        fresh=_scores(forecast["fresh"]["layouts"], new["rows"]),
        measured_leaders=[lead(study) for study in (reference, new)],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path)
    p.add_argument("--check", type=Path)
    p.add_argument("--inputs-only", action="store_true")
    args = p.parse_args()
    def file(name):
        return read(f"results/{name}.json")
    docs = list(map(file, ("pairs", "transfer-anchor", "transfer-forecast")))
    if args.inputs_only:
        print(check_input(*docs)["binding"])
    else:
        result = score(*docs, *map(file, ("pairs-seven", "fresh-nominal", "fresh-seven")))
        if args.check:
            same(result, read(args.check), "transfer score")
        if args.save:
            with args.save.open("x") as f:
                f.write(json.dumps(result, allow_nan=False, indent=2) + "\n")
        print(
            json.dumps(
                {k: v["summary"] for k, v in result.items() if k in ("fresh", "pending")}, indent=2
            )
        )
