"""Replay the frozen comparison rule and score every challenged point with the standard library."""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_pair import verify
    from .verify_robust import check_field, digest, require, same
else:
    from verify_pair import verify
    from verify_robust import check_field, digest, require, same


def read(file):
    return json.loads(Path(file).read_text())


def point(data):
    x, y = data
    return Q(x), Q(y)


def power(x):
    return sum(t * t for t in x)


def norm(z):
    return math.sqrt(float(power(z)))


def error(estimate, actual):
    return tuple(x - y for x, y in zip(actual, estimate, strict=True))


def split(a, b):
    return tuple(tuple((x + s * y) / 2 for x, y in zip(a, b, strict=True)) for s in (1, -1))


def verdict(x, y):
    if x in ("tie", "unresolved") or y in ("tie", "unresolved"):
        return "unresolved"
    return "retains" if x == y else "reverses"


def validate(plan):
    require(
        plan["schema"] == "lightcone.blind-pairs/1"
        and plan["binding"]
        == digest({k: v for k, v in plan.items() if k not in ("binding", "cost")}),
        "unbound hypothesis",
    )
    same(
        plan["grids"], dict(nominal=[3, 3, 25, 0], all=[5, 5, 41, 0], seven=[7, 7, 57, 0]), "grids"
    )
    seen = set()
    for test in plan["tests"]:
        forecasts = test["forecasts"]
        require(set(forecasts) == set(plan["grids"]), "missing forecast")
        for key in ("left", "right"):
            design = test[key]
            mask = design["pattern"]
            require(
                type(mask) is list
                and len(mask) == 21
                and mask == mask[::-1]
                and all(
                    type(row) is str
                    and len(row) == 21
                    and row == row[::-1]
                    and set(row) <= set("x.")
                    for row in mask
                )
                and sum(row.count("x") for row in mask) == 48
                and tuple(mask) not in seen,
                "invalid mask",
            )
            seen.add(tuple(mask))
        for p in forecasts.values():
            verify(p)
        for mode, field in (("call", "decision"), ("raw", "smaller")):
            same(
                test[mode],
                [
                    verdict(forecasts["nominal"][field], forecasts[k][field])
                    for k in ("all", "seven")
                ],
                "decision",
            )
    require(len(seen) == 16, "expected eight disjoint pairs")


def validate_fields(plan, record):
    label = record["grid"]
    a, b, m, extra = plan["grids"][label]
    same(record["cells"], [21 * a, 21 * b, m], "cells")
    sizes = {"nominal": 3664100, "all": 9200340, "seven": 17827968}
    require(
        record["binding"] == digest({k: v for k, v in record.items() if k != "binding"})
        and record["prediction"] == plan["binding"]
        and record["schema"] == "lightcone.pair-fields/1"
        and record["components"] == sizes[label]
        and len(record["rows"]) == len(plan["tests"]) * 2,
        "unbound or incomplete field comparison",
    )
    for i, t in enumerate(plan["tests"]):
        for offset, key in enumerate(("left", "right")):
            row = record["rows"][2 * i + offset]
            doc = dict(plan["input"], pattern=t[key]["pattern"], grid=label)
            require(
                row["index"] == t[key]["index"] and row["question_sha256"] == digest(doc),
                "altered test order or model",
            )
            check_field(row, doc["ghz"])


def examine(forecast, pair):
    a, b = (point(row["measurements"]["s11"]) for row in pair)
    ua, ub = (point(forecast[k]) for k in ("left", "right"))
    er, ed = split(error(ua, a), error(ub, b))
    r, s = Q(forecast["shared"]), Q(forecast["differential"])
    inside = power(er) <= r * r and power(ed) <= s * s
    winner = "left" if power(a) < power(b) else "right" if power(b) < power(a) else "tie"
    call = forecast["decision"]
    require(not inside or call == "unresolved" or call == winner, "conditional ordering failed")
    return dict(
        predicted=forecast["smaller"],
        decision=call,
        observed=winner,
        predicted_gap=float(power(ub) - power(ua)),
        observed_gap=float(power(b) - power(a)),
        errors=[norm(er), norm(ed)],
        budgets=[float(r), float(s)],
        inside=inside,
        amplitude_errors=[norm(error(ua, a)), norm(error(ub, b))],
    )


def summarize(rows):
    called = [r for r in rows if r["decision"] != "unresolved"]
    return dict(
        total=len(rows),
        called=len(called),
        correct=sum(r["decision"] == r["observed"] for r in called),
        raw_correct=sum(r["predicted"] == r["observed"] for r in rows),
        inside=sum(r["inside"] for r in rows),
    )


def score(plan, studies):
    validate(plan)
    grids = {r["grid"]: r for r in studies}
    require(len(studies) == len(grids) and "nominal" in grids, "need a unique nominal reference")
    for rec in studies:
        validate_fields(plan, rec)
    tests = []
    for j, case in enumerate(plan["tests"]):
        rows = {
            k: examine(case["forecasts"][k], r["rows"][2 * j : 2 * j + 2]) for k, r in grids.items()
        }
        comparisons = {}
        for index, k in enumerate(("all", "seven")):
            if k in rows:
                comparisons[k] = dict(
                    predicted=case["raw"][index],
                    decision=case["call"][index],
                    observed=verdict(rows["nominal"]["observed"], rows[k]["observed"]),
                    inside=rows["nominal"]["inside"] and rows[k]["inside"],
                )
        tests.append(
            dict(
                indices=[case[k]["index"] for k in ("left", "right")],
                selection=case["selection"],
                rank=rows,
                transfer=comparisons,
            )
        )
    summary = {"rank": {}, "transfer": {}}
    for key in grids:
        rows = [row["rank"][key] for row in tests]
        summary["rank"][key] = dict(
            **summarize(rows), max_amplitude_error=max(max(row["amplitude_errors"]) for row in rows)
        )
        if key != "nominal":
            moves = [row["transfer"][key] for row in tests]
            summary["transfer"][key] = dict(
                **summarize(moves),
                observed_reversals=sum(row["observed"] == "reverses" for row in moves),
                predict_no_changes=sum(row["observed"] == "retains" for row in moves),
            )
    return dict(
        schema="lightcone.pair-score/1",
        prediction=plan["binding"],
        fields={k: r["binding"] for k, r in grids.items()},
        summary=summary,
        tests=tests,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("forecast", type=Path)
    p.add_argument("fields", type=Path, nargs="*")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--save", type=Path)
    group.add_argument("--check", type=Path)
    args = p.parse_args()
    plan = read(args.forecast)
    if args.fields:
        result = score(plan, [read(path) for path in args.fields])
        if args.save:
            with args.save.open("x") as f:
                f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
        if args.check:
            same(result, read(args.check), "pair scores")
        print(json.dumps(result["summary"], indent=2))
    else:
        if args.check or args.save:
            p.error("scoring requires field records")
        validate(plan)
        print("Checked conditional margins", plan["binding"])
