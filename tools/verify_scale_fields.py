"""Verify the independent complex-field challenge of the all-scale classification."""

import json
import math
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from .verify_oracle import bounds
    from .verify_periodic import identical, need
else:
    from verify_oracle import bounds
    from verify_periodic import identical, need


def cases():
    return [
        (178, 177, 0, "right"),
        (179, 178, 0, "left"),
        (4019, 4017, 0, "left"),
        (4019, 4018, 0, "left"),
        (4019, 4019, 0, "left"),
        (4019, 4020, 0, "right"),
        (4019, None, 0, "right"),
        (4019, 4018, 1, "left"),
        (4019, 4018, -1, "right"),
    ]


def make(doc, k, choice):
    # Replace the single fast wave number in each of the two materials.
    item = dict(doc, independent=0, shared=0, margin=0)
    for j, key in enumerate(("left", "right")):
        waves = [r[:] for r in doc[key]["cosines"]]
        need(waves[-1][j] == 113, "pattern")
        waves[-1][j] = k
        eps = F(doc[key]["constant"]) + F(doc["independent"]) * choice * (1 - 2 * j)
        item[key] = dict(cosines=waves, constant=str(eps))
    return item


def verify_case(doc, spec, result):
    k, cap, choice, winner = spec
    candidate = make(doc, k, choice)
    identical(result["world"], candidate, "controlled experiment")
    identical(result["cutoff"], cap, "controlled grid")
    intervals = []
    for key in ("left", "right"):
        row = result[key]
        lo, hi = bounds(candidate, key, row, cap)
        need(lo <= hi, "power bound")
        identical(row["interval"], [str(lo), str(hi)], "individual power enclosure")
        need(
            all(
                type(row[x]) is float and math.isfinite(row[x])
                for x in ("heating", "power", "truncated_residual")
            )
            and float(lo) - 1e-7 <= row["power"] <= float(hi) + 1e-7
            and abs(row["heating"] - row["power"]) < 1e-7
            and 0 <= row["truncated_residual"] <= 1e-7,
            "field consistency",
        )
        intervals.append((lo, hi))
    left, right = intervals
    gap = (right[0] - left[1], right[1] - left[0])
    verdict = "right" if gap[0] > 0 else "left" if gap[1] < 0 else "unresolved"
    return dict(
        pattern=k,
        cutoff=cap,
        shift=choice,
        predicted=winner,
        observed=verdict,
        gap=list(map(str, gap)),
    )


def check(doc, record, complete=True):
    need(record["schema"] == "lightcone.scale-challenge/1", "scale challenge")
    identical(record["source"], doc, "challenge binding")
    rows = record["records"]
    need(
        len(rows) == len(cases()) if complete else len(rows) <= len(cases()),
        "controlled case count",
    )
    results = [verify_case(doc, spec, row) for spec, row in zip(cases(), rows)]
    identical(record["summary"], results, "challenge outcomes")
    return results


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("record", type=Path)
    args = p.parse_args()
    for row in check(json.loads(args.question.read_text()), json.loads(args.record.read_text())):
        print(
            row["pattern"],
            row["cutoff"],
            row["shift"],
            row["observed"],
            [float(F(x)) for x in row["gap"]],
        )
