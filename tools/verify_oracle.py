"""Bound both individual nominal powers from independently proposed fields."""

import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from .verify_periodic import dot, field, gather, identical, need, number, spectrum
else:
    from verify_periodic import dot, field, gather, identical, need, number, spectrum


def energy(field, scale):
    return F(sum(dot(x, x) for x in field.values()), scale**2)


def bounds(doc, side, record, cutoff):
    g = number(doc["loss"])
    need(g > 0, "loss")
    b = spectrum(doc["drive"], False)
    p, q = field(record["rows"], 4096)
    unit = 2**58
    if cutoff is not None:
        need(max(abs(x) for k in set(b) | set(p) | set(q) for x in k) <= cutoff, "oracle extent")
    r, t, _ = gather(doc[side], b, p, F(0), unit, True, cutoff)
    h, s, w = gather(doc[side], b, q, F(0), unit, False, cutoff)
    return 2 * w - g * energy(q, unit) - energy(h, s) / g, g * energy(p, unit) + energy(r, t) / g


def check(doc, study, complete=True):
    need(
        study["schema"] == "lightcone.periodic-oracle/1"
        and doc["law"] == "periodic_maxwell"
        and doc["schema"] == "lightcone/1"
        and "cutoff" not in doc,
        "oracle problem",
    )
    identical(study["world"], doc, "oracle inputs")
    cutoffs = [111, 112, 113, 114, "continuum"]
    rows = study["checks"]
    need(len(rows) == 5 if complete else len(rows) <= 5, "oracle count")
    decisions = []
    for i, item in enumerate(rows):
        c = item["cutoff"]
        identical(c, cutoffs[i], "oracle cutoff")
        intervals = {}
        for key in ("left", "right"):
            record = item[key]
            lo, hi = bounds(doc, key, record, None if c == "continuum" else c)
            identical(record["interval"], [str(lo), str(hi)], "oracle bounds")
            # These point estimates are consistency checks, outside the exact proof.
            p = record["power"]
            need(
                type(p) is float
                and math.isfinite(p)
                and float(lo) - 1e-7 <= p <= float(hi) + 1e-7
                and abs(p - record["heating"]) < 1e-7
                and 0 <= record["truncated_residual"] <= 1e-7,
                "complex solve",
            )
            intervals[key] = (lo, hi)
        a, b = intervals["left"], intervals["right"]
        gap = (b[0] - a[1], b[1] - a[0])
        winner = "right" if gap[0] > 0 else "left" if gap[1] < 0 else "unresolved"
        decisions.append(dict(cutoff=c, winner=winner, gap=[str(x) for x in gap]))
    return decisions


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("study", type=Path)
    args = p.parse_args()
    answer = check(json.loads(args.question.read_text()), json.loads(args.study.read_text()))
    for row in answer:
        print(row["cutoff"], row["winner"], [float(F(x)) for x in row["gap"]])
