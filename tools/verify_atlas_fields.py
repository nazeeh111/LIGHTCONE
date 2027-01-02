"""Score the fixed independent Maxwell challenge from integer field coefficients.

The floating-point solve diagnostics are checked for consistency only. The
power intervals use the checked reciprocal coordinates without trusting the
transform, preconditioner or solver's truncations.
"""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_atlas import checked_regions, conditions, lookup
    from .verify_oracle import bounds
    from .verify_periodic import LABELS, identical, need
else:
    from verify_atlas import checked_regions, conditions, lookup
    from verify_oracle import bounds
    from verify_periodic import LABELS, identical, need


def read(path):
    return json.loads(Path(path).read_text())


def cases():
    for k in (113, 3253):
        for n in (2, 4, *range(k - 3, k + 4), None):
            yield k, n


def nominal(doc, k):
    w = doc["world"]
    out = dict(w, shared=0, independent=0, margin=0)
    for name in LABELS:
        rows = []
        for row in w[name]["cosines"]:
            omega = [(k if x > 0 else -k) if abs(x) == 113 else x for x in row[:3]]
            rows.append(omega + [row[3]])
        out[name] = dict(w[name], cosines=rows)
    return out


def field_interval(world, name, trial, cutoff):
    lo, hi = bounds(world, name, trial, cutoff)
    need(lo <= hi, "inverted enclosure")
    identical([str(lo), str(hi)], trial["interval"], "individual power")
    need(
        trial["phase_radius"] == 7 and type(trial["components"]) is int and trial["components"] > 0,
        "field protocol",
    )
    need(
        all(
            type(trial[key]) is float and math.isfinite(trial[key])
            for key in ("truncated_residual", "power", "heating")
        )
        and float(lo) - 1e-7 <= trial["power"] <= float(hi) + 1e-7
        and abs(trial["power"] - trial["heating"]) <= 1e-7
        and 0 <= trial["truncated_residual"] <= 1e-7,
        "solver diagnostics",
    )
    return lo, hi


def inspect(doc, k, n, entry):
    identical(entry["pattern"], k, "wrong moving frequency")
    identical(entry["cutoff"], n, "wrong physical cutoff")
    w = nominal(doc, k)
    identical(entry["world"], w, "different material")
    a, b = (field_interval(w, name, entry[name], n) for name in LABELS)
    gap = (b[0] - a[1], b[1] - a[0])
    winner = "right" if gap[0] > 0 else "left" if gap[1] < 0 else "unresolved"
    return dict(pattern=k, cutoff=n, gap=list(map(str, gap)), observed=winner)


def inspect_prefix(doc, data, complete):
    conditions(doc)
    need(data["schema"] == "lightcone.atlas-fields/1", "wrong challenge")
    identical(data["input"], doc, "different input")
    entries = data["fields"]
    expected = list(cases())
    need(
        len(entries) == len(expected) if complete else len(entries) <= len(expected),
        "wrong number of challenges",
    )
    return [inspect(doc, k, n, entry) for (k, n), entry in zip(expected, entries)]


def comparison(regions, row):
    k, n = row["pattern"], row["cutoff"]
    selection = lookup(regions, k, n)
    sign = selection["winner"]
    minimum = next(
        t[5]
        for t in regions
        if t[0] <= k
        and (t[1] is None or k <= t[1])
        and (
            n is None
            and t[3] is None
            or n is not None
            and endpoint(t[2], k) <= n
            and (t[3] is None or n <= endpoint(t[3], k))
        )
    )
    lo, hi = map(Q, row["gap"])
    upper = hi if sign == "right" else -lo
    if sign == "unresolved":
        result = "abstention"
    elif upper < minimum or row["observed"] not in ("unresolved", sign):
        result = "contradiction"
    elif row["observed"] == "unresolved":
        result = "inconclusive"
    else:
        result = "agreement"
    return dict(
        **row, predicted=sign, guaranteed=None if minimum is None else str(minimum), result=result
    )


def endpoint(x, k):
    p = (x + 56) // 113
    return x + p * (k - 113)


def score(doc, receipt, data):
    if receipt.get("schema") is None and "evidence" in receipt:
        receipt = receipt["evidence"]
    regions = checked_regions(doc, receipt)
    rows = [comparison(regions, row) for row in inspect_prefix(doc, data, True)]
    baseline = []
    for k in (113, 3253):
        choices = [r["observed"] for r in rows if r["pattern"] == k]
        baseline.append(
            dict(
                pattern=k,
                first=choices[0],
                second=choices[1],
                continuum=choices[-1],
                mismatches=None
                if choices[0] == "unresolved"
                else sum(a != choices[0] and a != "unresolved" for a in choices),
                inconclusive=choices.count("unresolved"),
            )
        )
    counts = {
        x: sum(r["result"] == x for r in rows)
        for x in ("agreement", "contradiction", "abstention", "inconclusive")
    }
    return dict(counts=counts, baselines=baseline, checks=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("fields", type=Path)
    args = p.parse_args()
    res = score(read(args.world), read(args.receipt), read(args.fields))
    print(res["counts"], res["baselines"])
    for row in res["checks"]:
        print(
            row["pattern"],
            row["cutoff"],
            row["predicted"],
            row["observed"],
            row["result"],
            [float(Q(v)) for v in row["gap"]],
        )
    if res["counts"]["contradiction"]:
        raise SystemExit(1)
