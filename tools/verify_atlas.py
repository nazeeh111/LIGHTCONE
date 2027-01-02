"""Check a discovered mesh phase diagram with no reference split points or winners.

Recursion partitions the integer pattern interval or clips the highest
proved cutoff range. Every leaf either proves a decision or explicitly
abstains. Every accepted quartic is derived in two different ways.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .symbolic_scale import minimum
    from .verify_family_scale import BASE, control, instantiate, line, localize
    from .verify_periodic import LABELS, identical, inputs, need, number, spectrum
else:
    from symbolic_scale import minimum
    from verify_family_scale import BASE, control, instantiate, line, localize
    from verify_periodic import LABELS, identical, inputs, need, number, spectrum


def conditions(doc):
    need(
        type(doc) is dict
        and set(doc) == {"schema", "law", "world", "max_nodes"}
        and doc["schema"] == "lightcone/1"
        and doc["law"] == "periodic_scales"
        and type(doc["max_nodes"]) is int
        and 1 <= doc["max_nodes"] <= 256,
        "phase input",
    )
    world = doc["world"]
    _, a, b, margin, drive, limit, _ = inputs(world)
    start = max(abs(i) for k in drive for i in k)
    need("cutoff" not in world and start <= 16 and limit <= 2048, "carrier assumptions")
    fast = False
    for name in LABELS:
        medium = world[name]
        need(set(medium) == {"constant", "cosines"}, "carrier material")
        data = spectrum(medium["cosines"], True)
        need(
            len(data) <= 32 and sum(map(abs, data.values())) + a + b < number(medium["constant"]),
            "invalid carrier bounds",
        )
        for k in data:
            for x in k:
                if abs(x) > 16:
                    need(abs(x) == BASE, "invalid high shift")
                    fast = True
    need(fast, "missing fine structure")
    return start, margin


def checked_regions(doc, receipt):
    start, threshold = conditions(doc)
    need(receipt["schema"] == "lightcone.scale-atlas/1", "phase schema")
    identical(doc, receipt["world"], "phase inputs")
    regions = []
    stack = [(receipt["tree"], BASE, None, None)]
    inspected = 0
    while stack:
        node, first, last, upper = stack.pop()
        need(type(node) is dict, "tree node")
        if set(node) == {"unknown"}:
            need(node["unknown"] is True, "unknown branch")
            regions.append((first, last, start, upper, "unresolved", None))
            continue
        inspected += 1
        need(inspected <= doc["max_nodes"], "too many tested nodes")
        if set(node) == {"split", "before", "after"}:
            mid = node["split"]
            need(
                type(mid) is int and first <= mid <= 10**12 and (last is None or mid < last),
                "invalid integer split",
            )
            stack.append((node["after"], mid + 1, last, upper))
            stack.append((node["before"], first, mid, upper))
            continue
        required = {"winner", "minimum", "lower", "witness"}
        need(required <= set(node), "missing mesh fields")
        lower = node["lower"]
        need(
            type(lower) is int
            and start <= lower <= 10**11
            and (upper is None or lower <= upper)
            and node["winner"] in LABELS,
            "invalid mesh strip",
        )
        if lower > start:
            # Check exact adjacency for every K, including the unbounded tail.
            need(line(lower - 1)[0] == line(lower)[0], "cutoff adjacency")
            required.add("rest")
            need("rest" in node, "missing smaller cutoffs")
            stack.append((node["rest"], first, last, lower - 1))
        need(
            set(node) == required and set(node["witness"]) == {"rows", "majorant"},
            "unexpected phase fields",
        )
        question = doc["world"] if upper is None else dict(doc["world"], cutoff=upper)
        item = dict(
            world=question,
            witness=node["witness"],
            claim=dict(
                winner=node["winner"], cutoffs=[lower, upper if upper is not None else "continuum"]
            ),
        )
        score = min(localize(control(item, general=True), first, last))
        need(
            score == minimum(item, first, last)
            and score > threshold
            and str(score) == node["minimum"],
            "unproved phase bound",
        )
        regions.append((first, last, lower, upper, node["winner"], score))
    lost = sum(r[-1] is None for r in regions)
    claim = dict(
        status="certified" if not lost else "unresolved",
        scope="higher normalized dissipated power over all integer pattern frequencies and cubic cutoffs",
        minimum_pattern=113,
        certified_regions=len(regions) - lost,
        unresolved_regions=lost,
    )
    identical(receipt["claim"], claim, "phase completeness")
    return regions


def verify(doc, receipt):
    checked_regions(doc, receipt)
    return receipt["claim"]


def labels(regions):
    """Compress only identical conclusions. The original inequalities stay in the receipt."""
    boundaries = sorted({row[0] for row in regions})
    pieces = []
    for first, last in zip(boundaries, [v - 1 for v in boundaries[1:]] + [None], strict=True):
        active = sorted(
            (lo, hi, label)
            for a, b, lo, hi, label, _ in regions
            if a <= first and (b is None or first <= b)
        )
        row = []
        for lo, hi, name in active:
            if row and row[-1]["winner"] == name:
                row[-1]["through"] = hi
            else:
                row.append(dict(start=lo, through=hi, winner=name))
        if pieces and row == pieces[-1]["ranges_at_113"]:
            pieces[-1]["through"] = last
        else:
            pieces.append(dict(first=first, through=last, ranges_at_113=row))
    return pieces


def lookup(regions, k, n=None):
    need(type(k) is int and k >= BASE and (n is None or type(n) is int), "query")
    for a, b, lo, hi, name, gap in regions:
        if not (a <= k and (b is None or k <= b)):
            continue
        if (n is None and hi is None) or (
            n is not None and n >= instantiate(lo, k) and (hi is None or n <= instantiate(hi, k))
        ):
            return dict(
                pattern=k,
                cutoff=n,
                winner=name,
                lower=None if gap is None else str(Q(gap * 10**12 // 1, 10**12)),
            )
    raise ValueError("cutoff smaller than the drive")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("--pattern", type=int)
    p.add_argument("--cutoff", type=int)
    args = p.parse_args()
    doc = json.loads(args.question.read_text())
    data = json.loads(args.receipt.read_text())
    if data.get("schema") is None and "evidence" in data:
        data = data["evidence"]
    regions = checked_regions(doc, data)
    if args.pattern is not None:
        report = lookup(regions, args.pattern, args.cutoff)
    elif args.cutoff is not None:
        p.error("supply the pattern wave number")
    else:
        report = labels(regions)
    print(json.dumps(report, indent=2))
