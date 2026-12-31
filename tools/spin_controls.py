"""Compare every spin assignment with a fresh adaptive solve and a graph baseline."""

import json
from collections import Counter
from pathlib import Path

from lightcone.meter import Meter
from lightcone.spin import first_crossing
from lightcone.spin_family import assignment, solve_spin_family


def graph_key(question):
    """Canonicalize the probe component, with reflection for this Ising family."""
    base = question["world"]
    if base["couplings"] != {"X": 4, "Z": 2, "ZZ": 4}:
        raise ValueError("this timing control is for the documented Ising case")
    site = base["probe"]["site"]
    if site * 2 + 1 != base["sites"]:
        raise ValueError("require central probe")
    cuts = set()
    removed = set()
    for e in base["edits"]:
        if e["value"] != 0 or e["term"] not in ("ZZ", "X"):
            raise ValueError("expected deletion of a bond or field")
        if e["term"] == "ZZ":
            cuts.add(e["site"])
        else:
            removed.add(e["site"])
    left = max([v + 1 for v in cuts if v < site] + [0])
    right = min([v for v in cuts if v >= site] + [base["sites"] - 1])
    active = sorted(i - site for i in removed if left <= i <= right)
    return min(
        (site - left, right - site, tuple(active)),
        (right - site, site - left, tuple(-j for j in reversed(active))),
    )


def main():
    doc = json.loads(Path("examples/switches.json").read_text())
    cases = 1 << len(doc["switches"])
    timer = Meter()
    cover = solve_spin_family(doc)
    compact = timer.read()
    records = cover["records"]
    if cover["claim"]["status"] != "certified":
        raise ArithmeticError("no complete cover")
    rows = [(int(r["fixed"], 16), int(r["code"], 16), r["crossing"]["interval"]) for r in records]
    control = {}
    checks = []
    timer.reset()
    for code in range(cases):
        q = assignment(doc["event"], doc["switches"], code)
        key = graph_key(q)
        if key not in control:
            c = first_crossing(q)["claim"]
            if c["status"] != "certified":
                raise ArithmeticError("inconclusive graph case")
            control[key] = c["interval"]
        checks.append(control[key])
    graph = timer.read()
    print("component + reflection", len(control), graph, flush=True)
    timer.reset()
    counts = Counter()
    for code in range(cases):
        question = assignment(doc["event"], doc["switches"], code)
        proof = first_crossing(question)
        c = proof["claim"]
        matches = [v for mask, i, v in rows if ((i ^ code) & mask) == 0]
        if (
            c["status"] != "certified"
            or len(matches) != 1
            or matches[0] != c["interval"]
            or checks[code] != matches[0]
        ):
            raise ArithmeticError(f"disagreement at code {code}")
        counts[proof["evidence"]["world"]["max_order"]] += 1
        if (code + 1) % 256 == 0:
            print("checked", code + 1, timer.read()["wall_s"], flush=True)
    all_cost = timer.read()
    results = dict(
        cases=cases,
        matching_brackets=cases,
        orders=dict(counts),
        representatives=len(rows),
        graph_representatives=len(control),
        compact=compact,
        components_and_reflection=graph,
        fresh_with_comparison=all_cost,
        scope="one run after imports. Each fresh solve includes the cover lookup and graph comparison. Timings exclude independent certificate replay.",
    )
    Path("results/spin-controls.json").write_text(json.dumps(results, indent=2) + "\n")
    print(results)


if __name__ == "__main__":
    main()
