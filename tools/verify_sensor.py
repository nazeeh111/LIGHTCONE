"""Validate the per-world power proofs and independently solve the bit lower bound."""

import argparse
import json
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path

if __package__:
    from .verify_periodic import (
        LABELS,
        ZERO,
        identical,
        inputs,
        need,
        number,
        spectrum,
    )
    from .verify_periodic import (
        verify as periodic,
    )
    from .verify_yee_mesh import pi
else:
    from verify_periodic import (
        LABELS,
        ZERO,
        identical,
        inputs,
        need,
        number,
        spectrum,
    )
    from verify_periodic import (
        verify as periodic,
    )
    from verify_yee_mesh import pi

SCOPE = "minimum observation cutoff then worst-case threshold bits in the declared interval model"


def expand(doc):
    need(
        set(doc) - {"explain_reversals"}
        == {"world", "schema", "law", "alternatives", "noise", "limit"}
        and type(doc.get("explain_reversals", False)) is bool
        and doc["schema"] == "lightcone/1"
        and doc["law"] == "periodic_measurements"
        and type(doc["limit"]) is int
        and 0 <= doc["limit"] <= 10**6
        and number(doc["noise"]) >= 0
        and type(doc["alternatives"]) is list
        and 1 <= len(doc["alternatives"]) <= 12,
        "measurement law",
    )
    w = doc["world"]
    _, _, _, _, _, limit, _ = inputs(w)
    need(limit <= 2048, "sensor trial budget")
    worlds = {}
    for m in doc["alternatives"]:
        need(
            set(m) == {"name", *LABELS}
            and type(m["name"]) is str
            and 1 <= len(m["name"]) <= 48
            and m["name"] not in worlds,
            "alternative",
        )
        case = dict(w)
        for name in LABELS:
            need(type(m[name]) is list, "measurement grating")
            rows = w[name]["cosines"] + m[name]
            need(len(spectrum(rows, True)) <= 32, "number of gratings")
            case[name] = dict(w[name], cosines=rows)
        worlds[m["name"]] = case
    return worlds


def effects(doc, worlds):
    pi0 = Q(314159265358979323846, 10**20)
    need(pi0 < pi()[0], "pi rounding")
    w = doc["world"]
    margin = number(doc["noise"]) + 2 * (number(w["shared"]) + number(w["independent"])) / pi0
    for side in LABELS:
        f = {name: spectrum(case[side]["cosines"], True) for name, case in worlds.items()}
        for k in set().union(*(v.keys() for v in f.values())):
            if k <= ZERO:
                continue
            n = max((abs(i) + 1) // 2 for i in k)
            if n <= doc["limit"]:
                intervals = {
                    name: (table.get(k, 0) - margin, table.get(k, 0) + margin)
                    for name, table in f.items()
                }
                if len(set(intervals.values())) > 1:
                    yield (side, k), n, intervals


def lower_bounds(winners, channels):
    """Separate every opposing pair first. Then search thresholds at interval endpoints."""
    if "unresolved" in winners.values():
        return None, None
    required = 0
    for a, b in combinations(winners, 2):
        if winners[a] == winners[b]:
            continue
        # In the interval game a common response can be repeated at
        # every node if no available channel separates this pair.
        radii = [r for r, v in channels.values() if v[a][1] < v[b][0] or v[b][1] < v[a][0]]
        if not radii:
            return None, None
        required = max(required, min(radii))
    splits = set()
    for cost, m in channels.values():
        if cost > required:
            continue
        for q in {x for v in m.values() for x in v}:
            # At equality the high response is used. Every meaningful
            # partition occurs at one of these exact endpoints.
            a = frozenset(n for n, i in m.items() if i[0] < q)
            b = frozenset(n for n, i in m.items() if i[1] >= q)
            splits.add((a, b))

    @lru_cache(None)
    def possible(S, count):
        if len({winners[name] for name in S}) <= 1:
            return True
        if count == 0:
            return False
        return any(
            S - a and S - b and possible(S & a, count - 1) and possible(S & b, count - 1)
            for a, b in splits
        )

    for i in range(len(winners)):
        if possible(frozenset(winners), i):
            return required, i
    raise ValueError("inconsistent separation argument")


def inspect(tree, channels, winners, active):
    if "winner" in tree:
        need(
            set(tree) == {"winner", "possible"}
            and tree["possible"] == active
            and active
            and tree["winner"] in (*LABELS, "reversible")
            and all(winners[n] == tree["winner"] for n in active),
            "incorrect sensing decision",
        )
        return 0, 0
    need(set(tree) == {"test", "below", "at_least"}, "invalid sensing node")
    t = tree["test"]
    need(
        set(t) == {"medium", "harmonic", "row", "column", "threshold", "cutoff"}
        and all(
            type(t[f]) is list and len(t[f]) == 3 and all(type(v) is int for v in t[f])
            for f in ("harmonic", "row", "column")
        ),
        "measurement arguments",
    )
    key = (t["medium"], tuple(t["harmonic"]))
    need(key in channels, "unknown measurement")
    cost, intervals = channels[key]
    need(
        type(t["cutoff"]) is int
        and t["cutoff"] == cost == max(map(abs, t["row"] + t["column"]))
        and [x - y for x, y in zip(t["row"], t["column"], strict=True)] == t["harmonic"],
        "measurement frequencies",
    )
    threshold = Q(t["threshold"])
    need(str(threshold) == t["threshold"], "threshold encoding")
    a = [n for n in active if intervals[n][0] < threshold]
    b = [n for n in active if intervals[n][1] >= threshold]
    need(a and b and a != active and b != active, "noninformative question")
    left, d = inspect(tree["below"], channels, winners, a)
    r, e = inspect(tree["at_least"], channels, winners, b)
    return max(cost, left, r), 1 + max(d, e)


def reversal(base, entries):
    need(set(entries) == set(LABELS), "opposing demonstrations")
    for tag in LABELS:
        case = entries[tag]
        factors = case["signs"]
        need(
            type(factors) is list
            and len(factors) == 3
            and all(type(q) is int and -1 <= q <= 1 for q in factors),
            "bias outside allowance",
        )
        common = number(base["shared"]) * factors[0]
        candidate = dict(base, shared=0, independent=0, margin=0)
        for name, q in zip(LABELS, factors[1:], strict=True):
            value = number(base[name]["constant"]) + common + q * number(base["independent"])
            candidate[name] = dict(base[name], constant=str(value))
        verified = periodic(candidate, case["proof"])
        need(verified["winner"] == tag, "no sign reversal")


def verify(doc, receipt):
    need(receipt["schema"] == "lightcone.measurements/1", "sensor receipt")
    identical(doc, receipt["world"], "different survey input")
    worlds = expand(doc)
    comparisons = receipt["comparisons"]
    need(set(comparisons) == set(worlds), "missing alternative")
    winners = {name: periodic(w, comparisons[name])["winner"] for name, w in worlds.items()}
    if doc.get("explain_reversals"):
        for name, proofs in receipt["counterexamples"].items():
            need(name in worlds and winners[name] == "unresolved", "unexpected counterexample")
            reversal(worlds[name], proofs)
            winners[name] = "reversible"
    else:
        need("counterexamples" not in receipt, "unrequested counterexamples")
    channels = {key: (n, t) for key, n, t in effects(doc, worlds)}
    cap, depth = lower_bounds(winners, channels)
    if cap is None:
        need(receipt["tree"] is None, "unsupported recommendation")
    else:
        need(
            inspect(receipt["tree"], channels, winners, list(worlds)) == (cap, depth),
            "nonoptimal measurement schedule",
        )
    claim = dict(
        status="certified" if cap is not None else "unresolved",
        scope=SCOPE,
        minimum_cutoff=cap,
        maximum_bits=depth,
        winners=winners,
    )
    identical(claim, receipt["claim"], "policy result")
    return claim


def query(receipt, sequence):
    need(type(sequence) is str and set(sequence) <= set("01"), "invalid bit sequence")
    node = receipt["tree"]
    for ch in sequence:
        need(node and "test" in node, "observation past decision")
        node = node["below" if ch == "0" else "at_least"]
    if node is None:
        return dict(status="unresolved")
    if "test" in node:
        return dict(status="measurement_required", test=node["test"])
    if node["winner"] == "reversible":
        return dict(
            status="ambiguous",
            possible=node["possible"],
            reason="opposite choices under permitted biases",
        )
    return dict(status="certified", **node)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("program", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("--bits")
    args = p.parse_args()
    d = json.loads(args.program.read_text())
    r = json.loads(args.receipt.read_text())
    if "schema" not in r:
        r = r["evidence"]
    result = verify(d, r)
    if args.bits is not None:
        result = query(r, args.bits)
    print(json.dumps(result, indent=2))
    if result["status"] == "unresolved":
        raise SystemExit(2)
