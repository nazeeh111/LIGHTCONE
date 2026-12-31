"""Partition binary Hamiltonian edits by which ones can affect a certified event."""

from copy import deepcopy
from fractions import Fraction as Q

from .spin import RADIUS, TERMS, _int, _problem, first_crossing


def _switches(doc):
    if (
        type(doc) is not dict
        or set(doc) != {"schema", "law", "event", "switches", "max_solves"}
        or doc["schema"] != "lightcone/1"
        or doc["law"] != "spin_family"
        or type(doc["switches"]) is not list
        or not 1 <= len(doc["switches"]) <= 52
    ):
        raise ValueError("expected a spin_family with 1..52 switches")
    event = doc["event"]
    if event.get("law") != "spin_crossing":
        raise ValueError("expected a first crossing question")
    world = event["world"]
    _problem(world)
    limit = _int(doc["max_solves"], 1, 65536)
    keys = {(x["site"], x["term"]) for x in world["edits"]}
    for e in doc["switches"]:
        if type(e) is not dict or set(e) != {"term", "site", "value"} or e["term"] not in TERMS:
            raise ValueError("invalid spin switch")
        site = _int(e["site"], 0, world["sites"] - len(e["term"]))
        new = _int(e["value"], -(10**6), 10**6)
        pair = site, e["term"]
        if pair in keys or world["couplings"].get(e["term"], 0) == new:
            raise ValueError("switches must be distinct edits of the base model")
        keys.add(pair)
    return event, doc["switches"], limit


def assignment(event, switches, code):
    _int(code, 0, (1 << len(switches)) - 1)
    base = event["world"]
    edits = base["edits"] + [term for j, term in enumerate(switches) if (code >> j) & 1]
    return dict(event, world=dict(base, edits=edits))


def _reduce(proof):
    # The independent checker reconstructs the entire input from the mask.
    p = proof["evidence"]
    return dict(
        horizon=p["world"]["horizon"],
        order=p["world"]["max_order"],
        witness=p["witness"],
        observation=p["claim"],
        crossing=proof["claim"],
    )


def _covered(mask, switches, proof, trace):
    """Fix only terms that fail to commute with a word of the verified prefix."""
    center = proof["world"]["world"]["probe"]["site"]
    for i, term in enumerate(switches):
        j = term["site"] - center + RADIUS
        if 0 <= j < len(trace) and trace[j, TERMS.index(term["term"])]:
            mask |= 1 << i
    return mask


def solve_spin_family(doc):
    event, switches, limit = _switches(doc)
    full = (1 << len(switches)) - 1
    # Start at the weaker coupling. Cutting a bond can make every bit on
    # its far side irrelevant, so splitting from a fully coupled chain can
    # waste more solves than the strength of the final bound requires.
    current = event["world"]["couplings"]
    prototype = sum(
        1 << j for j, e in enumerate(switches) if abs(e["value"]) < abs(current.get(e["term"], 0))
    )
    origin = event["world"]["probe"]["site"]

    def reach(j):
        item = switches[j]
        a = item["site"] - origin
        return max(abs(a), abs(a + len(item["term"]) - 1))

    order = sorted(range(len(switches)), key=reach)
    waiting = [(0, prototype)]
    records = []
    while waiting and len(records) < limit:
        fixed, code = waiting.pop()
        details = {}
        proof = first_crossing(assignment(event, switches, code), _trace=details)
        if proof["claim"]["status"] != "certified":
            return dict(
                schema="lightcone.spin-family/1",
                world=deepcopy(doc),
                records=records,
                failed=proof,
                claim=dict(
                    status="unresolved",
                    reason="a representative lacked a crossing bound",
                    code=code,
                ),
            )
        required = _covered(fixed, switches, proof, details["used"])
        records.append(dict(fixed=f"0x{required:x}", code=f"0x{code:x}", **_reduce(proof)))
        # Partition the uncovered remainder by its first differing bit.
        for j in order:
            bit = 1 << j
            if (required & ~fixed) & bit:
                fixed |= bit
                waiting.append((fixed, code ^ bit))
    if waiting:
        claim = dict(status="unresolved", reason="solve budget exhausted")
    else:
        earliest = min(Q(r["crossing"]["interval"][0]) for r in records)
        latest = max(Q(r["crossing"]["interval"][1]) for r in records)
        claim = dict(
            status="certified",
            configurations=full + 1,
            representatives=len(records),
            interval=[str(earliest), str(latest)],
            scope="all first crossings in the binary spin family",
        )
    return dict(schema="lightcone.spin-family/1", world=deepcopy(doc), records=records, claim=claim)
