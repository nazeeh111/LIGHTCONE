"""Which threshold readings of a material are enough to choose a design?"""

from copy import deepcopy
from fractions import Fraction as Q
from functools import lru_cache
from itertools import pairwise, product

from .periodic import NAMES, ZERO, PeriodicPair, _number, compare_periodic

PI_FLOOR = Q("3.14159265358979323846")
SCOPE = "minimum observation cutoff then worst-case threshold bits in the declared interval model"


def scenarios(doc):
    if (
        type(doc) is not dict
        or set(doc) - {"explain_reversals"}
        != {"schema", "law", "world", "alternatives", "noise", "limit"}
        or type(doc.get("explain_reversals", False)) is not bool
        or doc["schema"] != "lightcone/1"
        or doc["law"] != "periodic_measurements"
        or type(doc["alternatives"]) is not list
        or not 1 <= len(doc["alternatives"]) <= 12
        or _number(doc["noise"]) < 0
        or type(doc["limit"]) is not int
        or not 0 <= doc["limit"] <= 10**6
    ):
        raise ValueError(
            "expected 1..12 periodic alternatives, nonnegative noise and a cutoff budget"
        )
    base = doc["world"]
    pair = PeriodicPair.read(base)
    if pair.limit > 2048:
        raise ValueError("use up to 2048 signed modes")
    worlds = {}
    for opt in doc["alternatives"]:
        if (
            type(opt) is not dict
            or set(opt) != {"name", "left", "right"}
            or type(opt["name"]) is not str
            or not 1 <= len(opt["name"]) <= 48
            or opt["name"] in worlds
            or any(type(opt[key]) is not list for key in NAMES)
        ):
            raise ValueError("give every alternative a unique name and two lists of gratings")
        w = deepcopy(base)
        for key in NAMES:
            w[key]["cosines"].extend(deepcopy(opt[key]))
        test = PeriodicPair.read(w)
        if any(len(f) > 32 for _, f in test.media):
            raise ValueError("use at most 16 gratings in each medium")
        worlds[opt["name"]] = w
    return worlds


def _options(doc, worlds):
    media = [PeriodicPair.read(w).media for w in worlds.values()]
    noise = _number(doc["noise"])
    pair = PeriodicPair.read(doc["world"])
    radius = noise + 2 * (pair.shared + pair.independent) / PI_FLOOR
    for j, name in enumerate(NAMES):
        modes = sorted(
            {k for item in media for k in item[j][1] if k > ZERO},
            key=lambda k: (-abs(k[0]), -abs(k[1]), k),
        )
        for h in modes:
            cost = (max(map(abs, h)) + 1) // 2
            if cost > doc["limit"]:
                continue
            v = [item[j][1].get(h, Q(0)) for item in media]
            if len(set(v)) == 1:
                continue
            # The coefficient is read by the difference of two modes. Their
            # maximum coordinate is the least possible for this difference.
            first = tuple(-(k // 2) for k in h)
            second = tuple(a + b for a, b in zip(first, h, strict=True))
            for lo, hi in pairwise(sorted({x + s * radius for x in v for s in (1, -1)})):
                cut = (lo + hi) / 2
                below = sum(1 << i for i, x in enumerate(v) if x - radius < cut)
                above = sum(1 << i for i, x in enumerate(v) if x + radius >= cut)
                full = (1 << len(v)) - 1
                if max(above, below) < full:
                    action = dict(
                        medium=name,
                        harmonic=list(h),
                        row=list(second),
                        column=list(first),
                        threshold=str(cut),
                        cutoff=cost,
                    )
                    yield cost, below, above, action


def optimize(doc, worlds, winners):
    """Minimax over the current set of possible worlds, with optional overlap."""
    names = list(worlds)
    if any(winners[n] == "unresolved" for n in names):
        return None
    choices = list(_options(doc, worlds))

    def attempt(budget):
        @lru_cache(None)
        def search(mask):
            active = [n for i, n in enumerate(names) if mask >> i & 1]
            outcomes = {winners[n] for n in active}
            if len(outcomes) == 1:
                return 0, 0, dict(winner=outcomes.pop(), possible=active)
            best = None
            seen = set()
            for cost, a, b, op in choices:
                a &= mask
                b &= mask
                if cost > budget or mask in (a, b) or (a, b) in seen:
                    continue
                seen.add((a, b))
                left = search(a)
                if left is None:
                    continue
                right = search(b)
                if right is None:
                    continue
                score = (1 + max(left[0], right[0]), 1 + left[1] + right[1])
                if best is None or score < best[:2]:
                    best = (*score, dict(test=op, below=left[2], at_least=right[2]))
            return best

        return search((1 << len(names)) - 1)

    limits = sorted({0} | {x[0] for x in choices})
    lo, hi = 0, len(limits)
    while lo < hi:
        mid = (lo + hi) // 2
        if attempt(limits[mid]) is None:
            lo = mid + 1
        else:
            hi = mid
    if lo == len(limits):
        return None
    depth, _, tree = attempt(limits[lo])
    return limits[lo], depth, tree


def _opposite(world):
    """Try a center and corners of the common and individual bias box.

    Two opposing certificates prove genuine ambiguity of the preference
    under the material assumptions. A failed search never proves stability.
    """
    a, d = map(_number, (world["shared"], world["independent"]))
    if not a and not d:
        return None
    seen = set()
    evidence = {}
    for c, f, g in [(0, 0, 0), *product((1, -1), (-1, 1), (1, -1))]:
        deltas = (c * a + f * d, c * a + g * d)
        if deltas in seen:
            continue
        seen.add(deltas)
        item = dict(world, shared=0, independent=0, margin=0)
        for key, offset in zip(NAMES, deltas, strict=True):
            item[key] = dict(world[key], constant=str(_number(world[key]["constant"]) + offset))
        test = compare_periodic(item)
        who = test["claim"]["winner"]
        if who in NAMES:
            evidence.setdefault(who, dict(signs=[c, f, g], proof=test))
        if len(evidence) == 2:
            return evidence
    return None


def design_measurements(doc):
    """Build a policy and a checkable all-mode trial comparison for each scenario."""
    worlds = scenarios(doc)
    proofs = {key: compare_periodic(w) for key, w in worlds.items()}
    winners = {n: r["claim"]["winner"] for n, r in proofs.items()}
    conflicts = {}
    if doc.get("explain_reversals"):
        for n, world in worlds.items():
            if winners[n] == "unresolved":
                example = _opposite(world)
                if example is not None:
                    conflicts[n] = example
                    winners[n] = "reversible"
    result = optimize(doc, worlds, winners)
    cap, depth, tree = result if result else (None, None, None)
    claim = dict(
        status="certified" if result else "unresolved",
        scope=SCOPE,
        minimum_cutoff=cap,
        maximum_bits=depth,
        winners=winners,
    )
    return dict(
        schema="lightcone.measurements/1",
        **({"counterexamples": conflicts} if doc.get("explain_reversals") else {}),
        world=deepcopy(doc),
        comparisons=proofs,
        tree=tree,
        claim=claim,
    )


def next_measurement(receipt, bits=""):
    """Return the next question or the winner. Check imported policies first."""
    if type(bits) is not str or not set(bits) <= set("01"):
        raise ValueError("responses are a string of bits")
    node = receipt["tree"]
    if node is None:
        if bits:
            raise ValueError("no measurement policy available")
        return dict(status="unresolved")
    for v in bits:
        if "test" not in node:
            raise ValueError("observation after terminal decision")
        node = node["at_least" if v == "1" else "below"]
    if "winner" in node:
        if node["winner"] == "reversible":
            return dict(
                status="ambiguous",
                possible=list(node["possible"]),
                reason="opposite choices under permitted biases",
            )
        return dict(status="certified", winner=node["winner"], possible=list(node["possible"]))
    return dict(status="measurement_required", test=deepcopy(node["test"]))
