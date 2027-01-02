"""Discover changes of the preferred periodic medium without supplying a phase diagram.

A node either proves a whole strip of mesh cutoffs, subdivides the integer
pattern frequencies, or reports the remaining rectangle unresolved. No
prediction ever fills an uncovered rectangle.
"""

from copy import deepcopy
from fractions import Fraction as F
from math import comb, isqrt

from .periodic import NAMES, ZERO, PeriodicPair, _extent, _negative, _product

BASE = 113
SCOPE = "higher normalized dissipated power over all integer pattern frequencies and cubic cutoffs"


def label(t, anchor=BASE):
    slope = (t + anchor // 2) // anchor
    return slope, t - slope * anchor


def move(t, scale, anchor=BASE):
    p, r = label(t, anchor)
    return p * scale + r


def _at(k, scale, anchor=BASE):
    return tuple(move(t, scale, anchor) for t in k)


def _world(doc, cap, scale):
    out = dict(doc)
    if cap is not None:
        out["cutoff"] = move(cap, scale)
    for name in NAMES:
        waves = [[*_at(row[:3], scale), row[-1]] for row in doc[name]["cosines"]]
        out[name] = dict(doc[name], cosines=waves)
    return out


def validate(doc):
    if (
        type(doc) is not dict
        or set(doc) != {"schema", "law", "world", "max_nodes"}
        or doc["schema"] != "lightcone/1"
        or doc["law"] != "periodic_scales"
        or type(doc["max_nodes"]) is not int
        or not 1 <= doc["max_nodes"] <= 256
    ):
        raise ValueError("expected a periodic_scales input and 1..256 search nodes")
    w = doc["world"]
    pair = PeriodicPair.read(w)
    if (
        pair.cutoff is not None
        or _extent(pair.drive) > 16
        or any(abs(t) > 16 and abs(t) != BASE for _, table in pair.media for k in table for t in k)
        or not any(BASE in map(abs, k) for _, table in pair.media for k in table)
        or any(len(table) > 32 for _, table in pair.media)
        or pair.limit > 2048
    ):
        raise ValueError(
            "use a periodic pair with a low drive, up to 16 waves per material, coordinates in [-16,16] or ±113 and up to 2048 signed modes"
        )
    return pair


def _pull(k, x, anchor):
    # For a high label n(a), transport the longitudinal part as n(a)/d
    # and the transverse remainder as 1/d^2, d=a/113. Store at d=1.
    axis = max(range(3), key=lambda i: abs(k[i]))
    if label(k[axis])[0] == 0:
        return x
    d = F(anchor, BASE)
    live = _at(k, anchor)
    c = round(d * x[axis] / live[axis])
    return tuple(
        c * k[i] + (round(d * d * x[i] - d * c * live[i]) if i != axis else 0) for i in range(3)
    )


def _continue(trial, d):
    result = {}
    for k, x in trial.items():
        n = _at(k, BASE * d)
        index = max(range(3), key=lambda j: abs(k[j]))
        if label(k[index])[0]:
            c = round(F(x[index], k[index]))
            v = tuple(x[j] + c * (d * n[j] - k[j]) for j in range(3))
        else:
            v = tuple(d * d * y for y in x)
        result[n] = v
    return result


def _controls(values, start, end):
    """Use a rational Lagrange basis, restricted directly to the target interval."""
    x = 1 - F(BASE, start)
    y = F(1) if end is None else 1 - F(BASE, end)
    nodes = [1 - F(1, k) for k in range(1, 6)]
    out = [F(0)] * 5
    for i, q in enumerate(values):
        p = [q]
        for j, v in enumerate(nodes):
            if j != i:
                p = [
                    (a * (x - v) + b * (y - v)) / (nodes[i] - v)
                    for a, b in zip([*p, 0], [0, *p], strict=True)
                ]
        for j, t in enumerate(p):
            out[j] += t / comb(4, j)
    return out


def _charge(pair, case, scale, u, v, winner, price, weights):
    # Case._image represents integers divided by 2^bits. The moving
    # template has an extra scale^2 denominator. Apply it to the image
    # and field only, leaving the physical drive unchanged.
    def image(trial, j, upper):
        field = _continue(trial, scale)
        z = scale * scale
        a, r, w = case._image(field, case.media[j], upper)
        values, denom = r
        if upper and z > 1:
            for k, b in case.drive.items():
                for i, x in enumerate(b):
                    values[k][i] += (z - 1) * int(x * denom)
        return (a[0], a[1] * z), (values, denom * z), w / z

    x, r, _ = image(u, 1 - winner, True)
    y, h, w = image(v, winner, False)
    products = (x, r, y, h)
    G = [[_product(i, j) for j in products] for i in products]
    if not weights:
        for i in (0, 2):
            q = G[i + 1][i + 1] / G[i][i] if G[i][i] else F(1)
            weights.append(F(1 + isqrt(int(q * 10**20)), 10**10))
    uncertain = sum(P * t for A, B in zip(price, G, strict=True) for P, t in zip(A, B, strict=True))
    separate = sum(g * G[i][i] + G[i + 1][i + 1] / g for g, i in zip(weights, (0, 2), strict=True))
    q = pair.shared + pair.independent
    energy = (G[0][0] + G[2][2]) * (pair.loss**2 + q * q) + G[1][1] + G[3][3]
    return 2 * w - (energy + pair.shared * uncertain + pair.independent * separate) / pair.loss


def _template(doc, modes, anchor, bound, first, last, selected):
    winner, u, v, price = selected
    a, b = ({k: _pull(k, trial[_at(k, anchor)], anchor) for k in modes} for trial in (u, v))
    pair = PeriodicPair.read(doc)
    weights = []
    values = []
    for d in range(1, 6):
        case = PeriodicPair.read(_world(doc, bound, d * BASE))
        values.append(_charge(pair, case, d, a, b, winner, price, weights))
    controls = _controls(values, first, last)
    if min(controls) <= pair.margin:
        return None
    return dict(
        lower=_extent(modes),
        winner=NAMES[winner],
        minimum=str(min(controls)),
        witness=dict(
            rows=[[*k, *map(str, a[k]), *map(str, b[k])] for k in sorted(modes) if k >= ZERO],
            majorant=[[str(x) for x in row] for row in price],
        ),
    )


def _seek(doc, cap, first, last, trace):
    anchor = min(500000, (2 * first * last) // (first + last) if last else 2 * first)
    pair = PeriodicPair.read(_world(doc, cap, anchor))
    modes = set(pair.drive)
    maximum_offset = max(
        (abs(label(x, anchor)[1]) for m in pair.media for k in m[1] for x in k), default=0
    )
    if 2 * (maximum_offset + _extent(modes)) >= BASE:
        raise ValueError("drive and material shifts collide")
    while True:
        support = sorted(_at(k, anchor) for k in modes)
        options = [pair._proposal(support, mat) for mat in pair.media]
        best = None
        for j in (0, 1):
            u, v = options[1 - j][0][0], options[j][1][0]
            gap, _, price = pair._judge(1 - j, j, u, v)
            if best is None or gap > best[0]:
                best = (gap, j, u, v, price)
        trace["support_tests"] += 1
        trace["largest_trial"] = max(trace["largest_trial"], len(modes))
        if best[0] > pair.margin:
            block = _template(doc, modes, anchor, cap, first, last, best[1:])
            if block is not None:
                return block
        if len(modes) >= pair.limit:
            break
        weights = {}
        for j, choice in enumerate(options):
            for component, (_, scores) in enumerate(choice):
                for k, value in scores.items():
                    if any(2 * (abs(label(n, anchor)[1]) + maximum_offset) >= BASE for n in k):
                        continue
                    mapped = _at(k, BASE, anchor)
                    if _at(mapped, anchor) != k or cap is not None and max(map(abs, mapped)) > cap:
                        continue
                    weights[mapped] = weights.get(mapped, 0) + value * (
                        8 if component == int(j == best[1]) else 1
                    )
        room = min(pair.limit - len(modes), max(6, len(modes)))
        size = len(modes)
        for key, value in sorted(weights.items(), key=lambda v: (-v[1], v[0])):
            weight = 1 + int(key != ZERO)
            if weight <= room and value > 0:
                modes.update((key, _negative(key)))
                room -= weight
            if room == 0:
                break
        if len(modes) == size:
            break
    return None


def discover_scales(doc):
    """Produce a covering tree or explicit unresolved subdomains."""
    base = validate(doc)
    initial = _extent(base.drive)
    trace = dict(nodes=0, support_tests=0, largest_trial=0)

    def visit(cap, first, last, depth):
        if trace["nodes"] >= doc["max_nodes"] or depth > 48:
            return {"unknown": True}
        trace["nodes"] += 1
        result = _seek(doc["world"], cap, first, last, trace)
        if result is not None:
            if result["lower"] > initial:
                result["rest"] = visit(result["lower"] - 1, first, last, depth + 1)
            return result
        if first == last or first > 500000 or depth > 28:
            return {"unknown": True}
        split = 2 * first if last is None else (2 * first * last) // (first + last)
        return dict(
            split=split,
            before=visit(cap, first, split, depth + 1),
            after=visit(cap, split + 1, last, depth + 1),
        )

    tree = visit(None, BASE, None, 0)
    return dict(
        schema="lightcone.scale-atlas/1",
        world=deepcopy(doc),
        steps=trace,
        tree=tree,
        claim=summary(tree),
    )


def summary(tree):
    frontier = [tree]
    blocks, missed = 0, 0
    while frontier:
        node = frontier.pop()
        if "unknown" in node:
            missed += 1
        elif "split" in node:
            frontier.extend((node["before"], node["after"]))
        else:
            blocks += 1
            if "rest" in node:
                frontier.append(node["rest"])
    return dict(
        status="certified" if not missed else "unresolved",
        scope=SCOPE,
        minimum_pattern=BASE,
        certified_regions=blocks,
        unresolved_regions=missed,
    )


def atlas_query(receipt, pattern, cutoff=None):
    """Specialize a trusted tree. Run the independent verifier on external trees first."""
    pair = validate(receipt["world"])
    if (
        type(pattern) is not int
        or pattern < BASE
        or (cutoff is not None and (type(cutoff) is not int or cutoff < _extent(pair.drive)))
    ):
        raise ValueError("pattern frequency must be at least 113 and cutoff must include drive")
    node = receipt["tree"]
    while True:
        if "unknown" in node:
            return dict(status="unresolved")
        if "split" in node:
            node = node["before" if pattern <= node["split"] else "after"]
        elif cutoff is None or cutoff >= move(node["lower"], pattern):
            return dict(status="certified", winner=node["winner"], minimum=node["minimum"])
        else:
            node = node["rest"]
