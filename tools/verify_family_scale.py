"""Move existing real Maxwell trials to an unbounded family of finer material periods.

There are no new linear solves. Separate each wave number as w(K) = a*K+b.
With d=K/113 the continued field has numerator either d^2 x or
d*w(K)*c+e. The curl-curl of the longitudinal term vanishes. Thus d^4
times each certified gap is polynomial of degree at most four as long
as the Fourier labels and inclusion relations are stable.
"""

import argparse
import math
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from .symbolic_scale import minimum
    from .verify_cutoffs import read
    from .verify_periodic import LABELS, dot, field, gather, identical, inputs, need, price
else:
    from symbolic_scale import minimum
    from verify_cutoffs import read
    from verify_periodic import LABELS, dot, field, gather, identical, inputs, need, price

BASE = 113


def line(n):
    slope = (n + BASE // 2) // BASE
    return slope, n - BASE * slope


def moving(n, d):
    slope, offset = line(n)
    return slope * BASE * d + offset


def vector(k, d):
    return tuple(moving(n, d) for n in k)


def structure(doc, active, bottom, top, *, general=False):
    """Prove independence of the labels and constancy of every projection mask."""
    for row in doc["drive"]:
        need(all(line(x)[0] == 0 for x in row[:3]), "moving drive")
    offsets = {(0, 0, 0)}
    for i, side in enumerate(LABELS):
        slopes = []
        for x, y, z, _ in doc[side]["cosines"]:
            k = x, y, z
            offsets.update((k, tuple(-j for j in k)))
            if any(line(t)[0] for t in k):
                slopes.append(k)
        if not general:
            need(slopes == [(113, 1, 0) if i == 0 else (1, 113, 2)], "different fine material law")
    # If n_i = a_i K + b_i, 2|b_i| < BASE makes distinct labels
    # disjoint and makes their lexicographic order independent of K.
    # For each possible sum check that no offset carries between labels.
    for k in active:
        for q in offsets:
            for a, b in zip(k, q, strict=True):
                need(2 * abs(line(a)[1] + line(b)[1]) < BASE, "ambiguous sideband")
        need(max(map(abs, k)) <= bottom, "trial outside first grid")
    need(max(abs(i) for r in doc["drive"] for i in r[:3]) <= bottom, "source outside first grid")
    need(top is None or bottom <= top, "inverted moving shell")


def extend(trial, d):
    out = {}
    for k, x in trial.items():
        axis = max(range(3), key=lambda j: abs(k[j]))
        n = vector(k, d)
        if line(k[axis])[0]:
            c = round(F(x[axis], k[axis]))
            w = tuple(x[j] + c * (d * n[j] - k[j]) for j in range(3))
        else:
            w = tuple(u * d * d for u in x)
        need(n not in out, "alias in trial")
        out[n] = w
    return out


def shift(media, d):
    return dict(
        constant=media["constant"],
        cosines=[[*vector(row[:3], d), row[-1]] for row in media["cosines"]],
    )


def polynomial(values):
    """Recover coefficients in d-1 by exact differences at 1,2,3,4,5."""
    delta = values[:5]
    result = [F(0)] * 5
    product = [F(1)]
    for j in range(5):
        for i, q in enumerate(product):
            result[i] += q * delta[0] / math.factorial(j)
        product = [a - j * b for a, b in zip([F(0)] + product, product + [F(0)])]
        delta = [b - a for a, b in zip(delta, delta[1:])]
    need(sum(x * 5**j for j, x in enumerate(result)) == values[5], "degree check")
    return result


def control(receipt, *, general=False):
    """Bernstein coefficients on z=(d-1)/d in [0,1] for the unscaled gap."""
    doc = receipt["world"]
    claim = receipt["claim"]
    witness = receipt["witness"]
    loss, a, t, margin, b, limit, unit = inputs(doc)
    u, v = field(witness["rows"], limit)
    name = claim["winner"]
    other = LABELS[1 - LABELS.index(name)]
    bottom, top = claim["cutoffs"]
    top = None if top == "continuum" else top
    structure(doc, set(u) | set(v), bottom, top, general=general)
    prices = None
    out = []
    for d in range(1, 7):
        x = extend(u, d)
        y = extend(v, d)
        cap = None if top is None else moving(top, d)
        scale = unit * d * d
        R, r, _ = gather(shift(doc[other], d), b, x, a + t, scale, True, cap)
        H, h, w = gather(shift(doc[name], d), b, y, a + t, scale, False, cap)
        V = [(x, scale), (R, r), (y, scale), (H, h)]
        G = [
            [F(sum(dot(X[k], Y[k]) for k in X.keys() & Y.keys()), n * m) for X, n in V]
            for Y, m in V
        ]
        common = price(witness["majorant"], G)
        if prices is None:
            prices = []
            for j in (0, 2):
                # Choose one fixed positive Young weight, then check exactly.
                z = G[j + 1][j + 1] / G[j][j] if G[j][j] else F(1)
                prices.append(F(1 + math.isqrt(z.numerator * 10**20 // z.denominator), 10**10))
        separate = sum(
            y0 * G[j][j] + G[j + 1][j + 1] / y0 for j, y0 in zip((0, 2), prices, strict=True)
        )
        W = G[0][0] + G[2][2]
        lower = (
            2 * w
            - ((loss**2 + (a + t) ** 2) * W + G[1][1] + G[3][3] + a * common + t * separate) / loss
        )
        out.append(d**4 * lower)
    coefficients = polynomial(out)
    return [q / math.comb(4, j) for j, q in enumerate(coefficients)]


def scenarios(doc, label):
    if label == "spatial":
        return doc
    base = dict(doc, shared=0, independent=0, margin=0)
    if label == "nominal":
        return base
    need(label in ("left bias", "right bias"), "scenario")
    for name in LABELS:
        offset = F(doc["independent"]) * (1 if label.startswith(name) else -1)
        base[name] = dict(doc[name], constant=str(F(doc[name]["constant"]) + offset))
    return base


def schedule():
    # A cutoff endpoint N on this list represents the affine continuation
    # line(N). The sorted ranges cover every integer N >= 2.
    return [
        ("spatial", 2, 2, "left", BASE, None),
        ("spatial", 3, 110, "left", BASE, None),
        ("spatial", 111, 111, "left", BASE, None),
        ("nominal", 112, 112, "right", BASE, 178),
        ("nominal", 112, 112, "left", 179, None),
        ("left bias", 112, 112, "left", BASE, None),
        ("right bias", 112, 112, "right", BASE, None),
        ("nominal", 113, 113, "left", BASE, None),
        ("spatial", 114, 114, "right", BASE, None),
        ("spatial", 115, 224, "right", BASE, None),
        ("spatial", 225, 226, "right", BASE, None),
        ("spatial", 227, 337, "right", BASE, None),
        ("spatial", 338, None, "right", BASE, None),
    ]


def certificate(question, label, left, right, winner, template):
    doc = scenarios(question, label)
    if right is not None:
        doc = dict(doc, cutoff=right)
    claim = dict(cutoffs=[left, "continuum" if right is None else right], winner=winner)
    return dict(world=doc, witness=template, claim=claim)


def split(values, t):
    left, right = [values[0]], [values[-1]]
    while len(values) > 1:
        values = [(1 - t) * x + t * y for x, y in zip(values, values[1:])]
        left.append(values[0])
        right.append(values[-1])
    return left, right[::-1]


def localize(values, lo, hi):
    """Restrict the controls to a closed interval of the period reciprocal."""
    a = 1 - F(BASE, lo)
    b = 1 - F(BASE, hi) if hi is not None else F(1)
    tail = split(values, a)[1]
    return split(tail, (b - a) / (1 - a))[0]


def verify(doc, study):
    need(study["schema"] == "lightcone.period-family/1" and "cutoff" not in doc, "family input")
    identical(study["world"], doc, "family question")
    need(
        doc["shared"] == "0.02" and doc["independent"] == "0.001" and doc["margin"] == "0.1",
        "error budget",
    )
    need(len(study["proofs"]) == len(schedule()), "missing scale statement")
    result = []
    for rows, statement in zip(study["proofs"], schedule(), strict=True):
        label, left, right, winner, first, last = statement
        item = certificate(doc, label, left, right, winner, None)
        threshold = F(item["world"]["margin"])
        need(1 <= len(rows) <= 64, "missing period cover")
        start = first
        bounds = []
        for row in rows:
            lower, upper = row["period"]
            need(
                type(lower) is int
                and lower == start
                and lower >= BASE
                and (upper is None or type(upper) is int and lower <= upper <= 10**12),
                "period gap",
            )
            need(set(row) == {"period", "template", "minimum"}, "unrecognized period proof")
            item["witness"] = row["template"]
            values = control(item)
            floor = min(localize(values, lower, upper))
            need(floor == minimum(item, lower, upper), "symbolic and interpolation bounds disagree")
            need(floor > threshold and str(floor) == row["minimum"], "period decision fails")
            bounds.append(floor)
            start = None if upper is None else upper + 1
        need(start == (None if last is None else last + 1), "incomplete period cover")
        result.append(
            dict(
                hypothesis=label,
                cutoffs=[left, right],
                winner=winner,
                period=[first, last],
                leaves=len(bounds),
                strict_margin=str(min(bounds)),
            )
        )
    identical(study["summary"], result, "family statements")
    return result


def instantiate(n, k):
    a, b = line(n)
    return a * k + b


def query(summary, k, cap=None):
    """Specialize already checked statements to any requested integer scale."""
    need(
        type(k) is int and k >= BASE and (cap is None or type(cap) is int and cap >= 2),
        "pattern or cutoff",
    )
    matches = []
    for row in summary:
        a, b = row["period"]
        lft, rgt = row["cutoffs"]
        if k < a or (b is not None and k > b):
            continue
        lower = instantiate(lft, k)
        upper = instantiate(rgt, k) if rgt is not None else None
        if cap is None and upper is not None:
            continue
        if cap is not None and not (lower <= cap and (upper is None or cap <= upper)):
            continue
        value = F(row["strict_margin"])
        matches.append(
            dict(
                scenario=row["hypothesis"],
                winner=row["winner"],
                guaranteed_lead=str(F((value * 10**10) // 1, 10**10)),
            )
        )
    need(matches, "uncovered frequency")
    return dict(
        pattern=k,
        cutoff=cap if cap is not None else "continuum",
        components=None if cap is None else 3 * (2 * cap + 1) ** 3,
        results=matches,
    )


if __name__ == "__main__":
    import json

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("family", type=Path)
    p.add_argument("--pattern", type=int)
    p.add_argument("--cutoff", type=int)
    args = p.parse_args()
    results = verify(read(args.question), read(args.family))
    if args.pattern is not None:
        print(json.dumps(query(results, args.pattern, args.cutoff), indent=2))
    elif args.cutoff is not None:
        p.error("provide a pattern frequency with the cutoff")
    else:
        for row in results:
            print(
                row["hypothesis"],
                row["cutoffs"],
                row["period"],
                row["winner"],
                row["leaves"],
                float(F(row["strict_margin"])),
            )
