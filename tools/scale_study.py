"""Search for a finite proof over infinitely many periodic dielectrics and Fourier cutoffs."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from lightcone.meter import Meter
from lightcone.periodic import PeriodicPair
from tools.verify_family_scale import (
    BASE,
    LABELS,
    certificate,
    control,
    line,
    localize,
    read,
    schedule,
    verify,
)


def target(t, k):
    a, b = line(t)
    return a * k + b


def translate(doc, k):
    q = dict(doc)
    if "cutoff" in q:
        q["cutoff"] = target(q["cutoff"], k)
    for name in LABELS:
        waves = doc[name]["cosines"]
        q[name] = dict(
            doc[name], cosines=[[*[target(j, k) for j in row[:3]], row[3]] for row in waves]
        )
    return q


def template_at(base, k, modes):
    """Encode high-frequency vectors in a moving longitudinal frame.

    Solve at the anchor k. Undo the change of coordinates and store just
    the six integer coefficients per inversion pair needed at BASE.
    """

    def pull(vector, x):
        axis = max(range(3), key=lambda j: abs(vector[j]))
        if not line(vector[axis])[0]:
            return list(map(str, x))
        n = [target(t, k) for t in vector]
        d = F(k, BASE)
        c = round(d * x[axis] / n[axis])
        residual = [round(d * d * x[j] - d * c * n[j]) for j in range(3)]
        residual[axis] = 0
        return [str(c * vector[j] + residual[j]) for j in range(3)]

    doc = translate(base["world"], k)
    case = PeriodicPair.read(doc)
    converted = {v: tuple(target(t, k) for t in v) for v in modes}
    support = sorted(converted.values())
    winner = LABELS.index(base["claim"]["winner"])
    upper = case._proposal(support, case.media[1 - winner])[0][0]
    lower = case._proposal(support, case.media[winner])[1][0]
    _, _, side = case._judge(1 - winner, winner, upper, lower)
    rows = []
    for v in sorted(modes):
        if v < (0, 0, 0):
            continue
        n = converted[v]
        rows.append([*v, *pull(v, upper[n]), *pull(v, lower[n])])
    return dict(rows=rows, majorant=[[str(x) for x in row] for row in side])


def supports(base, max_size):
    """Train on the average scale, excluding every mode outside the lowest claimed cutoff."""
    from lightcone.periodic import _negative

    pair = PeriodicPair.read(base["world"])
    winner = LABELS.index(base["claim"]["winner"])
    start = base["claim"]["cutoffs"][0]
    modes = set(pair.drive)
    while True:
        choices = sorted(modes)
        weights = {}
        for i in (0, 1):
            up, down = pair._proposal(choices, pair.media[i])
            _, scores = down if i == winner else up
            for k, v in scores.items():
                if max(map(abs, k)) <= start:
                    weights[k] = weights.get(k, 0) + v
        if len(modes) >= max_size:
            return modes
        wanted = min(max_size - len(modes), max(6, len(modes)))
        old = len(modes)
        for k, w in sorted(weights.items(), key=lambda kv: (-kv[1], kv[0])):
            cost = 1 + int(k != (0, 0, 0))
            if w > 0 and cost <= wanted:
                modes.update((k, _negative(k)))
                wanted -= cost
            if not wanted:
                break
        if len(modes) == old:
            return modes


def midpoint(lo, hi):
    # A harmonic midpoint respects the compact coordinate BASE/K.
    return 2 * lo if hi is None else (2 * lo * hi) // (lo + hi)


def generate(doc, statement, cache):
    label, left, right, side, start, end = statement
    cert = certificate(doc, label, left, right, side, None)
    limit = F(cert["world"]["margin"])
    if label == "nominal" and left == 112:
        count = 192
    elif left == 112:
        count = 80
    elif left <= 3:
        count = 24
    else:
        count = 80
    modes = supports(cert, count)

    def visit(lo, hi, depth):
        anchor = midpoint(lo, hi)
        if depth > 14:
            raise ArithmeticError("no finite proof found")
        if (lo, hi, depth) == (start, end, 0) and left == 112 and label == "nominal":
            anchor = hi or lo
        key = (statement, anchor)
        if key not in cache:
            template = template_at(cert, anchor, modes)
            values = control(dict(cert, witness=template))
            cache[key] = template, values
        template, values = cache[key]
        floor = min(localize(values, lo, hi))
        if floor > limit:
            return [dict(period=[lo, hi], template=template, minimum=str(floor))]
        if hi == lo:
            raise ArithmeticError(f"unproved at {lo} with bound {float(floor)}")
        if lo > 10**6:
            raise ArithmeticError("tail not established")
        mid = midpoint(lo, hi)
        return visit(lo, mid, depth + 1) + visit(mid + 1, hi, depth + 1)

    return visit(start, end, 0)


def run(doc):
    t = Meter()
    cache = {}
    proofs = []
    summary = []
    for item in schedule():
        rows = generate(doc, item, cache)
        label, left, right, winner, first, last = item
        floor = min(F(x["minimum"]) for x in rows)
        print(item, len(rows), len(rows[0]["template"]["rows"]), float(floor), flush=True)
        proofs.append(rows)
        summary.append(
            dict(
                hypothesis=label,
                cutoffs=[left, right],
                winner=winner,
                period=[first, last],
                leaves=len(rows),
                strict_margin=str(floor),
            )
        )
    result = dict(
        schema="lightcone.period-family/1",
        world=doc,
        proofs=proofs,
        summary=summary,
        computation=t.read(),
    )
    t.reset()
    verify(doc, result)
    result["replay"] = t.read()
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose a fresh record")
    result = run(read(args.question))
    with args.save.open("x") as f:
        f.write(json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n")
