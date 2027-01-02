"""Verify a constant-bias cover or an attainable reversal by exact endpoint evaluation."""

from fractions import Fraction as F
from itertools import product

if __package__:
    from .verify_periodic import LABELS, ZERO, dot, field, gather, identical, inputs, need, number
else:
    from verify_periodic import LABELS, ZERO, dot, field, gather, identical, inputs, need, number


def norm(trial):
    return sum(dot(z, z) for z in trial.values())


def shifted(v, sv, x, sx, bias):
    """The exact norm of v + bias*x for dyadic x and rational v."""
    denominator = sv * sx * bias.denominator
    a = sx * bias.denominator
    b = sv * bias.numerator
    total = 0
    for k in v.keys() | x.keys():
        f = v.get(k, ZERO)
        g = x.get(k, ZERO)
        total += sum((a * f[i] + b * g[i]) ** 2 for i in range(3))
    return F(total, denominator * denominator)


def bound(doc, rows, winner, vertices):
    loss, shared, individual, _, b, limit, scale = inputs(doc)
    u, v = field(rows, limit)
    top = doc.get("cutoff")
    need(top is None or all(max(map(abs, k)) <= top for k in u), "trial outside cutoff")
    j = LABELS.index(winner)
    r, n, _ = gather(doc[LABELS[1 - j]], b, u, shared + individual, scale, True, top)
    h, m, w = gather(doc[winner], b, v, shared + individual, scale, False, top)
    scores = []
    for vertex in vertices:
        s = shared * vertex[0]
        a = s + individual * vertex[2 - j]
        z = s + individual * vertex[1 + j]
        high = loss * F(norm(u), scale**2) + shifted(r, n, u, scale, a) / loss
        low = 2 * w - loss * F(norm(v), scale**2) - shifted(h, m, v, scale, -z) / loss
        scores.append(low - high)
    return min(scores)


def verify(doc, receipt):
    need(receipt["schema"] == "lightcone.uniform-offsets/1", "offset schema")
    identical(doc, receipt["world"], "bias input")
    margin = inputs(doc)[3]
    result = receipt["claim"]
    witness = receipt["witness"]
    if result["kind"] == "uniform winner":
        name = result["winner"]
        need(name in LABELS and type(witness) is list and 0 < len(witness) <= 256, "uniform cover")
        left = F(-1)
        values = []
        for item in witness:
            lo, hi = map(number, item["common"])
            need(lo == left and lo < hi <= 1, "cover discontinuity")
            value = bound(doc, item["rows"], name, product((lo, hi), (-1, 1), (-1, 1)))
            need(value > margin and str(value) == item["lower"], "insufficient separation")
            values.append(value)
            left = hi
        need(left == 1, "incomplete cover")
        expected = dict(
            status="certified", kind="uniform winner", winner=name, lower=str(min(values))
        )
    elif result["kind"] == "preference changes":
        nominal = result["nominal"]
        a, b = map(number, result["scale"])
        need(
            nominal in LABELS
            and 0 <= a < b <= 1
            and witness["safe"] == str(a)
            and witness["unsafe"] == str(b),
            "bias scales",
        )
        safe = bound(doc, witness["safe_rows"], nominal, product((-a, a), repeat=3))
        point = tuple(map(number, witness["point"]))
        need(len(point) == 3 and all(abs(x) <= b for x in point), "infeasible reversal")
        reversal = bound(doc, witness["opposite_rows"], LABELS[1 - LABELS.index(nominal)], [point])
        need(
            safe > 0
            and reversal > 0
            and witness["safe_lower"] == str(safe)
            and witness["opposite_lower"] == str(reversal),
            "no strict reversal",
        )
        expected = dict(
            status="certified", kind="preference changes", nominal=nominal, scale=[str(a), str(b)]
        )
    else:
        need(witness is None, "unknown evidence")
        expected = dict(status="unresolved", kind="no conclusion")
    identical(result, expected, "bias decision")
    return expected
