"""Separate uniform process bias from spatially varying Maxwell uncertainty.

For a fixed pair of real trials the lower bound on the power gap is a
concave quadratic in the two material offsets. Its minimum on any box of
common and individual biases occurs at a vertex. Refit the trials only
where the current certificate is inconclusive.
"""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import product

from .periodic import NAMES, ZERO, PeriodicPair, _negative, _product, compare_periodic


def _vertices(radius, lo=None, hi=None):
    common = (-radius, radius) if lo is None else (lo, hi)
    return product(common, (-radius, radius), (-radius, radius))


def _offsets(pair, point):
    return tuple(pair.shared * point[0] + pair.independent * v for v in point[1:])


def _trial(pair, modes, where):
    fields = []
    models = []
    for j, (shift, material) in enumerate(zip(_offsets(pair, where), pair.media, strict=True)):
        up, low = pair._proposal(modes, (material[0] + shift, material[1]))
        u, v = up[0], low[0]
        fields.append((u, v))
        a, r, _ = pair._image(u, pair.media[j], True)
        c, h, w = pair._image(v, pair.media[j], False)
        g = pair.loss
        # Both functions take an offset from the original material.
        U = (_product(a, a) * g + _product(r, r) / g, 2 * _product(a, r) / g, _product(a, a) / g)
        L = (
            2 * w - _product(c, c) * g - _product(h, h) / g,
            2 * _product(c, h) / g,
            -_product(c, c) / g,
        )
        models.append((U, L))

    def test(winner, point):
        args = _offsets(pair, point)

        def eval_poly(j, index):
            a, b, c = models[j][index]
            return a + args[j] * (b + c * args[j])

        return eval_poly(winner, 1) - eval_poly(1 - winner, 0)

    def pack(winner):
        u, v = fields[1 - winner][0], fields[winner][1]
        return [[*k, *map(str, u[k]), *map(str, v[k])] for k in modes if k >= ZERO]

    return test, pack


def _minimum(test, winner, vertices):
    return min((test(winner, p), p) for p in vertices)


def _separate(pair, modes, fit, winner, radius, max_depth):
    """Cover a common bias interval. Separate errors span their entire ranges at each leaf."""
    witnesses = []

    def visit(lo, hi, depth):
        test, pack = fit if not depth else _trial(pair, modes, ((lo + hi) / 2, Q(0), Q(0)))
        value, _ = _minimum(test, winner, _vertices(radius, lo, hi))
        if value > pair.margin:
            witnesses.append(dict(common=[str(lo), str(hi)], rows=pack(winner), lower=str(value)))
            return True
        if depth >= max_depth:
            return False
        middle = (lo + hi) / 2
        return visit(lo, middle, depth + 1) and visit(middle, hi, depth + 1)

    if visit(-radius, radius, 0):
        return witnesses
    return None


def _radius(pair, modes, fit, winner, bins):
    """Prove success on a whole cube and exhibit a defeat just outside it."""
    test, pack = fit
    best = None
    for _ in range(6):

        def holds(index, test=test):
            return _minimum(test, winner, _vertices(Q(index, bins)))

        low, high = 0, bins
        if holds(low)[0] <= 0:
            break
        if holds(high)[0] > 0:
            break
        while high > low + 1:
            half = (low + high) // 2
            if holds(half)[0] > 0:
                low = half
            else:
                high = half
        location = holds(high)[1]
        active = _trial(pair, modes, location)
        if best is None or low > best[0]:
            best = low, test, pack
        floor, safe, rows = best
        # The first nonpositive endpoint may be an exact tie. Bracket
        # it with a half-cell shift, retaining the requested bracket width.
        for half_step in (0, 1):
            begin = Q(2 * floor + half_step, 2 * bins)
            radius = begin + Q(1, bins)
            if radius > 1:
                continue
            negative = max((active[0](1 - winner, p), p) for p in _vertices(radius))
            if negative[0] > 0:
                for test_safe, save in [(safe, rows), active]:
                    bound, _ = _minimum(test_safe, winner, _vertices(begin))
                    if bound > 0:
                        return dict(
                            safe=str(begin),
                            unsafe=str(radius),
                            safe_rows=save(winner),
                            safe_lower=str(bound),
                            point=list(map(str, negative[1])),
                            opposite_rows=active[1](1 - winner),
                            opposite_lower=str(negative[0]),
                        )
        test, pack = active
    return None


def uniform_offsets(doc, prior=None, *, bins=10000, depth=3):
    """Check constant errors on the requested grid, or bracket a strict preference reversal.

    The two guaranteed claims are different. Separation includes the requested
    lead throughout the full bias box. Reversal brackets the first possible
    change of sign, without imposing a lead. Both ignore spatial variation.
    """
    pair = PeriodicPair.read(doc)
    if (
        type(bins) is not int
        or not 1 <= bins <= 10**8
        or type(depth) is not int
        or not 0 <= depth <= 8
    ):
        raise ValueError("use 1..100000000 bins and depth 0..8")
    if prior is None:
        prior = compare_periodic(doc)
    # Treat the earlier calculation as a proposal for the support only.
    if prior.get("world") != doc:
        raise ValueError("prior calculation used different inputs")
    support = set(pair.drive)
    for row in prior["witness"]["rows"]:
        k = tuple(row[:3])
        if len(k) != 3 or any(type(i) is not int or abs(i) > 10**11 for i in k):
            raise ValueError("invalid prior mode")
        if pair.cutoff is not None and max(map(abs, k)) > pair.cutoff:
            raise ValueError("prior exceeds requested cutoff")
        support.update((k, _negative(k)))
    if len(support) > pair.limit:
        raise ValueError("oversized prior support")
    modes = sorted(support)
    origin = (Q(0),) * 3
    fit = _trial(pair, modes, origin)
    winner = max((0, 1), key=lambda k: fit[0](k, origin))
    out = dict(
        schema="lightcone.uniform-offsets/1",
        world=deepcopy(doc),
        claim=dict(status="unresolved", kind="no conclusion"),
        witness=None,
    )
    if fit[0](winner, origin) <= 0:
        return out
    # A strict reversal excludes a uniform winner before attempting a cover.
    counter = _radius(pair, modes, fit, winner, bins)
    if counter:
        out["claim"] = dict(
            status="certified",
            kind="preference changes",
            nominal=NAMES[winner],
            scale=[counter["safe"], counter["unsafe"]],
        )
        out["witness"] = counter
        return out
    partition = _separate(pair, modes, fit, winner, Q(1), depth)
    if partition:
        out["claim"] = dict(
            status="certified",
            kind="uniform winner",
            winner=NAMES[winner],
            lower=str(min(Q(r["lower"]) for r in partition)),
        )
        out["witness"] = partition
    return out
