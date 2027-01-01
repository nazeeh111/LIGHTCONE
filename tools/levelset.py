"""Enclose every connected pass band of several rational powers on [0,1].

Pure integer subdivision, common dyadic coordinates, no root finder.
The caller is responsible for establishing positivity of every denominator.
"""

from fractions import Fraction as Q

if __package__:
    from .verify_path import halves, require, transform
else:
    from verify_path import halves, require, transform


def partition(pairs, threshold, bits):
    """Return a run length encoding of the closed cells, plus leaf counts.

    'pass' covers an interval on which every ratio is at most threshold.
    'fail' excludes an entire interval including its endpoints.
    'open' marks a cell left undecided at the requested subdivision depth.
    """
    require(type(bits) is int and 1 <= bits <= 64, "expected a depth from 1 through 64")
    require(type(threshold) is Q and 0 <= threshold <= 1, "bad power ceiling")
    data = tuple(
        transform(
            [d * threshold.numerator - p * threshold.denominator for p, d in zip(P, D, strict=True)]
        )
        for P, D in pairs
    )
    require(len(data) > 0, "empty constraint family")
    runs = []
    leaves = 0

    def visit(polys, left, right):
        nonlocal leaves
        if any(max(row) < 0 for row in polys):
            state = "fail"
        elif all(min(row) >= 0 for row in polys):
            state = "pass"
        elif right - left == 1:
            state = "open"
        else:
            # On children, a satisfied inequality can be discarded forever.
            lower, upper = zip(*(halves(p) for p in polys if min(p) < 0))
            mid = (left + right) // 2
            visit(lower, left, mid)
            visit(upper, mid, right)
            return
        leaves += 1
        if runs and runs[-1][0] == state:
            runs[-1][2] = right
        else:
            runs.append([state, left, right])

    visit(data, 0, 1 << bits)
    return runs, leaves


def windows(runs):
    """Every real feasible interval lies in an outer component.

    Any inner interval is itself feasible. A single interior fail separates
    two components regardless of whether both of the outer endpoints pass.
    """
    inner = []
    outer = []
    for state, a, b in runs:
        if state == "pass":
            inner.append([a, b])
        if state != "fail":
            if outer and outer[-1][1] == a:
                outer[-1][1] = b
            else:
                outer.append([a, b])
    return inner, outer


def longest(intervals):
    return max(intervals, key=lambda x: x[1] - x[0], default=(0, 0))


def length(intervals, bits):
    a, b = longest(intervals)
    return Q(b - a, 1 << bits)


def search(pairs, allowance, bits=32, depth=52):
    """Propose an optimum by bisection in power instead of center.

    Lower and upper endpoints can be audited without trusting this search.
    Increasing the ceiling can merge two pass bands abruptly.
    """
    require(type(bits) is int and 1 <= bits <= 48 and bits <= depth <= 64, "bad search precision")
    require(type(allowance) is Q and 0 < allowance < Q(1, 2), "invalid half-width")
    width = 2 * allowance

    def decide(v):
        for k in dict.fromkeys((min(10, depth), min(24, depth), depth)):
            blocks, _ = partition(pairs, v, k)
            inner, outer = windows(blocks)
            if length(inner, k) >= width:
                a, b = longest(inner)
                return Q(a + b, 2 << k)
            if length(outer, k) < width:
                return False
        return None

    lo, hi = Q(0), Q(1)
    winner = decide(hi)
    if not winner or decide(lo) is not False:
        raise ArithmeticError("could not bracket a positive optimum below one")
    for _ in range(bits):
        mid = (lo + hi) / 2
        result = decide(mid)
        if result is None:
            # A level may land exactly on a tangency or a dyadic equality.
            # Query both sides rather than guessing which one holds.
            left, right = (lo + mid) / 2, (mid + hi) / 2
            left_status, right_status = decide(left), decide(right)
            if left_status is False and right_status:
                lo, hi, winner = left, right, right_status
            elif left_status:
                hi, winner = left, left_status
            elif right_status is False:
                lo = right
            else:
                raise ArithmeticError("increase the interval depth to resolve this level")
        elif result is False:
            lo = mid
        else:
            hi, winner = mid, result
    return winner, lo, hi
