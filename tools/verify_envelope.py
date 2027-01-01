"""Verify a sampled minimax result on an exact integer cosine quotient.

A row winner defeats all the frequencies on that row. A small set of adverse
columns can also prove that *every* competing material row is worse. No full
grid or numerical maximum reduction is an input to these sign tests.
"""

from fractions import Fraction as Q
from functools import lru_cache

if __package__:
    from .cosine import weights
    from .verify_path import require, value
    from .verify_robust import segment
else:
    from cosine import weights
    from verify_path import require, value
    from verify_robust import segment


@lru_cache(maxsize=32)
def shifted_cosines(count, offset=-1, slope=2):
    """T_k(2x-1) in ascending integer powers of x."""
    polys = [[1]]
    if count > 1:
        polys.append([offset, slope])
    while len(polys) < count:
        a, b = polys[-2:]
        polys.append(
            [
                2 * slope * u + 2 * offset * v - w
                for u, v, w in zip([0] + b, b + [0], a + [0, 0], strict=True)
            ]
        )
    return polys


def collapse(factors, coordinate, frequency):
    """Specialize both tables in the same variable and common integer scale."""
    out = []
    for name in ("p", "d"):
        table = factors[name]
        if frequency:
            table = list(zip(*table))
        w = weights(coordinate, len(table))
        series = [sum(q * c for q, c in zip(w, col, strict=True)) for col in zip(*table)]
        poly = [0] * len(series)
        for coef, row in zip(series, shifted_cosines(len(series)), strict=True):
            for i, v in enumerate(row):
                poly[i] += coef * v
        out.append(poly)
    return out


def defeat(polys, steps, lo, hi):
    """Each integer from lo through hi has a strict adverse witness."""
    if lo > hi:
        return 0
    if lo == hi:
        require(any(value(p, lo, steps) > 0 for p in polys), "counterexample at index " + str(lo))
        return 1
    left, right = Q(lo, steps), Q(hi, steps)
    for row in polys:
        if (
            value(row, lo, steps) > 0
            and value(row, hi, steps) > 0
            and min(segment(row, left, right)) > 0
        ):
            return 1
    mid = (lo + hi) // 2
    return defeat(polys, steps, lo, mid) + defeat(polys, steps, mid + 1, hi)


def cover(polys, steps, winner):
    return defeat(polys, steps, 0, winner - 1) + defeat(polys, steps, winner + 1, steps)


def sampled_minimax(surface, controls, steps, winner, margin=Q(0)):
    """Assumes the positive cosine denominator established by verify_surface."""
    require(surface["schema"] == "lightcone.cosine-surface/1", "expected cosine response")
    factors = surface["factors"]
    parts = 0
    best = None
    for row in controls:
        j, k = row["index"], row["column"]
        P, D = collapse(factors, Q(j, steps), False)
        p, d = value(P, k, steps), value(D, k, steps)
        require(d > 0, "nonpositive denominator")
        # Every other frequency on this row has strictly lower power.
        poly = [p * b - d * a for a, b in zip(P, D, strict=True)]
        parts += cover([poly], steps, k)
        if j == winner:
            best = Q(p, d)
    require(best is not None, "winner absent")
    # At least one adverse frequency on every competing row has strictly higher power.
    require(type(margin) is Q and 0 <= margin < 1, "invalid power allowance")
    best += 2 * margin
    columns = sorted({r["column"] for r in controls})
    rivals = []
    for k in columns:
        P, D = collapse(factors, Q(k, steps), True)
        rivals.append(
            [best.denominator * a - best.numerator * b for a, b in zip(P, D, strict=True)]
        )
    cells = cover(rivals, steps, winner)
    return dict(
        scope="integer cosine quotient on the stated grid with supplied allowance",
        charged_error=str(margin),
        unique_best=winner,
        all_rows=steps + 1,
        row_coverage=cells,
        adverse_columns=columns,
        control_row_frequency_coverage=parts,
    )
