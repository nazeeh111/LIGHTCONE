"""Check polynomial inequalities on closed rectangles with integer arithmetic."""

from functools import lru_cache
from math import comb, gcd, lcm

if __package__:
    from .verify_path import halves, require, root_cap
else:
    from verify_path import halves, require, root_cap


@lru_cache(maxsize=12)
def conversion(n, left, right):
    """Columns for the homogeneous pullback of the monomial basis on [left,right]."""
    require(left < right, "empty sign interval")
    d = lcm(left.denominator, right.denominator)
    a, b = int(d * left), int(d * right)
    # (a+bu)^j (1+u)^(n-j) d^(n-j). Divide the last polynomial
    # by 1+u exactly to advance to the next monomial.
    v = [comb(n, i) for i in range(n + 1)]
    cols = []
    for j in range(n + 1):
        scale = d ** (n - j)
        cols.append([x * scale for x in v])
        if j == n:
            break
        divided = [v[0]]
        for x in v[1:-1]:
            divided.append(x - divided[-1])
        require(divided[-1] == v[-1], "invalid chart division")
        v = [a * x + b * y for x, y in zip(divided + [0], [0] + divided)]
    return tuple(tuple(x) for x in zip(*cols))


def transform_rows(rows, left, right):
    matrix = conversion(len(rows[0]) - 1, left, right)
    # Keep the same normalization across rows. Scaling rows individually
    # would change the polynomial before the second transformation.
    return [[sum(a * b for a, b in zip(row, m)) for m in matrix] for row in rows]


def block(poly, x0, x1, y0, y1):
    require(bool(poly), "empty inequality")
    nx = max(i for i, j in poly) + 1
    ny = max(j for i, j in poly) + 1
    data = [[0] * ny for _ in range(nx)]
    for (i, j), v in poly.items():
        data[i][j] = v
    y = transform_rows(data, y0, y1)
    return transform_rows(list(zip(*y)), x0, x1)


def positive_row(row):
    if min(row) > 0:
        return True
    if row[0] <= 0 or row[-1] <= 0:
        return False
    common = gcd(*row) or 1
    return root_cap([v // common for v in row], 40) == 0


def test_block(rows, depth=14):
    """Each y coefficient is a polynomial of x. First try proving them separately.

    If a coefficient fails, bisect y and try both subrectangles. Negative
    boundary samples immediately refute the requested strict positive sign.
    """
    require(depth >= 0, "failed to prove rectangular coverage")
    for edge in (rows[0], rows[-1]):
        require(positive_row(edge), "unresolved or violated boundary inequality")
    if all(positive_row(row) for row in rows[1:-1]):
        return 1
    left, right = zip(*(halves(col) for col in zip(*rows)))
    a = test_block(list(zip(*left)), depth - 1)
    b = test_block(list(zip(*right)), depth - 1)
    return a + b


def rectangle(poly, x0, x1, y0, y1):
    return test_block(block(poly, x0, x1, y0, y1))
