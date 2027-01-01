"""Integer polynomials of a two-parameter reciprocal pencil.

The independent construction reads binary64 coefficients as dyadic rationals.
All subsequent interpolation, convolution and sign calculations are exact.
"""

import json
import math
from fractions import Fraction as Q
from functools import lru_cache

if __package__:
    from .verify_path import determinant, mul, quotient, require, sub
else:
    from verify_path import determinant, mul, quotient, require, sub


def symmetric_border(matrix, source):
    """Return det(A) and b^T adj(A) b in one symmetric fraction-free elimination."""
    n = len(matrix)
    a = [row[:] + [v] for row, v in zip(matrix, source, strict=True)]
    a.append(source[:] + [(0, 0)])
    previous = (1, 0)
    for k in range(n):
        pivot = a[k][k]
        if pivot == (0, 0):
            # A leading principal minor vanished. The bordered determinant may
            # still contribute to the interpolant, even when det(A) is zero.
            original = [row + [v] for row, v in zip(matrix, source, strict=True)]
            original.append(source + [(0, 0)])
            return determinant(matrix), sub((0, 0), determinant(original))
        for i in range(k + 1, n + 1):
            for j in range(i, n + 1):
                a[i][j] = quotient(sub(mul(a[i][j], pivot), mul(a[k][i], a[k][j])), previous)
        previous = pivot
    return previous, sub((0, 0), a[-1][-1])


def coefficient_count(model):
    require(
        model["schema"] == "lightcone.port-pencil/1"
        and model["status"] == "estimate"
        and model["reference_ghz"] == 30.0,
        "expected 30 GHz reference",
    )
    n = len(model["source"])
    require(1 <= n <= 32, "rank outside the independent checker range")
    return n


def evaluator(model):
    n = coefficient_count(model)
    names = ("stiffness", "mass", "change")
    for key in names:
        m = model[key]
        require(
            len(m) == n
            and all(len(row) == n for row in m)
            and all(m[i][j] == m[j][i] for i in range(n) for j in range(i)),
            "invalid symmetric matrix",
        )
    pairs = model["source"][:] + [x for key in names for row in model[key] for x in row]
    require(
        all(
            type(z) is list
            and len(z) == 2
            and all(
                type(v) in (int, float) and math.isfinite(v) and (v == 0 or 1e-90 < abs(v) < 1e90)
                for v in z
            )
            for z in pairs
        ),
        "invalid coefficients",
    )
    scale = max(float(x).as_integer_ratio()[1] for z in pairs for x in z)

    def scaled(z):
        return tuple(int(Q(float(x)) * scale) for x in z)

    b = [scaled(z) for z in model["source"]]
    K, M, D = [[[scaled(z) for z in row] for row in model[name]] for name in names]

    def entry(x, y):
        A = [
            [
                (k[0] - x * m[0] - y * d[0], k[1] - x * m[1] - y * d[1])
                for k, m, d in zip(kk, mm, dd)
            ]
            for kk, mm, dd in zip(K, M, D)
        ]
        (r, s), (p, q) = symmetric_border(A, b)
        return r * scale, s * scale, p, q

    return entry, n


def falling(n):
    basis = [[1]]
    for i in range(n):
        prior = basis[-1]
        basis.append([a - i * b for a, b in zip([0] + prior, prior + [0])])
    return basis


def differences(line):
    out = []
    while line:
        out.append(line[0])
        line = [b - a for a, b in zip(line, line[1:])]
    return out


def simplex(table, n):
    """Triangular Newton interpolation, scaled by n!, in x and y.

    table[y][x] holds integer values for x+y <= n. The result has
    keys (i,j) for the coefficient of x**i y**j.
    """
    require([len(r) for r in table] == list(range(n + 1, 0, -1)), "invalid simplex")
    B = falling(n)
    delta = [differences(row) for row in table]
    out = {}
    for i in range(n + 1):
        for j, z in enumerate(differences([row[i] for row in delta[: n + 1 - i]])):
            scale = z * (math.factorial(n) // (math.factorial(i) * math.factorial(j)))
            for a, x in enumerate(B[i]):
                if not x:
                    continue
                for b, y in enumerate(B[j]):
                    if y:
                        out[a, b] = out.get((a, b), 0) + scale * x * y
    return {k: v for k, v in out.items() if v}


def evaluate(poly, x, y):
    return sum(v * x**i * y**j for (i, j), v in poly.items())


def transfer(model):
    sample, n = evaluator(model)
    rows = [[sample(x, y) for x in range(n + 1 - y)] for y in range(n + 1)]
    entries = [simplex([[z[i] for z in row] for row in rows], n) for i in range(4)]
    for x, y in ((-1, 2), (n + 1, -2)):
        require(
            tuple(evaluate(p, x, y) for p in entries)
            == tuple(v * math.factorial(n) for v in sample(x, y)),
            "bivariate interpolation failed",
        )
    g = math.gcd(*(v for p in entries for v in p.values()))
    require(g > 0, "zero transfer pair")
    # x=(f/30)^2, y=x*t. Port impedance = (f/30) times the bordered ratio.
    return [
        {(2 * (i + j) + int(k >= 2), j): v // g for (i, j), v in p.items()}
        for k, p in enumerate(entries)
    ]


def square(poly):
    items = list(poly.items())
    out = {}
    for i, ((a, b), v) in enumerate(items):
        out[2 * a, 2 * b] = out.get((2 * a, 2 * b), 0) + v * v
        w = 2 * v
        for (c, d), z in items[:i]:
            out[a + c, b + d] = out.get((a + c, b + d), 0) + w * z
    return out


def polynomial_sum(*terms):
    out = {}
    for factor, p in terms:
        for key, v in p.items():
            out[key] = out.get(key, 0) + factor * v
    return {k: v for k, v in out.items() if v}


def absolute_square(real, imag):
    return polynomial_sum((1, square(real)), (1, square(imag)))


def powers(model):
    """Reuse a derivation only for bitwise-identical JSON coefficients in this process."""
    key = json.dumps(model, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return tuple(p.copy() for p in _polynomials(key))


@lru_cache(maxsize=2)
def _polynomials(key):
    a, b, c, d = transfer(json.loads(key))
    det = absolute_square(a, b)

    def shifted(k):
        return absolute_square(polynomial_sum((1, c), (k, a)), polynomial_sum((1, d), (k, b)))

    P, D = shifted(-50), shifted(50)
    require(det and D, "degenerate projected transfer")
    return P, D, det
