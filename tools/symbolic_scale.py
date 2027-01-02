"""Check the moving Maxwell bounds by symbolic convolution, with no sampled frequencies.

The variable is z = 1 - 113/K. Trial fields, residuals and curl-curls
are triplets of integer vectors in ascending powers of z. Unlike the
interpolating checker, this one constructs each polynomial explicitly.
"""

from fractions import Fraction as F
from math import comb, isqrt, lcm

if __package__:
    from .verify_periodic import LABELS, ZERO, dot, field, inputs, need, number, spectrum
else:
    from verify_periodic import LABELS, ZERO, dot, field, inputs, need, number, spectrum


def label(k):
    # The high and low parts of k satisfy k=113*p+r.
    p = tuple((x + 56) // 113 for x in k)
    return p, tuple(x - 113 * j for x, j in zip(k, p))


def subscript(k, shift):
    p, r = label(k)
    q, s = label(shift)
    n = tuple(i + j for i, j in zip(p, q))
    b = tuple(i + j for i, j in zip(r, s))
    need(all(-56 <= x <= 56 for x in b), "aliased moving label")
    return tuple(113 * i + j for i, j in zip(n, b))


def transverse(k, x):
    return tuple(dot(k, k) * v - dot(k, x) * t for v, t in zip(x, k))


def lift(k, v):
    """Vector coefficients in z, and twice-curled coefficients in z."""
    p, r = label(k)
    if p == ZERO:
        return [v, ZERO, ZERO], [transverse(k, v), ZERO, ZERO]
    h = max(range(3), key=lambda i: abs(k[i]))
    c = round(F(v[h], k[h]))
    w = tuple(value - c * j for value, j in zip(v, k))
    field_poly = [v, tuple(-j * c - 2 * x for j, x in zip(r, w)), w]
    mixed = tuple(
        a * dot(r, w) + b * dot(k, w) - 2 * dot(k, r) * x for a, b, x in zip(k, r, w, strict=True)
    )
    return field_poly, [transverse(k, w), mixed, transverse(r, w)]


def norm_product(a, b):
    A, t = a
    B, s = b
    nums = [0] * 5
    for k in A.keys() & B.keys():
        for i, u in enumerate(A[k]):
            for j, v in enumerate(B[k]):
                nums[i + j] += dot(u, v)
    return [F(x, t * s) for x in nums]


def images(medium, trial, drive, scale, cap, upper):
    terms = spectrum(medium["cosines"], True)
    terms[ZERO] = number(medium["constant"])
    mult = lcm(
        *(x.denominator for x in terms.values()),
        *(q.denominator for row in drive.values() for q in row),
    )
    weights = {k: int(a * mult) for k, a in terms.items()}
    source = {k: [tuple(int(x * scale * mult) for x in v), ZERO, ZERO] for k, v in drive.items()}
    vectors = {}
    action = {}

    def add(k, vec, value):
        if cap is None or all(-cap <= x <= cap for x in k):
            dest = action.setdefault(k, [[0, 0, 0] for _ in range(3)])
            for coefficients, block in zip(dest, vec, strict=True):
                for j, w in enumerate(block):
                    coefficients[j] += w * value

    if upper:
        for k, v in source.items():
            add(k, v, 1)
    sign = -1 if upper else 1
    for k, x in trial.items():
        v, y = lift(k, x)
        vectors[k] = v
        add(k, y, sign * mult)
        for offset, weight in weights.items():
            add(subscript(k, offset), v, -sign * weight)
    return (vectors, scale), (action, mult * scale), (source, mult * scale)


def positive(matrix):
    need(len(matrix) == 4 and all(len(r) == 4 for r in matrix), "price dimensions")
    for i in range(4):
        for j in range(i):
            need(matrix[i][j] == matrix[j][i], "price symmetry")
    for direction in (-1, 1):
        P = [list(row) for row in matrix]
        for i, j, a in [(0, 1, direction), (2, 3, -direction)]:
            P[i][j] += a
            P[j][i] += a
        for i in range(4):
            need(P[i][i] > 0, "nonpositive price pivot")
            for j in range(i + 1, 4):
                for k in range(i + 1, 4):
                    P[j][k] -= P[j][i] * P[i][k] / P[i][i]


def projection(receipt):
    doc = receipt["world"]
    label = receipt["claim"]["winner"]
    cap = doc.get("cutoff")
    other = LABELS[1 - LABELS.index(label)]
    g, a, b, margin, drive, limit, scale = inputs(doc)
    witness = receipt["witness"]
    trial, dual = field(witness["rows"], limit)
    u, r, _ = images(doc[other], trial, drive, scale, cap, True)
    v, h, f = images(doc[label], dual, drive, scale, cap, False)
    V = [u, r, v, h]
    G = [[norm_product(X, Y) for X in V] for Y in V]
    P = [[F(z) for z in row] for row in witness["majorant"]]
    positive(P)
    # For the individual error use 2xy <= c x^2 + y^2/c, with a single
    # rational weight chosen from the anchor. Only positivity is needed.
    charges = [F(0)] * 5
    for j in (0, 2):
        t = G[j + 1][j + 1][0] / G[j][j][0] if G[j][j][0] > 0 else F(1)
        c = F(isqrt(int(10**20 * t)) + 1, 10**10)
        for n in range(5):
            charges[n] += G[j][j][n] * c + G[j + 1][j + 1][n] / c
    power = norm_product(f, v)
    out = []
    for n in range(5):
        linear = sum(G[i][j][n] * P[i][j] for i in range(4) for j in range(4))
        norm = G[0][0][n] + G[2][2][n]
        expense = (
            G[1][1][n] + G[3][3][n] + (g * g + (a + b) ** 2) * norm + a * linear + b * charges[n]
        )
        out.append(2 * power[n] - expense / g)
    return out


def minimum(receipt, first, last):
    """Compose the monomial polynomial with an affine map to the requested interval."""
    a = 1 - F(113, first)
    b = 1 - F(113, last) if last is not None else F(1)
    power = projection(receipt)
    shifted = [
        sum(power[j] * comb(j, i) * a ** (j - i) * (b - a) ** i for j in range(i, 5))
        for i in range(5)
    ]
    return min(sum(shifted[i] * F(comb(k, i), comb(4, i)) for i in range(k + 1)) for k in range(5))
