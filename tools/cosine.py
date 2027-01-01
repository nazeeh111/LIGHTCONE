"""Convert a homogeneous chart to an exact two-variable cosine series."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb

if __package__:
    from .verify_path import require
else:
    from verify_path import require


@lru_cache(maxsize=10)
def cosine_rows(n):
    """Scaled by 4**n. For x=(1+cos(a))/2, write z=exp(ia).

    Then x=(1+z)^2/(4z) and 1-x=-(1-z)^2/(4z). The positive and
    negative harmonics of the Laurent expansion are paired exactly.
    """
    basis = []
    v = [(-1) ** (n + j) * comb(2 * n, j) for j in range(2 * n + 1)]
    for j in range(n + 1):
        basis.append([v[n]] + [2 * x for x in v[n + 1 :]])
        if j == n:
            break
        for _ in range(2):
            # Replace a factor of 1-z by 1+z.
            out = [v[0]]
            for x in v[1:-1]:
                out.append(out[-1] + x)
            require(out[-1] == -v[-1], "inexact cosine transform")
            v = [x + y for x, y in zip(out + [0], [0] + out)]
        v = [-x for x in v]
    return tuple(zip(*basis))


def transform(data):
    def lines(rows):
        basis = cosine_rows(len(rows[0]) - 1)
        return [[sum(x * y for x, y in zip(v, w, strict=True)) for w in basis] for v in rows]

    return list(map(list, zip(*lines(list(zip(*lines(data)))))))


def scale_floor(denominator):
    """An integer power of two below the minimum of the scaled denominator."""
    nx, ny = len(denominator[0]) - 1, len(denominator) - 1
    scale = 4 ** (nx + ny)
    lower = min(
        (v * scale) // (comb(nx, i) * comb(ny, j))
        for j, row in enumerate(denominator)
        for i, v in enumerate(row)
    )
    require(lower > 0, "positive denominator floor unavailable")
    return lower.bit_length() - 1


def delta(exact, rounded, exponent):
    """Integer upper bound on an absolute cosine-series residual.

    Rounded is a rectangular integer table times 2**exponent, zero padded
    into the source basis. Missing coefficients count toward the bound.
    """
    require(0 <= exponent <= 100000, "invalid quantization scale")
    n = len(rounded)
    require(0 < n <= len(exact) and 0 < len(rounded[0]) <= len(exact[0]), "invalid cosine shape")
    m = len(rounded[0])
    require(
        all(
            type(row) is list
            and len(row) == m
            and all(type(v) is int and abs(v) < 2**53 for v in row)
            for row in rounded
        ),
        "invalid factor",
    )
    return sum(
        abs(x - ((rounded[j][i] if j < n and i < m else 0) << exponent))
        for j, row in enumerate(exact)
        for i, x in enumerate(row)
    )


def audit(A, B, factors):
    """A is the homogeneous numerator and B the denominator."""
    require(
        set(factors) == {"p", "d", "shift"} and type(factors["shift"]) is int,
        "unexpected coefficient table",
    )
    require(
        type(factors["p"]) is list
        and type(factors["d"]) is list
        and len(factors["p"]) == len(factors["d"]) > 0
        and len(factors["p"][0]) == len(factors["d"][0]),
        "use a common order in both variables",
    )
    scale = scale_floor(B)
    floor = 1 << scale
    require(
        all(d > abs(p) for a, b in zip(A, B, strict=True) for p, d in zip(a, b, strict=True)),
        "unresolved passivity",
    )
    cap = max((abs(p) * 10**15 + d - 1) // d for a, b in zip(A, B) for p, d in zip(a, b))
    errors = []
    for x, k in [(A, "p"), (B, "d")]:
        residue = delta(transform(x), factors[k], factors["shift"])
        errors.append((residue * 10**15 + floor - 1) // floor)
    ep, ed = [Q(q, 10**15) for q in errors]
    require(ed < 1, "denominator floor lost")
    max_error = (ep + ed * Q(cap, 10**15)) / (1 - ed)
    return dict(
        power_error=str(max_error),
        power_cap=str(Q(cap, 10**15)),
        numerator_error=str(ep),
        denominator_error=str(ed),
        floor_exponent=scale,
    )


def weights(t, n):
    """Integer Chebyshev values for 2*t-1 with a common denominator removed."""
    r = 2 * t - 1
    a, b = r.numerator, r.denominator
    terms = [1]
    if n > 1:
        terms.append(a)
    for _ in range(2, n):
        terms.append(2 * a * terms[-1] - b * b * terms[-2])
    return [x * b ** (n - j - 1) for j, x in enumerate(terms)]


def ratio(factors, x, y):
    def dot(p, q):
        return sum(a * b for a, b in zip(p, q, strict=True))

    u = weights(x, len(factors["p"][0]))
    v = weights(y, len(factors["p"]))
    p, d = [dot(v, [dot(u, row) for row in factors[k]]) for k in ("p", "d")]
    require(d > 0, "unresolved Chebyshev denominator")
    return Q(p, d)
