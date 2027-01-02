"""Replay two all-mode power enclosures without NumPy or the field solver.

The computed trials can be arbitrarily inaccurate. Reconstruct both curls
by cross products and gather every possible coefficient of the defect,
including modes just outside the candidate fields.
"""

import json
import re
from fractions import Fraction as F
from math import isqrt, lcm

ZERO = (0, 0, 0)
LABELS = ("left", "right")


def need(condition, what):
    if not condition:
        raise ValueError("invalid periodic Maxwell " + what)


def identical(x, y, label):
    need(
        json.dumps(x, sort_keys=True, allow_nan=False)
        == json.dumps(y, sort_keys=True, allow_nan=False),
        label,
    )


def number(x):
    need(
        type(x) in (int, str)
        and len(str(x)) <= 48
        and re.fullmatch(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+|[0-9]+/[0-9]+)", str(x)),
        "input number",
    )
    v = F(x)
    need(v.denominator <= 10**12 and abs(v) <= 10**8, "input scale")
    return v


def mirror(k):
    return (-k[0], -k[1], -k[2])


def coord(row, size, limit):
    need(
        type(row) is list
        and len(row) == size
        and all(type(i) is int and abs(i) <= limit for i in row[:3]),
        "wave vector",
    )
    k = tuple(row[:3])
    need(k >= ZERO, "cosine orientation")
    return k


def spectrum(rows, scalar):
    need(type(rows) is list and len(rows) <= 64, "source dimensions")
    table = {}
    for row in rows:
        k = coord(row, 4 if scalar else 6, 10**6)
        need(k not in table and (not scalar or k != ZERO), "duplicate or constant harmonic")
        values = tuple(number(x) / (2 if any(k) else 1) for x in row[3:])
        need(any(values), "vanishing coefficient")
        table[k] = table[mirror(k)] = values[0] if scalar else values
    return table


def field(rows, limit):
    need(type(rows) is list and 0 < len(rows) <= limit, "support")
    result = [{}, {}]
    for row in rows:
        k = coord(row, 9, 10**11)
        need(k not in result[0], "duplicate trial")
        need(
            all(type(x) is str and len(x) < 96 and str(int(x)) == x for x in row[3:]),
            "dyadic witness",
        )
        for j, part in enumerate(result):
            v = tuple(int(x) for x in row[3 + 3 * j : 6 + 3 * j])
            part[k] = part[mirror(k)] = v
    need(len(result[0]) <= limit, "mode count")
    return result


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def root(square, unit=1):
    # Minimal 16-place nonnegative decimal above or equal to the norm.
    scale = 10**16
    n = (square * scale**2 + unit**2 - 1) // unit**2
    return F(1 + isqrt(n - 1) if n else 0, scale)


def gather(data, b, trial, tolerance, scale, upper, cutoff):
    """Build H l or b-H u by a real double curl at each output mode."""
    need(type(data) is dict and set(data) == {"constant", "cosines"}, "material")
    spectrum_k = spectrum(data["cosines"], True)
    base = number(data["constant"])
    need(base > tolerance + sum(map(abs, spectrum_k.values())), "material floor")
    den = lcm(
        base.denominator,
        *(q.denominator for q in spectrum_k.values()),
        *(x.denominator for row in b.values() for x in row),
    )
    forcing = {k: tuple(int(q * den) for q in row) for k, row in b.items()}
    energy = sum(dot(v, trial.get(k, ZERO)) for k, v in forcing.items())
    spectrum_k[ZERO] = base
    mass = {k: int(q * den) for k, q in spectrum_k.items()}
    targets = set(b) | {(a + x, c + y, d + z) for a, c, d in trial for x, y, z in mass}
    out = {}
    for k in targets:
        if cutoff is not None and any(i > cutoff or i < -cutoff for i in k):
            continue
        v = trial.get(k, ZERO)
        curl = cross(k, cross(k, v))
        residual = [den * x for x in curl]
        for g, x in mass.items():
            coeff = trial.get((k[0] - g[0], k[1] - g[1], k[2] - g[2]))
            if coeff is not None:
                for j in range(3):
                    residual[j] += x * coeff[j]
        if upper:
            out[k] = tuple(
                u + scale * c for u, c in zip(residual, forcing.get(k, ZERO), strict=True)
            )
        else:
            out[k] = tuple(-x for x in residual)
    return out, den * scale, F(energy, den * scale)


def determinant(A):
    if len(A) == 1:
        return A[0][0]
    return sum(
        (-1) ** j * x * determinant([row[:j] + row[j + 1 :] for row in A[1:]])
        for j, x in enumerate(A[0])
    )


def price(table, gram):
    need(
        type(table) is list
        and len(table) == 4
        and all(type(r) is list and len(r) == 4 for r in table),
        "matrix size",
    )
    for row in table:
        for q in row:
            need(
                type(q) is str
                and len(q) <= 160
                and re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?", q)
                and str(F(q)) == q,
                "rational matrix",
            )
    P = [[F(q) for q in row] for row in table]
    need(all(P[i][j] == P[j][i] for i in range(4) for j in range(4)), "matrix symmetry")
    # Sylvester's criterion with exact cofactor expansions. No eigenvalues.
    for sign in (-1, 1):
        A = [row[:] for row in P]
        A[0][1] += sign
        A[1][0] += sign
        A[2][3] -= sign
        A[3][2] -= sign
        for n in (1, 2, 3, 4):
            need(determinant([row[:n] for row in A[:n]]) > 0, "matrix inequality")
    return sum(P[i][j] * gram[i][j] for i in range(4) for j in range(4))


def inputs(doc):
    need(
        set(doc) - {"cutoff"}
        == {
            "schema",
            "law",
            "loss",
            "drive",
            "left",
            "right",
            "shared",
            "independent",
            "margin",
            "max_modes",
            "bits",
        }
        and doc["law"] == "periodic_maxwell"
        and doc["schema"] == "lightcone/1",
        "law",
    )
    loss, shared, individual, margin = [
        number(doc[key]) for key in ("loss", "shared", "independent", "margin")
    ]
    b = spectrum(doc["drive"], False)
    limit = doc["max_modes"]
    need(
        loss > 0
        and min(shared, individual, margin) >= 0
        and type(limit) is int
        and 1 <= len(b) <= limit <= 50000
        and type(doc["bits"]) is int
        and 16 <= doc["bits"] <= 80,
        "domain",
    )
    scale = 2 ** doc["bits"]
    need(
        "cutoff" not in doc
        or (
            type(doc["cutoff"]) is int
            and max(abs(x) for k in b for x in k) <= doc["cutoff"] <= 10**11
        ),
        "cutoff",
    )
    return loss, shared, individual, margin, b, limit, scale


def verify(doc, evidence):
    need(type(evidence) is dict and evidence["schema"] == "lightcone.periodic-pair/1", "record")
    identical(doc, evidence["world"], "input")
    loss, shared, individual, margin, b, limit, scale = inputs(doc)
    V = evidence["witness"]
    need(set(V) == {"rows", "majorant"}, "witness fields")
    u, v = field(V["rows"], limit)
    chosen = evidence["claim"]["direction"]
    need(chosen in LABELS, "direction")
    other = LABELS[1 - LABELS.index(chosen)]
    q = shared + individual
    extent = max(abs(x) for k in set(b) | set(u) | set(v) for x in k)
    cutoff = doc.get("cutoff")
    need(
        "cutoff" not in doc or (type(cutoff) is int and extent <= cutoff <= 10**11),
        "missing trial mode",
    )
    R, n, _ = gather(doc[other], b, u, q, scale, True, cutoff)
    H, m, work = gather(doc[chosen], b, v, q, scale, False, cutoff)
    vectors = [u, R, v, H]
    units = [scale, n, scale, m]
    G = [
        [
            F(sum(dot(a[k], c[k]) for k in a.keys() & c.keys()), t * s)
            for c, s in zip(vectors, units, strict=True)
        ]
        for a, t in zip(vectors, units, strict=True)
    ]
    common = price(V["majorant"], G)

    def round_up(value):
        return root(value.numerator * value.denominator, value.denominator)

    separate = 2 * (round_up(G[0][0] * G[1][1]) + round_up(G[2][2] * G[3][3]))
    common = min(separate, common)
    lower = 2 * loss * work - loss**2 * G[2][2] - G[3][3]
    upper = loss**2 * G[0][0] + G[1][1]
    norm = G[0][0] + G[2][2]
    guaranteed = (lower - upper - q * q * norm - common * shared - separate * individual) / loss
    reference = (lower - upper - q * q * norm - separate * q) / loss
    passed = guaranteed > margin
    expected = dict(
        status="certified" if passed else "unresolved",
        scope="greater normalized dissipated power for every permitted real permittivity error",
        direction=chosen,
        cutoffs=[extent, cutoff if cutoff is not None else "continuum"],
        winner=chosen if passed else "unresolved",
        lower=str(guaranteed),
        nominal_lower=str((lower - upper) / loss),
        independent_lower=str(reference),
        shared_linear=str(common / loss),
        independent_linear=str(separate / loss),
        quadratic=str(norm / loss),
    )
    identical(expected, evidence["claim"], "gap claim")
    return expected
