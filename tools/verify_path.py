"""Exact continuous optimization of one *projected* reciprocal material model.

Only the standard library is used. Input coefficients are interpreted as exact
binary64 numbers. An estimate of the full Maxwell system remains an estimate.
The checker derives its own transfer function and proves interval statements
about the projected equations. No sampled field values enter the decisions.
"""

import argparse
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path


def require(ok, message="invalid projected material model"):
    if not ok:
        raise ValueError(message)


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def norm2(x):
    return x[0] * x[0] + x[1] * x[1]


def quotient(x, y):
    a, b = mul(x, (y[0], -y[1]))
    n = norm2(y)
    u, r = divmod(a, n)
    v, s = divmod(b, n)
    require(not (r or s), "inexact determinant division")
    return u, v


def determinant(rows):
    """Fraction-free elimination with row swaps over Gaussian integers."""
    a = [row[:] for row in rows]
    n = len(a)
    previous = (1, 0)
    sign = 1
    for k in range(n - 1):
        r = next((i for i in range(k, n) if a[i][k] != (0, 0)), None)
        if r is None:
            return 0, 0
        if r != k:
            a[k], a[r] = a[r], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = quotient(sub(mul(pivot, a[i][j]), mul(a[i][k], a[k][j])), previous)
        previous = pivot
    return mul((sign, 0), a[-1][-1])


def projected(model):
    require(model["schema"] == "lightcone.material-path/1" and model["status"] == "estimate")
    n = len(model["linear"])
    require(1 <= n <= 16)
    require(
        all(
            len(model[k]) == n and all(len(row) == n for row in model[k])
            for k in ("gram", "action")
        )
    )
    pairs = [model["impedance"], model["factor"], *model["linear"]]
    pairs.extend(x for name in ("gram", "action") for row in model[name] for x in row)
    require(
        all(
            type(z) is list
            and len(z) == 2
            and all(
                type(x) in (float, int)
                and math.isfinite(x)
                and (x == 0 or 1e-100 <= abs(x) <= 1e100)
                for x in z
            )
            for z in pairs
        )
    )
    # A power-of-two denominator covers each finite binary64 coordinate.
    scale = max(float(x).as_integer_ratio()[1] for z in pairs for x in z)

    def integer(z):
        return tuple(int(Q(float(x)) * scale) for x in z)

    base, factor = integer(model["impedance"]), integer(model["factor"])
    b = [integer(x) for x in model["linear"]]
    G, H = [[[integer(x) for x in row] for row in model[k]] for k in ("gram", "action")]

    def sample(t):
        S = [[sub(x, mul(y, (t, 0))) for x, y in zip(u, v)] for u, v in zip(G, H)]
        det = determinant(S)
        augmented = [row + [v] for row, v in zip(S, b)]
        augmented.append([mul(x, (-t, 0)) for x in b] + [(0, 0)])
        numerator = determinant(augmented)

        # Border expands to t b^T adj(G-tH)b. Both terms below have
        # common scale scale**(n+2), including the complex determinant.
        def shifted(offset):
            z = mul(sub(base, (offset * scale, 0)), mul(det, (scale, 0)))
            return norm2(sub(z, mul(factor, (-numerator[0], -numerator[1]))))

        return shifted(50), shifted(-50), norm2(det)

    return sample, 2 * n


def interpolate(values):
    """Integer monomial coefficients of degree! times the interpolant at 0..degree."""
    degree = len(values) - 1
    p = [0] * len(values)
    factor = [1]
    deltas = list(values)
    for j in range(degree + 1):
        coeff = deltas[0] * (math.factorial(degree) // math.factorial(j))
        for k, x in enumerate(factor):
            p[k] += coeff * x
        factor = [a - j * b for a, b in zip([0] + factor, factor + [0])]
        deltas = [b - a for a, b in zip(deltas, deltas[1:])]
    return p


def primitive(a, b):
    g = math.gcd(*a, *b)
    require(g > 0, "zero transfer pair")
    return [x // g for x in a], [x // g for x in b]


def value(p, x, d=1):
    """d**degree times p(x/d)."""
    z = 0
    scale = 1
    for c in reversed(p):
        z = z * x + c * scale
        scale *= d
    return z


def transform(p):
    """Coefficients of (1+u)^n p(u/(1+u)), where u ranges over the positive ray."""
    n = len(p) - 1
    return [sum(p[j] * math.comb(n - j, i - j) for j in range(i + 1)) for i in range(n + 1)]


def halves(a):
    n = len(a) - 1
    left = [
        sum(a[i] * (1 << (n - k)) * math.comb(n - i, k - i) for i in range(k + 1))
        for k in range(n + 1)
    ]
    right = [sum(a[i] * (1 << k) * math.comb(i, k) for i in range(k, n + 1)) for k in range(n + 1)]
    return left, right


def variation(a):
    b = [x > 0 for x in a if x]
    return sum(x != y for x, y in zip(b, b[1:]))


def root_cap(a, depth=64):
    """Upper bound on roots in the open interval including split-point zeros."""
    require(any(a), "identically zero polynomial")
    v = variation(a)
    if v <= 1 or not depth:
        return v
    L, R = halves(a)
    return root_cap(L, depth - 1) + int(L[-1] == 0) + root_cap(R, depth - 1)


def positive(p):
    q = transform(p)
    return q[0] > 0 and q[-1] > 0 and root_cap(q) == 0


def isolate(p, bits=44):
    """Return a dyadic bracket for a unique negative-to-positive crossing."""
    require(
        p[0] < 0 and sum(p) > 0 and root_cap(transform(p)) == 1,
        "no unique ascending crossing proved",
    )
    d = 1 << bits
    lo, hi = 0, d
    while hi - lo > 1:
        m = (lo + hi) // 2
        z = value(p, m, d)
        if z < 0:
            lo = m
        elif z > 0:
            hi = m
        else:
            return m, m, d
    return lo, hi, d


def derive(model):
    sample, degree = projected(model)
    rows = [sample(i) for i in range(degree + 1)]
    P, D, C = [interpolate(v) for v in zip(*rows)]
    for i in (-1, degree + 1):
        require(
            tuple(value(f, i) for f in (P, D, C))
            == tuple(j * math.factorial(degree) for j in sample(i)),
            "interpolation audit failed",
        )
    require(positive(C) and positive(D), "determinant or scattering denominator may vanish")
    P, D = primitive(P, D)
    w = [0] * (2 * degree)
    for i, x in enumerate(P):
        for j, y in enumerate(D):
            if i != j:
                w[i + j - 1] += (i - j) * x * y
    a, b, d = isolate(w)
    denominator = value(D, b, d)
    places = 10**12
    upper = (places * value(P, b, d) + denominator - 1) // denominator
    lower = upper - 2
    require(positive([places * x - lower * y for x, y in zip(P, D)]), "power floor unresolved")
    # A downward crossing of -10 dB is an upward crossing of D - 10 P.
    h, k, u = isolate([y - 10 * x for x, y in zip(P, D)])
    model_id = hashlib.sha256(
        json.dumps(model, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    ).hexdigest()
    claim = dict(
        schema="lightcone.projected-optimum/1",
        scope="binary64 reduced bilinear projection",
        model_sha256=model_id,
        rank=degree // 2,
        poles_excluded=True,
        unique_minimum=[str(Q(a, d)), str(Q(b, d))],
        power=[str(Q(lower, places)), str(Q(upper, places))],
        crossing_one_tenth=[str(Q(h, u)), str(Q(k, u))],
    )
    # These two arrays are convenient for lightweight display only.
    A, B = transform(P), transform(D)
    norm = max(map(abs, B))
    claim["display"] = dict(numerator=[x / norm for x in A], denominator=[x / norm for x in B])
    return claim


def check_input(study):
    require(study.get("complete") is True and study["schema"] == "lightcone.material-study/1")
    require(study["ghz"] == study["model"]["ghz"])
    require(type(study["depth_cells"]) is int and study["depth_cells"] == 25, "unsupported depth")
    for key in ("tiles", "boxes"):
        rows = study[key]
        require(type(rows) is list and len(rows) == 21 and rows == rows[::-1])
        require(
            all(
                type(v) is str and len(v) == 21 and not (set(v) - {"x", "."}) and v == v[::-1]
                for v in rows
            )
        )
    require(study["tiles"][10][9:12] == "x.x", "invalid central feed")
    count = sum(row.count("x") for row in study["boxes"])
    require(
        count and count == study["changed_columns"] and 225 * count == study["changed_cells"],
        "invalid edited volume",
    )
    require(
        all(
            type(study[k]) in (int, float) and 0 < study[k] < math.inf
            for k in ("base_eps", "end_eps", "ghz")
        )
    )
    require(study["base_eps"] != study["end_eps"], "identical endpoint materials")
    payload = {
        k: study[k]
        for k in ("tiles", "boxes", "ghz", "depth_cells", "base_eps", "end_eps", "model")
    }
    packed = json.dumps(payload, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()
    require(study["binding"] == hashlib.sha256(packed).hexdigest(), "material inputs changed")


def decision(study):
    check_input(study)
    return dict(**derive(study["model"]), study_sha256=study["binding"])


def verify(study, proof):
    actual = decision(study)
    require(
        json.dumps(actual, sort_keys=True, allow_nan=False)
        == json.dumps(proof, sort_keys=True, allow_nan=False),
        "proof does not match the model",
    )
    return actual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("proof", type=Path)
    p.add_argument("--write", action="store_true", help="derive a new record at an unused path")
    args = p.parse_args()
    study = json.loads(args.study.read_text())
    if args.write:
        doc = decision(study)
        text = json.dumps(doc, indent=2, allow_nan=False) + "\n"
        verify(study, json.loads(text))
        with args.proof.open("x") as f:
            f.write(text)
    result = verify(study, json.loads(args.proof.read_text()))
    print(json.dumps({k: v for k, v in result.items() if k != "display"}, indent=2))


if __name__ == "__main__":
    main()
