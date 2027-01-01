"""Replay a uniform low-rank compression bound and enclose individual powers.

Only Python's standard library is needed. This certifies a compression of
the stored pencil. No solver residual is interpreted as a forward bound.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from . import cosine
    from .joint_polynomial import powers
    from .rectangle import block
    from .verify_band import validate
    from .verify_path import require
    from .verify_robust import digest, fraction, packed
else:
    import cosine
    from joint_polynomial import powers
    from rectangle import block
    from verify_band import validate
    from verify_path import require
    from verify_robust import digest, fraction, packed

SCALE = 10**15


def chart(P, D, band):
    """Both polynomials must use exactly the same bidegree and scale."""
    a, b = band
    require(0 < a < b, "invalid band")
    degree = max(i for p in (P, D) for i, j in p), max(j for p in (P, D) for i, j in p)
    return tuple(block({degree: 0, **p}, a / 30, b / 30, Q(0), Q(1)) for p in (P, D))


def structure(factors, ny, nx):
    require(set(factors) == {"x", "p", "d", "x_exp", "y_exp", "bits", "rank"}, "unknown factors")
    rank = factors["rank"]
    bits = factors["bits"]
    require(
        type(rank) is int
        and 1 <= rank <= min(2 * ny, nx)
        and type(bits) is int
        and 8 <= bits <= 48,
        "bad rank or precision",
    )
    for key, n in (("x", nx), ("p", ny), ("d", ny)):
        rows = factors[key]
        require(
            type(rows) is list
            and len(rows) == n
            and all(
                type(row) is list
                and len(row) == rank
                and all(type(q) is int and abs(q) < 2**53 for q in row)
                for row in rows
            ),
            "invalid low-rank factor",
        )
    for key, n in (("x_exp", nx), ("y_exp", ny)):
        v = factors[key]
        require(
            type(v) is list
            and len(v) == n
            and all(type(k) is int and abs(k) <= 100000 for k in v)
            and max(v) - min(v) <= 512,
            "invalid exponent scale",
        )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def defect(P, D, factors):
    """Bound coefficient errors relative to each positive exact denominator coefficient."""
    ny, nx = len(D), len(D[0])
    structure(factors, ny, nx)
    errors = [0, 0]
    cap = 0
    for j in range(ny):
        for i in range(nx):
            p, d = P[j][i], D[j][i]
            require(d > abs(p), "strict coefficient-wise passivity unresolved")
            cap = max(cap, (SCALE * abs(p) + d - 1) // d)
            exponent = factors["x_exp"][i] + factors["y_exp"][j] - 2 * factors["bits"]
            den = d << max(-exponent, 0)
            for k, (key, v) in enumerate((("p", p), ("d", d))):
                approximated = dot(factors[key][j], factors["x"][i])
                residual = abs((v << max(-exponent, 0)) - (approximated << max(exponent, 0)))
                errors[k] = max(errors[k], (SCALE * residual + den - 1) // den)
    require(errors[1] < SCALE, "uncertain denominator sign")
    # |P'/D' - P/D| <= (delta_P + cap * delta_D)/(1-delta_D)
    bound = Q(errors[0] * SCALE + cap * errors[1], SCALE * (SCALE - errors[1]))
    return dict(
        power_error=str(bound),
        numerator_error=str(Q(errors[0], SCALE)),
        denominator_error=str(Q(errors[1], SCALE)),
        power_cap=str(Q(cap, SCALE)),
        coefficients=nx * ny,
    )


def verify(study, question, doc):
    model = validate(study, question)
    require(
        set(doc)
        == {"schema", "scope", "binding", "grid", "band_ghz", "factors", "bound", "tolerance"}
        and doc["schema"] in ("lightcone.power-surface/1", "lightcone.cosine-surface/1")
        and doc["scope"] == "uniform compression of the stored reciprocal pencil"
        and doc["binding"] == study["binding"]
        and doc["grid"] == study["grid"],
        "stale power surface",
    )
    lo, hi = map(fraction, doc["band_ghz"])
    tol = fraction(doc["tolerance"])
    require(model["band"][0] <= lo < hi <= model["band"][1] and 0 < tol < 1, "invalid domain")
    P, D, _ = powers(model)
    checker = cosine.audit if doc["schema"] == "lightcone.cosine-surface/1" else defect
    bound = checker(*chart(P, D, (lo, hi)), doc["factors"])
    require(
        packed(doc["bound"]) == packed(bound) and Q(bound["power_error"]) <= tol,
        "invalid error budget",
    )
    return dict(
        schema="lightcone.surface-check/1",
        surface_sha256=digest(doc),
        scope=doc["scope"],
        grid=doc["grid"],
        band_ghz=doc["band_ghz"],
        bound=bound,
    )


def weights(t, exponents):
    n = len(exponents) - 1
    a, b = t.numerator, t.denominator - t.numerator
    bottom = min(exponents)
    return [(a**i * b ** (n - i)) << (w - bottom) for i, w in enumerate(exponents)]


def exact_query(doc, ghz, strength):
    """Use only after the above verification. This routine performs no floating arithmetic."""
    lo, hi = map(fraction, doc["band_ghz"])
    g, t = map(fraction, (ghz, strength))
    require(lo <= g <= hi and 0 <= t <= 1, "point outside checked surface")
    factors = doc["factors"]
    if doc["schema"] == "lightcone.cosine-surface/1":
        middle = cosine.ratio(factors, (g - lo) / (hi - lo), t)
    else:
        x = weights((g - lo) / (hi - lo), factors["x_exp"])
        y = weights(t, factors["y_exp"])
        right = [dot(x, col) for col in zip(*factors["x"])]
        p, d = [dot(y, [dot(row, right) for row in factors[key]]) for key in ("p", "d")]
        require(d > 0, "unresolved surface denominator")
        middle = Q(p, d)
    err = Q(doc["bound"]["power_error"])
    # Return short decimal-sized rational endpoints, rounding outwards.
    low = max(Q((middle - err) * SCALE // 1, SCALE), Q(0))
    high = min(Q(-((-(middle + err) * SCALE) // 1), SCALE), Q(1))
    require(low <= high, "inconsistent interval")
    return dict(ghz=str(g), strength=str(t), power=[str(low), str(high)])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument(
        "--question",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "examples/patterned.json",
    )
    p.add_argument("--point", nargs=2, action="append", metavar=("GHZ", "STRENGTH"))
    args = p.parse_args()
    data = json.loads(args.surface.read_text())
    result = verify(json.loads(args.study.read_text()), json.loads(args.question.read_text()), data)
    result["points"] = [exact_query(data, g, t) for g, t in args.point or []]
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
