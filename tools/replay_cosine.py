"""Short decision checks on a portable integer rational surface.

By default the subject is the supplied cosine quotient. Optional source
verification independently reconstructs the compression bound first.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from . import verify_band, verify_envelope, verify_surface
    from .rectangle import rectangle
    from .verify_path import require
    from .verify_robust import digest, fraction
else:
    import verify_band
    import verify_envelope
    import verify_surface
    from rectangle import rectangle
    from verify_path import require
    from verify_robust import digest, fraction


def expand(surface):
    """U,V in ascending monomials (frequency/30)^i t^j, exact integer coefficients."""
    require(
        surface["schema"] == "lightcone.cosine-surface/1" and surface["band_ghz"] == ["25", "35"],
        "expected the 25 to 35 GHz cosine surface",
    )
    p, d = [surface["factors"][k] for k in ("p", "d")]
    require(
        1 <= len(p) == len(d) <= 65
        and 1 <= len(p[0]) <= 129
        and all(
            type(row) is list
            and len(row) == len(p[0])
            and all(type(a) is int and abs(a) < 2**53 for a in row)
            for row in p + d
        ),
        "invalid cosine quotient",
    )
    # The shifted Chebyshev coordinate is (f-30)/5 = 6*(f/30)-6.
    left = verify_envelope.shifted_cosines(len(p[0]), -6, 6)
    right = verify_envelope.shifted_cosines(len(p))

    def convert(rows):
        data = {}
        for j, row in enumerate(rows):
            terms = [0] * len(row)
            for i, v in enumerate(row):
                for k, c in enumerate(left[i]):
                    terms[k] += v * c
            for h, b in enumerate(right[j]):
                for k, a in enumerate(terms):
                    data[k, h] = data.get((k, h), 0) + a * b
        return {k: x for k, x in data.items() if x}

    U, V = convert(p), convert(d)
    return U, V, rectangle(V, Q(5, 6), Q(7, 6), Q(0), Q(1))


def decision(surfaces, request, *, with_budget=False):
    require(
        type(surfaces) is list
        and 1 <= len(surfaces) <= 7
        and len({s["grid"] for s in surfaces}) == len(surfaces),
        "one surface per grid required",
    )
    band = tuple(map(fraction, request["band_ghz"]))
    require(Q(25) <= band[0] < band[1] <= Q(35), "invalid band")
    e, c, L, U = map(
        fraction, (request["allowance"], request["center"], request["lower"], request["upper"])
    )
    require(0 <= e < Q(1, 2) and e <= c <= 1 - e and 0 <= L < U <= 1, "invalid decision")
    margin = max(fraction(s["bound"]["power_error"]) for s in surfaces) if with_budget else Q(0)
    require(L + margin < U - margin, "compression error exceeds the gap")
    pairs = {}
    counts = {}
    for surface in surfaces:
        p, d, positive = expand(surface)
        grid = surface["grid"]
        cover = verify_band.prove_ratio(p, d, band, c, e, U - margin)
        pairs[grid] = (p, d)
        counts[grid] = dict(
            positive_denominator=positive, upper_cover=cover, sha256=digest(surface)
        )
    lower = verify_band.exclude_better(pairs, band, e, L + margin, request["witnesses"])
    return dict(
        scope="cosine quotients with supplied error allowance"
        if with_budget
        else "exact cosine quotients",
        surfaces=counts,
        lower_cover=lower,
        charged_error=str(margin),
        center=str(c),
        allowance=str(e),
        band_ghz=list(map(str, band)),
        worst_power=[str(L), str(U)],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("proof", type=Path)
    p.add_argument("surfaces", nargs="+", type=Path)
    p.add_argument(
        "--models",
        type=Path,
        nargs="+",
        help="reconstruct the source projection before using its error allowance",
    )
    p.add_argument(
        "--question",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "examples/patterned.json",
    )
    args = p.parse_args()
    record = json.loads(args.proof.read_text())
    docs = [json.loads(f.read_text()) for f in args.surfaces]
    require(
        record["schema"] == "lightcone.band-proof/1"
        and record["bindings"] == {s["grid"]: s["binding"] for s in docs},
        "inconsistent studies",
    )
    if args.models:
        q = json.loads(args.question.read_text())
        for path, doc in zip(args.models, docs, strict=True):
            verify_surface.verify(json.loads(path.read_text()), q, doc)
    accepted = decision(docs, record["request"], with_budget=bool(args.models))
    if args.models:
        accepted["scope"] = "stored pencils with independently verified compression error"
    print(json.dumps(accepted, indent=2))


if __name__ == "__main__":
    main()
