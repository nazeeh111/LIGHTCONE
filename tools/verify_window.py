"""Verify all admissible frequencies inside the window and all excluded settings outside."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from . import replay_cosine, verify_band, verify_surface
    from .joint_polynomial import polynomial_sum, powers
    from .verify_robust import cover, digest, fraction, require, same, segment
else:
    import replay_cosine
    import verify_band
    import verify_surface
    from joint_polynomial import polynomial_sum, powers
    from verify_robust import cover, digest, fraction, require, same, segment


def read(path):
    return json.loads(Path(path).read_text())


def prove(pairs, request, errors=None):
    require(
        set(request) == {"power_limit", "band_ghz", "inner", "outer", "exclusions"},
        "bad window fields",
    )
    tau = fraction(request["power_limit"])
    a, b = map(fraction, request["inner"])
    x, y = map(fraction, request["outer"])
    lo, hi = map(fraction, request["band_ghz"])
    require(
        0 < x < a < b < y < 1 and (lo, hi) == (25, 35) and 0 < tau < 1 and pairs, "invalid window"
    )
    if errors is None:
        errors = {name: Q(0) for name in pairs}
    require(
        errors.keys() == pairs.keys() and all(0 <= e < min(tau, 1 - tau) for e in errors.values()),
        "bad compression allowance",
    )
    costs = {
        k: verify_band.prove_ratio(p, d, (lo, hi), (a + b) / 2, (b - a) / 2, tau - errors[k])
        for k, (p, d) in pairs.items()
    }
    excluded = []
    require(
        type(request["exclusions"]) is list and len(request["exclusions"]) == 2,
        "need both exterior covers",
    )
    for bounds, tests in zip([(Q(0), x), (y, Q(1))], request["exclusions"], strict=True):
        require(type(tests) is list and 1 <= len(tests) <= 64, "invalid exterior cover")
        rows = []
        for obs in tests:
            name = obs["grid"]
            f = fraction(obs["ghz"])
            require(
                set(obs) == {"grid", "ghz"} and lo <= f <= hi and name in pairs, "invalid witness"
            )
            P, D = pairs[name]
            level = tau + errors[name]
            poly = polynomial_sum((level.denominator, P), (-level.numerator, D))
            require(poly, "identically equal to threshold")
            section = verify_band.specialize(
                poly, f / 30, max(i for i, j in poly), max(j for i, j in poly)
            )
            rows.append(segment(section, *bounds))
        excluded.append(cover(rows))
    return dict(
        inside=costs,
        outside=excluded,
        strength_center=str((a + b) / 2),
        strength_half_width=[str((b - a) / 2), str((y - x) / 2)],
    )


def certify(studies, question, surfaces, request):
    require(
        len(studies) == len(surfaces) == len({v["grid"] for v in studies}), "inconsistent grids"
    )
    pairs = {}
    compressed = {}
    errors = {}
    bindings = {}
    for study, chart in zip(studies, surfaces, strict=True):
        name = study["grid"]
        model = verify_band.validate(study, question)
        verify_surface.verify(study, question, chart)
        pairs[name] = powers(model)[:2]
        compressed[name] = replay_cosine.expand(chart)[:2]
        errors[name] = fraction(chart["bound"]["power_error"])
        bindings[name] = dict(model=study["binding"], chart=digest(chart))
    return dict(
        schema="lightcone.band-window/1",
        scope="stored reciprocal projections only",
        bindings=bindings,
        request=request,
        projection=prove(pairs, request),
        compressed=prove(compressed, request, errors),
    )


def sources():
    return (
        [read("results/pencil" + s + ".json") for s in ("", "-all")],
        read("examples/patterned.json"),
        [read("results/cosine" + s + ".json") for s in ("", "-all")],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    args = p.parse_args()
    data = read(args.record)
    same(certify(*sources(), data["request"]), data, "band window")
    print(json.dumps(data["projection"], indent=2))
