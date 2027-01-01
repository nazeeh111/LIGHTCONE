"""Invert a common power specification into guaranteed and possible material ranges.

Run with no third-party libraries. An answer concerns stored reduced projections
at one frequency. All interval endpoints and power limits are exact fractions.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .levelset import length, longest, partition, search, windows
    from .verify_path import require
    from .verify_robust import check_pair, digest, fraction, packed, proof, ratios
else:
    from levelset import length, longest, partition, search, windows
    from verify_path import require
    from verify_robust import check_pair, digest, fraction, packed, proof, ratios


def limits(pairs, ceiling, bits=44):
    """Inner and outer sets for P_i <= ceiling, jointly for every i."""
    runs, leaves = partition(pairs, ceiling, bits)
    inner, outer = windows(runs)
    low, high = length(inner, bits), length(outer, bits)
    scale = 1 << bits

    def serialize(group):
        return [[str(Q(a, scale)), str(Q(b, scale))] for a, b in group]

    selected = None
    if inner:
        a, b = longest(inner)
        selected = str(Q(a + b, 2 * scale))
    return dict(
        ceiling=str(ceiling),
        bits=bits,
        leaves=leaves,
        status="enclosed" if inner else "excluded" if not outer else "unresolved",
        inside=serialize(inner),
        outside_bound=serialize(outer),
        guaranteed_center=selected,
        maximum_allowance=[str(low / 2), str(high / 2)],
    )


def decimal_setting(inside, a, b, places=5):
    """Largest symmetric interval with decimal center and radius inside a proven component."""
    require(type(places) is int and 1 <= places <= 16, "invalid number of places")
    scale = 10**places

    def decimal(n):
        return f"{n // scale}.{n % scale:0{places}d}"

    best = None
    for row in inside:
        lo, hi = sorted(a + Q(t) * (b - a) for t in row)
        center = round(scale * (lo + hi) / 2)
        radius = min(center - scale * lo, scale * hi - center) // 1
        if radius <= 0 or (best is not None and radius <= best[0]):
            continue
        require(
            lo <= Q(center - radius, scale) <= Q(center + radius, scale) <= hi,
            "rounding escaped interval",
        )
        best = (radius, center)
    if best is None:
        return None
    return dict(center_eps=decimal(best[1]), tolerance_eps=decimal(best[0]))


def frontier(question, base, fine, levels, bits=44):
    models = check_pair(question, base, fine)
    require(type(levels) is list and 0 < len(levels) <= 64, "expected 1 to 64 thresholds")
    thresholds = list(map(fraction, levels))
    require(len(set(thresholds)) == len(levels), "duplicate threshold")
    pairs = list(map(ratios, models))
    a, b = map(Q, (question["start_eps"], question["end_eps"]))
    decisions = []
    for threshold in thresholds:
        d = limits(pairs, threshold, bits)
        t = d["guaranteed_center"]
        d["nominal_eps"] = None if t is None else str(a + Q(t) * (b - a))
        d["maximum_tolerance_eps"] = [str(Q(e) * abs(b - a)) for e in d["maximum_allowance"]]
        d["decimal_setting"] = decimal_setting(d["inside"], a, b)
        decisions.append(d)
    return dict(
        schema="lightcone.material-tolerance/1",
        scope="stored bilinear projections at one frequency",
        ghz=question["ghz"],
        grids=["nominal", fine["grid"]],
        bindings=[base["binding"], fine["binding"]],
        models_sha256=digest(models),
        bits=bits,
        levels=decisions,
    )


def verify(question, base, fine, record):
    result = frontier(
        question, base, fine, [r["ceiling"] for r in record["levels"]], record["bits"]
    )
    require(packed(result) == packed(record), "invalid tolerance record")
    return result


def solve(models, allowed, *, bits=32):
    """Search with no sampled spectra. Verify via independent center or level coverage."""
    e = fraction(allowed)
    pairs = list(map(ratios, models))
    c, low, high = search(pairs, e, bits)
    # Allow slack for equality at exactly representable boundary levels.
    slack = Q(1, 1 << (bits + 1))
    return proof(models, str(c), str(e), str(max(Q(0), low - slack)), str(min(Q(1), high + slack)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg, filename in [
        ("experiment", "examples/patterned.json"),
        ("nominal", "results/material.json"),
        ("refined", "results/refined.json"),
    ]:
        p.add_argument(
            "--" + arg, type=Path, default=Path(__file__).resolve().parents[1] / filename
        )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--power", nargs="+", help="one or more ceilings as power fractions")
    group.add_argument("--allowance", help="solve for a fixed absolute strength uncertainty")
    group.add_argument("--verify", type=Path, help="audit the saved tolerance record")
    p.add_argument("--bits", type=int, help="bisection or subdivision depth")
    p.add_argument("--save", type=Path, help="new path for the output")
    args = p.parse_args()
    if args.verify and (args.bits is not None or args.save):
        p.error("verify uses precision from the record and writes no data")
    inputs = [
        json.loads(path.read_text()) for path in (args.experiment, args.nominal, args.refined)
    ]
    if args.verify:
        result = verify(*inputs, json.loads(args.verify.read_text()))
    elif args.allowance is not None:
        result = solve(
            check_pair(*inputs), args.allowance, bits=32 if args.bits is None else args.bits
        )
    else:
        result = frontier(*inputs, args.power, 44 if args.bits is None else args.bits)
    text = json.dumps(result, indent=2, allow_nan=False)
    if args.save:
        with args.save.open("x") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
