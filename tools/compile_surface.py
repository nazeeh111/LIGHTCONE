"""Stream a uniformly checked tensor approximation of a small port pencil."""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone.meter import Meter
from tools.fit_cosine import fit_cosine
from tools.joint_polynomial import powers
from tools.verify_band import validate
from tools.verify_robust import fraction
from tools.verify_surface import chart, defect


def fit(P, D, tolerance):
    """Equilibrate the positive denominator with exact powers of two.

    SVD is used only to propose factors. Integer comparisons decide rank and
    precision, independent of the library and singular-vector signs.
    """
    if not all(d > abs(p) for a, b in zip(P, D) for p, d in zip(a, b)):
        raise ArithmeticError(
            "power surface requires a positive denominator chart with strict passivity"
        )
    logd = np.array([[math.log2(v) for v in row] for row in D])
    xe = np.rint(logd.mean(axis=0)).astype(int)
    ye = np.rint((logd - xe).mean(axis=1)).astype(int)

    def normalize(table):
        return np.array(
            [
                [
                    v / (1 << int(x + y)) if x + y >= 0 else float(v << int(-x - y))
                    for v, x in zip(row, xe)
                ]
                for row, y in zip(table, ye)
            ]
        )

    B, A = map(normalize, (P, D))
    m = len(A)
    u, s, v = np.linalg.svd(np.vstack([B, A]), full_matrices=False)
    left, right = u * np.sqrt(s), v.T * np.sqrt(s)
    best = None
    trials = 0
    for bits in (22, 28, 34, 40, 46, 48):
        a, b = [np.rint(q * (1 << bits)).astype(np.int64) for q in (left, right)]
        if max(abs(a).max(), abs(b).max()) >= 2**53:
            continue
        for rank in range(1, len(s) + 1):
            size = bits * rank
            if best is not None and size >= best[0]:
                break
            # Cheap heuristic to skip obviously inadequate proposals.
            pred = (a[:, :rank].astype(float) @ b[:, :rank].astype(float).T) * 2.0 ** (-2 * bits)
            guess = max(np.max(abs(pred[:m] - B) / A), np.max(abs(pred[m:] - A) / A))
            if guess > max(1e-12, 4 * float(tolerance)):
                continue
            factors = dict(
                x=b[:, :rank].tolist(),
                p=a[:m, :rank].tolist(),
                d=a[m:, :rank].tolist(),
                rank=rank,
                bits=bits,
                x_exp=xe.tolist(),
                y_exp=ye.tolist(),
            )
            trials += 1
            try:
                proof = defect(P, D, factors)
            except ValueError:
                continue
            if Q(proof["power_error"]) <= tolerance:
                best = size, factors, proof
                break
    if best is None:
        raise ArithmeticError("no proposed low-rank factorization met the requested tolerance")
    return *best[1:], trials


def compile_surface(study, question, band=(25, 35), tolerance="0.000000001", basis="lowrank"):
    model = validate(study, question)
    lo, hi = map(fraction, band)
    budget = fraction(tolerance)
    if not model["band"][0] <= lo < hi <= model["band"][1] or not 0 < budget < 1:
        raise ValueError("bad compression domain")
    timer = Meter()
    P, D, _ = powers(model)
    interpolation = timer.read()
    timer.reset()
    A, B = chart(P, D, (lo, hi))
    transformation = timer.read()
    timer.reset()
    if basis not in ("lowrank", "cosine"):
        raise ValueError("unknown surface basis")
    method = fit if basis == "lowrank" else fit_cosine
    factors, bound, trials = method(A, B, budget)
    res = dict(
        schema="lightcone.power-surface/1" if basis == "lowrank" else "lightcone.cosine-surface/1",
        scope="uniform compression of the stored reciprocal pencil",
        grid=study["grid"],
        band_ghz=[str(lo), str(hi)],
        binding=study["binding"],
        factors=factors,
        bound=bound,
        tolerance=str(budget),
    )
    return res, dict(
        interpolation=interpolation,
        transformation=transformation,
        compression=timer.read(),
        checked_proposals=trials,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--question", type=Path, default=Path("examples/patterned.json"))
    p.add_argument("--band", nargs=2, default=["25", "35"])
    p.add_argument("--tolerance", default="1/1000000000")
    p.add_argument("--cost", type=Path)
    p.add_argument("--basis", choices=["lowrank", "cosine"], default="lowrank")
    args = p.parse_args()
    if args.output.exists() or (
        args.cost and (args.cost.exists() or args.output.resolve() == args.cost.resolve())
    ):
        p.error("choose distinct unused outputs")
    result, log = compile_surface(
        json.loads(args.study.read_text()),
        json.loads(args.question.read_text()),
        args.band,
        args.tolerance,
        args.basis,
    )
    with args.output.open("x") as out:
        out.write(json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n")
    if args.cost:
        with args.cost.open("x") as out:
            out.write(json.dumps(log, allow_nan=False, indent=2) + "\n")
    print(result["schema"], result["bound"], log)


if __name__ == "__main__":
    main()
