"""Change both query axes and compare fixed-grid and portable tensor methods."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.fft import dctn

from lightcone.surface import PowerSurface
from tools.pencil_study import check_model
from tools.surface_bench import Interpolant, Modes, measure
from tools.verify_robust import digest


class TensorChebyshev:
    """Fit both variables once, then compress the coefficient matrix by SVD."""

    def __init__(self, model, nf, nt):
        self.nf, self.nt = nf, nt
        # DCT-II expects descending nodes. The coefficient orientation is
        # edit by frequency. Interpolation is done on power, not decibels.
        g = 30 + 5 * np.cos(np.pi * (np.arange(nf) + 0.5) / nf)
        t = 0.5 + 0.5 * np.cos(np.pi * (np.arange(nt) + 0.5) / nt)
        values = Modes(model, g).power(t)
        C = dctn(values, type=2, norm="backward") / (nf * nt)
        C[0] *= 0.5
        C[:, 0] *= 0.5
        u, s, v = np.linalg.svd(C, full_matrices=False)
        r = len(s)
        while r > 1 and np.linalg.norm(s[r - 1 :]) * math.sqrt(nt * nf) < 1e-10:
            r -= 1
        self.left = u[:, :r] * s[:r]
        self.right = v[:r].T

    def sweep(self, g, t):
        a = np.polynomial.chebyshev.chebvander(2 * t - 1, self.nt - 1) @ self.left
        b = np.polynomial.chebyshev.chebvander((g - 30) / 5, self.nf - 1) @ self.right
        return a @ b.T


def rebuild(model, g, t):
    return Interpolant(model, g, 96).power(t)


def run(study, doc, repeats=5, n=1025, cosine=None):
    model = check_model(study)
    surface = PowerSurface.read(doc)
    if (
        doc["binding"] != study["binding"]
        or surface.band != (25.0, 35.0)
        or study["complete"] is not True
    ):
        raise ValueError("incompatible surface")
    rng = np.random.default_rng(3451341)
    draws = []
    for _ in range(repeats):
        g = np.r_[25.0, np.sort(rng.uniform(25.0, 35.0, n - 2)), 35.0]
        t = np.r_[0.0, np.sort(rng.uniform(size=n - 2)), 1.0]
        i = np.r_[0, n - 1, rng.integers(0, n, 2048)]
        j = np.r_[0, n - 1, rng.integers(0, n, 2048)]
        direct = model.power(g[i], t[j])
        draws.append((g, t, i, j, direct))
    methods = {"surface": surface.sweep, "fixed96": lambda g, t: rebuild(model, g, t)}
    records = {name: dict(times=[]) for name in methods}
    records["surface"]["serialized_bytes"] = len(json.dumps(doc, separators=(",", ":")).encode())
    if cosine is not None:
        other = PowerSurface.read(cosine)
        if (
            other.binding != surface.binding
            or other.band != surface.band
            or other.grid != surface.grid
        ):
            raise ValueError("mismatched compression experiment")
        methods["cosine"] = other.sweep
        records["cosine"] = dict(
            times=[],
            surface_sha256=digest(cosine),
            serialized_bytes=len(json.dumps(cosine, separators=(",", ":")).encode()),
        )
    for nf, nt in [(128, 96), (256, 128), (512, 192)]:
        trial, setup = measure(TensorChebyshev, model, nf, nt)
        name = f"tensor{nf}"
        records[name] = dict(
            times=[],
            setup=setup,
            strength_nodes=nt,
            frequency_nodes=nf,
            rank=trial.left.shape[1],
            raw_factor_bytes=trial.left.nbytes + trial.right.nbytes,
        )
        methods[name] = trial.sweep
    order = list(methods)
    for rep, (g, t, i, j, direct) in enumerate(draws):
        ref = methods["surface"](g, t)
        for name in order[rep:] + order[:rep]:
            y, cost = measure(methods[name], g, t)
            if not np.isfinite(y).all() or y.shape != ref.shape:
                raise ArithmeticError("invalid matrix")
            gap = float(np.max(abs(y - ref)))
            witness = float(np.max(abs(y[j, i] - direct)))
            records[name]["times"].append(dict(**cost, max_vs_surface=gap, max_vs_direct=witness))
            print(
                rep,
                name,
                "wall",
                cost["wall_s"],
                "cpu",
                cost["cpu_s"],
                "gap",
                gap,
                witness,
                flush=True,
            )
    for row in records.values():
        row["max_vs_direct"] = max(x["max_vs_direct"] for x in row["times"])
        row["max_vs_surface"] = max(x["max_vs_surface"] for x in row["times"])
        row["matched"] = max(row["max_vs_direct"], row["max_vs_surface"]) <= 1e-8
        for key in ("cpu_s", "wall_s"):
            row["median_" + key] = float(np.median([x[key] for x in row["times"]]))
    return dict(
        schema="lightcone.retarget/1",
        binding=doc["binding"],
        surface_sha256=digest(doc),
        seed=3451341,
        grids=repeats,
        frequencies=n,
        strengths=n,
        control_points_per_grid=len(i),
        max_error_threshold=1e-8,
        methods=records,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument("--save", type=Path, required=True)
    p.add_argument("--cosine", type=Path)
    args = p.parse_args()
    if args.save.exists():
        p.error("use an unused path")
    doc = run(
        json.loads(args.study.read_text()),
        json.loads(args.surface.read_text()),
        repeats=6 if args.cosine else 5,
        cosine=json.loads(args.cosine.read_text()) if args.cosine else None,
    )
    with args.save.open("x") as f:
        f.write(json.dumps(doc, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
