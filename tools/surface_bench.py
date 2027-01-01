"""Compare a tensor contraction with reuse of a spectral expansion at every frequency."""

import argparse
import json
import platform
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone.meter import Meter
from lightcone.pencil import REFERENCE
from lightcone.surface import PowerSurface
from tools.pencil_study import check_model
from tools.verify_robust import digest
from tools.verify_surface import exact_query


class Modes:
    """Amortize the per-frequency pencil over a full row of material settings."""

    def __init__(self, model, ghz):
        r = ghz / REFERENCE
        x = r[:, None, None] ** 2
        A = model.stiffness - x * (model.mass + 0.5 * model.change)
        delta = x * model.change
        input_vector = np.broadcast_to(model.source[None, :, None], (len(r), model.rank, 1))
        coeff = np.linalg.solve(A, np.concatenate([delta, input_vector], axis=-1))
        self.modes, basis = np.linalg.eig(coeff[:, :, :-1])
        entries = np.linalg.solve(basis, coeff[:, :, [-1]])[:, :, 0]
        self.residues = r[:, None] * (model.source @ basis) * entries

    def power(self, strengths):
        t = strengths[:, None, None] - 0.5
        out = np.empty((len(t), len(self.modes)))
        for j in range(0, len(self.modes), 16):
            sl = slice(j, j + 16)
            z = np.sum(self.residues[sl] / (1 - t * self.modes[sl]), axis=-1)
            out[:, sl] = abs((z - 50) / (z + 50)) ** 2
        return out


class Interpolant:
    """A competing offline polynomial interpolation for a fixed frequency set.

    This intentionally reuses spectral evaluations at Chebyshev nodes.
    It has a very fast matrix multiplication path, with no uniform certificate.
    """

    def __init__(self, model, g, degree):
        x = np.polynomial.chebyshev.chebpts1(degree + 1)
        V = np.polynomial.chebyshev.chebvander(x, degree)
        self.coef = np.linalg.solve(V, Modes(model, g).power((1 + x) / 2))

    def power(self, t):
        return np.polynomial.chebyshev.chebvander(2 * t - 1, len(self.coef) - 1) @ self.coef


def measure(fn, *args):
    meter = Meter()
    result = fn(*args)
    return result, meter.read()


def benchmark(study, doc, ng, nt, reps, degree):
    if (
        not 8 <= ng <= 4096
        or not 8 <= nt <= 4096
        or nt * ng > 2**22
        or not 1 <= reps <= 20
        or not 4 <= degree <= 256
    ):
        raise ValueError("invalid problem size")
    model = check_model(study)
    if doc["binding"] != study["binding"] or study["complete"] is not True:
        raise ValueError("different pencil and surface")
    fast = PowerSurface.read(doc)
    g = np.linspace(*fast.band, ng)
    t = np.linspace(0, 1, nt)
    modes, t1 = measure(Modes, model, g)
    curve, t2 = measure(Interpolant, model, g, degree)
    methods = dict(
        surface=lambda: fast.sweep(g, t),
        modes=lambda: modes.power(t),
        chebyshev=lambda: curve.power(t),
    )
    cases = {k: dict(times=[]) for k in methods}
    cases["modes"]["setup"] = t1
    cases["chebyshev"]["setup"] = t2
    # The conversion from pencil to tensor factors has its own cost file.
    rng = np.random.default_rng(268911)
    i = np.r_[0, ng - 1, rng.integers(0, ng, 2048)]
    j = np.r_[0, nt - 1, rng.integers(0, nt, 2048)]
    direct, direct_cost = measure(model.power, g[i], t[j])

    def exact_points():
        upper = 0.0
        for y, x, val in zip(j[:31], i[:31], direct[:31]):
            ghz = Q(str(fast.band[0])) + Q(int(x), ng - 1) * Q(str(fast.band[1] - fast.band[0]))
            row = exact_query(doc, str(ghz), str(Q(int(y), nt - 1)))
            lo, hi = map(Q, row["power"])
            upper = max(upper, float(hi - lo))
            if not float(lo) - 1e-11 <= val <= float(hi) + 1e-11:
                raise ArithmeticError("independent query inconsistency")
        return upper

    width, point_cost = measure(exact_points)
    order = list(methods)
    reference = None
    for k in range(reps):
        for name in order[k % 3 :] + order[: k % 3]:
            arr, cost = measure(methods[name])
            if arr.shape != (nt, ng) or not np.isfinite(arr).all():
                raise ArithmeticError("invalid sweep")
            if reference is None:
                reference = arr
            case = cases[name]
            case["times"].append(cost)
            case["max_against_pencil"] = float(np.max(abs(direct - arr[j, i])))
            case["max_against_surface"] = float(np.max(abs(reference - arr)))
            idx = np.unravel_index(np.argmax(arr), arr.shape)
            case["maximum_power"] = float(arr[idx])
            case["location"] = [float(g[idx[1]]), float(t[idx[0]])]
            case["matched"] = bool(
                max(case["max_against_pencil"], case["max_against_surface"]) <= 1e-8
            )
            del arr
    for c in cases.values():
        c["median"] = {k: float(np.median([d[k] for d in c["times"]])) for k in ("wall_s", "cpu_s")}
    if not cases["surface"]["matched"]:
        raise ArithmeticError("unresolved validation points")
    return dict(
        schema="lightcone.surface-benchmark/1",
        binding=study["binding"],
        surface_sha256=digest(doc),
        platform=platform.machine(),
        python=platform.python_version(),
        numpy=np.__version__,
        frequencies=ng,
        strengths=nt,
        pairs=ng * nt,
        repetitions=reps,
        degree=degree,
        acceptance_power=1e-8,
        reference_count=len(direct),
        direct_cost=direct_cost,
        exact_count=31,
        max_interval_width=width,
        exact_query_cost=point_cost,
        methods=cases,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument("--save", type=Path)
    p.add_argument("--frequencies", type=int, default=1025)
    p.add_argument("--edits", type=int, default=1025)
    p.add_argument("--repeat", type=int, default=5)
    p.add_argument("--degree", type=int, default=40)
    args = p.parse_args()
    if args.save and args.save.exists():
        p.error("choose an unused output")
    result = benchmark(
        json.loads(args.study.read_text()),
        json.loads(args.surface.read_text()),
        args.frequencies,
        args.edits,
        args.repeat,
        args.degree,
    )
    if args.save:
        with args.save.open("x") as f:
            f.write(json.dumps(result, allow_nan=False, indent=2) + "\n")
    for name, row in result["methods"].items():
        print(
            name,
            row["matched"],
            row["median"],
            row["max_against_pencil"],
            row["max_against_surface"],
        )


if __name__ == "__main__":
    main()
