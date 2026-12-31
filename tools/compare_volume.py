"""Fixed-layout comparison with a second Maxwell solver at six frequencies."""

import json
from pathlib import Path

import numpy as np
import scipy

from lightcone.box import Box
from lightcone.meter import Meter
from lightcone.volume import VolumeSolver


def errors(a, b):
    return dict(
        impedance_ohm=float(abs(complex(*a["impedance_ohm"]) - complex(*b["impedance_ohm"]))),
        s11=float(abs(complex(*a["s11"]) - complex(*b["s11"]))),
        **{k: abs(a[k] - b[k]) for k in ("reflection_db", "directivity", "objective")},
    )


def targets():
    published = Path("examples/stanford.txt").read_text().strip().splitlines()
    antenna = json.loads(Path("results/antenna.json").read_text())
    if published != antenna["search"]["tiles"] or len(antenna["validation"]) != 5:
        raise ValueError("missing reference geometry or measurements")
    for v in antenna["validation"]:
        yield "published", published, v["measurements"]
    miss = json.loads(Path("results/broadband.json").read_text())["fresh_solves"][0]
    if not (miss["spec"]["code"] == 1802 and miss["violates"]):
        raise ValueError("missing off-grid experiment")
    yield "1802", miss["tiles"], miss["full"]["measurements"]


def evaluate(layout, tiles, ref):
    mask = np.array([[c == "x" for c in row] for row in reversed(tiles)])
    timer = Meter()
    solver = VolumeSolver(Box(), ref["ghz"], mask)
    setup = timer.read()
    timer.reset()
    residuals = []
    result = solver.solve(tol=2e-11, restart=80, progress=lambda _, x: residuals.append(x))
    solve = timer.read()
    gap = errors(result.metrics, ref)
    if any(not 0 <= v < 1e-6 for v in gap.values()):
        raise ArithmeticError(f"methods disagree: {gap}")
    return dict(
        layout=layout,
        tiles=tiles,
        ghz=ref["ghz"],
        volume=result.metrics,
        surface=ref,
        difference=gap,
        checks=result.checks,
        setup=setup,
        solve_and_check=solve,
        unknowns=solver.box.unknowns,
        volume_unknowns=solver.size,
        metal_unknowns=len(solver.metal),
        basis_defect=solver.defect,
        gmres=dict(iterations=result.iterations, relative=result.residual, history=residuals),
    )


def main():
    total = Meter()
    results = []
    for layout, tiles, ref in targets():
        row = evaluate(layout, tiles, ref)
        print(layout, row["ghz"], row["gmres"]["iterations"], row["difference"], flush=True)
        results.append(row)
    summary = dict(
        schema="lightcone.volume-comparison/1",
        numpy=np.__version__,
        scipy=scipy.__version__,
        scope="Fixed layouts after imports, including full field reconstruction and checks. Memory peaks are cumulative. No projection files.",
        method="transverse modes, axial tridiagonal elimination, air metal block, iterative dielectric volume",
        relative_tolerance=2e-11,
        restart=80,
        rows=results,
        total=total.read(),
    )
    Path("results/volume.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(summary["total"])


if __name__ == "__main__":
    main()
