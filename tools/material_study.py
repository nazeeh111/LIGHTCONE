"""Optimize a patterned substrate at a missed peak. Save no field or matrix cache."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone import Box
from lightcone.dielectric import MaterialPath, material_sequence, study_key
from lightcone.meter import Meter
from lightcone.volume import VolumeSolver


def encoded(mask):
    return ["".join("x" if q else "." for q in row) for row in mask.T[::-1]]


def pattern(gradient, budget=96):
    """Select complete mirror orbits by the depth-integrated derivative."""
    n = gradient.shape[0] // 3
    a = gradient.sum(2).reshape(n, 3, n, 3).sum((1, 3))
    sensitivity = (a + a[::-1] + a[:, ::-1] + a[::-1, ::-1]) / 4
    # Use an explicit orbit order so ties cannot violate the edit budget.
    candidates = []
    for i in range((n + 1) // 2):
        for j in range((n + 1) // 2):
            candidates.append((-sensitivity[i, j], i, j))
    mask = np.zeros_like(a, dtype=bool)
    for neg, i, j in sorted(candidates):
        orbit = {(i, j), (i, n - 1 - j), (n - 1 - i, j), (n - 1 - i, n - 1 - j)}
        if neg < 0 and mask.sum() + len(orbit) <= budget:
            for p in orbit:
                mask[p] = True
    return mask, sensitivity


def scenario():
    peak = json.loads(Path("results/broadband.json").read_text())["fresh_solves"][0]
    tiles = np.array([[v == "x" for v in row] for row in peak["tiles"][::-1]])
    return peak, tiles


def record(model_path, doc):
    tmp = model_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, separators=(",", ":"), allow_nan=False) + "\n")
    tmp.replace(model_path)


def run(dest, rank):
    total = Meter()
    peak, tiles = scenario()
    box = Box()
    solver = VolumeSolver(box, peak["spec"]["ghz"], tiles)
    ref = solver.solve(tol=2e-11)
    if abs(ref.metrics["reflection_db"] - peak["full"]["measurements"]["reflection_db"]) > 1e-7:
        raise ArithmeticError("wrong starting point")
    mask, gradient = pattern(ref.power_gradient)
    target = np.full(box.cells, box.eps)
    target[mask.repeat(3, 0).repeat(3, 1)] = 1.0
    reduction = (box.eps - 1) * gradient[mask].sum()
    header = dict(
        schema="lightcone.material-study/1",
        layout_code=peak["spec"]["code"],
        tiles=peak["tiles"],
        ghz=solver.ghz,
        boxes=encoded(mask),
        depth_cells=box.cells[2],
        changed_columns=int(mask.sum()),
        changed_cells=int(np.sum(target != box.eps)),
        base_eps=box.eps,
        end_eps=1.0,
        baseline=ref.metrics,
        initial_power_derivative=float(-reduction),
        gradient=gradient.T[::-1].tolist(),
        setup=total.read(),
    )
    print(
        "basis",
        header["changed_columns"],
        header["initial_power_derivative"],
        header["setup"],
        flush=True,
    )
    history = []
    previous = None
    timer = Meter()
    t = np.linspace(0.0, 1.0, 4097)
    for model, event in material_sequence(solver, ref, target, rank=rank, tol=2e-11):
        pred = model.predict(t)
        i = int(np.argmin(pred["power"]))
        delta = None if previous is None else float(np.max(np.abs(previous - pred["s11"])))
        previous = pred["s11"]
        event.update(
            max_s11_change=delta,
            pick=float(t[i]),
            min_db=float(10 * np.log10(pred["power"][i])),
            max_residual=float(pred["relative_residual"].max()),
            picked_residual=float(pred["relative_residual"][i]),
            time=timer.read(),
        )
        history.append(event)
        print(
            event["rank"], event["pick"], event["min_db"], delta, event["max_residual"], flush=True
        )
        record(dest, dict(**header, history=history, model=model.describe(), complete=False))
    build = timer.read()
    timer.reset()
    model = MaterialPath.read(json.loads(dest.read_text())["model"])
    pred = model.predict(t)
    i = int(np.argmin(pred["power"]))
    query = timer.read()
    rows = []
    chosen = float(t[i])
    for strength in dict.fromkeys([chosen, 0.125, 0.375, 0.625, 0.875, 1.0]):
        timer.reset()
        result = solver.solve(box.eps + strength * (target - box.eps), tol=2e-11)
        counters = timer.read()
        out = model.predict([strength])
        z = complex(*result.metrics["impedance_ohm"])
        data = dict(
            strength=strength,
            eps=box.eps + strength * (1.0 - box.eps),
            metrics=result.metrics,
            checks=result.checks,
            iterations=result.iterations,
            iterative_residual=result.residual,
            estimate_db=float(10 * np.log10(out["power"][0])),
            predicted_residual=float(out["relative_residual"][0]),
            corrected_ohm_error=float(abs(out["impedance_ohm"][0] - z)),
            raw_ohm_error=float(abs(out["raw_impedance_ohm"][0] - z)),
            cost=counters,
        )
        rows.append(data)
        print(
            "checked",
            strength,
            result.metrics["reflection_db"],
            data["raw_ohm_error"],
            data["corrected_ohm_error"],
            flush=True,
        )
        record(
            dest,
            dict(
                **header,
                history=history,
                model=model.describe(),
                build=build,
                query=query,
                states=len(t),
                chosen=chosen,
                checks=rows,
                complete=False,
            ),
        )
        del result
    study = dict(
        **header,
        history=history,
        model=model.describe(),
        build=build,
        query=query,
        states=len(t),
        chosen=chosen,
        checks=rows,
        complete=True,
        total=total.read(),
    )
    study["binding"] = study_key(study)
    record(dest, study)
    return study


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("results/material.json"))
    p.add_argument("--rank", type=int, default=12)
    a = p.parse_args()
    if a.output.exists():
        p.error("choose an unused path so an existing study is preserved")
    if not 1 <= a.rank <= 32:
        p.error("rank must be in 1..32")
    run(a.output, a.rank)
