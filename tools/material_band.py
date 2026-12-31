"""Check a proposed material at frequencies withheld from the single-point objective."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone import Box
from lightcone.meter import Meter
from lightcone.volume import VolumeSolver
from tools.material_study import encoded, record, scenario


def geometry(study):
    peak, mask = scenario()
    if (
        study["layout_code"] != peak["spec"]["code"]
        or study["tiles"] != peak["tiles"]
        or study["ghz"] != peak["spec"]["ghz"]
        or not study["complete"]
    ):
        raise ValueError("expected completed study for the missed reflection peak")
    columns = np.array([[c == "x" for c in row] for row in study["boxes"][::-1]]).T
    if (
        columns.shape != (21, 21)
        or study["boxes"] != encoded(columns)
        or columns.sum() != study["changed_columns"]
        or not np.array_equal(columns, columns[::-1])
        or not np.array_equal(columns, columns[:, ::-1])
    ):
        raise ValueError("invalid edit mask")
    end = np.full(Box().cells, study["base_eps"])
    end[columns.repeat(3, 0).repeat(3, 1)] = study["end_eps"]
    if np.count_nonzero(end != Box().eps) != study["changed_cells"]:
        raise ValueError("wrong edit volume")
    return mask, end


def run(study, dest, frequencies):
    timer = Meter()
    box = Box()
    mask, end = geometry(study)
    new = box.eps + study["chosen"] * (end - box.eps)
    base = json.loads(Path("results/missed-peak.json").read_text())
    if base["tiles"] != study["tiles"] or len(base["spectrum"]) != 41:
        raise ValueError("wrong baseline")
    out = dict(
        schema="lightcone.material-band/1",
        strength=study["chosen"],
        layout=study["layout_code"],
        changed_cells=study["changed_cells"],
        boxes=study["boxes"],
        frequencies=frequencies,
        rows=[],
        complete=False,
    )
    if dest.exists():
        old = json.loads(dest.read_text())
        if (
            set(old) != set(out)
            or any(old[k] != out[k] for k in out if k not in ("rows", "complete", "frequencies"))
            or old["frequencies"] != frequencies[: len(old["frequencies"])]
            or [s["ghz"] for s in old["rows"]] != frequencies[: len(old["rows"])]
        ):
            raise ValueError("incompatible partial study")
        for row in old["rows"]:
            if (
                row["original_db"] != base["spectrum"][round((row["ghz"] - 25) * 4)][1]
                or row["new_db"] != row["new"]["reflection_db"]
                or row["ghz"] != row["new"]["ghz"]
                or not all(0 <= v < 1e-7 for v in row["residuals"].values())
            ):
                raise ValueError("invalid completed comparison")
        if old["complete"] and len(old["rows"]) == len(frequencies):
            return old
        out["rows"] = old["rows"]
    for ghz in frequencies[len(out["rows"]) :]:
        control = base["spectrum"][round((ghz - 25) * 4)]
        if control[0] != ghz:
            raise ValueError("no measured baseline for this frequency")
        step = Meter()
        solver = VolumeSolver(box, ghz, mask)
        edited = solver.solve(new, tol=2e-11)
        values = edited.metrics
        row = dict(
            ghz=ghz,
            original_db=float(control[1]),
            original_directivity=float(control[2]),
            new_db=values["reflection_db"],
            new=values,
            residuals=edited.checks,
            iterations=edited.iterations,
            cost=step.read(),
        )
        out["rows"].append(row)
        print(ghz, row["original_db"], row["new_db"], flush=True)
        record(dest, out)
        del solver, edited
    out["complete"] = True
    record(dest, out)
    print("last session", timer.read())
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=Path("results/material.json"))
    p.add_argument("--output", type=Path, default=Path("results/material-band.json"))
    args = p.parse_args()
    gs = [25.0, 27.5, 30.0, 32.5, 35.0, 25.75, 26.0, 26.25, 26.5, 26.75, 27.0, 27.25]
    gs += [25.0 + i / 4 for i in range(41) if 25.0 + i / 4 not in gs]
    run(json.loads(args.study.read_text()), args.output, gs)
