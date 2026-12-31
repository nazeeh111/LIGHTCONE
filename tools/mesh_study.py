"""Test the frozen patterned dielectric on different Yee grids at a fixed frequency."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone import VolumeSolver
from lightcone.meter import Meter
from lightcone.refinement import GRIDS, mesh
from tools.material_study import record


def physical(doc, spec):
    box = mesh(spec)
    pitch = spec[:2]

    def mask(name):
        return np.array([[x == "x" for x in row] for row in doc[name][::-1]])

    material = np.full(box.cells, doc["start_eps"])
    columns = mask("pattern").T.repeat(pitch[0], 0).repeat(pitch[1], 1)
    material[columns] = doc["start_eps"] + doc["strength"] * (doc["end_eps"] - doc["start_eps"])
    return box, mask("layout"), material


def evaluate(doc, name, *, keep=False):
    spec = GRIDS[name]
    box, tiles, material = physical(doc, spec)
    timer = Meter()
    op = VolumeSolver(box, doc["ghz"], tiles, cells_per_tile=spec[:2])
    result = dict(
        grid=name,
        cells=list(box.cells),
        spacing=list(box.step),
        padding=list(box.padding),
        unknowns=box.unknowns,
        volume=op.size,
        metal=len(op.metal),
        setup=timer.read(),
        basis_defect=op.defect,
    )
    for label, kwargs in (("original", {}), ("edited", {"cell_eps": material})):
        timer.reset()
        state = op.solve(tol=2e-11, **kwargs)
        result[label] = dict(
            metrics=state.metrics,
            checks=state.checks,
            relative=state.residual,
            iterations=state.iterations,
            cost=timer.read(),
        )
        print(
            name,
            label,
            result["unknowns"],
            state.metrics["reflection_db"],
            state.iterations,
            result[label]["cost"]["footprint_peak_bytes"],
            flush=True,
        )
        if keep and label == "original":
            # Only the restricted field and baseline metrics enter the path.
            state.fields.clear()
            reference = state
        del state
    return (result, op, reference) if keep else result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grids", nargs="+", choices=tuple(GRIDS))
    p.add_argument("--output", type=Path, default=Path("results/mesh.json"))
    args = p.parse_args()
    doc = json.loads(Path("examples/patterned.json").read_text())
    study = dict(schema="lightcone.mesh-study/1", question=doc, rows=[])
    if args.output.exists():
        study = json.loads(args.output.read_text())
        if study["question"] != doc or study["schema"] != "lightcone.mesh-study/1":
            raise ValueError("experiment changed")
        for r in study["rows"]:
            box = mesh(GRIDS[r["grid"]])
            if (
                list(box.cells) != r["cells"]
                or list(box.step) != r["spacing"]
                or list(box.padding) != r["padding"]
                or box.unknowns != r["unknowns"]
                or not all(max(r[k]["checks"].values()) <= 1e-7 for k in ("original", "edited"))
            ):
                raise ValueError("incompatible saved measurement")
    for name in args.grids:
        if any(r["grid"] == name for r in study["rows"]):
            continue
        study["rows"].append(evaluate(doc, name))
        record(args.output, study)


if __name__ == "__main__":
    main()
