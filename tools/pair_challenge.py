"""Challenge a sealed pair study on full 3D Maxwell fields. Never read a reduced model."""

import argparse
import json
from pathlib import Path

from lightcone import Board, VolumeSolver
from lightcone.meter import Meter
from lightcone.refinement import GRIDS
from tools.material_study import record
from tools.mesh_study import physical
from tools.verify_robust import check_field, digest, require, same


def read(path):
    return json.loads(Path(path).read_text())


def cases(plan, grid):
    content = {k: v for k, v in plan.items() if k not in ("binding", "cost")}
    require(digest(content) == plan["binding"], "altered prediction")
    require(plan["schema"] == "lightcone.blind-pairs/1", "unknown study")
    spec = GRIDS[grid]
    same(plan["grids"][grid], list(spec), "grid prescription")
    question = plan["input"]
    board = Board()
    board.parse(question["layout"])
    require(
        question["law"] == "patterned_substrate"
        and question["schema"] == "lightcone/1"
        and question["start_eps"] == 3.5
        and question["end_eps"] == 1.0
        and 0 < question["strength"] < 1
        and 25 <= question["ghz"] <= 35,
        "unsupported antenna prescription",
    )
    seen = set()
    for test in plan["tests"]:
        for key in ("left", "right"):
            row = test[key]
            pattern = row["pattern"]
            require(
                len(pattern) == 21
                and all(len(a) == 21 and a == a[::-1] and set(a) <= set(".x") for a in pattern)
                and pattern == pattern[::-1]
                and sum(a.count("x") for a in pattern) == 48,
                "incorrect test mask",
            )
            require(tuple(pattern) not in seen, "duplicated measurement")
            seen.add(tuple(pattern))
            yield row["index"], dict(question, pattern=pattern, grid=grid)


def check_row(row, number, doc):
    require(
        row["index"] == number and row["question_sha256"] == digest(doc),
        "field order or input changed",
    )
    return check_field(row, doc["ghz"])


def resume(plan, grid, dest):
    jobs = list(cases(plan, grid))
    spec = GRIDS[grid]
    box, mask, _ = physical(jobs[0][1], spec)
    base = dict(
        schema="lightcone.pair-fields/1",
        prediction=plan["binding"],
        grid=grid,
        cells=list(box.cells),
        components=box.unknowns,
    )
    result = dict(**base, rows=[], builds=[])
    if dest.exists():
        result = read(dest)
        same({k: result[k] for k in base}, base, "measurement settings")
        require(
            result["binding"] == digest({k: v for k, v in result.items() if k != "binding"}),
            "changed observations",
        )
        require(len(result["rows"]) <= len(jobs), "unexpected observations")
        for j, row in enumerate(result["rows"]):
            check_row(row, *jobs[j])
        if len(result["rows"]) == len(jobs):
            return result
    meter = Meter()
    op = VolumeSolver(box, plan["input"]["ghz"], mask, cells_per_tile=spec[:2])
    result["builds"].append(dict(start=len(result["rows"]), defect=op.defect, cost=meter.read()))
    for number, doc in jobs[len(result["rows"]) :]:
        meter.reset()
        _, _, cells = physical(doc, spec)
        # Start from zero every time. Reuse only the design-independent air and metal factor.
        state = op.solve(cells, tol=2e-11)
        row = dict(
            index=number,
            question_sha256=digest(doc),
            measurements=state.metrics,
            checks=state.checks,
            iterations=state.iterations,
            relative=state.residual,
            cost=meter.read(),
        )
        check_row(row, number, doc)
        result["rows"].append(row)
        result["binding"] = digest({k: v for k, v in result.items() if k != "binding"})
        record(dest, result)
        print(
            grid,
            len(result["rows"]),
            number,
            row["measurements"]["reflection_db"],
            row["cost"]["wall_s"],
            row["cost"]["footprint_peak_bytes"],
            flush=True,
        )
        del state
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("forecast", type=Path)
    p.add_argument("grid", choices=tuple(GRIDS))
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    resume(read(args.forecast), args.grid, args.save)
