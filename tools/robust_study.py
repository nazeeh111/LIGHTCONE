"""Compile the second mesh once. Reuse it for edits and independent controls."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import VolumeSolver, material_sequence
from lightcone.dielectric import study_key
from lightcone.meter import Meter
from lightcone.robust import bilinear_power, mesh_key, paired_models, robust_edit
from tools.material_study import record
from tools.mesh_study import GRIDS, evaluate, physical
from tools.verify_robust import fraction, propose_bounds, verify, verify_study


def load(name):
    return json.loads(Path(name).read_text())


def check(ok):
    if not ok:
        raise ArithmeticError("inconsistent grids or partial material study")


def full_point(operator, values, model, t):
    meter = Meter()
    eps0 = operator.box.eps
    measurement = operator.solve(eps0 + float(t) * (values - eps0), tol=2e-11)
    cost = meter.read()
    prediction = float(bilinear_power(model, [float(t)])[0])
    raw = measurement.metrics
    physical_power = abs(complex(*raw["s11"])) ** 2
    return dict(
        strength=str(t),
        predicted_power=prediction,
        actual_power=physical_power,
        discrepancy=abs(prediction - physical_power),
        checks=measurement.checks,
        measurements=raw,
        iterations=measurement.iterations,
        relative=measurement.residual,
        cost=cost,
    )


def compile_fine(doc, table, name, dest, rank):
    grid, op, reference = evaluate(doc, name, keep=True)
    saved = load(table)
    check(saved["question"] == doc and saved["schema"] == "lightcone.mesh-study/1")
    rows = {r["grid"]: r for r in saved["rows"]}
    if name not in rows:
        saved["rows"].append(grid)
        record(table, saved)
    else:
        for k in ("original", "edited"):
            check(
                abs(rows[name][k]["metrics"]["reflection_db"] - grid[k]["metrics"]["reflection_db"])
                < 1e-7
            )
    _, _, target = physical(dict(doc, strength=1), GRIDS[name])
    meter = Meter()
    steps = []
    samples = np.linspace(0.1, 0.6, 129)
    last = None
    for model, log in material_sequence(op, reference, target, rank=rank, tol=2e-11):
        y = bilinear_power(model, samples)
        diff = None if last is None else float(np.max(abs(y - last)))
        last = y
        log["change"] = diff
        log["accumulated"] = meter.read()
        log["frozen_db"] = float(10 * np.log10(bilinear_power(model, [doc["strength"]])[0]))
        steps.append(log)
        print("material", log["rank"], "change", diff, "frozen", log["frozen_db"], flush=True)
        rec = dict(
            schema="lightcone.mesh-projection/1",
            question=doc,
            grid=name,
            grid_parameters=list(GRIDS[name]),
            steps=steps,
            model=model.describe(),
            complete=len(steps) == rank,
        )
        rec["binding"] = mesh_key(rec)
        record(dest, rec)
    check(
        rec["complete"]
        and abs(log["frozen_db"] - grid["edited"]["metrics"]["reflection_db"]) < 0.001
    )
    return op, rec


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", choices=list(GRIDS)[1:], default="all")
    p.add_argument("--rank", type=int, default=6)
    p.add_argument("--allowance", default="1/25")
    p.add_argument("--table", type=Path, default=Path("results/mesh.json"))
    p.add_argument("--model", type=Path, default=Path("results/refined.json"))
    p.add_argument("--record", type=Path, default=Path("results/robust.json"))
    args = p.parse_args()
    if not 1 <= args.rank <= 16 or not 0 < fraction(args.allowance) < Q(1, 2):
        p.error("use a rank up to 16 and an allowance between zero and one half")
    doc = load("examples/patterned.json")
    if len({q.resolve() for q in (args.table, args.model, args.record)}) != 3:
        p.error("use separate table, projection and decision paths")
    before = Q(str(doc["strength"]))
    if Q(args.allowance) > min(before, 1 - before):
        p.error("the original material tolerance interval would leave the study domain")
    baseline = load("results/material.json")
    check(
        baseline["binding"] == study_key(baseline)
        and baseline["complete"]
        and doc["layout"] == baseline["tiles"]
        and doc["pattern"] == baseline["boxes"]
        and doc["ghz"] == baseline["ghz"]
        and doc["strength"] == baseline["chosen"]
        and doc["start_eps"] == baseline["base_eps"]
        and doc["end_eps"] == baseline["end_eps"]
    )
    check(load(args.table)["question"] == doc)
    solver = None
    if args.model.exists():
        fine = load(args.model)
        check(
            fine["question"] == doc
            and fine["grid"] == args.grid
            and fine["grid_parameters"] == list(GRIDS[args.grid])
            and len(fine["steps"]) == args.rank
            and fine["complete"]
        )
    else:
        if args.record.exists():
            p.error("existing decision without its source projection")
        solver, fine = compile_fine(doc, args.table, args.grid, args.model, args.rank)
    reduced = [baseline["model"], fine["model"]]
    paths = paired_models(baseline, fine)
    check(all(m.ghz == doc["ghz"] for m in paths))
    meter = Meter()
    if args.record.exists():
        result = load(args.record)
        check(
            result["question"] == doc
            and result["models"] == reduced
            and result["grid"] == args.grid
        )
        verify_study(result, doc, baseline, fine, load(args.table), partial=True)
        proof = result["proof"]
        check(Q(proof["allowance"]) == Q(args.allowance))
        if result["complete"]:
            print("verified", proof, flush=True)
            return
    else:
        proposal = robust_edit(paths, args.allowance)
        start = meter.read()
        meter.reset()
        proof = propose_bounds(reduced, proposal)
        verify(reduced, proof)
        result = dict(
            schema="lightcone.robust-study/1",
            question=doc,
            grid=args.grid,
            models=reduced,
            proposal=proposal,
            optimization=start,
            verification=meter.read(),
            proof=proof,
            checks={},
            complete=False,
        )
        record(args.record, result)
    print("verified", proof, flush=True)
    t = Q(proof["center"])
    delta = Q(proof["allowance"])
    ts = list(dict.fromkeys((t, t - delta, t + delta, before - delta, before + delta)))
    check(min(ts) >= 0 and max(ts) <= 1)
    for name, path in [(args.grid, paths[1]), ("nominal", paths[0])]:
        existing = result["checks"].setdefault(name, [])
        check([r["strength"] for r in existing] == [str(y) for y in ts[: len(existing)]])
        if len(existing) == len(ts):
            continue
        spec = GRIDS[name]
        box, tiles, end = physical(dict(doc, strength=1.0), spec)
        if solver is None or solver.box != box:
            solver = None
            solver = VolumeSolver(box, doc["ghz"], tiles, cells_per_tile=spec[:2])
        for x in ts[len(existing) :]:
            row = full_point(solver, end, path, x)
            print(
                name, float(x), row["measurements"]["reflection_db"], row["discrepancy"], flush=True
            )
            existing.append(row)
            record(args.record, result)
        solver = None
    result["complete"] = True
    verify_study(result, doc, baseline, fine, load(args.table))
    record(args.record, result)


if __name__ == "__main__":
    main()
