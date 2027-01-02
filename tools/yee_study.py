"""Solve a fixed set of antenna equations and test each one on the published forcing.

Use a new destination to regenerate all field proposals and residuals.
Only aggregate integers and experiment fingerprints go to disk.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import VolumeSolver
from lightcone.excitation import power_enclosure, probe, rank
from lightcone.meter import Meter
from lightcone.refinement import GRIDS
from lightcone.yee import DrivenBox
from tools.excitation_study import ROOT, entropy, identify, jobs, matrix, read
from tools.mesh_study import physical
from tools.verify_robust import digest, require, same


def check_record(doc, key, row, registered):
    same(key, {k: registered[k] for k in key}, "selection")
    same(row["operator"], registered, "matrix binding")
    require(digest(doc) == registered["question"], "question binding")
    proof = power_enclosure(
        registered["unknowns"],
        Q(registered["zscale"]),
        row["signal"]["integers"],
        row["probe"]["integers"],
    )
    same(proof, row["answer"], "answer changed")
    return proof


def save(path, item):
    body = {k: v for k, v in item.items() if k != "binding"}
    item["binding"] = digest(body)
    tmp = path.with_suffix(".part")
    with tmp.open("x") as f:
        f.write(json.dumps(item, allow_nan=False, separators=(",", ":")) + "\n")
    tmp.replace(path)


def trial(view, st, cells, rhs, tol):
    meter = Meter()
    x = view.solve(cells, rhs, tol=tol)
    cost = meter.read()
    meter.reset()
    evidence = st.evaluate(x.values, rhs)
    check = meter.read()
    return dict(
        steps=x.iterations,
        relative=x.estimated_relative,
        requested=tol,
        integers=evidence,
        field_cost=cost,
        check_cost=check,
    )


def run(plan, draw, grid, path):
    start = Meter()
    stream = entropy(plan, draw)
    items = [
        (reg, key, q)
        for reg, (key, q) in zip(plan["operators"], jobs(), strict=True)
        if key["grid"] == grid
    ]
    if not items:
        raise ValueError("missing grid")
    base = dict(
        schema="lightcone.yee-checks/1", plan=plan["binding"], draw=draw["digest"], grid=grid
    )
    data = dict(**base, builds=[], observations=[], decisions=[])
    if path.exists():
        data = read(path)
        same({k: data[k] for k in base}, base, "settings")
        require(
            data["binding"] == digest({k: v for k, v in data.items() if k != "binding"}), "records"
        )
        length = len(data["observations"])
        require(length <= len(items) and len(data["decisions"]) == length // 2, "check count")
        for i, row in enumerate(data["observations"]):
            reg, key, q = items[i]
            check_record(q, key, row, reg)
            if i % 2:
                a, b = data["observations"][i - 1 : i + 1]
                same(rank(a["answer"], b["answer"]), data["decisions"][i // 2], "ranking")
        if length == len(items):
            return data
    first = items[0][2]
    spec = GRIDS[grid]
    box, mask, _ = physical(first, spec)
    op = VolumeSolver(box, first["ghz"], mask, cells_per_tile=spec[:2])
    driven = DrivenBox(op)
    z = probe(driven.size, stream)
    data["builds"].append(dict(before=len(data["observations"]), cost=start.read()))
    print(grid, "setup", driven.size, data["builds"][-1]["cost"], flush=True)
    for reg, key, doc in items[len(data["observations"]) :]:
        meter = Meter()
        st = matrix(doc)
        same(identify(key, doc, st), reg, "not the registered operator")
        other, tiles, cells = physical(doc, spec)
        require(
            other == box
            and np.array_equal(mask, tiles)
            and doc["ghz"] == first["ghz"]
            and abs(1j * st.zscale - driven.zscale) < 1e-10
            and np.max(abs(st.port - driven.port())) < 1e-10,
            "changed drive or geometry",
        )
        row = dict(operator=reg, assembly_cost=meter.read())
        # Try the random right-hand side first. Its tolerance is only a
        # proposal parameter. The final gate is the absolute integer defect.
        for label, rhs, tol in (("probe", z, 1e-10), ("signal", st.port, 2e-11)):
            record = trial(driven, st, cells, rhs, tol)
            row[label] = record
            print(
                grid,
                key["index"],
                label,
                record["steps"],
                record["field_cost"]["wall_s"],
                record["check_cost"]["cpu_s"],
                record["check_cost"]["footprint_peak_bytes"],
                flush=True,
            )
        answer = power_enclosure(
            st.size, Q(st.zscale), row["signal"]["integers"], row["probe"]["integers"]
        )
        row["answer"] = answer
        check_record(doc, key, row, reg)
        data["observations"].append(row)
        if not len(data["observations"]) % 2:
            a, b = data["observations"][-2:]
            data["decisions"].append(rank(a["answer"], b["answer"]))
        save(path, data)
        print(
            grid,
            key["index"],
            answer["status"],
            float(Q(answer["probe_residual"])),
            float(Q(answer["signal_residual"])),
            [float(Q(v)) for v in answer.get("power", [])],
            flush=True,
        )
        del st
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grid", choices=["nominal", "all", "seven"])
    p.add_argument("--plan", type=Path, default=ROOT / "yee-plan.json")
    p.add_argument("--draw", type=Path, default=ROOT / "yee-draw.json")
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    answer = run(read(args.plan), read(args.draw), args.grid, args.save)
    print(answer["decisions"])
