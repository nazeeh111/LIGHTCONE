"""Replay the original antenna measurement on one mesh and audit the whole field.

The signal trial comes from the legacy volume solve and physical full-grid
lift. Recover the folded unknowns and explicit currents from those arrays.
No fields from the registered signal proposal are reused.
"""

import argparse
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import VolumeSolver
from lightcone.excitation import power_enclosure
from lightcone.meter import Meter
from lightcone.refinement import GRIDS
from tools.excitation_study import ROOT, identify, jobs, matrix, read, store
from tools.mesh_study import physical
from tools.verify_robust import same


def recover(op, state):
    forcing = op._unpack(op.k2 * state._contrast * state.state)
    for f, s in zip(forcing, op._base(), strict=True):
        f += s
    currents = op._constrained(forcing, True)[op.metal] / op.scale
    scales = op.box.step
    array = []
    for c, field in enumerate(state.fields):
        sx, sy = op.box.shape[0] // 2 + int(c == 0), op.box.shape[1] // 2
        v = field[:sx, :sy].copy() / op.scale
        for j in range(3):
            t = int(c == j)
            h = op.steps[j][t]
            s = op.stretch[j][t]
            factor = np.sqrt(h * s / scales[j])
            if t:
                factor /= s
            if j != 2:
                factor = factor[: v.shape[j]]
                factor *= np.sqrt(2.0)
                if j == 0 and c == 0:
                    factor[-1] /= np.sqrt(2.0)
            v *= factor.reshape(tuple(-1 if d == j else 1 for d in range(3)))
        array.append(v.transpose(2, 0, 1).ravel())
    return np.concatenate([*array, currents])


def run(index):
    key, doc = next(
        (key, doc) for key, doc in jobs() if key == dict(grid="nominal", set="pairs", index=index)
    )
    test = next(
        row
        for row in read(ROOT / "yee-nominal.json")["observations"]
        if row["operator"]["set"] == "pairs" and row["operator"]["index"] == index
    )
    old = next(row for row in read(ROOT / "pairs-nominal.json")["rows"] if row["index"] == index)
    spec = GRIDS[key["grid"]]
    st = matrix(doc)
    same(test["operator"], identify(key, doc, st), "diagnostic target")
    box, mask, cells = physical(doc, spec)
    meter = Meter()
    op = VolumeSolver(box, doc["ghz"], mask, cells_per_tile=spec[:2])
    result = dict(
        schema="lightcone.port-diagnostic/1",
        operator=test["operator"],
        original=old["measurements"],
        build=meter.read(),
        trials=[],
    )
    initial = None
    for tol in (2e-11, 2e-13, 2e-14):
        meter.reset()
        state = op.solve(cells, tol=tol, initial=initial, far=False)
        values = recover(op, state)
        data = st.evaluate(values, st.port)
        corrected = power_enclosure(st.size, Q(st.zscale), data, test["probe"]["integers"])
        a = complex(*state.metrics["s11"])
        z = 1j * st.zscale * np.dot(st.port, values)
        lifted = float(abs((z - 50) / (z + 50)) ** 2)
        record = dict(
            relative=state.residual,
            tolerance=tol,
            iterations=state.iterations,
            physical=state.metrics,
            checks=state.checks,
            normalized_power=lifted,
            integers=data,
            corrected=corrected,
            cost=meter.read(),
        )
        print(
            index,
            tol,
            record["iterations"],
            abs(a) ** 2,
            lifted,
            float(Q(corrected["signal_residual"])),
            [float(Q(i)) for i in corrected.get("power", [])],
            flush=True,
        )
        result["trials"].append(record)
        initial = state.state
        del state, values
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=(24, 98))
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose a new output")
    store(args.save, run(args.index))
