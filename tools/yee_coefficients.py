"""Pack a small coefficient dictionary for independently regenerating every matrix byte."""

import argparse
from pathlib import Path

import numpy as np

from tools.excitation_study import ROOT, identify, jobs, matrix, read, store
from tools.verify_robust import same


def collect(plan):
    axes = {}
    data = []
    for saved, (key, question) in zip(plan["operators"], jobs(), strict=True):
        stencil = matrix(question)
        same(saved, identify(key, question, stencil), "matrix generation")
        grid = saved["grid"]
        mask = axes.setdefault(
            grid,
            dict(
                weights=stencil.weights.tolist(),
                ground=int(stencil.diag[0]),
                port=[
                    [int(i), int(stencil.port[i].real * 2**40)]
                    for i in np.flatnonzero(stencil.port)
                ],
            ),
        )
        same(mask["weights"], stencil.weights.tolist(), "common gradients")
        del mask
        values = np.unique(stencil.mass).tolist()
        print(grid, saved["index"], len(values), values, flush=True)
        data.append(values)
    return dict(schema="lightcone.yee-tables/1", plan=plan["binding"], axes=axes, mass=data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", type=Path, default=ROOT / "yee-plan.json")
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    store(args.save, collect(read(args.plan)))
