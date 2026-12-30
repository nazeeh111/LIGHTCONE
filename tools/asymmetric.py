"""One physical tile can break both mirror symmetries. Measure the global response."""

import argparse
import json
from pathlib import Path

from lightcone import Board
from lightcone.asymmetric import SharedBoard, prepare
from lightcone.meter import Meter
from lightcone.search import discrepancy


def run(archive):
    f = 30.0
    t = Meter()
    info = prepare(archive, f, lambda k, dt: print(k, dt, flush=True))
    prep = t.read()
    print("sectors prepared", prep, flush=True)
    t.reset()
    board = Board()
    ref = board.read("examples/stanford.txt")
    model = SharedBoard(archive, f, ref)
    baseline = model.solve(ref)
    init = t.read()
    print("base", baseline, flush=True)
    outcomes = []
    for edits in [[(2, 6)], [(1, 10)], [(9, 9), (7, 8)], [(4, 4), (0, 0), (3, 2)]]:
        a = ref.copy()
        for x, y in edits:
            a[y, x] ^= True
        t.reset()
        estimate = model.solve(a)
        fast = t.read()
        t.reset()
        oracle = model.fresh(a)
        slow = t.read()
        err = discrepancy([estimate["measurements"]], [oracle])
        if err >= 1e-7:
            raise ArithmeticError((err, estimate, oracle))
        t.reset()
        full = model.solve(a, verify=True)
        checks = t.read()
        print(edits, err, full["checks"], full["cross_fraction"], flush=True)
        outcomes.append(
            dict(edits=edits, fast=fast, fresh=slow, lift=checks, full=full, refactor_gap=err)
        )
    data = dict(
        ghz=f,
        compiles=[x[0]["key"] for x in info],
        reused=[x[1] for x in info],
        preparation=prep,
        initialization=init,
        original=baseline,
        variants=outcomes,
    )
    Path("results/asymmetric.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    run(p.parse_args().archive)
