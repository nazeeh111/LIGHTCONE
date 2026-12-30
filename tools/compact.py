"""Export all 41 conditioned operators and verify them against the measured sweeps."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family


def run(primary, spectral, output):
    board = Board()
    meta = json.loads(Path("results/discovery.json").read_text())["family"]
    family = Family(board, board.parse(meta["base"]), list(map(tuple, meta["locations"])))
    expected = np.load("work/atlas.npy", allow_pickle=False)
    ops = []
    t = perf_counter()
    for i, g in enumerate(np.arange(25.0, 35.25, 0.25)):
        cache = primary if g in FREQUENCIES else spectral
        r = Archive(cache).load(float(g))
        M, control = family.compile(r)
        ops.append(M)
        del r
    temp = output.with_suffix(".partial")
    with temp.open("wb") as stream:
        np.savez(
            stream,
            operators=np.stack(ops),
            controls=control,
            frequencies=np.arange(25.0, 35.25, 0.25),
            tiles=np.array(meta["base"]),
            locations=meta["locations"],
        )
    error = 0.0
    with np.load(temp, allow_pickle=False) as packed:
        template = Family(
            board,
            board.parse(packed["tiles"].tolist()),
            list(map(tuple, packed["locations"].tolist())),
        )
        matrices = packed["operators"]
        for i, g in enumerate(packed["frequencies"]):
            values = template.evaluate(dict(ghz=float(g)), (matrices[i], packed["controls"]))
            error = max(error, float(np.max(abs(values - expected[:, i]))))
    if not error < 1e-7:
        raise ArithmeticError(error)
    temp.replace(output)
    print(output, output.stat().st_size, error, perf_counter() - t, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--spectral", default="work/spectral")
    p.add_argument("--output", type=Path, default=Path("dist/LIGHTCONE-family.npz"))
    a = p.parse_args()
    a.output.parent.mkdir(exist_ok=True, parents=True)
    run(a.archive, a.spectral, a.output)
