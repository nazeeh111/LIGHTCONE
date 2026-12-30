"""Find five-point matching failures and independently reconstruct the strongest one."""

import json
from pathlib import Path

import numpy as np

from lightcone.antenna import Board
from lightcone.compile import Archive, SplitCompiler
from lightcone.family import Family
from lightcone.meter import Meter
from lightcone.validate import full_check
from lightcone.visual import sample_volume


def run():
    data = np.load("work/atlas.npy", allow_pickle=False)
    power = np.sum(data[:, :, :2] ** 2, axis=-1)
    if power.shape != (4096, 41):
        raise ValueError("expected complete 41-frequency measurements")
    coarse = power[:, ::10].max(axis=1) <= 0.1
    fine = power.max(axis=1) <= 0.1
    failures = np.flatnonzero(coarse & ~fine)
    worst = int(failures[power[failures].max(axis=1).argmax()])
    i = int(power[worst].argmax())
    g = 25 + 0.25 * i
    b = Board()
    d = json.loads(Path("results/discovery.json").read_text())["family"]
    f = Family(b, b.parse(d["base"]), list(map(tuple, d["locations"])))
    tiles = f.map(worst)
    result = dict(
        coarse=int(coarse.sum()),
        fine=int(fine.sum()),
        missed=failures.tolist(),
        worst=worst,
        ghz=g,
        tiles=b.rows(tiles),
        worst_coarse_db=float(10 * np.log10(power[worst, ::10].max())),
        worst_db=float(10 * np.log10(power[worst, i])),
        spectrum=[
            [25 + j / 4, float(10 * np.log10(row)), float(data[worst, j, 2])]
            for j, row in enumerate(power[worst])
        ],
    )
    print("case", worst, g, len(failures), flush=True)
    reference = b.solve(Archive("work/spectral").load(g), tiles)[0]
    timer = Meter()
    r = SplitCompiler().compile(g, True, True)
    report, E = full_check(r, tiles, b.box, return_field=True)
    result.update(direct=reference, lift=report, resources=timer.read())
    if (
        max(
            abs(result["worst_db"] - m["reflection_db"])
            for m in (reference, report["measurements"])
        )
        > 1.0e-7
    ):
        raise ArithmeticError("peak did not survive independent reconstruction")
    path = Path("results/missed-peak.json")
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    Path("work/miss-field.json").write_text(
        json.dumps(sample_volume(b.box, E), separators=(",", ":"))
    )
    print(reference, report["relative_rhs"], flush=True)


if __name__ == "__main__":
    run()
