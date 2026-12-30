"""Evaluate fixed hypotheses at unsampled frequencies, one archive object at a time."""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.meter import Meter


def extract(rows, label):
    x = [item[label] for item in rows]

    def sample(v):
        return dict(ghz=v["ghz"], reflection_db=v["reflection_db"], directivity=v["directivity"])

    dips = [
        sample(v)
        for i, v in enumerate(x)
        if i
        and i + 1 < len(x)
        and x[i - 1]["reflection_db"] > v["reflection_db"] < x[i + 1]["reflection_db"]
    ]
    peaks = [
        sample(v)
        for i, v in enumerate(x)
        if i
        and i + 1 < len(x)
        and x[i - 1]["reflection_db"] < v["reflection_db"] > x[i + 1]["reflection_db"]
    ]
    zeros = [
        [x[i]["ghz"], x[i + 1]["ghz"]]
        for i in range(len(x) - 1)
        if x[i]["impedance_ohm"][1] * x[i + 1]["impedance_ohm"][1] < 0
    ]

    def group(v):
        return dict(
            worst=sample(max(v, key=lambda u: u["reflection_db"])),
            mean_objective=sum(i["objective"] for i in v) / len(v),
            above_minus10_db=sum(i["reflection_db"] > -10 for i in v),
            points=len(v),
        )

    return dict(
        sampled_minima=dips,
        sampled_maxima=peaks,
        reactance_brackets=zeros,
        all=group(x),
        optimization=group([v for v in x if v["ghz"] in FREQUENCIES]),
        additional=group([v for v in x if v["ghz"] not in FREQUENCIES]),
    )


def run(args):
    b = Board()
    reference = b.read("examples/stanford.txt")
    challenger = b.parse(json.loads(Path(args.discovery).read_text())["tiles"])
    archive = Archive(args.archive)
    alternate = Archive(args.spectral)
    stages = [
        FREQUENCIES,
        [i / 2 for i in range(50, 71) if i % 5],
        [i / 4 for i in range(101, 140, 2)],
    ]
    data = []
    total = Meter()
    for stage, grid in enumerate(stages):
        for g in grid:
            meter = Meter()
            obj = alternate if stage else archive
            if not obj.folder(g).exists() and shutil.disk_usage(".").free < 1_000_000_000:
                raise OSError("insufficient free disk for a new spectral object")
            meta, reused = obj.build(g, retain=False)
            r = obj.load(g)
            original = b.solve(r, reference)[0]
            new = b.solve(r, challenger)[0]
            del r
            data.append(
                dict(
                    ghz=g,
                    key=meta["key"],
                    reused=reused,
                    reciprocity=meta["reciprocity"],
                    original=original,
                    challenger=new,
                    counters=meter.read(),
                )
            )
            print(
                g,
                round(original["reflection_db"], 3),
                round(new["reflection_db"], 3),
                meter.read()["wall_s"],
                flush=True,
            )
            interim = Path(args.output + ".partial")
            interim.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    data.sort(key=lambda v: v["ghz"])
    assert [v["ghz"] for v in data] == list(np.arange(25.0, 35.25, 0.25))
    report = dict(
        rows=data,
        summary={name: extract(data, name) for name in ("original", "challenger")},
        total=total.read(),
        tiles=b.rows(challenger),
    )
    interim.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    interim.replace(args.output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--spectral", default="work/spectral")
    p.add_argument("--output", default="results/spectrum.json")
    p.add_argument("--discovery", default="results/discovery.json")
    run(p.parse_args())
