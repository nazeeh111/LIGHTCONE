"""Replay a spectral question as the protected Pauli neighborhood grows."""

import argparse
import json
import statistics
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import Spectroscopy, resolve_linewidth
from lightcone.meter import Meter
from lightcone.spin import _native
from lightcone.spin_spectrum import _orbits, parse
from tools.verify_spectroscopy import verify, verify_resolution


def read(name):
    return json.loads(Path(name).read_text())


def measure(fn, *args, **kwargs):
    timer = Meter()
    value = fn(*args, **kwargs)
    return value, timer.read()


def moments(doc):
    spec = parse(doc)[0]
    small, cost = measure(_native, *spec)
    trials = {True: [], False: []}
    reference = None
    for j in range(4):
        for grouped in (bool(j % 2), not bool(j % 2)):
            raw, timing = measure(_orbits, *spec, fold=grouped)
            if reference is None:
                reference = raw
            if (
                raw[:2] != reference[:2]
                or raw[3] != reference[3]
                or not np.array_equal(raw[2], reference[2])
                or raw[0][: len(small[0])] != small[0]
                or raw[1][: len(small[1])] != small[1]
            ):
                raise ArithmeticError("inconsistent local moments or dependencies")
            trials[grouped].append(timing)
            print("orbits", grouped, raw[-1]["representatives"][-1], timing["wall_s"], flush=True)

    def summarize(rows):
        return dict(
            trials=rows,
            median_cpu=statistics.median(x["cpu_s"] for x in rows),
            median_wall=statistics.median(x["wall_s"] for x in rows),
        )

    return dict(
        narrow=dict(order=len(small[0]) - 1, stop=small[3], cost=cost),
        folded=summarize(trials[True]),
        plain=summarize(trials[False]),
        largest_bits=max(x.bit_length() for x in reference[0]),
    )


def run(doc, profile=True):
    tests = moments(doc) if profile else None
    session = Spectroscopy()
    receipt, solving = measure(session.run, doc)
    line = dict(doc, law="spin_resolution", precision="1/1000000")
    del line["linewidth"], line["peak_width"]
    threshold, choice = measure(resolve_linewidth, line, session)
    if threshold["witness"]["moments"] != receipt["witness"]["moments"]:
        raise ArithmeticError("changed local prefix")
    print("proposed", receipt["claim"]["status"], threshold["claim"]["interval"], flush=True)
    example, verification = measure(verify, doc, receipt)
    print("verified peak", example["peak_band"], verification["wall_s"], flush=True)
    limits, resolution_check = measure(verify_resolution, line, threshold)
    print("verified resolution", limits["interval"], resolution_check["wall_s"], flush=True)
    curve = session.response
    if curve is None:
        raise ArithmeticError("no reusable curve")
    rows = []
    for k in range(65):
        w = Q(k, 8)
        low, high = curve.at(w)
        rows.append([float(w), float(low), float(high)])
    return dict(
        schema="lightcone.spectroscopy-study/1",
        evidence=receipt,
        resolution=threshold,
        benchmark=tests,
        display=rows,
        costs=dict(
            spectrum=solving,
            linewidth=choice,
            check_spectrum=verification,
            check_linewidth=resolution_check,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose an unused output")
    result = run(read(args.question))
    with args.save.open("x") as f:
        f.write(json.dumps(result, allow_nan=False, indent=2) + "\n")
