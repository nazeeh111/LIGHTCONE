"""Probe unsampled reflection minima, one-axis resolution and material sensitivity."""

import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from lightcone.antenna import Board
from lightcone.box import Box
from lightcone.compile import SplitCompiler
from lightcone.meter import Meter
from lightcone.validate import full_check


def find_probes(spectrum):
    freq = np.array([row["ghz"] for row in spectrum])
    vals = np.array([row["challenger"]["s11"] for row in spectrum])
    reflection = np.sum(vals**2, axis=1)
    # A parabolic minimum of power is a hypothesis. Compute it with the
    # original Maxwell operator before interpreting it.
    minima = (
        1 + np.where((reflection[1:-1] < reflection[2:]) & (reflection[1:-1] < reflection[:-2]))[0]
    )
    for i in minima:
        a, b, c = reflection[i - 1 : i + 2]
        x = round(float(freq[i] + 0.125 * (a - c) / (a - 2 * b + c)), 5)
        yield f"predicted-minimum-{freq[i]}", Box(), x
    z = np.array([row["challenger"]["impedance_ohm"][1] for row in spectrum])
    for i in np.flatnonzero(z[1:] * z[:-1] < 0):
        x = round(float(freq[i] - 0.25 * z[i] / (z[i + 1] - z[i])), 5)
        yield f"reactance-crossing-{freq[i]}", Box(), x


def cases():
    spectrum = json.loads(Path("results/spectrum.json").read_text())["rows"]
    yield from find_probes(spectrum)
    b = Box()
    for eps in (3.465, 3.535):
        yield f"dielectric-{eps}", replace(b, eps=eps), 26.5
    yield "extra-six-air-cells", replace(b, padding=(30, 30, 44)), 26.5
    for n in (15, 35, 45):
        yield (
            f"thickness-{n}",
            replace(
                b,
                cells=(63, 63, n),
                step=(1.0, 1.0, 25 / (3 * n)),
                padding=(24, 24, 38 + (n - 25) // 5),
            ),
            26.5,
        )


def compute(box, g, rows):
    b = Board(box)
    c = SplitCompiler(box)
    r = c.compile(g, retain=True)
    cases = {k: full_check(r, b.parse(tiles), box) for k, tiles in rows.items()}
    return dict(ghz=g, box=asdict(box), sectors=r["sectors"], reciprocity=r["reciprocity"], **cases)


if __name__ == "__main__":
    saved = Path("results/sensitivity.json")
    layouts = {
        "original": Board().rows(Board().read("examples/stanford.txt")),
        "challenger": json.loads(Path("results/discovery.json").read_text())["tiles"],
    }
    data = json.loads(saved.read_text()) if saved.exists() else dict(layouts=layouts, tests={})
    if data["layouts"] != layouts:
        raise ValueError("layout has changed")
    for key, box, g in cases():
        if key in data["tests"]:
            old = data["tests"][key]
            if (
                old["ghz"] != g
                or old["box"] != json.loads(json.dumps(asdict(box)))
                or any(old[name]["relative_rhs"] > 1e-7 for name in layouts)
            ):
                raise ValueError("unverified prior result")
            continue
        timer = Meter()
        item = compute(box, g, layouts)
        item["resources"] = timer.read()
        data["tests"][key] = item
        temp = saved.with_suffix(".pending")
        temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        temp.replace(saved)
        print(key, g, item["challenger"]["measurements"], item["resources"], flush=True)
