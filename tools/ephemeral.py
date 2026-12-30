"""Reconstruct a full field without persisting lifting factors."""

import argparse
import json
from pathlib import Path

from lightcone import Laboratory
from lightcone.compile import digest


def run(path):
    session = Laboratory(path)
    g = 30.0
    directory = session.archive.folder(g)

    def contents():
        return {p.name: digest(p) for p in directory.iterdir()}

    before = contents()
    if "even.npy" in before:
        raise ValueError("use a projection-only archive for this test")
    doc = json.loads(Path("examples/antenna.json").read_text())
    doc["frequencies_ghz"] = [g]
    doc["flips"] = []
    r = session.run(doc)
    ref = json.loads(Path("results/antenna.json").read_text())["search"]["final"][2]
    m = r["checks"][0]["measurements"]
    error = float(abs(m["objective"] - ref["objective"]))
    if r["status"] != "checked" or error >= 1e-7 or contents() != before:
        raise ArithmeticError("reconstruction mismatch or modified archive")
    return dict(
        ghz=g,
        unchanged=before,
        counters=r["counters"],
        measurements=m,
        max_check=r["largest_check"],
        absolute_cost_error=error,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--output", type=Path, default=Path("build/ephemeral.json"))
    a = p.parse_args()
    a.output.write_text(json.dumps(run(a.archive), indent=2, allow_nan=False) + "\n")
