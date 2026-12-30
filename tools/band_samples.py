"""Independent, off-grid Maxwell samples for the frequency interpolation experiment.

Specify the test points before running the final models. None is a member
of the 41-point atlas. The list probes the edges, a high-reflection region,
a near-zero, and irregularly spaced interior points.
"""

import argparse
import json
from pathlib import Path

from lightcone.compile import Archive
from lightcone.meter import Meter

TEST_POINTS = (25.037, 25.711, 25.813, 26.383, 27.839, 28.581, 29.967, 31.719, 33.659, 34.943)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/offgrid")
    p.add_argument("--output", type=Path, default=Path("results/offgrid.json"))
    args = p.parse_args()
    a = Archive(args.archive)
    saved = (
        json.loads(args.output.read_text())
        if args.output.exists()
        else dict(points=TEST_POINTS, rows=[])
    )
    if tuple(saved["points"]) != TEST_POINTS:
        raise ValueError("different predeclared samples")
    for i, g in enumerate(TEST_POINTS):
        if i < len(saved["rows"]):
            if saved["rows"][i]["object"] != a.load(g)["meta"]:
                raise ValueError("different operator for a previous sample")
            continue
        t = Meter()
        obj, reused = a.build(g, retain=False)
        if a.load(g)["meta"] != obj:
            raise ArithmeticError("archive changed after creation")
        saved["rows"].append(dict(object=obj, reused=reused, measure=t.read()))
        temp = args.output.with_suffix(".pending")
        temp.write_text(json.dumps(saved, indent=2, allow_nan=False) + "\n")
        temp.replace(args.output)
        print(g, obj["key"], saved["rows"][-1]["measure"], flush=True)


if __name__ == "__main__":
    main()
