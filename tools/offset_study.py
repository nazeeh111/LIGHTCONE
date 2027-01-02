"""Try spatially constant material biases at the unresolved periodic cutoffs."""

import argparse
import json
from pathlib import Path

from lightcone import uniform_offsets
from tools.verify_cutoffs import check, read
from tools.verify_offsets import verify


def run(doc, study, folder, bins=10000):
    check(doc, study)
    for row in study["records"]["tolerance"]:
        if row["claim"]["status"] != "unresolved":
            continue
        world = row["world"]
        dest = Path(folder) / ("bias-" + str(world["cutoff"]) + ".json")
        if dest.exists():
            print(dest, verify(world, read(dest)))
            continue
        answer = uniform_offsets(world, row, bins=bins)
        print(dest, verify(world, answer), flush=True)
        with dest.open("x") as f:
            f.write(json.dumps(answer, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("study", type=Path)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    run(read(args.question), read(args.study), args.output)
