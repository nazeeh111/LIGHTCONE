"""Find and verify the mesh intervals swept out by two real trial functions."""

import argparse
import json
from pathlib import Path

from lightcone import compare_periodic
from lightcone.meter import Meter
from tools.verify_cutoffs import cases, check, read, summarize


def study(world):
    timer = Meter()
    start = max(abs(x) for row in world["drive"] for x in row[:3])
    records = {}
    for label, doc in cases(world).items():
        q = doc
        records[label] = []
        for _ in range(128):
            witness = compare_periodic(q)
            claim = witness["claim"]
            a, b = claim["cutoffs"]
            if claim["status"] == "unresolved" and a != b:
                raise ArithmeticError("insufficient resolution for an interval study")
            print(label, a, b, claim["winner"], len(witness["witness"]["rows"]), flush=True)
            records[label].append(witness)
            if a == start:
                break
            q = dict(doc, cutoff=a - 1)
        else:
            raise ArithmeticError("cutoff study limit")
    result = dict(
        schema="lightcone.cutoffs/1",
        world=world,
        records=records,
        decisions={label: summarize(s) for label, s in records.items()},
        compute=timer.read(),
    )
    timer.reset()
    check(world, result)
    result["replay"] = timer.read()
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose a new destination")
    result = study(read(args.question))
    with args.save.open("x") as f:
        f.write(json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n")
