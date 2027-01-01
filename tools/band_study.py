"""Search for, then verify, a common material across a frequency band."""

import argparse
import json
from pathlib import Path

from lightcone.band import band_design
from lightcone.meter import Meter
from lightcone.surface import PowerSurface
from tools.verify_band import prove


def read(file):
    return json.loads(Path(file).read_text())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair", nargs=2, action="append", required=True, metavar=("STUDY", "SURFACE"))
    p.add_argument("--question", type=Path, default=Path("examples/patterned.json"))
    p.add_argument("--design", type=Path, required=True)
    p.add_argument("--proof", type=Path, required=True)
    p.add_argument("--allowance", default="1/25")
    p.add_argument("--places", type=int, default=7)
    args = p.parse_args()
    if args.proof.exists() or args.design.exists() or args.design.resolve() == args.proof.resolve():
        p.error("choose unused, distinct destinations")
    question = read(args.question)
    studies = [read(x) for x, y in args.pair]
    surfaces = [PowerSurface.read(read(y)) for x, y in args.pair]
    if not all(
        s.binding == d["binding"] and s.grid == d["grid"] and d["question"] == question
        for s, d in zip(surfaces, studies)
    ):
        p.error("incompatible inputs")
    meter = Meter()
    proposed = band_design(surfaces, args.allowance, places=args.places)
    query = meter.read()
    print(json.dumps(proposed, indent=2), flush=True)
    meter.reset()
    decision = prove(studies, question, proposed["request"])
    check = meter.read()
    proposed.update(proposal_cost=query, verification_cost=check)
    print(decision, flush=True)
    for dest, record in [(args.design, proposed), (args.proof, decision)]:
        with dest.open("x") as file:
            file.write(json.dumps(record, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
