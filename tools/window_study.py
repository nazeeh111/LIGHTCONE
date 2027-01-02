"""Find the full band specification limit across the two released grid projections."""

import argparse
import json
from pathlib import Path

from lightcone.band import band_window
from lightcone.meter import Meter
from lightcone.surface import PowerSurface
from tools.replay_cosine import expand
from tools.verify_window import certify, fraction, prove, sources

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path, required=True)
    p.add_argument("--cost", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists() or args.cost.exists() or args.save.resolve() == args.cost.resolve():
        p.error("choose two unused destinations")
    studies, q, tables = sources()
    timer = Meter()
    request = band_window([PowerSurface.read(t) for t in tables])
    plan = timer.read()
    print(request, flush=True)
    timer.reset()
    short = prove(
        {t["grid"]: expand(t)[:2] for t in tables},
        request,
        {t["grid"]: fraction(t["bound"]["power_error"]) for t in tables},
    )
    cheap = timer.read()
    print(short, flush=True)
    timer.reset()
    record = certify(studies, q, tables, request)
    stats = dict(proposal=plan, compressed_only=cheap, full=timer.read())
    print(record["projection"], stats, flush=True)
    for name, data in [(args.save, record), (args.cost, stats)]:
        with name.open("x") as out:
            out.write(json.dumps(data, allow_nan=False, indent=2) + "\n")
