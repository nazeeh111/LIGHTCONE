"""Run the five-frequency inverse design, compare geometry, lift and check each field."""

import time

process_start = time.perf_counter()
import argparse
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive, SplitCompiler
from lightcone.meter import Meter
from lightcone.search import search
from lightcone.validate import full_check


def record(destination, doc):
    temp = destination.with_suffix(".partial")
    temp.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    os.replace(temp, destination)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--output", default="results/antenna.json")
    p.add_argument("--depth", type=int, default=1280)
    p.add_argument("--cold", action="store_true", help="require a previously empty object store")
    opts = p.parse_args()
    root = Path(__file__).resolve().parents[1]
    dest = Path(opts.output)
    dest.parent.mkdir(parents=True, exist_ok=True)
    cache = Archive(opts.archive)
    if opts.cold and any(cache.folder(g).exists() for g in FREQUENCIES):
        p.error("use an empty archive directory for a cold run")
    total = Meter()
    import_s = time.perf_counter() - process_start
    b = Board()
    compiler = SplitCompiler()
    port_indices = np.flatnonzero(b.port)
    port = dict(
        indices=port_indices.tolist(), binary64=[float(b.port[i]).hex() for i in port_indices]
    )
    doc = dict(
        port=port,
        platform=platform.platform(),
        machine=platform.machine(),
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        blas=np.__config__.CONFIG["Build Dependencies"]["blas"]["name"],
        units="SI except frequency in GHz and reflection in dB",
        grid=b.box.shape,
        unknowns=b.box.unknowns,
        trace=compiler.full.size,
        design=compiler.full.top,
        import_s=import_s,
        compiles=[],
    )
    print("compile", flush=True)
    section = Meter()
    for g in FREQUENCIES:
        meta, reused = cache.build(g, True)
        doc["compiles"].append(dict(reused=reused, object=meta, counters=section.read()))
        print(g, "reused" if reused else "built", section.read(), flush=True)
        section.reset()
    doc["compile_total"] = total.read()
    rs = [cache.load(g) for g in FREQUENCIES]
    doc["reload"] = section.read()
    section.reset()
    print("search", flush=True)
    result = search(
        rs,
        depth=opts.depth,
        check_every=20,
        report=lambda i, j, s: print(i, j, s, flush=True) if j % 10 == 0 else None,
    )
    doc.update(search=result, search_counters=section.read())
    # The published solution enters the workflow only after the search terminates.
    ref = b.read(root / "examples/stanford.txt")
    tiles = b.parse(result["tiles"])
    doc["tile_mismatches"] = int(np.count_nonzero(tiles ^ ref))
    print("different tiles", doc["tile_mismatches"], flush=True)
    section.reset()
    checks = []
    for g in FREQUENCIES:
        r = cache.load(g, True)
        checks.append(full_check(r, tiles, b.box))
        print(g, checks[-1]["relative_rhs"], flush=True)
        del r
    doc.update(validation=checks, check_counters=section.read(), total=total.read())
    doc["total"]["wall_including_import_s"] = time.perf_counter() - process_start
    doc["peak_bytes"] = max(
        doc["total"]["rss_peak_bytes"], doc["total"]["footprint_peak_bytes"] or 0
    )
    doc["matched_geometry"] = doc["tile_mismatches"] == 0 and result["exhausted"]
    record(dest, doc)
    print(doc["total"], flush=True)
    if not doc["matched_geometry"] or doc["peak_bytes"] >= 24_000_000_000:
        raise SystemExit("target unresolved, inspect record")


if __name__ == "__main__":
    main()
