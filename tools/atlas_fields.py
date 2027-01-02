"""Generate challenge fields from physical inputs only, with checked restart."""

import argparse
import json
from copy import deepcopy
from pathlib import Path
from time import perf_counter, process_time

from tools.periodic_oracle import solve
from tools.verify_atlas_fields import cases, inspect, inspect_prefix, read


def run(doc, path):
    result = dict(schema="lightcone.atlas-fields/1", input=doc, fields=[])
    if path.exists():
        result = read(path)
    inspect_prefix(doc, result, False)
    for k, n in list(cases())[len(result["fields"]) :]:
        t, c = perf_counter(), process_time()
        w = deepcopy(doc["world"])
        w.update(shared=0, independent=0, margin=0)
        for name in ("left", "right"):
            for wave in w[name]["cosines"]:
                for j in range(3):
                    if wave[j] in (113, -113):
                        wave[j] = wave[j] // 113 * k
        item = dict(pattern=k, cutoff=n, world=w)
        for name in ("left", "right"):
            item[name] = solve(w, name, 7, n)
        row = inspect(doc, k, n, item)
        item["cost"] = dict(wall_s=perf_counter() - t, cpu_s=process_time() - c)
        result["fields"].append(item)
        stage = path.with_suffix(".part")
        with stage.open("x") as f:
            f.write(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
        stage.replace(path)
        print(
            path.name,
            k,
            n,
            row["observed"],
            item["right"]["power"] - item["left"]["power"],
            item["cost"],
            flush=True,
        )
    return inspect_prefix(doc, result, True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("--save", type=Path, required=True)
    a = p.parse_args()
    run(read(a.world), a.save)
