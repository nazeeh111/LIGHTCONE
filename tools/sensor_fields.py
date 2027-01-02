"""Independent fields for each distinct medium of a threshold-observation problem."""

import argparse
import json
from pathlib import Path
from time import perf_counter, process_time

from tools.periodic_oracle import solve
from tools.verify_atlas_fields import field_interval
from tools.verify_periodic import identical


def cases(doc):
    # Use the physical inputs and fixed ordering only. There is no policy input.
    base = doc["world"]
    for side in ("left", "right"):
        seen = []
        for item in doc["alternatives"]:
            if item[side] in seen:
                continue
            seen.append(item[side])
            material = dict(base[side], cosines=base[side]["cosines"] + item[side])
            yield side, dict(base, **{side: material}, shared=0, independent=0, margin=0)


def run(doc, save):
    a = list(cases(doc))
    result = dict(schema="lightcone.sensor-fields/1", input=doc, fields=[])
    if save.exists():
        result = json.loads(save.read_text())
        identical(result["input"], doc, "different sensor")
        if len(result["fields"]) > len(a):
            raise ValueError("too many fields")
        for row, (side, w) in zip(result["fields"], a):
            identical([row["medium"], row["side"]], [w[side], side], "material")
            field_interval(w, side, row["field"], w.get("cutoff"))
    for side, w in a[len(result["fields"]) :]:
        t, c = perf_counter(), process_time()
        field = solve(w, side, 7, w.get("cutoff"))
        lo, hi = field_interval(w, side, field, w.get("cutoff"))
        result["fields"].append(
            dict(
                side=side,
                medium=w[side],
                field=field,
                cost=dict(wall_s=perf_counter() - t, cpu_s=process_time() - c),
            )
        )
        stage = save.with_suffix(".part")
        with stage.open("x") as f:
            f.write(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
        stage.replace(save)
        print(side, w[side]["cosines"][-1], float(lo), float(hi), field["components"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("doc", type=Path)
    p.add_argument("--save", required=True, type=Path)
    a = p.parse_args()
    run(json.loads(a.doc.read_text()), a.save)
