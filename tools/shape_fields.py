"""Check changed column masks by fresh full solves, retaining a common trace support."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from lightcone import PortBuilder, VolumeSolver
from lightcone.meter import Meter
from lightcone.refinement import GRIDS
from tools.material_study import record
from tools.mesh_study import physical
from tools.pencil_study import pack, save_trace
from tools.verify_robust import check_field, digest, require, same


def read(file):
    return json.loads(Path(file).read_text())


def selected(doc, question):
    """For the new geometry to use the old basis it must fit in the existing support."""

    def mask(key):
        return np.asarray([[v == "x" for v in r] for r in key["pattern"][::-1]])

    original = mask(question)
    design = mask(doc)
    if (
        doc != dict(question, pattern=doc["pattern"], strength=doc["strength"], grid=doc["grid"])
        or design.shape != original.shape
        or not design.any()
        or (design & ~original).any()
        or not np.array_equal(design, design[::-1])
        or not np.array_equal(design, design[:, ::-1])
        or any(set(row) - set(".x") for row in doc["pattern"])
        or not 0 <= doc["strength"] <= 1
    ):
        raise ValueError("the new mask must be a symmetric subset of the training columns")
    return design


def run(question, candidate, targets, destination, cache):
    design = selected(candidate, question)
    spec = GRIDS[candidate["grid"]]
    base = dict(
        schema="lightcone.shape-fields/1",
        question=question,
        design=candidate,
        cells_per_tile=list(spec[:2]),
        columns=int(design.sum()),
    )
    res = dict(**base, rows=[])
    if destination.exists():
        res = read(destination)
        same({k: res[k] for k in base}, base, "saved design")
        require(len(res["rows"]) <= len(targets), "shortened targets")
        require(digest(dict(**base, rows=res["rows"])) == res["binding"], "modified observation")
        for i, row in enumerate(res["rows"]):
            check_field(row, row["ghz"])
            require((row["ghz"], row["strength"]) == targets[i], "mismatched field sequence")
            if len(res["rows"]) < len(targets):
                arr = np.load(cache / f"anchor-{i}.npy", allow_pickle=False)
                require(
                    hashlib.sha256(arr.tobytes()).hexdigest() == row["trace_sha256"],
                    "changed trace",
                )
        if len(res["rows"]) == len(targets):
            return res
    box, tiles, end = physical(dict(question, strength=1.0), spec)
    cache.mkdir(exist_ok=True, parents=True)
    if len(set(f for f, t in targets)) != len(targets):
        raise ValueError("use distinct frequencies")
    for index, (ghz, t) in enumerate(targets):
        if index < len(res["rows"]):
            continue
        if not (25 <= ghz <= 35 and 0 <= t <= 1):
            raise ValueError("sample outside the physical design domain")
        timer = Meter()
        _, _, cells = physical(dict(candidate, strength=t), spec)
        op = VolumeSolver(box, ghz, tiles, cells_per_tile=spec[:2])
        field = op.solve(cells, tol=2e-11)
        builder = PortBuilder(box, tiles, end, cells_per_tile=spec[:2])
        # A field produced by the new mask is weighted by the original
        # full direction before the restricted field is discarded.
        builder._retain(op, field, t)
        sha = save_trace(cache / f"anchor-{index}.npy", builder.traces[0])
        row = pack(field, builder.samples[0], timer.read(), sha)
        print(
            "anchor",
            index,
            ghz,
            t,
            row["measurements"]["reflection_db"],
            row["cost"]["footprint_peak_bytes"],
            flush=True,
        )
        check_field(row, ghz)
        res["rows"].append(row)
        res["binding"] = digest(dict(**base, rows=res["rows"]))
        record(destination, res)
        del field, op, builder
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--point", nargs=2, action="append", required=True, type=float)
    args = p.parse_args()
    run(
        read("examples/patterned.json"),
        read(args.file),
        list(map(tuple, args.point)),
        args.output,
        args.cache,
    )
