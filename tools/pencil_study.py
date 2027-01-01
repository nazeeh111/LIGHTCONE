"""Stream a two-parameter reciprocal pencil from independent full solves.

The training strengths and frequencies are chosen in advance. No held-out
port response is used to fit a pencil. Resume uses only local edge traces.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from lightcone.meter import Meter
from lightcone.pencil import PortBuilder, PortPencil
from lightcone.refinement import GRIDS
from tools.material_study import record
from tools.mesh_study import physical

# Dyadic offsets keep the original 41 frequencies out of training. The
# response is evaluated inside the support interval of 24.875 to 35.125 GHz.
POINTS = [
    (24.875, 0.265),
    (35.125, 0.305),
    (29.875, 0.225),
    (27.125, 0.384),
    (32.625, 0.18),
    (25.625, 0.15),
    (31.125, 0.35),
    (33.875, 0.42),
    (28.375, 0.09),
    (26.375, 0.32),
    (30.625, 0.08),
    (34.625, 0.15),
    (27.875, 0.30),
    (31.875, 0.26),
    (29.125, 0.415),
    (25.125, 0.38),
    (33.375, 0.12),
    (26.875, 0.1),
    (30.375, 0.415),
    (32.375, 0.385),
    (26.125, 0.245),
    (28.875, 0.22),
    (31.375, 0.149),
    (34.125, 0.285),
    (25.375, 0.28),
    (33.125, 0.315),
    (32.125, 0.095),
    (29.625, 0.115),
    (26.625, 0.445),
    (30.125, 0.31),
    (34.875, 0.425),
    (28.125, 0.445),
]


def binding(doc):
    obj = {k: doc[k] for k in ("question", "grid", "grid_parameters", "nodes", "model")}
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    ).hexdigest()


def save_trace(path, array):
    if path.exists():
        prior = np.load(path, allow_pickle=False)
        if not np.array_equal(prior, array):
            raise ValueError("conflicting field data")
    else:
        temp = path.with_suffix(".tmp")
        with temp.open("xb") as f:
            np.save(f, array, allow_pickle=False)
        temp.replace(path)
    return hashlib.sha256(array.tobytes()).hexdigest()


def pack(row, state, cost, digest):
    g, t, b, d = state
    return dict(
        ghz=g,
        strength=t,
        source=[b.real, b.imag],
        mass=[d.real, d.imag],
        measurements=row.metrics,
        checks=row.checks,
        relative=row.residual,
        iterations=row.iterations,
        cost=cost,
        trace_sha256=digest,
    )


def check_model(doc):
    if doc.get("schema") != "lightcone.pencil-study/1" or doc["binding"] != binding(doc):
        raise ValueError("incompatible model")
    model = PortPencil.read(doc["model"])
    if len(doc["nodes"]) != model.rank or doc["grid_parameters"] != list(GRIDS[doc["grid"]]):
        raise ValueError("mismatched projection")
    for row in doc["nodes"]:
        if (
            not 0 <= row["relative"] <= 2e-11
            or not all(0 <= x <= 1e-7 for x in row["checks"].values())
            or row["ghz"] != row["measurements"]["ghz"]
        ):
            raise ValueError("unresolved training point")
    return model


def run(grid, points, dest, cache):
    question = json.loads(Path("examples/patterned.json").read_text())
    if question["start_eps"] != 3.5 or question["end_eps"] != 1.0:
        raise ValueError("unsupported medium")
    spec = GRIDS[grid]
    box, mask, end = physical(dict(question, strength=1.0), spec)
    builder = PortBuilder(box, mask, end, cells_per_tile=spec[:2])
    nodes = []
    timings = []
    if dest.exists():
        existing = json.loads(dest.read_text())
        check_model(existing)
        nodes = existing["nodes"]
        timings = existing["steps"]
        if (
            existing["question"] != question
            or existing["grid"] != grid
            or len(timings) != len(nodes)
            or [(node["ghz"], node["strength"]) for node in nodes] != points[: len(nodes)]
        ):
            raise ValueError("refusing to mix two studies")
        if len(nodes) == len(points) and existing["complete"] is True:
            return existing
        for i, row in enumerate(nodes):
            arr = np.load(cache / f"edge-{i}.npy", allow_pickle=False)
            if (
                hashlib.sha256(arr.tobytes()).hexdigest() != row["trace_sha256"]
                or arr.ndim != 1
                or arr.dtype != np.complex128
            ):
                raise ValueError("incompatible trace")
            builder.samples.append(
                (row["ghz"], row["strength"], complex(*row["source"]), complex(*row["mass"]))
            )
            builder.traces.append(arr)
        if builder.finish().describe() != existing["model"]:
            raise ValueError("changed contraction on restart")
    cache.mkdir(parents=True, exist_ok=True)
    for index, (ghz, t) in enumerate(points[len(nodes) :], len(nodes)):
        meter = Meter()
        field = builder.add(ghz, t)
        cost = meter.read()
        meter.reset()
        hashed = save_trace(cache / f"edge-{index}.npy", builder.traces[-1])
        row = pack(field, builder.samples[-1], cost, hashed)
        nodes.append(row)
        del field
        model = builder.finish()
        freqs, edits = zip(*points[: len(nodes)])
        predicted = model.impedance(freqs, edits)
        actual = np.array([complex(*node["measurements"]["impedance_ohm"]) for node in nodes])
        defect = float(np.max(abs(predicted - actual)))
        timings.append(dict(rank=len(nodes), max_node_error_ohm=defect, cost=meter.read()))
        result = dict(
            schema="lightcone.pencil-study/1",
            question=question,
            grid=grid,
            grid_parameters=list(spec),
            unknowns=box.unknowns,
            nodes=nodes,
            steps=timings,
            trace_bytes=builder.traces[-1].nbytes,
            model=model.describe(),
            complete=len(nodes) == len(points),
        )
        result["binding"] = binding(result)
        check_model(result)
        record(dest, result)
        print(
            grid,
            len(nodes),
            ghz,
            t,
            "dB",
            row["measurements"]["reflection_db"],
            "defect",
            defect,
            "peak",
            cost["footprint_peak_bytes"],
            "trace",
            result["trace_bytes"],
            flush=True,
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", choices=GRIDS, default="nominal")
    p.add_argument("--count", type=int, default=24)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    args = p.parse_args()
    if not 2 <= args.count <= len(POINTS):
        p.error("expected 2 through 32 nodes")
    run(args.grid, POINTS[: args.count], args.output, args.cache)
