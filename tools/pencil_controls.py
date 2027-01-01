"""Report withheld-frequency errors for every prescribed pencil prefix."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone.meter import Meter
from lightcone.pencil import PortPencil
from tools.pencil_study import POINTS, check_model


def read(name):
    return json.loads(Path(name).read_text())


def prefix(model, n, band=None):
    """Use only the first n streamed samples for a convergence control."""
    if type(n) is not int or not 2 <= n <= model.rank:
        raise ValueError("need at least two snapshots")
    return PortPencil(
        model.source[:n],
        model.stiffness[:n, :n],
        model.mass[:n, :n],
        model.change[:n, :n],
        model.band if band is None else band,
    )


def db(power):
    return 10 * np.log10(power)


def evaluate(doc):
    start = Meter()
    model = check_model(doc)
    grid = doc["grid"]
    question = doc["question"]
    records = read("results/robust.json")
    mesh = read("results/mesh.json")
    if (
        not doc["complete"]
        or not records["complete"]
        or question != records["question"]
        or question != mesh["question"]
        or grid not in records["checks"]
        or [(v["ghz"], v["strength"]) for v in doc["nodes"]] != POINTS[: model.rank]
    ):
        raise ValueError("incompatible study")
    center = next(r for r in mesh["rows"] if r["grid"] == grid)
    values = [(float(Q(row["strength"])), row["measurements"]) for row in records["checks"][grid]]
    values.extend(
        [(0.0, center["original"]["metrics"]), (question["strength"], center["edited"]["metrics"])]
    )
    t = np.array([s for s, _ in values])
    z = np.array([complex(*m["impedance_ohm"]) for _, m in values])
    f = question["ghz"]
    if set(np.arange(25, 35.01, 0.25)) & set(r["ghz"] for r in doc["nodes"]) or any(
        r["ghz"] == f for r in doc["nodes"]
    ):
        raise ValueError("overlap between training and withheld frequencies")
    if grid == "nominal":
        base = read("results/missed-peak.json")
        band = read("results/material-band.json")
        if (
            not band["complete"]
            or band["boxes"] != question["pattern"]
            or base["tiles"] != question["layout"]
            or band["strength"] != question["strength"]
            or len(band["rows"]) != 41
        ):
            raise ValueError("mismatched blind comparison")
        rows = sorted(band["rows"], key=lambda k: k["ghz"])
        gs = np.array([r["ghz"] for r in rows])
        if [r[0] for r in base["spectrum"]] != gs.tolist() or not np.array_equal(
            gs, np.arange(25, 35.01, 0.25)
        ):
            raise ValueError("incomplete frequencies")
        old_db = np.array([v[1] for v in base["spectrum"]])
        actual = np.array([complex(*v["new"]["impedance_ohm"]) for v in rows])
        new_db = np.array([v["new_db"] for v in rows])
    convergence = []
    for n in range(2, model.rank + 1):
        m = prefix(model, n)
        target = m.impedance(f, t)
        row = dict(
            rank=n,
            condition_mass=float(np.linalg.cond(m.mass)),
            target_ohm=float(max(abs(target - z))),
            target_power=float(
                max(abs(abs((target - 50) / (target + 50)) ** 2 - abs((z - 50) / (z + 50)) ** 2))
            ),
        )
        if grid == "nominal":
            a = m.impedance(gs, question["strength"])
            err = abs(db(abs((a - 50) / (a + 50)) ** 2) - new_db)
            j = int(np.argmax(err))
            row.update(
                edited_max_db=float(err[j]),
                edited_worst_ghz=float(gs[j]),
                edited_rms_db=float(np.mean(err**2) ** 0.5),
                edited_ohm=float(max(abs(a - actual))),
                original_max_db=float(max(abs(db(m.power(gs, 0)) - old_db))),
            )
        convergence.append(row)
    costs = [r["cost"] for r in doc["nodes"]] + [r["cost"] for r in doc["steps"]]
    total = {
        k: sum(r[k] for r in costs) if all(r[k] is not None for r in costs) else None
        for k in ("wall_s", "cpu_s", "process_energy_j")
    }
    total["peak_bytes"] = max(
        (x["footprint_peak_bytes"] for x in costs if x["footprint_peak_bytes"]), default=None
    )
    return dict(
        schema="lightcone.pencil-controls/1",
        binding=doc["binding"],
        grid=grid,
        withheld_frequencies=41 if grid == "nominal" else 0,
        withheld_at_target=len(z),
        max_field_check=max(max(r["checks"].values()) for r in doc["nodes"]),
        trace_bytes=doc["trace_bytes"],
        full_field_bytes=16 * doc["unknowns"],
        model_bytes=len(
            json.dumps(model.describe(), separators=(",", ":"), allow_nan=False).encode()
        ),
        convergence=convergence,
        training=total,
        validation=start.read(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    result = evaluate(read(args.study))
    if args.save:
        with args.save.open("x") as file:
            file.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({**result, "convergence": result["convergence"][-1]}, indent=2))


if __name__ == "__main__":
    main()
