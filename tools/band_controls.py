"""Check largest predicted reflections at unused frequencies with fresh field solves."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import Laboratory, PowerSurface
from lightcone.band import _peaks
from tools.material_study import record
from tools.pencil_study import check_model
from tools.verify_robust import check_field, digest, near, require, same


def read(name):
    return json.loads(Path(name).read_text())


def targets(surf, proof, previous, old):
    request = proof["request"]
    e = Q(request["allowance"])
    gs = np.linspace(*surf.band, 1001)
    records = []
    for name, strength in [
        ("band", Q(request["center"])),
        ("single", Q(previous["center"])),
        ("reference", old),
    ]:
        cases = []
        for d in (-e, e):
            t = strength + d
            peak, ghz = _peaks(surf, gs, float(t))[0]
            cases.append(dict(case=name, ghz=round(ghz, 8), strength=str(t), prediction=peak))
        records.extend(sorted(cases, key=lambda x: -x["prediction"]))
    return records


def consistent(rows, expected, pencil):
    require(len(rows) <= len(expected), "extra checks")
    for observed, want in zip(rows, expected):
        same(observed["case"], want["case"], "comparison")
        same(observed["strength"], want["strength"], "applied strength")
        near(observed["ghz"], want["ghz"], "peak frequency", 1e-5)
        g, t = observed["ghz"], float(Q(want["strength"]))
        near(observed["prediction"], want["prediction"], "surface response", 1e-10)
        measured = check_field(observed, g)
        near(observed["power"], measured, "field power", 1e-14)
        calculated = float(pencil.power(g, t))
        near(observed["pencil_power"], calculated, "pencil power", 1e-9)
        near(
            observed["absolute_error"],
            abs(measured - observed["pencil_power"]),
            "observed difference",
            1e-14,
        )


def run(source, surface, proof, output):
    doc = read(source)
    model = check_model(doc)
    surface_doc = read(surface)
    surf = PowerSurface.read(surface_doc)
    cert = read(proof)
    fixed = read("results/robust.json")
    q = read("examples/patterned.json")
    require(
        doc["complete"]
        and doc["question"] == fixed["question"] == q
        and surf.grid == doc["grid"]
        and doc["binding"] == cert["bindings"][surf.grid] == surf.binding
        and Q(cert["request"]["allowance"]) == Q(fixed["proof"]["allowance"]),
        "inconsistent sources",
    )
    desired = targets(surf, cert, fixed["proof"], Q(str(q["strength"])))
    base = dict(
        schema="lightcone.band-controls/1",
        grid=surf.grid,
        binding=doc["binding"],
        surface_sha256=digest(surface_doc),
        proof_sha256=digest(cert),
        single_frequency_sha256=digest(fixed["proof"]),
    )
    result = dict(**base, rows=[], complete=False)
    if output.exists():
        previous = read(output)
        same({k: previous[k] for k in base}, base, "prior decision")
        consistent(previous["rows"], desired, model)
        if previous["complete"]:
            require(len(desired) == len(previous["rows"]), "incomplete checks")
            return
        result = previous
    for case in desired[len(result["rows"]) :]:
        g, t = case["ghz"], float(Q(case["strength"]))
        if any(abs(g - node["ghz"]) < 1e-7 for node in doc["nodes"]):
            raise ValueError("training frequency")
        # A separate session discards both the preceding field and factorization.
        answer = Laboratory().run(dict(q, grid=surf.grid, ghz=g, strength=t))
        require(
            answer["status"] == "checked" and not answer["reused_air_and_metal"],
            "invalid field result",
        )
        power = abs(complex(*answer["measurements"]["s11"])) ** 2
        estimate = float(model.power(g, t))
        row = dict(
            **case,
            pencil_power=estimate,
            power=power,
            absolute_error=abs(power - estimate),
            measurements=answer["measurements"],
            checks=answer["checks"],
            relative=answer["volume_residual"],
            iterations=answer["iterations"],
            cost=answer["counters"],
        )
        result["rows"].append(row)
        consistent(result["rows"], desired, model)
        record(output, result)
        print(surf.grid, case["case"], g, t, power, row["absolute_error"], flush=True)
    result["complete"] = True
    record(output, result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument("proof", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    run(a.study, a.surface, a.proof, a.output)
