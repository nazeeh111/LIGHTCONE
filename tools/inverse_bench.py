"""Benchmark the fixed PDE, new readings and independent shifted forward checks."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

from lightcone import compile_inverse, solve_spectral
from lightcone.meter import Meter
from tools.verify_inverse import checked_response
from tools.verify_spectral import verify


def check(ok):
    if not ok:
        raise ArithmeticError("inverse benchmark invariant failed")


def main():
    doc = json.loads(Path("examples/identify.json").read_text())
    sample = json.loads(Path("results/meter-proof.json").read_text())
    proof = json.loads(Path("results/inverse-proof.json").read_text())
    truth = Q("173/1000")
    shifted = deepcopy(doc["world"])
    shifted["reaction"]["cosines"].append(dict(mode=doc["harmonic"], amplitude=str(truth)))
    shifted["tolerance"] = "1e-12"
    meter = verify(shifted, sample)
    check(meter["status"] == "certified")
    obs = doc["observation"]
    check(abs(Q(meter["center"]) - Q(obs["reading"])) + Q(meter["radius"]) <= Q(obs["measurement"]))
    total = Meter()
    timer = Meter()
    curve, witness, history = compile_inverse(doc)
    answer = curve.locate(obs, doc["tolerance"])
    compilation = timer.read()
    # Recheck this platform's own witness, which may have different last bits.
    timer.reset()
    header = dict(proof, steps=history, curve=curve.describe(), witness=witness, claim=answer)
    judge = checked_response(doc, header)
    certification = timer.read()
    lo, hi = map(Q, answer["interval"])
    check(answer["status"] == "certified" and lo <= truth <= hi)
    batch = 4096
    timer.reset()
    inputs = [
        dict(obs, reading=str(Q(29, 100) + Q(6 * i, 1000 * (batch - 1)))) for i in range(batch)
    ]
    preparation = timer.read()
    timer.reset()
    decisions = [curve.locate(o, doc["tolerance"]) for o in inputs]
    query = timer.read()
    timer.reset()
    for o, c in zip(inputs, decisions, strict=True):
        d = judge(o, doc["tolerance"], c)
        check(d["status"] == "certified" and d["interval"] is not None)
    audit = timer.read()
    widths = [Q(c["width"]) for c in decisions]
    tests = {}
    for name, o in [
        ("ambient_uncertainty", dict(obs, model="0.00002")),
        ("out_of_range", dict(obs, reading="0.302")),
        ("spans_edge", dict(obs, measurement="0.008")),
    ]:
        c = curve.locate(o, doc["tolerance"])
        tests[name] = judge(o, doc["tolerance"], c)
    check(
        tests["ambient_uncertainty"]["status"] == "unresolved"
        and tests["spans_edge"]["status"] == "unresolved"
        and tests["out_of_range"]["conclusion"] == "incompatible reading"
    )
    controls = []
    for t in ("-1/2", "-2/7", "0", "173/1000", "4/9", "1/2"):
        problem = deepcopy(shifted)
        problem["reaction"]["cosines"][-1]["amplitude"] = t
        timer.reset()
        fresh = solve_spectral(problem)
        single = timer.read()
        timer.reset()
        valid = verify(problem, fresh)
        independent = timer.read()
        check(valid["status"] == "certified")
        x, y = curve.at(t)
        value, radius = Q(valid["center"]), Q(valid["radius"])
        check(x <= value - radius <= value + radius <= y)
        controls.append(
            dict(
                parameter=t,
                fresh=single,
                check=independent,
                modes=len(fresh["witness"]["modes"]),
                radius=float(radius),
                difference=float(abs(value - (x + y) / 2)),
            )
        )
    output = dict(
        schema="lightcone.inverse-benchmark/1",
        source="examples/identify.json",
        scope="One run after imports. Individual process counters. Verification uses fractions. Peak memory is cumulative.",
        meter=dict(
            parameter=str(truth),
            reading=obs["reading"],
            center=float(Q(meter["center"])),
            radius=float(Q(meter["radius"])),
        ),
        modes=len(witness["modes"]),
        degree=len(witness["columns"]) - 1,
        adaptations=len(history),
        uniform_radius=float(curve.radius),
        slope_floor=float(curve.slope_floor),
        interval=[float(lo), float(hi)],
        width=float(hi - lo),
        compilation=compilation,
        certificate=certification,
        controls=controls,
        sensitivity=tests,
        batch=dict(
            count=batch,
            first=inputs[0]["reading"],
            last=inputs[-1]["reading"],
            generation=preparation,
            query=query,
            validation=audit,
            max_width=float(max(widths)),
            min_width=float(min(widths)),
        ),
        total=total.read(),
    )
    Path("results/inverse.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print({k: output[k] for k in ["degree", "modes", "interval", "batch", "total"]})


if __name__ == "__main__":
    main()
