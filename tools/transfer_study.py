"""Pre-register a correction learned from just the first completed seven-cell field."""

import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from lightcone.calibration import calibrate, guard, transfer
from lightcone.columns import prefix
from lightcone.decision import compare_reflection
from lightcone.meter import Meter
from tools.blind_pairs import extrapolate, generate, predict
from tools.column_study import unpack
from tools.score_pairs import read, validate
from tools.verify_robust import check_field, digest, require

METHODS = ("first_order", "second_order", "translation", "secant", "disk")


def coordinates(z):
    return [float(z.real), float(z.imag)]


def initial(plan, anchor):
    validate(plan)
    need = {k: v for k, v in anchor.items() if k != "binding"}
    require(
        digest(need) == anchor["binding"]
        and anchor["prediction"] == plan["binding"]
        and anchor["grid"] == "seven"
        and len(anchor["rows"]) == 1,
        "unbound anchor",
    )
    case = plan["tests"][0]
    first = anchor["rows"][0]
    require(
        first["index"] == case["left"]["index"] == 0
        and first["question_sha256"]
        == digest(dict(plan["input"], grid="seven", pattern=case["left"]["pattern"])),
        "wrong calibration case",
    )
    check_field(first, plan["input"]["ghz"])
    p = case["forecasts"]
    x, y = (complex(*(float(F(v)) for v in p[k]["left"])) for k in ("nominal", "all"))
    return x, y, complex(*first["measurements"]["s11"])


def method(x, y, triple):
    a, b, c = triple
    ratio = calibrate(a, b, c)
    p = transfer(x, y, ratio)
    old = extrapolate(x, y, 1)
    second = extrapolate(x, y, 2)
    translated = old + (c - extrapolate(a, b, 1))
    linear = y + (y - x) * (c - b) / (b - a)
    return dict(first_order=old, second_order=second, translation=translated, secant=linear, disk=p)


def row(x, y, triple, index):
    values = method(x[-1], y[-1], triple)
    references = [values[k] for k in ("second_order", "translation", "secant")]
    references.extend(
        transfer(coarse, middle, calibrate(*triple))
        for coarse, middle in zip(x[:-1], y[:-1], strict=True)
    )
    # The fixed floor is a hypothesis. Evaluate containment, even on correct calls.
    radius = math.ceil(1e6 * (0.004 + max(abs(v - values["disk"]) for v in references)))
    return dict(
        index=index,
        nominal=coordinates(x[-1]),
        middle=coordinates(y[-1]),
        estimates={k: coordinates(v) for k, v in values.items()},
        radius_millionths=radius,
        decision=guard(values["disk"], F(radius, 10**6)),
    )


def retest(masks, models, ghz, strength, triple, ids):
    x, y = [
        np.stack([predict(prefix(m, rank), masks, ghz, strength) for rank in (16, 20, 24)])
        for m in models
    ]
    return [row(x[:, j], y[:, j], triple, index) for j, index in enumerate(ids)]


def fresh(models, plan, triple):
    strength = 0.63
    q = dict(plan["input"], strength=strength)
    seed = "LIGHTCONE-new-coupons-02"
    candidates = generate(seed, models[0].groups, 512)
    old = {tuple(t[k]["removed"]) for t in plan["tests"] for k in ("left", "right")}
    require(not set(candidates) & old, "a new geometry coincides with an existing test")
    rows = retest(candidates, models, q["ghz"], strength, triple, range(len(candidates)))
    m = np.array([abs(complex(*r["estimates"]["disk"])) for r in rows])
    p = np.array([abs(complex(*r["estimates"]["first_order"])) for r in rows])
    c = np.array([abs(complex(*r["nominal"])) for r in rows])
    # Ask for a large change in preference, then stress the -10 dB cutoff.
    a, b = np.triu_indices(len(rows), 1)
    old_order = c[b] - c[a]
    new_order = m[b] - m[a]
    score = np.minimum(abs(old_order), abs(new_order))
    score[old_order * new_order >= 0] = -1
    i = int(np.argmax(score))
    require(score[i] > 0, "no reversal")
    ids = [int(a[i]), int(b[i])]
    disagreement = np.minimum(p - math.sqrt(0.1), math.sqrt(0.1) - m)
    disagreement[ids] = -1
    j = int(np.argmax(disagreement))
    require(disagreement[j] > 0, "no predicted change of specification")
    ids.append(j)
    ids.append(max((k for k in range(len(m)) if k not in ids), key=m.__getitem__))
    record = []
    for k in ids:
        mask = models[0].mask((21, 21), candidates[k])
        pattern = ["".join("x" if v else "." for v in line) for line in mask[::-1]]
        record.append(dict(**rows[k], removed=list(candidates[k]), pattern=pattern))
    i, j = record[:2]
    left, right = map(lambda r: complex(*r["estimates"]["disk"]), (i, j))
    # Individual amplitude disks give a guaranteed joint envelope of this size.
    size = F(i["radius_millionths"] + j["radius_millionths"], 2 * 10**6)
    claim = compare_reflection(left, right, shared=size, differential=size)
    return dict(seed=seed, candidates=len(rows), input=q, layouts=record, pair=claim)


def build(plan, anchor):
    timer = Meter()
    triple = initial(plan, anchor)
    docs = [read(f"results/pencil{s}.json") for s in ("", "-all")]
    tables = [read(f"results/columns{s}.json") for s in ("", "-all")]
    models = [unpack(d, t) for d, t in zip(docs, tables, strict=True)]
    require([t["digest"] for t in tables] == plan["training"], "other columns")
    ids = [t[side]["index"] for t in plan["tests"] for side in ("left", "right")][1:]
    masks = [tuple(t[side]["removed"]) for t in plan["tests"] for side in ("left", "right")][1:]
    rows = retest(masks, models, plan["input"]["ghz"], plan["input"]["strength"], triple, ids)
    for r in rows:
        frozen = next(
            t["forecasts"]["seven"][side]
            for t in plan["tests"]
            for side in ("left", "right")
            if t[side]["index"] == r["index"]
        )
        require(
            abs(
                complex(*r["estimates"]["first_order"])
                - complex(*map(lambda x: float(F(x)), frozen))
            )
            < 1e-9,
            "old forecast was not recovered",
        )
    new = fresh(models, plan, triple)
    doc = dict(
        schema="lightcone.mesh-transfer/1",
        original=plan["binding"],
        anchor=anchor["binding"],
        ratio=coordinates(calibrate(*triple)),
        test=rows,
        fresh=new,
    )
    return dict(**doc, binding=digest(doc), cost=timer.read())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("refusing to replace a preregistration")
    data = build(read("results/pairs.json"), read("results/transfer-anchor.json"))
    print("calibration", data["ratio"], data["binding"])
    for r in data["test"] + data["fresh"]["layouts"]:
        print(
            r["index"],
            r["decision"],
            *[round(20 * math.log10(abs(complex(*v))), 4) for v in r["estimates"].values()],
        )
    with args.save.open("x") as f:
        f.write(json.dumps(data, indent=2, allow_nan=False) + "\n")
