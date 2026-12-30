"""Certify an implicit Dirichlet benchmark and compare with materialized smaller worlds."""

import copy
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from lightcone.lattice import Lattice, solve_lattice
from lightcone.meter import Meter
from tools.verify_lattice import verify


def small_reference(doc, rng):
    shape = tuple(doc["shape"])
    a = np.zeros(shape)
    b = np.zeros(shape)
    for v in doc["sources"]:
        b[tuple(v["at"])] += v["value"]
    for v in doc["sinks"]:
        a[tuple(v["at"])] += v["value"]
    for row in doc["passive_zones"]:
        zone = tuple(slice(i, j) for i, j in zip(row["lo"], row["hi"]))
        a[zone] += rng.integers(0, 200, size=a[zone].shape)

    def D(n):
        return sparse.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n))

    K = sparse.kronsum(D(shape[2]), sparse.kronsum(D(shape[1]), D(shape[0])))
    K = (K + sparse.diags(a.ravel())).tocsc()
    u = spsolve(K, b.ravel())
    residual = np.max(abs(K @ u - b.ravel()))
    return float(u.reshape(shape)[tuple(doc["probe"])]), float(residual)


def materialized(world):
    rng = np.random.default_rng(673)
    for k in range(6):
        doc = copy.deepcopy(world)
        doc["shape"] = [15 + k, 17, 14]
        doc["tolerance"] = "1/100000000"
        doc["probe"] = [7, 7, 1]
        for tag in ("sources", "sinks"):
            for term in doc[tag]:
                term["at"][:2] = [v - 499993 for v in term["at"][:2]]
        doc["passive_zones"] = [dict(lo=[12, 0, 0], hi=[15 + k, 17, 13])]
        if k % 2 == 0:
            doc["sources"][0]["value"] = -3
        if k == 4:
            # An unknown nonnegative loss overlaps a known sink and the probe.
            doc["passive_zones"][0]["lo"] = [7, 6, 0]
        if k == 5:
            doc["sinks"][1]["value"] = 2**20
        t = Meter()
        ref, res = small_reference(doc, rng)
        cost = t.read()
        receipt = solve_lattice(doc)
        c = verify(doc, receipt)
        value, radius = float(Q(c["center"])), float(Q(c["radius"]))
        if res > 1.0e-9 or abs(value - ref) > radius:
            raise ArithmeticError("inconsistent materialized reference")
        yield dict(
            shape=doc["shape"],
            direct=ref,
            residual=res,
            cost=cost,
            value=value,
            error=abs(value - ref),
            radius=radius,
            status=c["status"],
        )


def main():
    w = json.loads(Path("examples/bulk.json").read_text())
    m = Meter()
    receipt = solve_lattice(w)
    cold = m.read()
    m.reset()
    checked = verify(w, receipt)
    verify_time = m.read()
    if checked["status"] != "certified" or receipt != json.loads(
        Path("results/bulk-proof.json").read_text()
    ):
        raise ValueError("rebuild results/bulk-proof.json first")
    print("verified", cold, verify_time, flush=True)
    lattice = Lattice.parse(w)
    reference = list(materialized(w))
    tests = {}
    for name, low in [
        ("far", 850000),
        ("slightly_closer", 700000),
        ("near", 500012),
        ("over_probe", 500000),
    ]:
        variant = copy.deepcopy(w)
        variant["passive_zones"][0]["lo"][0] = low
        record = solve_lattice(variant)
        claim = verify(variant, record)
        tests[name] = dict(
            first_x=low,
            status=claim["status"],
            center=float(Q(claim["center"])),
            radius=float(Q(claim["radius"])),
            faces=record["witness"]["faces"],
        )
    report = dict(
        cold_solve=cold,
        independent=verify_time,
        center=float(Q(checked["center"])),
        radius=float(Q(checked["radius"])),
        unknowns=receipt["grid_points"],
        parts={k: float(Q(v)) for k, v in checked["parts"].items()},
        materialized=reference,
        zones=tests,
    )
    print("zone tests", tests, flush=True)
    # A grid of 64 x 64 passive coefficients. Reuse the image program,
    # then re-establish the exact certificate for each new trial vector.
    from dataclasses import replace

    counts = []
    ranked = []
    coord = tuple(lattice.sinks)
    faces = receipt["witness"]["faces"]
    m.reset()
    for i in range(1, 65):
        for j in range(1, 65):
            v = replace(lattice, sinks=dict(zip(coord, (i, j))))
            trial = v.propose(faces)
            claim = v.check(faces, trial)
            r = Q(claim["radius"])
            counts.append(float(r))
            ranked.append((Q(claim["center"]), r, i, j, trial))
    timing = m.read()
    ranked.sort()
    value, r, a, b, nums = ranked[0]
    gap = min(q - rad for q, rad, *_ in ranked[1:]) - (value + r)
    winner = copy.deepcopy(w)
    for term, strength in zip(winner["sinks"], [a, b]):
        term["value"] = strength
    audit = solve_lattice(winner)
    if verify(winner, audit)["center"] != str(value):
        raise ArithmeticError("winner changed")
    report["sweep"] = dict(
        count=len(ranked),
        certified=sum(x[1] <= lattice.tolerance for x in ranked),
        radius_max=max(counts),
        minimum=float(value),
        sink_strength=[a, b],
        gap_lower=float(gap),
        exact_comparison=str(gap),
        strictly_separated=gap > 0,
        resources=timing,
    )
    print("sweep", report["sweep"], flush=True)
    Path("results/bulk.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
