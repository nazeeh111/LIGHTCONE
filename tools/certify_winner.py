"""Short-circuit a finite ranking proof. Untrusted proposals select order only."""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from certify_family import (
    bounds,
    check_port,
    condition,
    controls,
    geometry,
    leaf,
    load,
    verified_rows,
)

from lightcone.meter import Meter


def run(args):
    full_timer = Meter()
    data = json.loads(Path(args.record).read_text())
    candidate = json.loads(Path(args.discovery).read_text())
    family = candidate["family"]
    winner = family["best_code"]
    if type(winner) is not int or not 0 <= winner < 4096:
        raise ValueError("invalid winner")
    records, rows = verified_rows(data, candidate)
    plan = controls(family["base"], family["locations"])
    fixed, optional, u, p, masks = plan
    actual = sorted(fixed + [idx for idx, m in zip(optional, masks) if m & winner])
    if actual != geometry(candidate["tiles"])[0]:
        raise ValueError("assignment mismatch")
    # These stored scores may be stale or arbitrarily inaccurate. No proof
    # decision uses their magnitudes. Every order is a complete permutation.
    script = Path(args.scores).read_text()
    if not script.startswith("window.LC_DATA="):
        raise ValueError("expected lab data")
    v = np.array(json.loads(script.split("=", 1)[1].strip().removesuffix(";"))["family"]["values"])
    if v.shape != (4096, 5, 3):
        raise ValueError("wrong hint shape")
    proposed = 200 * (v[:, :, 0] ** 2 + v[:, :, 1] ** 2) + (15 - v[:, :, 2]) ** 2
    order = np.argsort(-proposed, axis=1)
    operators = []
    diagnostics = []
    goal = []
    for r, row in zip(records, rows, strict=True):
        g = r["ghz"]
        M, rad, meta = condition(*load(Path(args.archive), r), plan)
        operators.append((M, rad, g))
        diagnostics.append(meta)
        test, _ = leaf(M, rad, np.flatnonzero(masks & winner), p, g)
        if not test[0] - 1e-8 <= row["objective"] <= test[1] + 1e-8:
            raise ValueError("winner does not match the reported score")
        goal.append(test)
    interval = bounds([sum(Q(x[j]) for x in goal) for j in range(2)])
    threshold = Q(interval[1])
    print("winner", winner, interval, flush=True)
    checks = []
    used = 5
    count = [0] * 6
    for code in range(4096):
        if code == winner:
            continue
        active = np.flatnonzero(masks & code)
        lower = Q(0)
        prefix = 0
        for i in order[code]:
            M, rad, g = operators[i]
            test, d = leaf(M, rad, active, p, g)
            lower += max(Q(0), Q(test[0]))
            prefix += 1
            if lower > threshold:
                break
        if lower <= threshold:
            raise ArithmeticError(f"ranking unresolved for layout {code}")
        checks.append([code, bounds((lower, lower))[0], order[code, :prefix].tolist()])
        used += prefix
        count[prefix] += 1
        if code % 512 == 0:
            print(code, used, flush=True)
    nearest = min(x[1] for x in checks)
    margin = math.nextafter(nearest - interval[1], -math.inf)
    if not margin > 0:
        raise ArithmeticError("separation lost to rounding")
    report = dict(
        port=check_port(data),
        operator_files=[{k: r["files"][k] for k in ("G", "L")} for r in records],
        scope="Strictly best of 4,096 assignments for stored binary64 operators",
        candidate=winner,
        candidate_interval=interval,
        base=family["base"],
        locations=family["locations"],
        guaranteed_separation=margin,
        terms=used,
        available=4096 * 5,
        by_length=count,
        counters=full_timer.read(),
        condition=diagnostics,
        checks=checks,
    )
    Path(args.output).write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    print(report["counters"], used, margin, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", default="results/antenna.json")
    p.add_argument("--discovery", default="results/discovery.json")
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--scores", default="lightcone/web/data.js")
    p.add_argument("--output", default="results/winner-certificate.json")
    run(p.parse_args())
