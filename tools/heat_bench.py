"""Measure localization, exact witness checking, refinement and schedule discovery."""

import json
from pathlib import Path

import numpy as np
from verify_heat import verify

from lightcone.discovery import discover
from lightcone.heat import Heat, direct
from lightcone.meter import Meter
from lightcone.thermal import parse, read_patch, solve_heat


def run():
    doc = json.loads(Path("examples/heat.json").read_text())
    meter = Meter()
    receipt = solve_heat(doc)
    start = meter.read()
    meter.reset()
    verify(doc, receipt)
    check = meter.read()
    Path("results/heat-proof.json").write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    t = parse(doc)
    p = tuple(doc["probe"])
    d, patch = discover(t, p, doc["tolerance"], radius=8)
    if patch is None:
        raise ArithmeticError(d["trials"][-1])
    report = dict(initial=start, independent_check=check, discovery=d, variants={})
    prior = read_patch(receipt)
    # A load that does not change the global cap is safe outside support.
    # Removing all reaction is a different problem and must propagate globally.
    n = 81
    coords = np.indices((n,) * 3)
    field = ((3 * coords[0] + 5 * coords[2] - 2 * coords[1]) % 10).astype(int)
    far = t.mass.copy()
    far[1:4, 1:4, 1:4] = 20
    local = t.mass.copy()
    local[p] = 1
    for name, world in [
        ("original", t),
        ("remote", Heat(t.shape, far, t.source)),
        ("nearby", Heat(t.shape, local, t.source)),
        ("screened", Heat(t.shape, 4, field)),
        ("unscreened", Heat(t.shape, 0, field)),
    ]:
        timer = Meter()
        a, w, history = world.solve(p, 1e-5, prior=prior)
        costs = timer.read()
        timer.reset()
        ref = direct(world.mass, world.source)[p]
        full = timer.read()
        error = abs(float(a.value) - ref)
        if not a.resolved or error > float(a.radius) + 1e-10:
            raise ArithmeticError((name, error, a))
        s = dict(
            error=float(error),
            direct=float(ref),
            query=a.report(),
            steps=history,
            solve=costs,
            full=full,
        )
        if name == "unscreened":
            low = world.solve(p, 1e-5, refine=False)[0]
            assert not low.resolved
            s["without_precision_retry"] = low.report()
        report["variants"][name] = s
        print(name, a.cells, a.resolved, error, flush=True)
    Path("results/heat.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
