"""Measure the quantum response, its event and independent verification."""

import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

import numpy as np
import scipy

from lightcone import SpinSession, first_crossing, solve_spin_family
from lightcone.meter import Meter
from tools.verify_spin import verify, verify_crossing, verify_family


def measured(f, *args):
    t = Meter()
    value = f(*args)
    return value, t.read()


def example(name):
    return json.loads(Path("examples", name + ".json").read_text())


def require(x):
    if not x:
        raise ArithmeticError("spin control failed")


def interval(claim):
    return [float(Q(x)) for x in claim["interval"]]


def main():
    doc = example("spin")
    total = Meter()
    session = SpinSession()
    r, creation = measured(session.run, doc)
    check, validation = measured(verify, doc, r)
    require(r == json.loads(Path("results/spin-proof.json").read_text()))
    w = r["witness"]
    n = w["rank"]
    naive = Q(w["moments"][n]) * (Q(doc["horizon"]) / doc["scale"]) ** (2 * n) / factorial(2 * n)
    improved = Q(check["parts"]["spectral"])
    t = np.linspace(0, float(Q(doc["horizon"])), 4097)
    points, plot = measured(session.response.sample, t)

    def certified_queries():
        return [session.response.at(Q(doc["horizon"]) * i / 4096) for i in range(4097)]

    grid, queries = measured(certified_queries)
    require(all(a <= b and b - a <= 2 * Q(doc["tolerance"]) for a, b in grid))
    estimate = max(abs(v - float((a + b) / 2)) for v, (a, b) in zip(points, grid))
    print("time series", creation, validation, queries, estimate, flush=True)
    trial = []
    for name, edit in [
        ("far field", dict(site=doc["sites"] - 1, term="Y", value=985433)),
        ("center field", dict(site=doc["probe"]["site"], term="Z", value=4)),
    ]:
        x = dict(doc, edits=[edit])
        item, cost = measured(session.run, x)
        require(item["steps"]["reused_moments"] == (name == "far field"))
        require((item["witness"] == w) == (name == "far field"))
        trial.append(
            dict(
                name=name,
                edit=edit,
                steps=item["steps"],
                time=cost,
                status=item["claim"]["status"],
                interval=interval(item["claim"]),
            )
        )
    long = session.run(dict(doc, horizon=4))
    require(long["claim"]["status"] == "unresolved")
    event = example("memory")
    answer, cross_time = measured(first_crossing, event)
    cross, event_check = measured(verify_crossing, event, answer)
    require(answer == json.loads(Path("results/first-crossing.json").read_text()))
    subjects = example("switches")
    coverage, cover_time = measured(solve_spin_family, subjects)
    verified, check_time = measured(verify_family, subjects, coverage)
    require(coverage == json.loads(Path("results/switches-proof.json").read_text()))
    # Identical physics after changing only the requested horizon. A small
    # perturbation on the central site changes the first threshold time.
    changed = dict(event, world=dict(doc, edits=[trial[1]["edit"]]))
    early = verify_crossing(changed, first_crossing(changed))
    require(Q(early["interval"][1]) < Q(cross["interval"][0]))
    result = dict(
        schema="lightcone.spin-benchmark/1",
        scope="One process after imports. Timings include witness construction. Memory peaks accumulate across stages.",
        numpy=np.__version__,
        scipy=scipy.__version__,
        sites=doc["sites"],
        source="examples/spin.json",
        order=n,
        peak_nonzero_words=max(w["words"]),
        protected=check["protected_sites"],
        horizon=doc["horizon"],
        interval=interval(check),
        uniform_radius=float(Q(check["uniform_radius"])),
        taylor_bound=float(naive),
        quadrature_bound=float(improved),
        spectral_bound_ratio=float(naive / improved),
        compile=creation,
        check=validation,
        queries=queries,
        estimated_plot=plot,
        grid_points=len(grid),
        max_plot_delta=float(estimate),
        edits=trial,
        extended=long["claim"],
        event=dict(
            compile=cross_time,
            check=event_check,
            interval=interval(cross),
            words=answer["evidence"]["witness"]["words"][-1],
            protected=cross["protected_sites"],
            order=answer["steps"][-1]["order"],
            changed=interval(early),
        ),
        family=dict(compile=cover_time, check=check_time, **verified),
        total=total.read(),
    )
    Path("results/spin.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("family", verified["representatives"], cover_time, check_time, flush=True)
    print("total", result["total"])


if __name__ == "__main__":
    main()
