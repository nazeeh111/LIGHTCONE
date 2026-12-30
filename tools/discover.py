"""Escape a one-move optimum. Evaluate all pairs, then search a selected subcube."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family, measurements, pair_response, paired, sweep, variables
from lightcone.meter import Meter
from lightcone.validate import full_check


def best_rows(order, specs, scores, k=8):
    return [dict(moves=specs[i], objective=float(scores[i])) for i in order[:k]]


def run(args):
    out = Path(args.output)
    b = Board()
    ref = b.read("examples/stanford.txt")
    t = ref
    cache = Archive(args.archive)
    total = Meter()
    timer = Meter()
    band = [cache.load(g) for g in FREQUENCIES]
    initial = sum(b.solve(r, ref)[0]["objective"] for r in band)
    log = dict(initial=initial, load_and_baseline=timer.read(), workers=args.workers, rounds=[])
    n = len(variables(b))
    for step in range(args.rounds):
        timer.reset()
        specs, edits = paired(b, t)
        setup = timer.read()
        timer.reset()
        arr = np.stack([pair_response(b, t, edits, r, args.workers) for r in band], axis=1)
        timing = timer.read()
        scores = arr[:, :, 3].sum(axis=1)
        order = np.argsort(scores)
        winner = order[0]
        base = sum(b.solve(r, t)[0]["objective"] for r in band)
        trial = t
        for loc in specs[winner]:
            trial = b.flip(trial, *loc)
        # Also compare an accepted or rejected single, an adjacent pair and a distant pair.
        checks = []
        for idx in dict.fromkeys([winner, int(np.argmin(scores[:n])), n, len(specs) - 1]):
            a = t
            for loc in specs[idx]:
                a = b.flip(a, *loc)
            err = max(
                abs(b.solve(r, a)[0]["objective"] - arr[idx, j, 3]) for j, r in enumerate(band)
            )
            checks.append([int(idx), float(err)])
            if err > 1e-7:
                raise ArithmeticError(checks)
        one_round = dict(
            preparation=setup,
            measure=timing,
            start=base,
            singles=n,
            pairs=len(specs) - n,
            improving_singles=int(np.count_nonzero(scores[:n] < base - 1e-8)),
            improving_pairs=int(np.count_nonzero(scores[n:] < base - 1e-8)),
            best_single=float(np.min(scores[:n])),
            best=best_rows(order, specs, scores),
            checks=checks,
            lower_quartile=float(np.quantile(scores, 0.25)),
            median=float(np.median(scores)),
            worst=float(scores.max()),
        )
        log["rounds"].append(one_round)
        print("round", step, base, one_round["best"][0], one_round["improving_pairs"], flush=True)
        if step == 0:
            np.savez("work/pairs.npz", values=arr)
        if scores[winner] >= base - 1e-8:
            break
        t = trial
    # Use the leading changes as a measured ordering heuristic. Search every
    # assignment to the selected groups, including coupled and shared edges.
    locations = []
    for i in order:
        for loc in specs[i]:
            if loc not in locations:
                locations.append(loc)
        if len(locations) >= args.bits:
            break
    locations = locations[: args.bits]
    f = Family(b, t, locations)
    rows = []
    costs = []
    benchmark = None
    for r in band:
        timer.reset()
        M, ctrl = f.compile(r)
        setup = timer.read()
        timer.reset()
        response = f.evaluate(r, (M, ctrl))
        costs.append(dict(ghz=r["ghz"], condition=setup, tree=timer.read()))
        rows.append(response)
        print("family", r["ghz"], M.shape, len(response), costs[-1]["tree"]["wall_s"], flush=True)
        if r["ghz"] == 30.0 and args.compare:
            # Same condensed root. Independent active-submatrix LU for every assignment.
            timer.reset()
            ids = [np.flatnonzero(ctrl & code) for code in range(len(response))]
            independent = measurements(b, r["ghz"], sweep(M, ids, args.workers))
            baseline = timer.read()
            error = float(np.max(abs(response - independent)))
            if error > 1e-7:
                raise ArithmeticError(error)
            benchmark = dict(
                ghz=r["ghz"],
                fresh_subproblems=baseline,
                max_abs_difference=error,
                identical_assignments=len(ids),
            )
    data = np.stack(rows, axis=1)
    scores = data[:, :, 3].sum(axis=1)
    code = int(np.argmin(scores))
    best = f.map(code)
    np.savez("work/family.npz", values=data)
    log["family"] = dict(
        locations=locations,
        base=b.rows(t),
        initial_code=f.initial_code,
        root_edges=len(ctrl),
        dimensions=len(locations),
        leaves=len(scores),
        best_code=code,
        objective=float(scores[code]),
        base_objective=float(scores[f.initial_code]),
        improvements=int((scores < scores[f.initial_code] - 1e-8).sum()),
        costs=costs,
        comparison=benchmark,
    )
    print("best", scores[code], flush=True)
    log.update(tiles=b.rows(best), full_checks=[])
    for r in band:
        g = r["ghz"]
        check = full_check(cache.response(g, True), best, b.box)
        log["full_checks"].append(check)
    log["final"] = sum(item["measurements"]["objective"] for item in log["full_checks"])
    if abs(log["final"] - scores[code]) > 1e-7:
        raise ArithmeticError("family differs from fresh solution")
    log.update(total=total.read())
    print(log["final"], log["total"], flush=True)
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text(json.dumps(log, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--output", default="results/discovery.json")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--bits", type=int, default=12, choices=range(1, 17))
    p.add_argument("--rounds", type=int, default=3, choices=range(1, 16))
    p.add_argument("--compare", action="store_true")
    run(p.parse_args())
