"""Matched family sweep. All coordinates and all assignments are held fixed."""

import argparse
import json
from pathlib import Path
from statistics import median

import numpy as np
from scipy.linalg.lapack import zgesv

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family, measurements, sweep
from lightcone.meter import Meter


def lapack(M, ids):
    values = np.empty((len(ids), 2), complex)
    for i, idx in enumerate(ids):
        values[i] = M[-2:, -2]
        if idx.size:
            K = np.asfortranarray(M[np.ix_(idx, idx)])
            _, _, x, info = zgesv(K, M[idx, -2, None], overwrite_a=True, overwrite_b=True)
            if info:
                raise ArithmeticError("singular fresh subproblem")
            values[i] -= M[-2:, idx] @ x[:, 0]
    return values


def trial(b, f, r, repeats, workers):
    timer = Meter()
    M, ctrl = f.compile(r)
    cond = timer.read()
    timer.reset()
    ids = [np.flatnonzero(ctrl & code) for code in range(1 << len(f.locations))]
    indices = timer.read()
    times = {k: [] for k in ["tree", "parallel_lu", "lapack"]}
    expected = None
    worst = 0
    for rep in range(repeats):
        order = list(times)
        for method in order[rep % 3 :] + order[: rep % 3]:
            timer.reset()
            if method == "tree":
                result = f.evaluate(r, (M, ctrl))
            else:
                y = lapack(M, ids) if method == "lapack" else sweep(M, ids, workers)
                result = measurements(b, r["ghz"], y)
            times[method].append(timer.read())
            if expected is None:
                expected = result.copy()
            worst = max(worst, float(np.max(abs(expected - result))))
            if not worst < 1e-7:
                raise ArithmeticError("inconsistent branch sweep")
    summary = {
        k: {name: median([s[name] for s in obs]) for name in ("wall_s", "cpu_s")}
        for k, obs in times.items()
    }
    return dict(
        ghz=r["ghz"],
        edges=len(ctrl),
        leaves=len(ids),
        shared_root=cond,
        index_generation=indices,
        methods=times,
        medians=summary,
        max_error=worst,
    ), expected


def run(args):
    cache = Archive(args.archive)
    report = json.loads(Path(args.discovery).read_text())
    b = Board()
    a = report["family"]
    f = Family(b, b.parse(a["base"]), list(map(tuple, a["locations"])))
    log = dict(workers=args.workers, repetitions=args.repeat, band=[])
    scores = []
    for g in FREQUENCIES:
        rec, y = trial(b, f, cache.load(g), args.repeat, args.workers)
        print(g, rec["max_error"], rec["medians"], flush=True)
        log["band"].append(rec)
        scores.append(y[:, 3])
    total = np.sum(scores, axis=0)
    best, runner = np.argsort(total)[:2]
    if best != a["best_code"] or abs(total[best] - report["final"]) > 1e-7:
        raise ArithmeticError("different family minimum")
    log.update(
        best=int(best),
        score=float(total[best]),
        runner_up=int(runner),
        margin=float(total[runner] - total[best]),
    )
    small = Family(b, b.parse(a["base"]), f.locations[:2])
    log["small"], _ = trial(b, small, cache.load(30.0), 5, args.workers)
    # Ratios of sums of stage medians, excluding index generation in favour of LU.
    times = {
        name: sum(x["medians"][name]["wall_s"] for x in log["band"])
        for name in ["tree", "parallel_lu", "lapack"]
    }
    prep = sum(x["shared_root"]["wall_s"] for x in log["band"])
    best_lu = min(times["lapack"], times["parallel_lu"])
    log.update(
        totals_s=times,
        conditioning_s=prep,
        query_ratio=best_lu / times["tree"],
        with_conditioning_ratio=(best_lu + prep) / (times["tree"] + prep),
    )
    Path(args.output).write_text(json.dumps(log, indent=2, allow_nan=False) + "\n")
    print("band", times, prep, log["margin"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", default="results/family-benchmark.json")
    p.add_argument("--discovery", default="results/discovery.json")
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--workers", type=int, default=4)
    run(p.parse_args())
