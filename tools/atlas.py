"""Adaptive branch compilation and a held-out approximation study on 167,936 results."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family
from lightcone.meter import Meter
from lightcone.planner import estimate, synthesize


def decision(data, ids):
    obj = data[:, ids, 3].mean(axis=1)
    winner = int(obj.argmin())
    p = np.sum(data[:, ids, :2] ** 2, axis=-1)
    gain = data[:, ids, 2] * (1 - p)
    valid = p.max(axis=1) <= 0.1
    if not valid.any():
        raise ArithmeticError("no tested layout meets the sample constraint")
    robust = int(np.where(valid, gain.min(1), -np.inf).argmax())
    return dict(
        best_mean_id=winner,
        mean_cost=float(obj[winner]),
        eligible=int(valid.sum()),
        maximin_id=robust,
        min_matched_directivity=float(gain[robust].min()),
    )


def describe(data, code, index):
    a = data[code, index]
    mag = np.sum(a[:, :2] ** 2, axis=1)
    return dict(
        id=code,
        points=len(mag),
        mean_cost=float(a[:, 3].mean()),
        worst_db=float(10 * np.log10(mag.max())),
        minimum_directivity=float(a[:, 2].min()),
        min_matched_directivity=float(np.min(a[:, 2] * (1 - mag))),
    )


def learn(data):
    """Greedy experimental design learned on training geometries only."""
    rng = np.random.default_rng(361)
    ids = rng.permutation(len(data))
    train, test = ids[:128], ids[128:]
    anchors = [0, 10, 20, 30, 40]
    # Real and imaginary reflection and linear D divided by its target.
    y = data[:, :, :3] / [1.0, 1.0, 15.0]
    fits = []
    for size in range(5, 14):
        X = y[:, anchors].reshape(len(data), -1)
        X = np.column_stack([np.ones(len(X)), X])
        Y = y[train].reshape(len(train), -1)
        # Ridge stabilized least squares, no held-out geometry in the fit.
        W = np.linalg.solve(X[train].T @ X[train] + np.eye(X.shape[1]) * 1.0e-9, X[train].T @ Y)
        pred = (X @ W).reshape(y.shape)
        pred[:, anchors] = y[:, anchors]
        loss = np.max(abs(pred - y), axis=2)
        rms = np.sqrt((loss[train] ** 2).mean(0))
        next_idx = int(np.argmax(rms))
        estimate = (
            200 * np.sum(pred[test, :, :2] ** 2, axis=-1) + 225 * (1 - pred[test, :, 2]) ** 2
        ).mean(1)
        actual = data[test, :, 3].mean(1)
        shortlist = np.argsort(estimate)[:16]
        opt = int(np.argmin(actual))
        fits.append(
            dict(
                anchors=[25 + i * 0.25 for i in anchors],
                assayed=size,
                median_max_error=float(np.median(loss[test].max(1))),
                maximum_error=float(loss[test].max()),
                rms_entry=float(np.sqrt(np.mean((pred[test] - y[test]) ** 2))),
                mean_cost_error=float(np.mean(abs(estimate - actual))),
                top16_contains_best=bool(opt in shortlist),
                winner_regret=float(actual[estimate.argmin()] - actual[opt]),
                checked_shortlist_regret=float(actual[shortlist].min() - actual[opt]),
            )
        )
        anchors.append(next_idx)
    return dict(train_count=len(train), test_count=len(test), seed=361, steps=fits)


def tensor_trial(data, rtol):
    """Sequential SVD of a 12-bit response table. Record actual bytes and max error."""
    a = data[:, :, :3] / [1.0, 1.0, 15.0]
    core = a.reshape([2] * 12 + [41, 3])
    budget = (rtol * np.linalg.norm(a)) ** 2 / 12
    ranks = []
    size = 0
    recon = None
    left = 1
    for _ in range(12):
        U, s, V = np.linalg.svd(core.reshape(2 * left, -1), full_matrices=False)
        discard = np.cumsum(s[::-1] ** 2)
        rank = max(1, len(s) - int(np.count_nonzero(discard <= budget)))
        block = U[:, :rank].reshape(left, 2, rank)
        core = s[:rank, None] * V[:rank]
        size += block.nbytes
        ranks.append(rank)
        recon = block[0] if recon is None else np.tensordot(recon, block, axes=1)
        left = rank
    size += core.nbytes
    approximation = (recon.reshape(len(a), left) @ core).reshape(a.shape)
    return dict(
        relative_target=rtol,
        ranks=ranks,
        raw_bytes=a.nbytes,
        compressed_bytes=size,
        measured_relative=float(np.linalg.norm(approximation - a) / np.linalg.norm(a)),
        max_scaled_error=float(np.max(abs(approximation - a))),
    )


def run(args):
    total = Meter()
    b = Board()
    d = json.loads(Path("results/discovery.json").read_text())["family"]
    f = Family(b, b.parse(d["base"]), list(map(tuple, d["locations"])))
    spectrum = json.loads(Path("results/spectrum.json").read_text())["rows"]
    if len(spectrum) != 41:
        raise ValueError("finish the frequency experiment first")
    controls = f.bits[f.bits > 0]
    # Propose programs from different analytic cost models. Fit a plan by
    # timing them on one frequency. Require agreement against direct LU data
    # before selecting it. Subsequent frequencies are unobserved by tuning.
    start = Meter()
    size = len(f.locations)
    original = estimate(controls, size)
    programs = [None]
    hypotheses = [dict(source="input order", symbolic_cost=original)]
    for w in [0.0, 32.0]:
        policy, cost = synthesize(controls, size, w)
        if estimate(controls, size, policy, w) != cost:
            raise ArithmeticError("independent count differs")
        if any(np.array_equal(p, policy) for p in programs):
            continue
        programs.append(policy)
        hypotheses.append(
            dict(
                source="conditional", copy_weight=w, symbolic_cost=estimate(controls, size, policy)
            )
        )
    log = dict(synthesis=start.read(), hypotheses=hypotheses)
    training = Meter()
    r0 = Archive(args.archive).load(30.0)
    base = f.compile(r0)
    reference = f.evaluate(r0, base)
    for h, p in zip(hypotheses, programs):
        tm = Meter()
        candidate = f.evaluate(r0, base, p)
        h.update(timing=tm.read(), gap=float(abs(candidate - reference).max()))
        if h["gap"] >= 1e-7:
            raise ArithmeticError("program rejected")
    # Process CPU is less sensitive to other jobs on this fanless machine.
    selection = int(np.argmin([h["timing"]["cpu_s"] for h in hypotheses]))
    policy = programs[selection]
    log.update(selected=selection, tuning=training.read(), checks=[])
    response = []
    uncompiled = 0
    for index, x in enumerate(spectrum):
        t = Meter()
        g = x["ghz"]
        r = Archive(args.archive if g in FREQUENCIES else args.spectral).load(g)
        if r["meta"]["key"] != x["key"]:
            raise ArithmeticError("spectral grid changed")
        compiled = f.compile(r)
        setup = t.read()
        t.reset()
        y = f.evaluate(r, compiled, policy)
        solve = t.read()
        t.reset()
        check = f.evaluate(r, compiled)
        verify = t.read()
        diff = float(abs(y - check).max())
        v = x["challenger"]
        gap = float(np.max(abs(y[d["best_code"]] - [*v["s11"], v["directivity"], v["objective"]])))
        if not (max(diff, gap) < 1e-7):
            raise ArithmeticError(("mismatched band", g, diff, gap))
        if g not in FREQUENCIES:
            uncompiled += r["meta"]["with_io_s"]
        response.append(y)
        log["checks"].append(
            dict(ghz=g, gap=diff, anchor_error=gap, setup=setup, planned=solve, input_order=verify)
        )
        print(g, solve["cpu_s"], verify["cpu_s"], diff, flush=True)
        del r, compiled
    data = np.stack(response, axis=1)
    np.save("work/atlas.npy", data, allow_pickle=False)
    log["precompute_additional_wall_s"] = uncompiled
    log["dimensions"] = data.shape
    coarse = np.arange(0, 41, 10)
    even = np.arange(0, 41, 2)
    odd = np.arange(1, 41, 2)
    log["coarse"] = decision(data, coarse)
    log["mid"] = decision(data, even)
    log["all"] = decision(data, np.arange(41))
    log["validation"] = {}
    for key in ["coarse", "mid", "all"]:
        for selector in ["best_mean_id", "maximin_id"]:
            code = log[key][selector]
            log["validation"][key + "_" + selector] = describe(data, code, odd)
    code = log["all"]["maximin_id"]
    log["maximin_layout"] = b.rows(f.map(code))
    log["maximin_all_samples"] = data[code].tolist()
    log["direct_checks"] = []
    for g in [25.0, 26.5, 30.0, 31.25, 35.0]:
        r = Archive(args.archive if g in FREQUENCIES else args.spectral).load(g)
        m = b.solve(r, f.map(code))[0]
        gap = float(abs(m["objective"] - data[code, int(round((g - 25) * 4)), 3]))
        if gap >= 1e-7:
            raise ArithmeticError("maximin layout check failed")
        log["direct_checks"].append(dict(ghz=g, absolute_error=gap))
    t = Meter()
    log["learned"] = learn(data)
    log["learned"]["cost"] = t.read()
    t.reset()
    log["tensor_train"] = [tensor_trial(data, tol) for tol in (0.01, 0.0001)]
    log["tensor_train_cost"] = t.read()
    log["total"] = total.read()
    print(log["all"], log["tensor_train"], flush=True)
    Path(args.output).write_text(json.dumps(log, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--spectral", default="work/spectral")
    p.add_argument("--output", default="results/atlas.json")
    run(p.parse_args())
