"""Independent principal factorizations for every proposal in a saved search trace."""

import argparse
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.linalg.lapack import zgesv, zsysv, zsysv_lwork

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.meter import Meter


def fresh(A, b, method):
    if method == "zsysv":
        size = int(zsysv_lwork(len(A))[0].real)
        _, _, x, info = zsysv(A, b, lwork=size, overwrite_a=True, overwrite_b=True)
    else:
        _, _, x, info = zgesv(A, b, overwrite_a=True, overwrite_b=True)
    if info:
        raise ArithmeticError(f"{method} failed, info={info}")
    return x.ravel()


def projection(r, p):
    return (r["G"], r["G"] @ p, p @ r["G"], r["L"], r["ghz"])


def evaluate(s, b, ids, method, check=False):
    G, q, v, L, g = s
    A = G[np.ix_(ids, ids)]
    z = fresh(np.asfortranarray(A), -q[ids, None], method)
    V = v @ b.port + v[ids] @ z
    F = L @ b.port + L[ids] @ z
    if check:
        residual = np.linalg.norm(A @ z + q[ids]) / np.linalg.norm(q[ids])
        if not residual < 1e-7:
            raise ArithmeticError(residual)
    return b.metrics(g, V, F)["objective"]


def run(args):
    timer = Meter()
    doc = json.loads(Path(args.input).read_text())
    b = Board()
    trial = doc["search"]
    archive = Archive(args.archive)
    rs = [archive.load(g) for g in FREQUENCIES]
    for rec, response in zip(doc["compiles"], rs):
        if any(rec["object"]["files"][tag] != response["meta"]["files"][tag] for tag in ("G", "L")):
            raise ValueError("replay requires the original response bytes")
    panel = [projection(r, b.port) for r in rs]
    mask = np.flatnonzero(b.mask(b.parse(trial["tiles"])))
    times = {}
    for name in ["zsysv", "zgesv"]:
        t = perf_counter()
        value = evaluate(panel[2], b, mask, name, True)
        times[name] = perf_counter() - t
        if abs(value - trial["final"][2]["objective"]) > 1e-7:
            raise ArithmeticError("pilot disagrees")
    method = min(times, key=times.get)
    print("pilot", times, method, flush=True)
    checkpoint = Path(args.output + ".partial")
    if checkpoint.exists():
        saved = json.loads(checkpoint.read_text())
        if saved["history"] != trial["history"] or saved["objects"] != [
            r["meta"]["files"]["G"] for r in rs
        ]:
            raise ValueError("resume inputs changed")
        log = saved["scores"]
        method = saved["method"]
        times = saved["pilot"]
        # Recheck the most recent row from scratch before extending the file.
        resume = len(log) - 1
    else:
        log = []
        resume = 0
    tiles = b.initial()
    initial = sum(evaluate(s, b, np.flatnonzero(b.mask(tiles)), method) for s in panel)
    if abs(initial - trial["initial_score"]) > 1e-7:
        raise ArithmeticError("incorrect initial score")
    best = initial
    before = timer.read()
    timer.reset()
    counts = [0, 0]
    closest = [math.inf, None]
    worst = [0, None]
    for i, (x, y, old, keep) in enumerate(trial["history"]):
        new = b.flip(tiles, x, y)
        if i >= resume:
            ids = np.flatnonzero(b.mask(new))
            value = sum(evaluate(s, b, ids, method) for s in panel)
            if i < len(log):
                if abs(value - log[i]) > 1e-7:
                    raise ArithmeticError("last solve changed, stop before retrying")
            else:
                log.append(value)
        value = log[i]
        gap = abs(old - value)
        if not gap <= 1e-7 or (value < best) != keep:
            raise ArithmeticError((i, x, y, old, value, best, keep))
        if abs(value - best) < closest[0]:
            closest = [abs(value - best), i + 1]
        if gap > worst[0]:
            worst = [gap, i + 1]
        counts[int(keep)] += 1
        if keep:
            tiles = new
            best = value
        if i >= resume and (i + 1) % 20 == 0:
            print(
                i + 1, counts, round(best, 8), worst, round(timer.read()["wall_s"], 3), flush=True
            )
            tmp = checkpoint.with_suffix(".tmp")
            tmp.write_text(
                json.dumps(
                    dict(
                        scores=log,
                        method=method,
                        history=trial["history"],
                        pilot=times,
                        objects=[r["meta"]["files"]["G"] for r in rs],
                    )
                )
            )
            tmp.replace(checkpoint)
    if b.rows(tiles) != trial["tiles"] or abs(best - trial["score"]) > 1e-7:
        raise ArithmeticError("final replay mismatch")
    out = dict(
        method=method,
        pilot=times,
        load_and_pilot=before,
        runtime=timer.read(),
        resume_from=resume,
        initial=initial,
        final=best,
        accepted=counts[1],
        rejected=counts[0],
        proposals=len(log),
        closest=closest,
        worst=worst,
        scores=log,
        frequencies=FREQUENCIES,
        matching_tiles=True,
    )
    print(out["runtime"], flush=True)
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if checkpoint.exists():
        checkpoint.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", default="work/greens")
    parser.add_argument("--input", default="results/antenna.json")
    parser.add_argument("--output", default="results/replay.json")
    run(parser.parse_args())
