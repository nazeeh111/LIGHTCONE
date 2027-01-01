"""Freeze a comparison of previously unbuilt dielectric masks, before full simulation.

Only the two single-pattern training studies and their split operators are
inputs. No solver or measurements on a selected mask enter the prediction.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from lightcone.columns import prefix
from lightcone.decision import compare_reflection
from lightcone.meter import Meter
from tools.column_study import load, unpack
from tools.verify_pair import verify
from tools.verify_robust import digest

PITCH = ("nominal", "all", "seven")


def generate(seed, groups, count):
    """Stratified masks with the same changed volume and dielectric constant."""
    large = [i for i, g in enumerate(groups) if len(g) == 4]
    small = [i for i, g in enumerate(groups) if len(g) == 2]
    if len(large) != 20 or len(small) != 8 or not 1 <= count <= 10000:
        raise ValueError("expected the 28 training orbits")
    result = []
    for i in range(count):

        def order(k, i=i):
            return hashlib.sha256(f"{seed}/{i}/{k}".encode()).digest()

        removed = sorted(sorted(large, key=order)[:10] + sorted(small, key=order)[:4])
        result.append(tuple(removed))
    if len(set(result)) != len(result):
        raise ValueError("duplicate randomized proposal")
    return result


def predict(model, masks, ghz, strength):
    """A single frequency, many topologies. All new shape responses are estimates."""
    p = model.source
    marked = np.array([model.indicator(mask) for mask in masks])
    columns = model.operators.reshape(len(model.groups), -1)
    D = (marked @ columns).reshape(-1, p.rank, p.rank)
    x = ghz / 30
    A = p.stiffness - x * x * (p.mass + strength * D)
    b = np.broadcast_to(p.source, (len(D), p.rank))
    y = np.linalg.solve(A, b[..., None])[..., 0]
    if np.max(abs((A @ y[..., None])[..., 0] - b)) > 1e-8 * np.linalg.norm(p.source):
        raise ArithmeticError("unresolved ranking screen")
    z = x * (y @ p.source)
    s = (z - 50) / (z + 50)
    if not np.isfinite(s).all() or np.max(abs(s)) >= 1:
        raise ArithmeticError("invalid scattering response")
    return s


def extrapolate(a, b, order):
    # Use a hypothetical leading 1/pitch**order error in complex reflection.
    alpha = (5 ** (-order) - 7 ** (-order)) / (3 ** (-order) - 5 ** (-order))
    return b + alpha * (b - a)


def select(predictions):
    """Two random controls and six deliberately stressful comparisons."""
    s = np.abs(predictions) ** 2
    a, b = np.triu_indices(s.shape[1], 1)
    g = s[:, b] - s[:, a]
    score = np.min(abs(g), axis=0)
    flips = g[0] * g[1] < 0
    stable = g[0] * g[1] > 0
    used = {0, 1, 2, 3}
    result = [("control", 0, 1), ("control", 2, 3)]
    for label, qualifies, priority in [
        ("reversal", flips, -score),
        ("retained", stable, -score),
        ("near tie", stable, abs(g[1])),
    ]:
        count = 0
        for k in np.argsort(priority, kind="stable"):
            if qualifies[k] and a[k] not in used and b[k] not in used:
                i, j = int(a[k]), int(b[k])
                used.update([i, j])
                result.append((label, i, j))
                count += 1
                if count == 2:
                    break
        if count != 2:
            raise ArithmeticError("insufficient candidates in " + label)
    return result


def estimate(cases, i, j, extra=None):
    """The floors and inflation rule are hypotheses to test, not error theorems."""
    pts = cases[:, [i, j]]
    if extra is not None:
        pts = np.vstack([extra[[i, j]], pts])
    mean = np.mean(pts, axis=1)
    half = (pts[:, 1] - pts[:, 0]) / 2
    common = 0.006 + np.max(abs(mean[:-1] - mean[-1]))
    diff = 0.0015 + 0.10 * abs(half[-1]) + np.max(abs(half[:-1] - half[-1]))
    # Round up to 0.000001 in absolute complex amplitude.
    pair = compare_reflection(
        complex(pts[-1, 0]),
        complex(pts[-1, 1]),
        shared=f"{np.ceil(common * 1e6) / 1e6:.6f}",
        differential=f"{np.ceil(diff * 1e6) / 1e6:.6f}",
    )
    verify(pair)
    return pair


def forecast(inputs, *, seed="LIGHTCONE-first-transfer", ghz=25.46, strength=0.58, count=512):
    timer = Meter()
    studies = [load(a) for a, b in inputs]
    records = [load(b) for a, b in inputs]
    question = studies[0]["question"]
    if (
        [s["grid"] for s in studies] != list(PITCH[:2])
        or studies[1]["question"] != question
        or any(x["ghz"] == ghz for s in studies for x in s["nodes"])
        or not 25 <= ghz <= 35
        or not 0 < strength < 1
    ):
        raise ValueError("incompatible training studies or test conditions")
    models = [unpack(a, b) for a, b in zip(studies, records, strict=True)]
    if models[0].groups != models[1].groups or any(p.source.rank != 24 for p in models):
        raise ValueError("mismatched projection spaces")
    masks = generate(seed, models[0].groups, count)
    loading = timer.read()
    timer.reset()
    a, b = [
        np.stack([predict(prefix(m, k), masks, ghz, strength) for k in [16, 20, 24]])
        for m in models
    ]
    c = extrapolate(a, b, 1)
    alternative = extrapolate(a[-1], b[-1], 2)
    choices = select(np.stack([a[-1], b[-1], c[-1]]))

    def design(i):
        marked = models[0].mask((21, 21), masks[i])
        rows = ["".join("x" if x else "." for x in row) for row in marked[::-1]]
        return dict(index=i, removed=list(masks[i]), pattern=rows)

    tests = []
    for label, i, j in choices:
        answers = [estimate(a, i, j), estimate(b, i, j), estimate(c, i, j, alternative)]

        def decision(k, key, answers=answers):
            left, right = answers[0][key], answers[k][key]
            if "unresolved" in (left, right) or "tie" in (left, right):
                return "unresolved"
            return "reverses" if left != right else "retains"

        tests.append(
            dict(
                selection=label,
                left=design(i),
                right=design(j),
                forecasts=dict(zip(PITCH, answers)),
                raw=[decision(k, "smaller") for k in (1, 2)],
                call=[decision(k, "decision") for k in (1, 2)],
            )
        )
    plan = dict(
        schema="lightcone.blind-pairs/1",
        scope="prospective simulation of equal-volume unseen material layouts on one known conductor",
        seed=seed,
        candidates=count,
        training=[r["digest"] for r in records],
        ranks=[16, 20, 24],
        input={
            k: v for k, v in dict(question, ghz=ghz, strength=strength).items() if k != "pattern"
        },
        grids=dict(nominal=[3, 3, 25, 0], all=[5, 5, 41, 0], seven=[7, 7, 57, 0]),
        criterion="smaller reflected power at the requested frequency",
        extrapolation="first order in reciprocal pitch on complex S11",
        tests=tests,
    )
    return dict(**plan, binding=digest(plan), cost=dict(load=loading, screen=timer.read()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path)
    p.add_argument("--frequency", type=float, default=25.46)
    p.add_argument("--strength", type=float, default=0.58)
    args = p.parse_args()
    if args.output and args.output.exists():
        p.error("choose an unused prediction file")
    result = forecast(
        [
            ("results/pencil.json", "results/columns.json"),
            ("results/pencil-all.json", "results/columns-all.json"),
        ],
        ghz=args.frequency,
        strength=args.strength,
    )
    for row in result["tests"]:
        print(
            row["selection"], row["left"]["index"], row["right"]["index"], row["raw"], row["call"]
        )
    print(result["binding"], result["cost"])
    if args.output:
        with args.output.open("x") as f:
            f.write(json.dumps(result, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
