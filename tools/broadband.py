"""Frequency compression benchmark with separate development and off-grid sets.

The 20 validation frequencies belong to the original atlas. Ten new Maxwell
problems form the off-grid test. A dense scan with the preselected model
makes a separate set of hypotheses, checked by new solves with field lift.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lightcone import Archive, CompiledFamily, SplitCompiler, antenna_model, predicted_reflection
from lightcone.meter import Meter
from lightcone.planner import synthesize
from lightcone.validate import full_check
from tools.band_samples import TEST_POINTS

MODELS = [(8, 0.0, 4), (11, 0.0, 2), (17, 0.0, 2), (17, 30.0, 2)]
SELECTED = MODELS[-1]


def save(path, result):
    part = path.with_suffix(".pending")
    part.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    part.replace(path)


def predict(d, program, g, A):
    return d.family.evaluate(dict(ghz=float(g)), (A, d.controls), program)


def compare(d, program, rows):
    models = []
    for order, load, stride in MODELS:
        timer = Meter()
        model = antenna_model(d, order, load, stride)
        fit = timer.read()
        timer.reset()
        tests = []
        for g, Z, ref in rows:
            t = Meter()
            M = model(g)
            y = predict(d, program, g, M)
            cost = t.read()
            a = np.sum(y[:, :2] ** 2, axis=1)
            b = np.sum(ref[:, :2] ** 2, axis=1)
            tests.append(
                dict(
                    ghz=float(g),
                    timing=cost,
                    max_relative_matrix=float(np.max(abs(M - Z)) / np.max(abs(Z))),
                    max_scaled_error=float(np.max(abs(y[:, :3] - ref[:, :3]) / [1.0, 1.0, 15.0])),
                    max_objective=float(np.max(abs(y[:, 3] - ref[:, 3]))),
                    threshold_mistakes=int(np.count_nonzero((a > 0.1) != (b > 0.1))),
                    max_absolute_db=float(np.max(abs(10 * np.log10(a / b)))),
                    max_power=float(np.max(abs(a - b))),
                )
            )
        summary = {key: max(x[key] for x in tests) for key in tests[0] if key.startswith("max_")}
        models.append(
            dict(
                training_ghz=d.frequencies[::stride].tolist(),
                nodes_ghz=model.nodes.tolist(),
                loading=load,
                supports=order,
                fit=fit,
                **summary,
                tests=tests,
                threshold_mistakes=sum(x["threshold_mistakes"] for x in tests),
                prediction_wall_s=sum(x["timing"]["wall_s"] for x in tests),
                prediction_cpu_s=sum(x["timing"]["cpu_s"] for x in tests),
                comparison=timer.read(),
            )
        )
        print(len(rows), order, load, summary, models[-1]["threshold_mistakes"], flush=True)
    return dict(
        cases=len(rows) * len(rows[0][-1]),
        frequencies_ghz=[float(r[0]) for r in rows],
        models=models,
    )


def explore(d, program, report, path):
    timer = Meter()
    model = antenna_model(d, *SELECTED)
    freq = np.linspace(25, 35, 401)
    db = []
    scores = []
    gain = []
    for i, g in enumerate(freq):
        v = predict(d, program, g, model(g))
        p = np.sum(v[:, :2] ** 2, axis=1)
        db.append(10 * np.log10(p))
        scores.append(v[:, 3])
        gain.append(v[:, 2] * (1 - p))
        if i % 50 == 0:
            print("grid", i, g, timer.read(), flush=True)
    db = np.array(db).T.copy()
    valid = db.max(axis=1) <= -10.0
    odd = np.flatnonzero(db[:, ::10].max(axis=1) <= -10.0)
    failed = odd[~valid[odd]]
    vulnerable = np.flatnonzero((db[:, ::100].max(axis=1) <= -10.0) & ~valid)
    worst = int(vulnerable[np.argmax(db[vulnerable].max(axis=1))])

    def peak(code):
        i = int(db[code].argmax())
        if not 0 < i < len(freq) - 1:
            raise ArithmeticError("expected an interior extremum")
        interval = [float(freq[i - 1]), float(freq[i + 1])]

        def slope(g):
            return predicted_reflection(d, model, code, g)["slope_per_ghz"]

        if not slope(interval[0]) > 0 > slope(interval[1]):
            raise ArithmeticError("peak not bracketed")
        root = brentq(slope, *interval, xtol=1.0e-11)
        return dict(
            code=code,
            ghz=root,
            bracket_ghz=interval,
            estimate=predicted_reflection(d, model, code, root),
        )

    mean = np.mean(scores, axis=0)
    pessimistic = np.min(gain, axis=0)
    fastest = int(np.argmin(mean))
    flat = int(np.argmax(np.where(valid, pessimistic, -np.inf)))
    report["proposals"] = dict(
        status="estimate",
        sample_count=len(freq),
        layout_frequencies=int(db.size),
        eligible=int(valid.sum()),
        coarse_passes=int(np.count_nonzero(db[:, ::100].max(axis=1) <= -10.0)),
        missed_by_5=vulnerable.tolist(),
        missed_by_41=failed.tolist(),
        worst_missed_by_5=worst,
        worst_missed_by_41=None
        if not len(failed)
        else int(failed[np.argmax(db[failed].max(axis=1))]),
        mean_winner=fastest,
        mean_score=float(mean[fastest]),
        maximin_id=flat,
        min_matched_directivity=float(pessimistic[flat]),
        cost=timer.read(),
    )
    proposal = report["proposals"]
    proposal["to_test"] = [dict(**peak(worst), reason="maximum among original five-point passes")]
    for other in sorted(failed, key=lambda i: -db[i].max()):
        proposal["to_test"].append(dict(**peak(int(other)), reason="passes all 41 samples"))
    print("test", proposal["to_test"], flush=True)
    save(path, report)


def check_extrema(d, program, report, path):
    model = antenna_model(d, *SELECTED)
    verified = report.setdefault("fresh_solves", [])
    for i, spec in enumerate(report["proposals"]["to_test"]):
        code = spec["code"]
        g = spec["ghz"]
        guess = predicted_reflection(d, model, code, g)
        if i < len(verified):
            prev = verified[i]
            if (
                prev["spec"] != spec
                or prev["full"]["relative_rhs"] >= 1e-7
                or abs(prev["predicted"]["power"] - guess["power"]) > 1.0e-8
            ):
                raise ValueError("result changed")
            continue
        t = Meter()
        compiled = SplitCompiler().compile(g, True, True)
        tiles = d.family.map(code)
        result = full_check(compiled, tiles, d.board.box)
        M, controls = d.family.compile(compiled)
        table = predict(d, program, g, M)
        if (
            not np.array_equal(controls, d.controls)
            or abs(table[code, 3] - result["measurements"]["objective"]) >= 1.0e-7
        ):
            raise ValueError("fresh peak verification failed")
        value = result["measurements"]["reflection_db"]
        verified.append(
            dict(
                spec=spec,
                tiles=d.board.rows(tiles),
                predicted=guess,
                full=result,
                violates=value > -10.0,
                db_gap=float(abs(value - guess["reflection_db"])),
                cost=t.read(),
            )
        )
        print(code, g, value, flush=True)
        save(path, report)


def test_samples(d, program, report, path, archive):
    saved = json.loads(Path("results/offgrid.json").read_text())
    if tuple(saved["points"]) != TEST_POINTS:
        raise ValueError("unexpected off-grid points")
    rows = []
    anchor_gap = 0.0
    t = Meter()
    for g, record in zip(TEST_POINTS, saved["rows"], strict=True):
        r = archive.load(g)
        if r["meta"] != record["object"]:
            raise ValueError("changed off-grid input")
        M, controls = d.family.compile(r)
        if not np.array_equal(controls, d.controls):
            raise ValueError("altered control labels")
        # Input order for reference, synthesized order for prediction.
        y = d.family.evaluate(r, (M, controls))
        ref = d.board.solve(r, d.family.map(1802))[0]
        anchor_gap = max(anchor_gap, abs(y[1802, 3] - ref["objective"]))
        rows.append((g, M, y))
    if not anchor_gap < 1.0e-7:
        raise ArithmeticError("off-grid principal solve mismatch")
    report["test_setup"] = dict(direct_gap=float(anchor_gap), time=t.read())
    report["offgrid_test"] = compare(d, program, rows)
    save(path, report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--family", type=Path, default=Path("dist/LIGHTCONE-family.npz"))
    p.add_argument("--archive", default="work/offgrid")
    p.add_argument("--output", type=Path, default=Path("results/broadband.json"))
    args = p.parse_args()
    d = CompiledFamily(args.family)
    program = synthesize(d.controls, len(d.family.locations))[0]
    sha = hashlib.sha256(args.family.read_bytes()).hexdigest()
    base = dict(family_sha256=sha, method=dict(supports=17, loading=30.0, stride=2))
    report = json.loads(args.output.read_text()) if args.output.exists() else base.copy()
    if any(report[k] != v for k, v in base.items()):
        raise ValueError("use a fresh output path for a different study")
    if "atlas_validation" not in report:
        reference = np.load("work/atlas.npy", allow_pickle=False)
        rows = [(d.frequencies[i], d.matrices[i], reference[:, i]) for i in range(1, 41, 2)]
        report["atlas_validation"] = compare(d, program, rows)
        save(args.output, report)
    if "offgrid_test" not in report:
        test_samples(d, program, report, args.output, Archive(args.archive))
    if "proposals" not in report:
        explore(d, program, report, args.output)
    check_extrema(d, program, report, args.output)


if __name__ == "__main__":
    main()
