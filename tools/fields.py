"""Lift sampled fields, validate the feed normalization, and emit local laboratory data."""

import argparse
import json
from pathlib import Path

import numpy as np

from lightcone.antenna import Board
from lightcone.box import Box, Compiler
from lightcone.check_maxwell import check, sparse_reference
from lightcone.compile import Archive
from lightcone.lift import currents, lift
from lightcone.validate import full_check
from lightcone.visual import feed_residual, sample_volume


def oracle():
    reports = []
    for cells, pad, pml, eps, ground, parity in [
        ((3, 3, 3), (3, 3, 3), 1, 3.5, True, (-1, 1, 0)),
        ((5, 3, 3), (3, 3, 3), 1, 2.2, False, (0, 0, 0)),
        ((5, 5, 3), (4, 4, 4), 2, 4.1, True, (1, -1, 0)),
    ]:
        box = Box(cells, pad, pml=pml, eps=eps, ground=ground, parity=parity)
        c = Compiler(box)
        g = 30.0
        rng = np.random.default_rng(802)
        j = rng.normal(size=c.top) + 1j * rng.normal(size=c.top)
        r = c.compile(g, False, True)
        jobs = currents(c, j)
        field = lift(c, g, r["equivalent"] @ j)
        direct = sparse_reference(box, g, jobs)
        errors = [float(np.linalg.norm(a - b) / np.linalg.norm(b)) for a, b in zip(field, direct)]

        def sample(E, jobs=jobs):
            return np.array(
                [E[i][x - int(i != 0), y - int(i != 1), z - 1] for (i, x, y, z), a in jobs]
            )

        trace = float(
            np.linalg.norm(sample(direct) - sample(field)) / np.linalg.norm(sample(direct))
        )
        report = dict(
            box=vars(box),
            ghz=g,
            seed=802,
            components=errors,
            trace=trace,
            residual=check(box, g, field, jobs),
            oracle=check(box, g, direct, jobs),
        )
        if max(errors + [trace]) > 1e-7:
            raise ArithmeticError(report)
        print("oracle", box.cells, errors, flush=True)
        reports.append(report)
    return reports


def run(args):
    results = {"direct_sparse": oracle(), "fields": []}
    archive = Archive(args.archive)
    b = Board()
    layouts = {
        "original": b.read("examples/stanford.txt"),
        "challenger": b.parse(json.loads(Path("results/discovery.json").read_text())["tiles"]),
    }
    path = Path("lightcone/web/fields.js")
    records = {}
    for g in [30.0, 25.0, 27.5, 32.5, 35.0]:
        r = archive.response(g, True)
        for name, tiles in layouts.items():
            m, E = full_check(r, tiles, b.box, return_field=True)
            _, j, _ = b.solve(r, tiles)
            m["relative_feed"] = feed_residual(b.box, j, b, m["relative_rhs"])
            results["fields"].append(dict(layout=name, **m))
            key = f"{name}-{g:g}"
            records[key] = sample_volume(b.box, E)
            print(key, m["relative_feed"], len(records[key]["lines"]), flush=True)
            del E
        del r
        tmp = path.with_suffix(".partial")
        tmp.write_text(
            "window.LC_FIELDS="
            + json.dumps(records, separators=(",", ":"), allow_nan=False)
            + ";\n"
        )
        tmp.replace(path)
    Path("results/field-checks.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    run(p.parse_args())
