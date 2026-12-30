"""Build the imaged thermal cross section and integer evidence for the local lab."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone.lattice import Lattice, green
from tools.verify_lattice import verify

DISTANCES = [
    1000,
    10000,
    50000,
    100000,
    150000,
    200000,
    250000,
    275000,
    300000,
    325000,
    350000,
    400000,
    450000,
]


def main():
    summary = json.loads(Path("results/cooling.json").read_text())
    reference = summary["world"]
    m = Lattice.parse(reference)
    faces = summary["candidates"][0]["witness"]["faces"]
    if faces != [0, 0, -1]:
        raise ValueError("unexpected image orientation")
    nx, nz = 23, 13

    def field(site):
        values = []
        for z in reversed(range(nz)):
            for x in range(-(nx // 2), nx // 2 + 1):
                target = (m.probe[0] + x, m.probe[1], z)
                v = sum(
                    sign * sum(green(tuple(a - b for a, b in zip(target, p)))) / 2
                    for p, sign in m._images(site, faces)
                )
                values.append(float(v))
        return values

    kernel = np.array([field(p) for p in [*m.sources, *m.sinks]])
    curves = []
    for i, case in enumerate(summary["candidates"]):
        doc = deepcopy(reference)
        doc["sinks"][0]["value"] = i + 1
        doc["sinks"][1]["value"] = 64 - i
        a = case["witness"]["dyadic_sink_values"]
        if case["witness"]["faces"] != faces:
            raise ArithmeticError("changed image program")
        q = [*m.sources.values(), -(i + 1) * a[0] / 2**56, -(64 - i) * a[1] / 2**56]
        values = q @ kernel
        p = values[(nz - 1 - m.probe[2]) * nx + nx // 2]
        if abs(p - float(Q(case["claim"]["center"]))) > 1.0e-14:
            raise ArithmeticError("cross section does not contain the certified probe")
        experiments = []
        for distance in DISTANCES:
            doc["passive_zones"][0]["lo"][0] = distance + 500000
            c = Lattice.parse(doc).check(faces, a)
            if distance == 350000 and c != case["claim"]:
                raise ValueError("the saved receipt changed")
            experiments.append(
                [
                    c["status"],
                    c["radius"],
                    c["parts"]["boundary_and_zones"],
                    c["parts"]["without_cancellation"],
                ]
            )
            if i + 1 == summary["winner"] or i == 0 and distance == 1000:
                verify(
                    doc,
                    dict(
                        schema="lightcone.sparse-heat-evidence/1",
                        world=doc,
                        grid_points=str(10**18),
                        witness=case["witness"],
                        claim=c,
                    ),
                )
        curves.append(experiments)
    out = Path("lightcone/web/bulk.js")
    # A witness numerator can exceed JavaScript's exact Number range.
    for row in summary["candidates"]:
        a = row["witness"]["dyadic_sink_values"]
        row["witness"]["dyadic_sink_values"] = [str(x) for x in a]
    data = dict(
        budget=summary,
        distances=DISTANCES,
        curves=curves,
        kernel=kernel.tolist(),
        width=nx,
        height=nz,
    )
    tmp = out.with_suffix(".pending")
    tmp.write_text(
        "window.LC_BULK=" + json.dumps(data, separators=(",", ":"), allow_nan=False) + ";\n"
    )
    tmp.replace(out)
    print(out, out.stat().st_size, flush=True)


if __name__ == "__main__":
    main()
