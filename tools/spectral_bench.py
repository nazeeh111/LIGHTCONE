"""An observation, a tangent, a symmetry-breaking perturbation and a mesh trap."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from math import prod
from pathlib import Path

import numpy as np
from scipy.fft import dstn

from lightcone import SpectralSession
from lightcone.meter import Meter
from tools.verify_spectral import verify


def reference(doc, n):
    """Second-order finite differences, constant-part sine preconditioner."""
    timer = Meter()
    counts = (n, n * 5 // 4, n * 3 // 2)
    shape = tuple(a - 1 for a in counts)
    pos = tuple(
        np.arange(1, N).reshape(tuple(-1 if d == j else 1 for d in range(3))) / N
        for j, N in enumerate(counts)
    )

    def sample(rows, fn):
        u = np.zeros(shape)
        for item in rows:
            u += float(Q(item["amplitude"])) * prod(
                fn(x * np.pi * k) for x, k in zip(pos, item["mode"])
            )
        return u

    drive = sample(doc["source"], np.sin)
    potential = sample(doc["reaction"]["cosines"], np.cos)
    base = float(Q(doc["reaction"]["constant"]))
    diffusion = [
        float(Q(k)) * (N / float(Q(L))) ** 2
        for k, N, L in zip(doc["conductivity"], counts, doc["lengths"])
    ]
    eigen = base + sum(4 * a * np.sin(x * np.pi / 2) ** 2 for a, x in zip(diffusion, pos))

    def invert(f):
        fhat = dstn(f, type=1, norm="ortho")
        fhat /= eigen
        return dstn(fhat, type=1, norm="ortho", overwrite_x=True)

    u = invert(drive)
    for step in range(30):
        next_u = invert(drive - potential * u)
        change = float(np.max(abs(next_u - u)))
        u = next_u
        if change < 2.0e-14:
            break
    residual = (base + potential) * u - drive
    for i, a in enumerate(diffusion):
        stepper = [(0, 0)] * 3
        stepper[i] = (1, 1)
        residual -= a * np.diff(np.pad(u, stepper), n=2, axis=i)
    gap = float(np.max(abs(residual)))
    if change > 1e-12 or gap > 2.0e-8:
        raise ArithmeticError((gap, change))
    indices = [Q(x) * N for x, N in zip(doc["probe"], counts)]
    if not all(a.denominator == 1 for a in indices):
        raise ValueError("probe is not on this grid")
    return dict(
        intervals=counts,
        unknowns=prod(shape),
        value=float(u[tuple(int(x) - 1 for x in indices)]),
        high_cosine_distance_to_one=float(np.max(abs(np.cos(4096 * np.pi * pos[0]) - 1))),
        max_residual=gap,
        iterations=step + 1,
        resources=timer.read(),
    )


def main():
    d = json.loads(Path("examples/crystal.json").read_text())
    out = Path("results/crystal.json")
    report = {}
    session = SpectralSession()

    def test(name, doc, status="certified"):
        timer = Meter()
        r = session.run(doc)
        solve = timer.read()
        timer.reset()
        a = verify(doc, r)
        check = timer.read()
        if status != a["status"]:
            raise ArithmeticError((name, a))
        state = float(Q(a["center"]))
        report[name] = dict(
            value=state,
            radius=float(Q(a["radius"])) if a["radius"] else None,
            status=a["status"],
            modes=len(r["witness"]["modes"]),
            steps=[x["action"] for x in r["steps"]],
            solve=solve,
            independent=check,
            parts={k: float(Q(v)) if v is not None else None for k, v in a["parts"].items()},
            omitted=r["omitted_source_modes"],
        )
        print(
            name,
            report[name]["modes"],
            state,
            report[name]["radius"],
            report[name]["steps"],
            flush=True,
        )
        return state, r

    center, r = test("nominal", d)
    if r != json.loads(Path("results/crystal-proof.json").read_text()):
        raise ArithmeticError("different nominal certificate")
    edited = deepcopy(d)
    edited["source"][-1]["amplitude"] = 5000
    hidden, _ = test("blind_edit", edited)
    if hidden != center or report["blind_edit"]["steps"] != ["recheck"]:
        raise ArithmeticError("failed selection rule")
    visible = deepcopy(d)
    visible["source"][0]["amplitude"] = 9
    test("visible_edit", visible)
    if "reuse factor" not in report["visible_edit"]["steps"]:
        raise ArithmeticError("expected to reuse the Galerkin matrix")
    tangent = dict(d, wrt=[1, 0, 0])
    deriv, r = test("symmetry_breaking_derivative", tangent)
    Path("examples/crystal-tangent.json").write_text(json.dumps(tangent, indent=2) + "\n")
    Path("results/tangent-proof.json").write_text(json.dumps(r, indent=2) + "\n")
    step = Q(1, 10000)

    def shift(k):
        world = deepcopy(d)
        world["reaction"]["cosines"].append(dict(mode=[1, 0, 0], amplitude=str(k)))
        world["tolerance"] = "1e-13"
        return world

    high, _ = test("positive", shift(step))
    low, _ = test("negative", shift(-step))
    secant = (high - low) / (2 * float(step))
    if abs(secant - deriv) > 2e-9:
        raise ArithmeticError("unmatched tangent")
    report["centered_difference"] = dict(
        value=secant, step=float(step), difference=abs(secant - deriv)
    )
    test("physical", dict(d, scope="physical", tolerance="0.0004"))
    test("unjustified_precision", dict(d, scope="physical"), "unresolved")
    test("limited", dict(d, max_modes=3), "unresolved")
    averaged = deepcopy(d)
    averaged["reaction"]["cosines"].pop()
    test("remove_fast", averaged)
    folded = deepcopy(averaged)
    folded["reaction"]["constant"] = "19/3"
    alias, _ = test("aliased_law", folded)
    report["mesh"] = []
    for n in [16, 32, 64, 128]:
        row = reference(d, n)
        row["error_vs_continuum"] = abs(row["value"] - center)
        row["error_vs_alias"] = abs(row["value"] - alias)
        if report["mesh"]:
            previous = report["mesh"][-1]["value"]
            extrapolated = (4 * row["value"] - previous) / 3
            row["second_order_extrapolation"] = extrapolated
            row["extrapolated_error_vs_continuum"] = abs(extrapolated - center)
            row["extrapolated_error_vs_alias"] = abs(extrapolated - alias)
        print(n, row, flush=True)
        report["mesh"].append(row)
    if report["mesh"][-1]["extrapolated_error_vs_alias"] > 1e-6:
        raise ArithmeticError("unexplained grid trace")
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
