"""Check the local guarantee after adding interactions entirely outside its support.

For this small control we diagonalize complete Hilbert-space Hamiltonians,
including a three-site term outside the chain input language.
"""

import argparse
import json
from fractions import Fraction as Q
from functools import reduce
from pathlib import Path

import numpy as np

from lightcone import Spectroscopy
from lightcone.meter import Meter
from tools.verify_spectroscopy import verify

PAULI = dict(
    I=np.eye(2), X=np.array([[0, 1], [1, 0]]), Y=np.array([[0, -1j], [1j, 0]]), Z=np.diag([1, -1])
)


def operator(sites, changes):
    return reduce(np.kron, (PAULI[changes.get(i, "I")] for i in range(sites)))


def original(chain):
    n = chain["sites"]
    H = np.zeros((2**n, 2**n), complex)
    for key, c in chain["couplings"].items():
        for j in range(n - len(key) + 1):
            term = operator(n, {i + j: p for i, p in enumerate(key)})
            H += term * c / (2 * chain["scale"])
    return H, operator(n, {chain["probe"]["site"]: chain["probe"]["axis"]})


def diagonalize(H, probe):
    if not np.array_equal(H, H.conj().T):
        raise ArithmeticError("the comparison Hamiltonian must be Hermitian")
    e, Q = np.linalg.eigh(H)
    a = abs(Q.conj().T @ probe @ Q) ** 2 / len(H)
    if abs(a.sum() - 1.0) > 1e-12:
        raise ArithmeticError("uncertain Hilbert-space normalization")
    return (e[:, None] - e).ravel(), a.ravel()


def response(spectrum, width, frequencies):
    w, weight = spectrum
    return np.array([np.sum(weight / (1 + ((w - f) / width) ** 2)) for f in frequencies])


def run():
    start = Meter()
    n = 8
    chain = dict(
        sites=n,
        scale=4,
        couplings=dict(X=3, ZZ=4, Z=1),
        edits=[],
        probe=dict(site=3, axis="Y"),
        max_order=4,
        max_words=20000,
    )
    world = dict(
        schema="lightcone/1",
        law="spin_spectrum",
        chain=chain,
        band=[0, 8],
        linewidth="1/5",
        tolerance="1/50",
        peak_width=8,
    )
    session = Spectroscopy()
    first = session.run(world)
    protected = verify(world, first)["protected_sites"]
    exterior = [i for i in range(n) if i not in protected]
    if len(exterior) < 3:
        raise ValueError("a three-site test needs at least three unprotected sites")
    q1, q2, q3 = exterior[0], exterior[-2], exterior[-1]
    edits = [(4.0, {q1: "X", q2: "Y", q3: "Z"}), (-1.5, {q1: "Z", q3: "X"}), (12.0, {q2: "X"})]
    H, probe = original(chain)
    alternate = H + sum(c * operator(n, m) for c, m in edits)
    active = H + 8 * operator(n, {3: "X"})
    spectra = [diagonalize(m, probe) for m in (H, alternate, active)]
    f = np.linspace(0.0, 8.0, 513)
    checks = []
    for eta in ("1/5", "3"):
        doc = dict(world, linewidth=eta)
        receipt = session.run(doc)
        claim = verify(doc, receipt)
        bounds = np.array([list(map(float, session.response.at(Q(i, 64)))) for i in range(len(f))])
        u, v, z = [response(s, float(Q(eta)), f) for s in spectra]

        def excess(a, bounds=bounds):
            return float(max(np.max(bounds[:, 0] - a), np.max(a - bounds[:, 1]), 0.0))

        if (
            excess(u) > 1e-12
            or excess(v) > 1e-12
            or not receipt["steps"]["reused_moments"]
            or any(not set(m).isdisjoint(protected) for _, m in edits)
        ):
            raise ArithmeticError("unexpected change in the protected evidence")
        index = int(np.argmax(abs(u - v)))
        checks.append(
            dict(
                linewidth=eta,
                evidence=receipt,
                grid_count=len(f),
                difference=float(abs(u[index] - v[index])),
                at_frequency=float(f[index]),
                original=float(u[index]),
                outside=float(v[index]),
                inside=float(z[index]),
                interval=list(map(float, bounds[index])),
                original_excess=excess(u),
                outside_excess=excess(v),
                inside_excess=excess(z),
                width=claim["uniform_width"],
            )
        )
    if checks[-1]["inside_excess"] < 0.1 or checks[0]["difference"] < 1e-4:
        raise ArithmeticError("controls do not discriminate")
    return dict(
        schema="lightcone.remote-control/1",
        outside=[dict(coefficient=c, sites=m) for c, m in edits],
        inside=dict(coefficient=8, sites={"3": "X"}),
        checks=checks,
        cost=start.read(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    if args.save.exists():
        p.error("use an unused destination")
    result = run()
    with args.save.open("x") as f:
        f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for row in result["checks"]:
        print({k: v for k, v in row.items() if k != "evidence"})
