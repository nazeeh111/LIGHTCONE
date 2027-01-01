"""Independent small dense circuits, hostile evidence and two full continuous decisions."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from lightcone import Laboratory, compare_periodic, plan
from tools.verify import replay
from tools.verify_cutoffs import check
from tools.verify_periodic import verify


def example():
    return json.loads(Path("examples/periodic.json").read_text())


def small_world():
    return dict(
        schema="lightcone/1",
        law="periodic_maxwell",
        drive=[[0, 0, 0, 1, 0, 0], [1, 0, 0, 0, 1, 0], [0, 1, 0, 0, 1, 1]],
        left=dict(constant="2.1", cosines=[[1, 1, 0, "0.3"], [0, 1, 1, "-0.2"]]),
        right=dict(constant="1.15", cosines=[[1, 0, 0, "0.1"], [0, 1, -1, "0.2"]]),
        loss="0.2",
        shared="0.025",
        independent="0.011",
        margin="0.1",
        cutoff=1,
        bits=47,
        max_modes=27,
    )


def dense(doc, label, common, independent):
    # Direct Galerkin assembly by quadrature. Non-even errors intentionally
    # break the mirror symmetry used by the numerical proposal.
    cutoff = doc["cutoff"]
    n = 2 * cutoff + 1
    lattice = np.array(list(product(range(-cutoff, cutoff + 1), repeat=3)))
    grid = np.array(list(product(range(6), repeat=3))) * (2 * np.pi / 6)
    waves = np.exp(1j * grid @ lattice.T)
    material = doc[label]

    def q(x):
        return float(Q(x))

    eps = q(material["constant"]) + sum(q(t) * np.cos(grid @ k) for *k, t in material["cosines"])
    eps += common * np.sin(grid @ [0, 0, 1]) + independent * np.cos(grid @ [1, 0, -1])
    b = sum(np.cos(grid @ r[:3])[:, None] * np.array(list(map(q, r[3:]))) for r in doc["drive"])
    source = (waves.conj().T @ b / len(grid)).ravel()
    M = waves.conj().T @ (waves * eps[:, None]) / len(grid)
    A = np.kron(1j * q(doc["loss"]) * np.eye(n**3) - M, np.eye(3))
    for i, k in enumerate(lattice):
        X = np.cross(np.eye(3), k)
        A[3 * i : 3 * i + 3, 3 * i : 3 * i + 3] += X.T @ X
    E = np.linalg.solve(A, source)
    power = -np.vdot(source, E).imag
    assert power == pytest.approx(q(doc["loss"]) * np.vdot(E, E).real)
    return power


def test_quadrature_against_unfolded_fields_and_nonmirror_errors():
    q = small_world()
    r = compare_periodic(q)
    claim = verify(q, r)
    assert claim["winner"] == "right"
    bound = float(Q(claim["lower"]))
    for sign in (-1, 0, 1):
        a = dense(q, "left", sign * 0.025, 0.011)
        b = dense(q, "right", sign * 0.025, -0.011)
        assert b - a > bound - 1e-12
    swap = dict(q, left=q["right"], right=q["left"])
    s = compare_periodic(swap)
    assert verify(swap, s)["winner"] == "left"


def test_exact_static_case_and_failure_on_a_tie():
    q = small_world()
    q.update(
        drive=[[0, 0, 0, 1, 2, 3]],
        loss=1,
        shared=0,
        independent=0,
        margin=0,
        left=dict(constant=3, cosines=[]),
        right=dict(constant=1, cosines=[]),
    )
    r = compare_periodic(q)
    claim = verify(q, r)
    assert float(Q(claim["lower"])) == pytest.approx(14 * (1 / 2 - 1 / 10))
    assert claim["winner"] == "right"
    q["left"] = q["right"]
    tie = compare_periodic(q)
    assert verify(q, tie)["status"] == "unresolved"
    assert Q(tie["claim"]["lower"]) <= 0


def test_real_continuum_and_low_rank_reversal():
    q = example()
    assert plan(q)["cutoff"] == "continuum"
    world = Laboratory()
    result = world.run(q)
    r = result["evidence"]
    claim = replay(r, q)["checked"]
    assert claim["winner"] == "right" and claim["cutoffs"][1] == "continuum"
    assert Q(claim["independent_lower"]) < 0 < Q(q["margin"]) < Q(claim["lower"])
    assert len(r["witness"]["rows"]) < 80
    for cutoff, outcome in ((3, "left"), (111, "left"), (114, "right")):
        other = dict(q, cutoff=cutoff)
        assert verify(other, compare_periodic(other))["winner"] == outcome
    small = dict(q, max_modes=4)
    assert verify(small, compare_periodic(small))["status"] == "unresolved"


def test_all_cutoffs_replay_and_tampering():
    q = example()
    s = json.loads(Path("results/cutoffs.json").read_text())
    verdict = check(q, s)
    assert [v["winner"] for v in verdict["nominal"]] == ["left", "right", "left", "right"]
    assert verdict["tolerance"][1] == dict(first=112, last=113, winner="unresolved")
    altered = deepcopy(s)
    del altered["records"]["nominal"][1]
    with pytest.raises(ValueError):
        check(q, altered)
    r = json.loads(Path("results/periodic.json").read_text())
    assert verify(q, r)["winner"] == "right"
    with pytest.raises(ValueError):
        verify(dict(q, loss="1/5"), r)
    for label in ("coefficient", "semidefinite", "claim", "range", "grid", "duplicate"):
        alt = deepcopy(r)
        w = alt["witness"]
        match label:
            case "coefficient":
                w["rows"][0][4] = str(int(w["rows"][0][4]) + 1)
            case "semidefinite":
                w["majorant"][2][2] = "-1"
            case "claim":
                alt["claim"]["winner"] = "left"
            case "range":
                alt["claim"]["cutoffs"][0] = 0
            case "grid":
                alt["world"]["cutoff"] = 5
            case "duplicate":
                w["rows"].append(w["rows"][0])
        with pytest.raises(ValueError):
            verify(alt["world"], alt)


@pytest.mark.parametrize(
    "kw",
    [
        dict(loss=0),
        dict(cutoff=1),
        dict(cutoff=None),
        dict(shared="6"),
        dict(bits=False),
        dict(max_modes=3),
        dict(drive=[]),
        dict(independent=-1),
        dict(left=dict(constant=1, cosines=[[0, 0, 0, 1]])),
    ],
)
def test_malformed_world(kw):
    with pytest.raises(ValueError):
        plan(dict(example(), **kw))
