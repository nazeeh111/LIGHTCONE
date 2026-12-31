import json
from copy import deepcopy
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

import numpy as np
import pytest

from lightcone.dielectric import MaterialPath, screen
from tools.verify_path import (
    derive,
    determinant,
    halves,
    interpolate,
    isolate,
    positive,
    projected,
    root_cap,
    transform,
    value,
    verify,
)


def test_determinant_interpolation_and_subdivision_exact():
    rng = np.random.default_rng(942)
    for n in range(1, 7):
        a = rng.integers(-4, 5, (n, n, 2))
        exact = determinant([[tuple(map(int, z)) for z in row] for row in a])
        approximate = np.linalg.det(a[:, :, 0] + 1j * a[:, :, 1])
        assert abs(approximate - complex(*exact)) < 1e-7
        p = [int(q) for q in rng.integers(-17, 17, n + 1)]
        re = interpolate([value(p, i) for i in range(n + 1)])
        assert re == [x * factorial(n) for x in p]
        left, right = halves(transform(p))
        for i in range(14):
            assert value(left, i, 13) == value(p, i, 2 * (13 + i))
            assert value(right, i, 13) == value(p, 13 + 2 * i, 2 * (13 + i))
    assert determinant([[(0, 0), (0, 1)], [(0, 2), (0, 0)]]) == (2, 0)
    assert positive([26, -100, 100])
    assert not positive([25, -100, 100])
    assert not positive([24, -100, 100])
    assert root_cap(transform([3, -16, 16])) == 2
    assert isolate([-1, 2])[:2] == (1 << 43, 1 << 43)
    with pytest.raises(ValueError):
        isolate([-3, 22, -48, 32])


def test_galerkin_scalar_law_against_independent_solves():
    study = json.loads(Path("results/material.json").read_text())
    proof = json.loads(Path("results/path-proof.json").read_text())
    check = verify(study, proof)
    m = MaterialPath.read(study["model"])
    t = np.linspace(0, 1, 113)
    S = m.gram - t[:, None, None] * m.action
    rhs = np.broadcast_to(m.linear, (len(t), m.rank))[..., None]
    c = np.linalg.solve(S, rhs)[..., 0]
    z = m.impedance + t * m.factor * (c @ m.linear)
    expected = abs((z - 50) / (z + 50)) ** 2
    sample, degree = projected(study["model"])
    for i in (-1, 0, 1, 2):
        A, B, C = sample(i)
        u = np.linalg.solve(m.gram - i * m.action, m.linear)
        h = m.impedance + i * m.factor * m.linear @ u
        assert C > 0 and abs(A / B - abs((h - 50) / (h + 50)) ** 2) < 1e-11

    def evaluate(k):
        terms = proof["display"][k]
        return sum(x * t**i * (1 - t) ** (degree - i) for i, x in enumerate(terms))

    actual = evaluate("numerator") / evaluate("denominator")
    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-13)
    assert max(abs(expected - m.predict(t)["power"])) < 1e-10
    a, b = map(Q, check["unique_minimum"])
    assert b - a < Q(1, 10**12) and Q("0.31792") < a < b < Q("0.31793")
    assert Q(check["power"][1]) < Q("0.023826")
    forged = deepcopy(proof)
    forged["power"][0] = "0"
    with pytest.raises(ValueError):
        verify(study, forged)
    doc = deepcopy(study)
    doc["model"]["factor"][0] += 1
    with pytest.raises(ValueError):
        verify(doc, proof)


def test_pole_at_intermediate_strength_is_not_certified():
    # A cancelled transfer numerator must not hide an internal pole.
    m = {
        "schema": "lightcone.material-path/1",
        "status": "estimate",
        "linear": [[0, 0]],
        "impedance": [40, 0],
        "factor": [1, 0],
        "gram": [[[1, 0]]],
        "action": [[[2, 0]]],
    }
    with pytest.raises(ValueError, match="may vanish"):
        derive(m)


def test_screen_portable_experiment():
    study = json.loads(Path("results/material.json").read_text())
    proposal = screen(study)
    assert proposal["status"] == "estimate"
    doc = json.loads(Path("examples/patterned.json").read_text())
    assert proposal["full_experiment"] == doc
    baseline = screen(study, strength=0)
    assert abs(baseline["reflection_db"] - study["baseline"]["reflection_db"]) < 1e-10
    with pytest.raises(ValueError):
        screen(dict(study, ghz=27.5))
    with pytest.raises(ValueError):
        screen(study, count=1)


def test_cannot_change_a_mask_while_reusing_the_compiled_study():
    study = json.loads(Path("results/material.json").read_text())
    study["boxes"][0] = "x" * 21
    with pytest.raises(ValueError, match="changed since"):
        screen(study, strength=0.5)


def test_rebinding_cannot_silently_change_the_experiment(tmp_path):
    import subprocess
    import sys

    from lightcone.dielectric import study_key

    study = json.loads(Path("results/material.json").read_text())
    proof = json.loads(Path("results/path-proof.json").read_text())
    for invalid in [
        dict(depth_cells=99),
        dict(boxes=["." * 21] * 21, changed_columns=0, changed_cells=0),
        dict(end_eps=study["base_eps"]),
    ]:
        bad = dict(study, **invalid)
        bad["binding"] = study_key(bad)
        with pytest.raises(ValueError):
            verify(bad, proof)
        with pytest.raises(ValueError):
            screen(bad, strength=0.4)
    changed = dict(study, end_eps=1.5)
    stale = tmp_path / "stale.json"
    target = tmp_path / "evidence.json"
    stale.write_text(json.dumps(changed))
    command = [sys.executable, "-B", "tools/verify_path.py", str(stale), str(target), "--write"]
    rejected = subprocess.run(command, capture_output=True, text=True)
    assert rejected.returncode != 0 and "material inputs changed" in rejected.stderr
    assert not target.exists()
    changed["binding"] = study_key(changed)
    with pytest.raises(ValueError, match="does not match"):
        verify(changed, proof)
