import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone import MaterialPath
from lightcone.robust import bilinear_power, robust_edit
from tools.verify_path import value
from tools.verify_robust import proof, propose_bounds, segment, verify


def affine(c, d):
    # A one-dimensional exact reduced impedance law z(t)=c+d*t.
    return MaterialPath(
        30.0,
        complex(c),
        complex(d),
        np.array([[1.0, 1.0, 0.0]], complex),
        np.array([1 + 0j]),
        np.array([[1 + 0j]]),
        np.array([[0j]]),
    )


def test_two_adversaries_and_continuous_optimality():
    models = [affine(31, 42), affine(34, 28)]
    exact = [m.describe() for m in models]
    proposal = robust_edit(models, "1/10")
    cert = propose_bounds(exact, proposal)
    assert verify(exact, cert) == cert
    assert Q(cert["optimality_gap_below"]) == Q(3, 10**9)
    center = float(Q(cert["center"]))
    edges = np.array([center - 0.1, center + 0.1])
    worst = max(bilinear_power(m, edges).max() for m in models)
    assert float(Q(cert["worst_power"][0])) < worst < float(Q(cert["worst_power"][1]))
    with pytest.raises((ArithmeticError, ValueError)):
        proof(exact, cert["center"], cert["allowance"], "0", "0.0001")
    with pytest.raises((ArithmeticError, ValueError)):
        proof(exact, cert["center"], cert["allowance"], "0.04", "0.1")
    # Rebinding the advertised margin or using a different model cannot reuse the proof.
    changed = deepcopy(exact)
    changed[0]["impedance"][0] = 1.0
    with pytest.raises((ArithmeticError, ValueError)):
        verify(changed, cert)
    with pytest.raises(ValueError):
        verify(exact, dict(cert, optimality_gap_below="0"))


def test_segment_affine_pullback_and_actual_projection():
    rng = np.random.default_rng(272)
    for n in range(2, 18):
        p = rng.integers(-5, 7, size=n + 1).tolist()
        p[0] = 20
        a, b = Q(1, 7), Q(5, 8)
        q = segment(p, a, b)
        for x in (1, 2, 7, 31):
            z = (a + b * x) / (1 + x)
            # The sign, zeros and all ratios are independent of common rescaling.
            assert value(q, x) * value(p, a) == value(p, z) * (1 + x) ** n * q[0]
    study = json.loads(Path("results/material.json").read_text())
    model = MaterialPath.read(study["model"])
    proposal = robust_edit([model], "1/25")
    result = propose_bounds([study["model"]], proposal)
    assert Q("0.32157") < Q(result["center"]) < Q("0.32159")
    assert Q(result["worst_power"][1]) < Q("0.02471")
    # Empty or spurious material widths must not pass as precise decisions.
    for bad in ("-1/10", 0, True, "1/2", 0.1):
        with pytest.raises(ValueError):
            robust_edit([model], bad)


def test_interior_pole_and_interior_peak_reject_bad_upper_bound():
    m = affine(49, 1)
    bad = MaterialPath(
        m.ghz, m.impedance, m.factor, m.reduced, m.linear, m.gram, np.array([[2 + 0j]])
    )
    with pytest.raises(ValueError, match="singularity"):
        proof([bad.describe()], "1/2", "1/4", 0, "1/2")
    # A damped coordinate with an interior peak. Only the center
    # violates this bound, so evaluating endpoints cannot pass this test.
    p = MaterialPath(30.0, 50 + 0j, -10j, m.reduced, m.linear, m.gram, np.array([[2 + 0.1j]]))
    edge = bilinear_power(p, [0.1, 0.9])
    peak = bilinear_power(p, [0.5])
    assert peak[0] > max(edge)
    with pytest.raises(ValueError, match="not enclosed"):
        proof([p.describe()], "1/2", "2/5", 0, str(float((max(edge) + peak[0]) / 2)))
