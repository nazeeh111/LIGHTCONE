"""Independent controls for disjoint intervals, poles, noisy peaks and saved evidence."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone import MaterialPath, bilinear_power, robust_design
from lightcone.robust import mesh_key
from tools.levelset import length, partition, search, windows
from tools.verify_robust import certify_design, verify, verify_study
from tools.verify_tolerance import frontier, limits, solve
from tools.verify_tolerance import verify as audit_levels


def study():
    def load(name):
        return json.loads(Path(name).read_text())

    return [
        load(path)
        for path in (
            "examples/patterned.json",
            "results/material.json",
            "results/refined.json",
            "results/mesh.json",
            "results/robust.json",
        )
    ]


def test_boundary_contacts_and_disjoint_feasible_sets():
    # P = 4t(1-t) <= 3/4 iff t <= 1/4 or t >= 3/4. Both endpoints pass.
    # A search over endpoints alone would allow a half-width of 1/2.
    case = [([0, 4, -4], [1, 0, 0])]
    decision = limits(case, Q(3, 4), 24)
    assert decision["inside"] == [["0", "1/4"], ["3/4", "1"]]
    lo, hi = map(Q, decision["maximum_allowance"])
    assert lo == Q(1, 8) and lo < hi < lo + Q(1, 2**24)
    coarser = limits(case, Q(3, 4), 1)
    assert coarser["status"] == "unresolved" and coarser["maximum_allowance"] == ["0", "1/2"]
    # Closed inequalities: an exact tangency at the top is allowed.
    assert limits(case, Q(1), 12)["inside"] == [["0", "1"]]
    # The only feasible point is the middle. Positive width is unresolved.
    singular = limits([([1, -4, 4], [1, 0, 0])], Q(0), 32)
    assert singular["status"] == "unresolved" and Q(singular["maximum_allowance"][1]) <= Q(1, 2**32)
    assert limits([([1], [2])], Q(1, 2))["maximum_allowance"] == ["1/2", "1/2"]
    assert limits([([1], [2])], Q(1, 3))["status"] == "excluded"


def test_level_bisection_and_interior_obstacle():
    # A width of 3/5 forces every center to include the interior maximum.
    cases = [([0, 3, -3], [1, 0, 0])]
    c, lo, hi = search(cases, Q(3, 10), 20)
    assert Q(3, 10) <= c <= Q(7, 10) and lo < Q(3, 4) <= hi
    assert hi - lo <= Q(1, 2**20)
    # Damped, symmetric scattering peak inside every admissible window.
    m = MaterialPath(
        29.0,
        50 + 0j,
        -10j,
        np.array([[1, 1, 0]], complex),
        np.array([1 + 0j]),
        np.array([[1 + 0j]]),
        np.array([[2 + 0.1j]]),
    )
    models = [m.describe()]
    cert = solve(models, "2/5", bits=23)
    assert "level_coverage_leaves" in cert and Q(cert["max_feasible_width"]) < Q(4, 5)
    verify(models, cert)
    lower, upper = map(Q, cert["worst_power"])
    assert float(lower) < bilinear_power(m, [0.5])[0] < float(upper)
    for damaged in (dict(cert, max_feasible_width="0"), dict(cert, level_coverage_leaves=0)):
        with pytest.raises(ValueError):
            verify(models, damaged)


def test_exact_set_inclusions_for_arrays_of_different_degree():
    rng = np.random.default_rng(51384)
    for _ in range(12):
        # Nonnegative squared polynomials, strictly positive constant denominators.
        pairs = []
        for n in (2, 3, 5):
            p = rng.integers(-3, 4, size=n)
            pairs.append((np.convolve(p, p).tolist(), [16] + [0] * (2 * n - 2)))
        runs, leaves = partition(pairs, Q(1, 5), 9)
        inner, outer = windows(runs)
        assert len(runs) <= leaves <= 512 and length(inner, 9) <= length(outer, 9)
        for i in range(513):
            t = Q(i, 512)
            valid = all(5 * sum(k * t**j for j, k in enumerate(p)) <= 16 for p, _ in pairs)
            assert not any(a <= i <= b for a, b in inner) or valid
            assert not valid or any(a <= i <= b for a, b in outer)


def test_real_material_inputs_and_controls():
    q, b, f, table, doc = study()
    record = verify_study(doc, q, b, f, table)
    rows = record["saved_field_consistency"]
    assert sum(r["count"] for r in rows.values()) == 10
    assert max(r["largest_discrepancy"] for r in rows.values()) < 1e-7
    assert rows["all"]["proposed_max"] < rows["all"]["previous_max"]
    assert rows["nominal"]["proposed_max"] > rows["nominal"]["previous_max"]
    design = robust_design(b, f, "0.04")
    assert design["status"] == "estimate" and design["tolerance_eps"] == 0.1
    certificate = certify_design(design, q, b, f)
    assert Q(certificate["worst_power"][1]) < Q(3, 50)
    assert abs(float(Q(certificate["center"])) - 0.264279) < 1e-7
    design["experiments"][1]["grid"] = "depth"
    with pytest.raises(ValueError, match="experiments"):
        certify_design(design, q, b, f)
    for changes in [
        dict(complete=False),
        dict(grid="depth"),
        dict(grid_parameters=[1, 2, 3, 4]),
        dict(question=dict(q, end_eps=1.1)),
    ]:
        stale = dict(f, **changes)
        stale["binding"] = mesh_key(stale)
        with pytest.raises(ValueError):
            robust_design(b, stale, "1/25")
    for key, val in [
        ("checks", {}),
        ("strength", "0"),
        ("actual_power", 0),
        ("predicted_power", 1.0),
    ]:
        altered = deepcopy(doc)
        altered["checks"]["all"][0][key] = val
        with pytest.raises(ValueError):
            verify_study(altered, q, b, f, table)
    for damaged in [
        dict(doc, complete=False),
        dict(doc, models=doc["models"][::-1]),
        dict(doc, question=dict(q, ghz=30)),
    ]:
        with pytest.raises(ValueError):
            verify_study(damaged, q, b, f, table)


def test_real_level_proof_controls():
    q, b, f, _, _ = study()
    out = frontier(q, b, f, ["0.05", "0.06"])
    assert out["levels"][0]["status"] == "excluded"
    inner, outer = map(Q, out["levels"][1]["maximum_tolerance_eps"])
    assert Q("0.11484685") < inner < outer < Q("0.11484686")
    assert audit_levels(q, b, f, out) == out
    out["levels"][1]["inside"][0][0] = "0"
    with pytest.raises(ValueError):
        audit_levels(q, b, f, out)


def test_published_settings_fit_the_certified_intervals_as_printed():
    from tools.verify_robust import projected_power, ratios
    from tools.verify_tolerance import decimal_setting

    q, b, f, table, doc = study()
    data = json.loads(Path("results/tolerance.json").read_text())
    paper = Path("papers/09-robust.md").read_text()
    a, finish = Q(q["start_eps"]), Q(q["end_eps"])
    decision = doc["proof"]
    exact = a + Q(decision["center"]) * (finish - a)
    assert exact == Q("2.83930249005") and "**2.83930249005**" in paper
    case = ratios(f["model"])
    assert projected_power(case, Q("0.30428")) > Q(decision["worst_power"][1])
    assert projected_power(case, Q("0.31144")) > Q("0.06")
    assert projected_power(case, Q("0.114984")) > Q("0.10")
    observed = 0
    for d in data["levels"]:
        s = d["decimal_setting"]
        if s is None:
            continue
        c, e = Q(s["center_eps"]), Q(s["tolerance_eps"])
        x, y = sorted(((c + e - a) / (finish - a), (c - e - a) / (finish - a)))
        assert any(Q(lo) <= x <= y <= Q(hi) for lo, hi in d["inside"])
        if Q(d["ceiling"]) <= Q(1, 10):
            observed += 1
            label = f"{float(Q(d['ceiling']) * 100):.1f}"
            assert f"| {label}% | {s['center_eps']} | {s['tolerance_eps']} |" in paper
    assert observed == 5
    assert decimal_setting([["0.10", "0.1000001"]], a, finish) is None
    doc["checks"]["all"][-1]["discrepancy"] = 5e-12
    with pytest.raises(ValueError, match="comparison"):
        verify_study(doc, q, b, f, table)
