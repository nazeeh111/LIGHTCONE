import json
from copy import deepcopy
from fractions import Fraction as Q
from math import pi
from pathlib import Path

import pytest

from lightcone import SpectralSession, solve_spectral
from tools.verify_spectral import verify


def world():
    return json.loads(Path("examples/crystal.json").read_text())


def test_analytic_single_mode_and_tangent():
    doc = world()
    doc.update(
        lengths=[1, 1, 1],
        conductivity=[1, 1, 1],
        probe=["1/2"] * 3,
        source=[dict(mode=[1, 1, 1], amplitude=3)],
        reaction=dict(constant=1, cosines=[]),
    )
    for x, want in [
        (doc, 3 / (3 * pi * pi + 1)),
        (dict(doc, wrt=[0, 0, 0]), -3 / (3 * pi * pi + 1) ** 2),
    ]:
        r = solve_spectral(x)
        v = verify(x, r)
        assert v["status"] == "certified" and Q(v["parts"]["discretization"]) == 0
        assert abs(float(Q(v["center"])) - want) < 1e-15


def test_tangent_reactivates_the_invisible_mode_and_reuse_is_checked():
    session = SpectralSession()
    doc = world()
    before = session.run(doc)
    assert before["omitted_source_modes"] == [[2, 1, 1]]
    edited = deepcopy(doc)
    edited["source"][-1]["amplitude"] = 123456
    result = session.run(edited)
    assert [x["action"] for x in result["steps"]] == ["recheck"]
    assert verify(doc, before)["center"] == verify(edited, result)["center"]
    tangent = dict(doc, wrt=[1, 0, 0])
    r = session.run(tangent)
    assert not r["omitted_source_modes"]
    assert verify(tangent, r)["status"] == "certified"
    r["witness"]["tangent"][0] = "0x1.0p+0"
    with pytest.raises(ValueError):
        verify(tangent, r)


def test_dominance_budget_and_missing_data():
    doc = world()
    for q in [
        dict(doc, max_modes=2),
        dict(doc, scope="physical"),
        dict(doc, scope="physical", uncertainty={"measurement": 0}, tolerance="1"),
    ]:
        assert verify(q, solve_spectral(q))["status"] == "unresolved"
    d = deepcopy(doc)
    d["reaction"]["constant"] = -50
    with pytest.raises(ArithmeticError):
        solve_spectral(d)
    hidden = dict(doc, probe=[0, 1, 0])
    v = verify(hidden, solve_spectral(hidden))
    assert v["center"] == v["radius"] == "0"


def test_rounding_to_a_symmetry_plane_cannot_forge_a_certificate():
    doc = world()
    doc.update(
        lengths=[1] * 3,
        conductivity=[1] * 3,
        probe=["1/2"] * 3,
        source=[dict(mode=[2, 1, 1], amplitude=10**10)],
        reaction=dict(constant=0, cosines=[]),
    )
    center = solve_spectral(doc)
    assert verify(doc, center)["radius"] == "0"
    bare = json.loads("0.50000000000000001")
    assert bare == 0.5
    rounded = dict(doc, probe=[bare, "1/2", "1/2"])
    with pytest.raises(ValueError):
        solve_spectral(rounded)
    with pytest.raises(ValueError):
        verify(rounded, dict(center, world=rounded))
    exact = dict(doc, probe=["0.50000000000000001", "1/2", "1/2"])
    with pytest.raises(ValueError):
        verify(exact, center)
    actual = verify(exact, solve_spectral(exact))
    assert abs(float(Q(actual["center"])) + 1.0610329539e-8) < 1e-15


def test_cross_axis_tangent_cancellation_is_possible():
    d = world()
    d.update(
        lengths=[1] * 3,
        conductivity=[1] * 3,
        probe=["1/2"] * 3,
        wrt=[1, 1, 0],
        source=[dict(mode=[2, 1, 1], amplitude=1)],
        reaction=dict(constant=0, cosines=[]),
    )
    r = solve_spectral(d)
    assert r["omitted_source_modes"] == []
    assert verify(d, r)["center"] == "0"
