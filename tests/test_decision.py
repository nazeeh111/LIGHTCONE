from copy import deepcopy
from fractions import Fraction as Q

import numpy as np
import pytest

from lightcone.decision import compare_reflection
from tools.verify_pair import verify


def test_equal_independent_and_shared_budgets():
    for a, b, c, h, expected in [
        (1 + 0j, 3 + 0j, 0, 1, "unresolved"),
        (1 + 0j, 3 + 0j, 0, 0.999, "left"),
        (3 + 0j, 1 + 0j, 1.999, 0, "right"),
        (3 + 0j, 1 + 0j, 2, 0, "unresolved"),
        (-1 + 1j, 1 - 1j, 0, 0, "unresolved"),
        (0j, 1 + 0j, 0, 0, "left"),
        # midpoint (1,0), half-gap (1,0). Both drift along 3-4-5 triangles.
        (0j, 2 + 0j, "3/5", "4/5", "unresolved"),
        (0j, 2 + 0j, "3/5", "799/1000", "left"),
        # Noncollinear example with integer cross term. (m,d)=((1,0),(3,4)).
        (-2 - 4j, 4 + 4j, "1/2", "3/5", "unresolved"),
        (-2 - 4j, 4 + 4j, "1/2", "1/2", "left"),
    ]:
        receipt = compare_reflection(a, b, shared=c, differential=h)
        assert receipt["decision"] == expected
        assert verify(receipt) == expected
        for attr in ("shared", "left", "squared_margin", "decision", "tie_scale_floor"):
            bad = deepcopy(receipt)
            bad[attr] = "999999" if attr != "left" else ["200", "-10"]
            with pytest.raises(ValueError):
                verify(bad)


def test_sharpness_matches_geometric_distance_on_random_pairs():
    rng = np.random.default_rng(7744)
    for _ in range(1000):
        u, v = map(complex, rng.normal(size=(2, 2)) @ np.array([1, 1j]))
        a, b = abs(u), abs(v)
        r, s = rng.random(2) * [a, b]
        theta = np.arccos(abs((u.conjugate() * v).real) / (a * b))
        expected = theta + np.arcsin(r / a) + np.arcsin(s / b) < np.pi / 2
        pair = compare_reflection(u - v, u + v, shared=float(r), differential=float(s))
        assert (verify(pair) != "unresolved") == expected
        assert (Q(pair["tie_scale_floor"]) >= 1) == expected
        if expected:
            agents = r * np.exp(2j * np.pi * rng.random(20))
            shifts = s * np.exp(2j * np.pi * rng.random(20))
            power = abs(u + agents + v + shifts) ** 2 - abs(u + agents - v - shifts) ** 2
            assert np.all((power > 0) == (pair["decision"] == "left"))


@pytest.mark.parametrize("value", [True, None, float("nan"), float("inf"), "0/0", -1])
def test_reject_bad_contract(value):
    with pytest.raises(ValueError):
        compare_reflection(0j, 1j, shared=value, differential=0)
