import cmath
from fractions import Fraction as Q

import numpy as np
import pytest

from lightcone.calibration import calibrate, guard, independent_order, transfer
from tools.score_pairs import read
from tools.transfer_study import build


def test_calibration_interpolates_is_equivariant_and_preserves_the_open_disk():
    rng = np.random.default_rng(4082)
    for _ in range(400):

        def inside(r=1):
            return complex(cmath.rect(r * rng.random(), rng.uniform(-np.pi, np.pi)))

        x, y, a = inside(), inside(), inside()
        z = transfer(x, y, a)
        assert abs(z) < 1
        phase = cmath.rect(1, rng.uniform(-np.pi, np.pi))
        assert transfer(x * phase, y * phase, a) == pytest.approx(z * phase)
        if abs(y - x) > 0.02:
            assert calibrate(x, y, z) == pytest.approx(a, abs=2e-11)
    for x, y, z in [(1j, 0j, 0.5j), (0.5j, 0.5j, -0.2j), (0.2j, 0.4j, -0.89j)]:
        with pytest.raises(ValueError):
            calibrate(x, y, z)


def test_geometric_budgets_and_exact_ties():
    assert guard(0.25, 0.25, "1/4") == "unresolved"
    assert guard(0.75, 0.25, "1/4") == "unresolved"
    assert guard(0.25j, 0.24, "1/4") == "pass"
    assert guard(-0.75j, 0.24, "1/4") == "fail"
    assert independent_order(0.25j, -0.5, 0.125, 0.125) == "unresolved"
    assert independent_order(-0.25j, 0.5, 0.125, 0.124) == "left"
    assert independent_order(-0.5, 0.25j, 0.124, 0.125) == "right"
    assert independent_order(0.5, -0.5, 0, 0) == "unresolved"


def test_reproduce_the_frozen_calibration_on_the_original_projected_support():
    p = read("results/pairs.json")
    baseline = read("results/transfer-anchor.json")
    saved = read("results/transfer-forecast.json")
    new = build(p, baseline)
    assert len(new["test"]) == 15 and len(new["fresh"]["layouts"]) == 4
    assert new["ratio"] == saved["ratio"]
    for a, b in zip(
        new["test"] + new["fresh"]["layouts"],
        saved["test"] + saved["fresh"]["layouts"],
        strict=True,
    ):
        assert a["index"] == b["index"] and a["decision"] == b["decision"]
        for k in b["estimates"]:
            np.testing.assert_allclose(a["estimates"][k], b["estimates"][k], atol=1e-8, rtol=0.0)
    lft, rgt = saved["fresh"]["layouts"][:2]
    assert (
        independent_order(
            complex(*lft["estimates"]["disk"]),
            complex(*rgt["estimates"]["disk"]),
            Q(lft["radius_millionths"], 10**6),
            Q(rgt["radius_millionths"], 10**6),
        )
        == "left"
    )
