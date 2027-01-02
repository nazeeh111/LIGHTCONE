from copy import deepcopy
from fractions import Fraction as Q

import pytest

from tools.symbolic_scale import lift, transverse
from tools.verify_family_scale import (
    extend,
    line,
    localize,
    polynomial,
    query,
    read,
    structure,
    vector,
    verify,
)


def test_balanced_labels_and_longitudinal_cancellation():
    data = {
        (0, 2, -1): (1, 4, -7),
        (229, 3, 1): (567, 234, -721),
        (-112, 5, -7): (123, 91, 56),
        (116, -337, 1): (-2, -7, -3),
    }
    for k, x in data.items():
        trial, curls = lift(k, x)
        for d in (1, 2, 5, 37, 10**10):
            z = Q(d - 1, d)
            n = vector(k, d)
            target = extend({k: x}, d)[n]

            def evaluate(coeff, z=z, d=d):
                return tuple(
                    sum(z**i * value[j] for i, value in enumerate(coeff)) * d * d for j in range(3)
                )

            assert evaluate(trial) == target
            assert evaluate(curls) == transverse(n, target)
    doc = read("examples/periodic.json")
    with pytest.raises(ValueError):
        structure(doc, {(56, 0, 3)}, 57, None)
    assert line(-57) == (-1, 56)
    assert line(56) == (0, 56)


def test_quartic_controls_and_tail():
    # Test on six values, then compare far from every reconstruction point.
    def cost(d):
        return 5 * d**4 - 4 * d**2 + 15 * d - 7

    a = polynomial([Q(cost(i)) for i in range(1, 7)])
    for n in (117, 143, 1483, 10**32):
        d = Q(n, 113)
        assert sum(x * (d - 1) ** j for j, x in enumerate(a)) == cost(d)
    with pytest.raises(ValueError):
        polynomial([Q(i**5) for i in range(1, 7)])
    coeff = list(map(Q, [1, 2, 3, 4, 5]))
    assert localize(coeff, 113, None) == coeff
    assert localize(coeff, 226, 226) == [3] * 5
    assert localize(coeff, 226, None) == [Q(6 + j, 2) for j in range(5)]


def test_checked_unbounded_scale_partition_and_corruptions():
    doc = read("examples/periodic.json")
    stored = read("results/period-family.json")
    table = verify(doc, stored)
    assert sum(x["leaves"] for x in table) == 20
    for period in (113, 178, 179, 302, 4019, 10**29):
        for n in (
            2,
            period - 3,
            period - 2,
            period - 1,
            period,
            period + 1,
            2 * period,
            3 * period - 1,
            7 * period,
            None,
        ):
            rows = query(table, period, n)["results"]
            expected = (
                "right"
                if n is None or n > period or (n == period - 1 and period <= 178)
                else "left"
            )
            assert rows[0]["winner"] == expected
            if n == period - 1:
                assert len(rows) == 3 and {a["winner"] for a in rows[1:]} == {"left", "right"}
            elif n != period:
                assert rows[0]["scenario"] == "spatial"
                assert Q(rows[0]["guaranteed_lead"]) > Q(1, 10)
    for kind in ("hole", "price", "alias", "coeff", "end", "minimum"):
        bad = deepcopy(stored)
        row = bad["proofs"][0][0]
        match kind:
            case "hole":
                row["period"][0] += 1
            case "price":
                row["template"]["majorant"][1][1] = "-1"
            case "alias":
                row["template"]["rows"][0][0] = 56
            case "coeff":
                row["template"]["rows"][0][4] = "123456789"
            case "end":
                row["period"][1] = 777
            case "minimum":
                row["minimum"] = "2"
        with pytest.raises(ValueError):
            verify(doc, bad)
    for label in [1, -10, 112, 114.0, True]:
        with pytest.raises(ValueError):
            query(table, label, 111)
