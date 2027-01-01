from copy import deepcopy
from fractions import Fraction as Q
from math import factorial

import numpy as np
import pytest

from lightcone.pencil import PortPencil
from tools.joint_polynomial import evaluate, powers, simplex, symmetric_border
from tools.rectangle import block, rectangle
from tools.verify_band import exclude_better, prove_ratio
from tools.verify_path import determinant, sub


def test_integer_elimination_and_interpolation():
    rng = np.random.default_rng(178)
    for n in range(1, 8):

        def pair():
            return tuple(map(int, rng.integers(-15, 16, size=2)))

        a = [[pair() for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(i):
                a[i][j] = a[j][i]
        b = [pair() for _ in range(n)]
        for vanishing in (False, True):
            if vanishing:
                a[0][0] = (0, 0)
            border = [row + [v] for row, v in zip(a, b)] + [b + [(0, 0)]]
            assert symmetric_border(a, b) == (determinant(a), sub((0, 0), determinant(border)))
        p = {(i, j): int(rng.integers(-50, 51)) for i in range(n + 1) for j in range(n + 1 - i)}
        vals = [[evaluate(p, x, y) for x in range(n - y + 1)] for y in range(n + 1)]
        assert simplex(vals, n) == {k: v * factorial(n) for k, v in p.items() if v}


def test_tensor_chart_both_variables_and_corner_cases():
    poly = {(0, 0): 8, (3, 4): 17, (2, 0): -30, (1, 1): 20, (0, 5): -3}
    lo, hi = Q(2, 7), Q(9, 8)
    left, right = Q(1, 19), Q(2, 3)
    data = block(poly, lo, hi, left, right)
    for x, y in [(3, 2), (1, 13), (0, 0), (0, 7)]:
        v = sum(q * x**i * y**j for j, row in enumerate(data) for i, q in enumerate(row))
        ref = evaluate(poly, (lo + hi * x) / (1 + x), (left + right * y) / (1 + y))
        assert v * evaluate(poly, lo, left) == data[0][0] * ref * (1 + x) ** 3 * (1 + y) ** 5
    # The corners and the complete edges satisfy this test. The interior fails.
    dip = {(0, 0): 5, (2, 0): 12, (1, 0): -12, (0, 2): 12, (0, 1): -12}
    with pytest.raises(ValueError):
        rectangle(dip, Q(0), Q(1), Q(0), Q(1))
    dip[0, 0] = 6
    with pytest.raises(ValueError):
        rectangle(dip, Q(0), Q(1), Q(0), Q(1))
    dip[0, 0] = 7
    assert rectangle(dip, Q(0), Q(1), Q(0), Q(1)) > 1


def test_power_is_from_the_published_pencil_and_flags_a_singularity():
    rng = np.random.default_rng(2041)

    def sym(n):
        a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return (a + a.T) * 0.05

    for n in [1, 3, 6]:
        A = sym(n) + np.eye(n)
        m = PortPencil(np.full(n, 4 + 0.2j), A, sym(n), sym(n), (20.0, 40.0))
        doc = m.describe()
        p, d, _ = powers(doc)
        for x, y in [(Q(5, 6), Q(1, 4)), (Q(7, 6), Q(0)), (Q(1), Q(1))]:
            np.testing.assert_allclose(
                float(evaluate(p, x, y) / evaluate(d, x, y)),
                m.power(float(x * 30), float(y)),
                rtol=1e-11,
                atol=1e-14,
            )
        bad = deepcopy(doc)
        bad["reference_ghz"] = 1.0
        with pytest.raises(ValueError):
            powers(bad)
    # The second mode is invisible in transfer data but has a pole at the center.
    m = PortPencil(
        np.array([7 + 0j, 0j]), np.eye(2), np.diag([0.0, 1.0]), np.zeros((2, 2)), (25, 35)
    )
    p, d, _ = powers(m.describe())
    with pytest.raises(ValueError):
        prove_ratio(p, d, (Q(25), Q(35)), Q(1, 2), Q(1, 10), Q(1, 10))
    # Same pencil restricted to one side. Its response is just 49 times f/30.
    assert prove_ratio(p, d, (Q(25), Q(29)), Q(1, 2), Q(1, 10), Q(1, 10)) == 1


def test_adversarial_frequencies_must_belong_to_the_target_band():
    # R=t^2 and a +/-1/10 error. The best maximum is 1/25.
    pairs = {"mesh": ({(0, 2): 1}, {(0, 0): 1})}
    witness = dict(grid="mesh", ghz="25", offset_magnitude="0.1", sign=1)
    cfg = (pairs, (Q(25), Q(35)), Q(1, 10))
    assert exclude_better(*cfg, Q(39, 1000), [witness]) == 1
    for bad in (
        dict(ghz=24),
        dict(grid="other"),
        dict(offset_magnitude="0.10001"),
        dict(sign=True),
    ):
        with pytest.raises(ValueError):
            exclude_better(*cfg, Q(39, 1000), [dict(witness, **bad)])
    with pytest.raises((ArithmeticError, ValueError)):
        exclude_better(*cfg, Q(41, 1000), [witness])
