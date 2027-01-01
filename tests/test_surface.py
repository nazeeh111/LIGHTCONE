import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone.pencil import PortPencil
from lightcone.surface import PowerSurface
from tools.compile_surface import fit
from tools.joint_polynomial import evaluate
from tools.verify_surface import chart, defect, exact_query


def test_fitted_quotient_and_exact_enclosure_even_at_corners():
    P = {(0, 0): 2, (1, 1): 1, (2, 2): 1, (0, 2): -1}
    D = {(0, 0): 20, (2, 1): -2, (0, 2): 4}
    a, b = chart(P, D, (Q(25), Q(35)))
    factors, bound, _ = fit(a, b, Q(1, 10**9))
    assert defect(a, b, factors) == bound
    d = dict(
        schema="lightcone.power-surface/1",
        scope="uniform compression of the stored reciprocal pencil",
        grid="test",
        binding="fixture",
        band_ghz=["25", "35"],
        factors=factors,
        bound=bound,
    )
    s = PowerSurface(d)
    for g in (25, 26, 30, 33, 35):
        for t in (Q(0), Q(3, 17), Q(1, 2), Q(1)):
            target = Q(evaluate(P, Q(g, 30), t), evaluate(D, Q(g, 30), t))
            v = s.power(g, float(t))
            lo, hi = map(Q, exact_query(d, g, str(t))["power"])
            assert lo <= target <= hi and lo <= v <= hi
            assert abs(float(target) - v) <= float(Q(bound["power_error"])) + 1e-14
    bad = deepcopy(factors)
    bad["d"][0] = [0] * factors["rank"]
    with pytest.raises(ValueError):
        defect(a, b, bad)
    with pytest.raises(ArithmeticError):
        fit(a, [[-x for x in row] for row in b], Q(1, 10**9))


def test_real_surface_and_gradients():
    study = json.loads(Path("results/pencil.json").read_text())
    data = json.loads(Path("results/surface.json").read_text())
    model = PortPencil.read(study["model"])
    s = PowerSurface(data)
    assert s.binding == study["binding"]
    g, t = np.linspace(25, 35, 93), np.linspace(0, 1, 99)
    tab = s.sweep(g, t)
    assert tab.shape == (len(t), len(g))
    v, gp, tp = s.power(g[None, :], t[:, None], slopes=True)
    np.testing.assert_allclose(v, tab, atol=1e-14, rtol=1e-13)
    z, dg, dt = model.impedance(g[None, :], t[:, None], slopes=True)
    refl = (z - 50) / (z + 50)
    # Estimates in floating arithmetic, independently of the integer proof.
    assert np.max(abs(v - abs(refl) ** 2)) < 1e-8
    for derivative, slope in [(dg, gp), (dt, tp)]:
        direct = (200 * refl.conjugate() * derivative / (z + 50) ** 2).real
        assert np.max(abs(slope - direct)) < 1e-6
    for a, b in [(24, 0), (35.1, 0.3), (30, -0.1), (True, 0.2), (32, float("nan"))]:
        with pytest.raises(ValueError):
            s.power(a, b)
    with pytest.raises(ValueError):
        s.sweep([25] * 4097, [0.5] * 1024)
    broken = deepcopy(data)
    broken["factors"]["x_exp"][0] += 1000
    with pytest.raises(ValueError):
        PowerSurface(broken)
