import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone import CosineSurface, PortPencil, PowerSurface
from tools.cosine import audit, transform, weights
from tools.fit_cosine import fit_cosine
from tools.verify_surface import chart, exact_query


def test_cosine_change_of_basis_and_uniform_error():
    rng = np.random.default_rng(4725)
    for n in range(1, 14):
        a = rng.integers(-8, 9, size=(n + 3, n)).tolist()
        c = transform(a)
        for x, y in ((Q(0), Q(1)), (Q(1, 3), Q(5, 13)), (Q(1), Q(1, 2))):
            u, v = weights(x, n), weights(y, n + 3)
            z = sum(u[i] * v[j] * q for j, row in enumerate(c) for i, q in enumerate(row))
            value = sum(
                x**i * (1 - x) ** (n - 1 - i) * y**j * (1 - y) ** (n + 2 - j) * q
                for j, row in enumerate(a)
                for i, q in enumerate(row)
            )
            assert z == value * 4 ** (2 * n + 1) * (2 * x - 1).denominator ** (n - 1) * (
                2 * y - 1
            ).denominator ** (n + 2)
    numer = {(0, 0): 9, (1, 1): 1, (2, 2): -1}
    denom = {(0, 0): 23, (2, 1): 2, (1, 0): 3}
    A, B = chart(numer, denom, (Q(25), Q(35)))
    f, bound, _ = fit_cosine(A, B, Q(1, 10**10))
    assert Q(bound["power_error"]) == 0
    damaged = deepcopy(f)
    damaged["d"][0][0] = 0
    with pytest.raises(ValueError):
        audit(A, B, damaged)
    f["p"][0].pop()
    with pytest.raises(ValueError):
        audit(A, B, f)


def test_published_cosine_runs_and_grads():
    doc = json.loads(Path("results/cosine.json").read_text())
    ref = PortPencil.read(json.loads(Path("results/pencil.json").read_text())["model"])
    surface = PowerSurface.read(doc)
    assert isinstance(surface, CosineSurface)
    x, y = np.linspace(25, 35, 131), np.linspace(0, 1, 83)
    a = surface.sweep(x, y)
    z, dg, dt = ref.impedance(x[None, :], y[:, None], slopes=True)
    p, g, t = surface.power(x[None, :], y[:, None], slopes=True)
    np.testing.assert_allclose(a, p, atol=1e-13)
    s = (z - 50) / (z + 50)
    assert np.max(abs(p - abs(s) ** 2)) < 1e-8
    for derivative, slope in [(dg, g), (dt, t)]:
        assert np.max(abs((200 * s.conjugate() * derivative / (z + 50) ** 2).real - slope)) < 1e-6
    for f, d in [(25, 0), ("27.1234", "0.56789"), (35, 1)]:
        record = exact_query(doc, f, d)
        lo, hi = map(Q, record["power"])
        assert lo < surface.power(float(f), float(d)) < hi
    assert surface.observation(ghz=28, strength=0.25)["power"] > 0
    for q in (dict(ghz=24, strength=0.2), dict(ghz=35, strength=0.2, edits=10)):
        with pytest.raises(ValueError):
            surface.observation(**q)


def test_native_sampled_envelope_and_incomplete_blocks():
    doc = json.loads(Path("results/cosine.json").read_text())
    model = CosineSurface(doc)
    rng = np.random.default_rng(3764)
    g = rng.uniform(25, 35, 3081)
    g[0] = 25
    g[-1] = 35
    t = np.r_[0.0, rng.uniform(0, 1, 128), 1.0]
    matrix = model.sweep(g, t)
    peak, indices = model.peaks(g, t)
    np.testing.assert_allclose(peak, matrix.max(axis=1), atol=2e-13, rtol=1e-12)
    np.testing.assert_array_equal(indices, matrix.argmax(axis=1))
    x, where = model.peaks([27, 27, 27], [0.0, 0.5])
    assert where.tolist() == [0, 0]
    np.testing.assert_allclose(x, model.power(27, [0.0, 0.5]))
    a = model.observation(frequencies=1543, edits=133, stream=True)
    b = model.observation(frequencies=1543, edits=133)
    assert a["sampled_minimax"] == pytest.approx(b["sampled_minimax"], abs=1e-12)
    with pytest.raises(ValueError):
        model.peaks([30, 24], [0.2])
    with pytest.raises(ValueError):
        model.peaks(30, [0.2])
    bad = deepcopy(doc)
    bad["factors"]["d"] = [[0 for _ in row] for row in doc["factors"]["d"]]
    with pytest.raises(ArithmeticError):
        CosineSurface(bad).peaks([26, 33], [0.2, 0.5])
