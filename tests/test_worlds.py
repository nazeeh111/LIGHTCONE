import json
from pathlib import Path

import numpy as np
import pytest

from lightcone import Heat, Laboratory, LinearWorld, WaveWorld
from lightcone.discovery import discover
from lightcone.heat import direct, relax, schedule
from lightcone.mechanics import stokes, truss
from lightcone.ports import contact


def test_zero_and_variable_screening_bounds():
    rng = np.random.default_rng(713)
    for loss in [0, 4, rng.integers(0, 8, size=(12, 9, 11))]:
        f = rng.integers(-15, 16, size=(12, 9, 11))
        w = Heat(f.shape, loss, f)
        p = (2, 0, 10)
        ans, patch, history = w.solve(p, 1e-7)
        ref = direct(w.mass, w.source)[p]
        assert ans.resolved and abs(float(ans.value) - ref) <= float(ans.radius) + 1e-12
        exact = w.check(patch, 1e-14)
        assert not exact.resolved


def test_reuse_is_rechecked_and_budget_fails_closed():
    w = Heat((45, 45, 45), 5, 7)
    a, z, _ = w.solve((22, 22, 22), 1e-5)
    assert a.cells < a.total
    loss = w.mass.copy()
    loss[0] = 7
    b, _, steps = Heat(w.shape, loss, w.source).solve((22, 22, 22), 1e-5, z)
    assert len(steps) == 1 and b == a
    far = Heat(w.shape, 0, w.source)
    ans, _, steps = far.solve((22, 22, 22), 1e-5, z, max_cells=z.z.size)
    assert not ans.resolved and steps[0]["status"] == "unresolved"


def test_generated_schedules_and_native_kernel():
    w = Heat((17, 17, 17), 4, 3)
    probe = (8, 8, 8)
    best, z = discover(w, probe, 1e-6)
    assert z is not None and w.check(z, 1e-6).resolved
    assert any(not t["ok"] for t in best["trials"])
    assert len(best["program"]) <= 256
    rhs = np.ones(w.shape)
    x, details = relax(w.mass, rhs, schedule(w.mass, 8, "paired", 10))
    np.testing.assert_allclose(x, direct(w.mass, rhs), atol=1e-11)


def test_cones_against_explicit_numpy_dynamics_and_initial_conditions():
    rng = np.random.default_rng(99)
    shape = (9, 10, 8)
    sites = [(1, 2, 3), (7, 6, 1), (3, 3, 3)]
    T = 31
    u = rng.normal(size=shape) * 0.05
    du = rng.normal(size=shape) * 0.02
    c = rng.uniform(0.12, 0.21, shape)
    damping = 0.04
    w = WaveWorld(shape, sites, T, c, damping, u, du)
    tr = w.compile()
    np.testing.assert_allclose(tr.G, w.compile(prune=False).G, atol=1e-13)
    drive = rng.normal(size=(T, len(sites))) * 0.03
    k = rng.random(size=drive.shape) * 0.25
    prev = u - du
    idx = tuple(np.array(sites).T)
    truth = []
    for t in range(T):
        neigh = sum(
            np.diff(np.pad(u, [(int(d == i), int(d == i)) for d in range(3)]), 2, axis=i)
            for i in range(3)
        )
        nxt = (2 - damping) * u - (1 - damping) * prev + c * neigh
        nxt[idx] += drive[t] - (k[t] + 0.05 * u[idx] ** 2) * u[idx]
        truth.append(nxt[idx])
        prev, u = u, nxt
    y = tr.solve(drive, k, 0.05)
    np.testing.assert_allclose(y, truth, atol=2e-13)
    np.testing.assert_allclose(w.direct(drive, k, 0.05), truth, atol=2e-13)
    g = rng.normal(size=drive.shape)
    gd, gk, gc = tr.backward(drive, k, 0.05, g)
    for i, expected in enumerate((gd, gk, gc)):
        inputs = [drive, k, np.full_like(k, 0.05)]

        def test(v, i=i, inputs=inputs):
            x = inputs.copy()
            x[i] = x[i] + v
            return np.sum(g * tr.solve(*x))

        assert abs((test(1e-6) - test(-1e-6)) / 2e-6 - expected.sum()) < 1e-8


def test_cone_invalidation_and_active_ports():
    shape = (40, 12, 10)
    speed = np.full(shape, 0.2)
    sites = [[4, 4, 4], [32, 4, 4]]
    before = WaveWorld(shape, sites, 10, speed)
    r = before.compile()
    speed[4, 4, 5] = 0.15
    after = WaveWorld(shape, sites, 10, speed)
    partial = after.compile(previous=(before, r))
    assert partial.columns == (0,)
    np.testing.assert_array_equal(partial.G, after.compile().G)
    speed[18, 0, 0] = 0.11
    far = WaveWorld(shape, sites, 10, speed)
    same = far.compile(previous=(after, partial))
    assert same.updates == 0
    assert far.compile(previous=(before, partial)).columns == (0, 1)
    np.testing.assert_array_equal(same.G, far.compile().G)
    with pytest.raises(ValueError):
        WaveWorld(shape, sites, 4, 0.5)


def test_nonsymmetric_implicit_jacobian_and_compression():
    rng = np.random.default_rng(1)
    m = 15
    w = LinearWorld(
        np.eye(m) * 8 + rng.normal(size=(m, m)),
        rng.normal(size=m),
        rng.normal(size=(m, 4)),
        rng.normal(size=(3, m)),
        rng.normal(size=(m, 4)),
    )
    r = w.compile(2)
    a = rng.normal(size=4) * 0.1
    y, c, J = r.solve(a, derivative=True)
    np.testing.assert_allclose(y, w.C @ w.fresh(a), rtol=1e-11)
    for i in range(4):
        d = np.eye(4)[i] * 1.0e-6
        np.testing.assert_allclose(
            J[:, i], (r.solve(a + d)[0] - r.solve(a - d)[0]) / 2e-6, rtol=1e-6
        )
    low, bound = r.compress(1.0).apply(c)
    assert np.linalg.norm(y - low) <= bound + 1e-12


def test_near_pole_fallback_and_exact_singularity():
    eye = np.eye(2)
    w = LinearWorld(eye, np.ones(2), eye, eye)
    r = w.compile()
    value = w.evaluate(r, [-1.0 + 1e-9, 0.0])
    assert value["route"] == "global" and value["value"][0] > 1e8
    with pytest.raises(ArithmeticError):
        r.solve([-1.0, 0.0])


def test_transfer_mechanics_and_contact():
    w, D = stokes((5, 4, 4), 4)
    r = w.compile()
    _, c = r.solve(np.ones(4))
    x = w.recover(c)
    assert np.max(abs(D @ x[: D.shape[1]])) < 1e-10
    w = truss((5, 3, 3), contact_face=True)
    r = w.compile()
    for gap in [np.ones(9), -np.ones(9) * 0.01, np.linspace(-0.04, 0.01, 9)]:
        state = contact(r, gap)
        f = state["force"]
        x = w.recover(f)
        np.testing.assert_allclose(w.U.T @ x + gap, state["gap"], atol=1e-12)
        assert state["complementarity"] < 1e-9


def test_program_session():
    lab = Laboratory()
    for name in ["heat", "room", "linear"]:
        doc = json.loads(Path("examples/" + name + ".json").read_text())
        first = lab.run(doc)
        second = lab.run(doc)
        assert first["status"] == second["status"] and first["status"] != "unresolved"
        if name == "heat":
            assert len(second["evidence"]["steps"]) == 1
        if name == "room":
            assert not second["execution"]["rebuilt_columns"]
        with pytest.raises(ValueError):
            lab.run(dict(doc, unknown=True))
