import numpy as np
import pytest

from lightcone import Board, Box, SplitCompiler
from lightcone.check_maxwell import sparse_reference
from lightcone.lift import lift
from lightcone.volume import VolumeSolver


def small(ground=True):
    return Box((9, 9, 5), (5, 5, 7), pml=2, ground=ground)


def mirrored(a):
    b = (a + a[::-1]) / 2
    return (b + b[:, ::-1]) / 2


@pytest.mark.parametrize("ground", [False, True])
def test_nonuniform_volume_vs_sparse_real_space(ground):
    b = Box((3, 3, 3), (3, 3, 3), pml=1, ground=ground)
    q = VolumeSolver(b, 30.0, np.zeros((1, 1), bool))
    cfg = mirrored(np.random.default_rng(9237).uniform(1, 4, b.cells))
    result = q.solve(cfg, tol=2e-12, far=False)
    jobs = [((0, i, j, 6), 1.0) for i in range(3, 6) for j in (4, 5)]
    direct = sparse_reference(b, 30.0, jobs, cell_eps=cfg)
    for v, w in zip(result.fields, direct):
        assert np.linalg.norm(v - w) < 1e-9 * np.linalg.norm(w)
    assert max(result.checks.values()) < 1e-8


@pytest.mark.parametrize("ground", [True, False])
def test_metal_reaction_vs_surface_lift(ground):
    b = small(ground)
    board = Board(b)
    mask = board.flip(board.initial(), 0, 0)
    sim = VolumeSolver(b, 29.0, mask)
    field = sim.solve(tol=2e-11, far=False)
    other = SplitCompiler(b)
    proj = other.compile(29.0, False, True)
    ids = np.flatnonzero(board.mask(mask))
    j = board.port.astype(complex)
    G = proj["G"]
    j[ids] = -np.linalg.solve(G[np.ix_(ids, ids)], (G @ j)[ids])
    reference = lift(other.full, 29.0, other.sources(proj["lift"], j))
    for x, y in zip(field.fields, reference):
        assert np.linalg.norm(x - y) < 1e-9 * np.linalg.norm(y)
    assert field.checks["pec_max_over_port"] < 1e-10
    again = sim.solve(np.full(b.cells, b.eps), initial=field.state, tol=2e-11, far=False)
    assert again.iterations == 0


def test_dielectric_gradient_and_changed_solution():
    b = small()
    q = VolumeSolver(b, 30.0, Board(b).initial())
    gen = np.random.default_rng(24)
    cells = mirrored(gen.uniform(1.25, 4.5, b.cells))
    ref = q.solve(cells, tol=2e-13, far=False)
    directions = [mirrored(gen.normal(size=b.cells)) for _ in range(2)]
    mask = np.zeros(b.cells)
    mask[:, :, 0] = 1
    mask[:, :, -1] = -1
    directions.append(mask)
    for d in directions:
        h = 1e-4
        p, m = [q.solve(cells + t * d, tol=2e-13, initial=ref.state, far=False) for t in (h, -h)]
        fp, fm = [complex(*x.metrics["impedance_ohm"]) for x in (p, m)]
        pp, pm = [abs(complex(*x.metrics["s11"])) ** 2 for x in (p, m)]
        np.testing.assert_allclose(
            np.sum(d * ref.impedance_gradient), (fp - fm) / (2 * h), rtol=2e-6, atol=2e-7
        )
        np.testing.assert_allclose(
            np.sum(d * ref.power_gradient), (pp - pm) / (2 * h), rtol=2e-5, atol=2e-9
        )
    changed = cells.copy()
    changed[3:6, 3:6, :] = 1.0
    warm = q.solve(changed, initial=ref.state, tol=2e-11, far=False)
    cold = q.solve(changed, tol=2e-11, far=False)
    np.testing.assert_allclose(warm.metrics["s11"], cold.metrics["s11"], atol=1e-9)
    assert abs(complex(*warm.metrics["s11"]) - complex(*ref.metrics["s11"])) > 1e-4


def test_rejects_bad_inputs_and_failed_iteration(monkeypatch):
    b = small()
    board = Board(b)
    bad = board.initial()
    bad[0, 0] = True
    with pytest.raises(ValueError):
        VolumeSolver(b, 30.0, bad)
    with pytest.raises(ValueError):
        VolumeSolver(b, 30.0, np.ones_like(bad))
    q = VolumeSolver(b, 30.0, board.initial())
    asym = np.ones(b.cells)
    asym[0, 0, 0] = 2
    for v in (
        asym,
        asym[:1],
        np.zeros(b.cells),
        np.full(b.cells, np.nan),
        np.full(b.cells, 1.0 - 1j),
    ):
        with pytest.raises(ValueError):
            q.solve(v, far=False)
    with pytest.raises(ValueError):
        q.solve(tol=1e-4, far=False)
    with pytest.raises(ValueError):
        q.solve(initial=np.zeros(q.size + 1))
    with pytest.raises(ArithmeticError):
        q.solve(restart=1, cycles=1, far=False)
    # A converged Krylov residual alone cannot excuse a failed PEC check.
    monkeypatch.setattr(q, "_measure", lambda *_: ([], {}, {"pec_max_over_port": 0.008}))
    with pytest.raises(ArithmeticError, match="Maxwell checks"):
        q.solve(far=False)
