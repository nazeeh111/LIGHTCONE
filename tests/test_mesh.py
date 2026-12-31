import json
from pathlib import Path

import numpy as np
import pytest

from lightcone import Box, VolumeSolver
from lightcone.check_maxwell import sparse_reference
from tools.mesh_study import GRIDS, physical


@pytest.mark.parametrize("pitch", [(5, 3), (3, 5), (5, 5)])
def test_refined_current_port_matches_unreduced_sparse_field(pitch):
    a, b = pitch
    box = Box((a, b, 3), (3, 3, 3), pml=1, step=(3 / a, 3 / b, 1 / 3))
    op = VolumeSolver(box, 30.0, np.zeros((1, 1), bool), cells_per_tile=pitch)
    # Integral weights of a constant sheet on the dual cells contained
    # within the two original transverse widths.
    weights = [0.0, 1.0, 1.0, 0.0] if b == 3 else [0.0, 0.4, 0.6, 0.6, 0.4, 0.0]
    jobs = [((0, i + 3, j + 3, 6), w) for i in range(a) for j, w in enumerate(weights) if w]
    expected = np.broadcast_to(weights, (a, b + 1))
    np.testing.assert_allclose(op.feed, expected, atol=5e-16)
    mat = np.full(box.cells, 3.5)
    mat[a // 2, :, 1] = 2.1
    result = op.solve(mat, tol=2e-12, far=False)
    direct = sparse_reference(box, 30.0, jobs, cell_eps=mat)
    for E, other in zip(result.fields, direct):
        assert np.linalg.norm(E - other) < 1e-9 * np.linalg.norm(other)
    port = sum(direct[0][i, j - 1, z - 1] * w for (_, i, j, z), w in jobs)
    voltage = -box.dx * (3 / a) * port / 2
    current = (3 / b) * box.dx**2 * box.step[2] * sum(weights)
    np.testing.assert_allclose(
        complex(*result.metrics["impedance_ohm"]), voltage / current, rtol=1e-9
    )


def test_invariants_of_physical_pattern_and_feed():
    doc = json.loads(Path("examples/patterned.json").read_text())
    for spec in GRIDS.values():
        box, mask, eps = physical(doc, spec)
        assert mask.shape == (21, 21)
        np.testing.assert_allclose(np.asarray(box.step) * box.cells, [63, 63, 25 / 3], rtol=1e-15)
        assert np.count_nonzero(eps != 3.5) == 96 * spec[0] * spec[1] * spec[2]
        assert np.isclose(eps.min(), 2.705322265625)
    for invalid in ((1, 3), (5, 3), (4, 4), (5, 5, 5), (3, True)):
        with pytest.raises(ValueError):
            VolumeSolver(Box(), 30.0, mask, cells_per_tile=invalid)


def test_refined_gradient_and_material_path():
    from lightcone import Board, compile_material

    b = Box((15, 9, 5), (5, 5, 7), step=(0.6, 1.0, 1 / 3), pml=2)
    native = Board(Box((9, 9, 5), (5, 5, 7), pml=2))
    solver = VolumeSolver(b, 30.0, native.initial(), cells_per_tile=(5, 3))
    start = solver.solve(tol=2e-13, far=False)
    d = np.zeros(b.cells)
    d[6:9, 3:6, :] = -1.0
    t = 0.0001

    def f(q):
        return complex(*solver.solve(b.eps + q * d, tol=2e-13, far=False).metrics["impedance_ohm"])

    np.testing.assert_allclose(
        (start.impedance_gradient * d).sum(), (f(t) - f(-t)) / (2 * t), rtol=2e-6
    )
    path, _ = compile_material(solver, start, b.eps + d, rank=4, tol=2e-13)
    np.testing.assert_allclose(path.predict([0.53])["impedance_ohm"][0], f(0.53), rtol=1e-8)


def test_portable_plan_material_and_reuse_key(monkeypatch):
    from types import SimpleNamespace

    import lightcone.volume as kernel
    from lightcone import Laboratory, plan
    from lightcone.dielectric import fabric
    from lightcone.refinement import resolution

    d = json.loads(Path("examples/patterned.json").read_text())
    for label, spec in GRIDS.items():
        doc = dict(d, grid=label)
        grid = plan(doc)["grid"]
        expected, _, eps = physical(doc, spec)
        assert grid["electric_components"] == expected.unknowns
        box, pitch = resolution(doc)
        active = fabric(
            box, d["pattern"], d["start_eps"], d["end_eps"], d["strength"], cells_per_tile=pitch
        )
        assert np.array_equal(active, eps)
    with pytest.raises(ValueError):
        plan(dict(d, grid="not-a-grid"))
    called = []

    class Stub:
        def __init__(self, box, frequency, tiles, *, cells_per_tile):
            called.append((box, cells_per_tile))

        def solve(self, values, initial, tol):
            return SimpleNamespace(
                checks={"relative_rhs": 1e-10},
                residual=1e-11,
                state=0,
                power_gradient=np.ones_like(values),
                metrics={},
                iterations=1,
            )

    monkeypatch.setattr(kernel, "VolumeSolver", Stub)
    lab = Laboratory()
    assert not lab.run(d)["reused_air_and_metal"]
    assert lab.run(dict(d, strength=0.2))["reused_air_and_metal"]
    r = lab.run(dict(d, grid="all"))
    assert not r["reused_air_and_metal"]
    assert len(called) == 2 and called[1][1] == (5, 5)
    assert r["power_gradient_by_column"] == [[5 * 5 * 41] * 21] * 21
