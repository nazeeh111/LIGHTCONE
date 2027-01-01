import numpy as np
import pytest

from lightcone import Board, Box, PortBuilder, VolumeSolver
from lightcone.columns import ColumnModel, ownership, prefix, search_columns


def fixture(a, b, ground=True):
    mask = Board(Box((9, 9, 5), (4, 4, 5), pml=1)).initial()
    marked = np.ones_like(mask)
    marked[0:3:2, 0:3:2] = False
    box = Box((3 * a, 3 * b, 5), (4, 4, 5), step=(3 / a, 3 / b, 1 / 3), pml=1, ground=ground)

    def direction(tiles):
        return -2.5 * np.repeat(tiles.T.repeat(a, 0).repeat(b, 1)[:, :, None], 5, axis=2)

    return box, mask, marked, direction


@pytest.mark.parametrize(
    "pitch,ground",
    [((3, 3), True), ((5, 3), False), ((3, 5), True), ((5, 5), True), ((7, 7), True)],
)
def test_partition_on_edges_and_ground(pitch, ground):
    box, metal, marked, change = fixture(*pitch, ground)
    solver = VolumeSolver(box, 26.0, metal, cells_per_tile=pitch)
    groups, ids, weights = ownership(box, pitch, metal, marked)
    original = solver.contrast()
    delta = solver.contrast(box.eps + change(marked)) - original
    np.testing.assert_array_equal(ids, np.flatnonzero(delta))
    assert len(groups) == 3
    assert np.all(weights.sum(axis=1) == 1)
    assert np.any((weights > 0) & (weights < 1))
    for j, group in enumerate(groups):
        active = np.zeros_like(marked)
        for x, y in group:
            active[y, x] = True
        expected = solver.contrast(box.eps + change(active)) - original
        np.testing.assert_allclose(weights[:, j] * delta[ids], expected[ids], atol=1e-13)
    with pytest.raises(ValueError):
        ownership(box, (3, 0), metal, marked)
    with pytest.raises(ValueError):
        ownership(box, pitch, metal, marked.astype(float))


def test_response_split_matches_cell_sensitivities_and_weighted_sums():
    box, metal, marked, change = fixture(5, 3)
    b = PortBuilder(box, metal, box.eps + change(marked), cells_per_tile=(5, 3))
    controls = [(24.9, 0.1), (35.2, 0.27), (27.4, 0.13), (31.25, 0.51)]
    fields = [b.add(f, t, tol=1e-13, far=False) for f, t in controls]
    p = b.finish()
    m = ColumnModel.recover(p, box, (5, 3), metal, marked, b.traces)
    np.testing.assert_allclose(m.operators.sum(axis=0), p.change, atol=1e-12)
    for row, (g, t) in zip(fields, controls):
        grad = m.gradient(g, t)
        expected = []
        for i in range(len(m.groups)):
            group = marked & ~m.mask(marked.shape, [i])
            expected.append(np.sum(row.power_gradient * change(group)))
        np.testing.assert_allclose(grad, expected, rtol=1e-7, atol=1e-11)
    assert prefix(m, 2).source.rank == 2
    np.testing.assert_array_equal(m.mask((3, 3)), marked)
    with pytest.raises(ValueError):
        m.subset([1, 1])
    with pytest.raises(ValueError):
        m.subset([True])
    with pytest.raises(ArithmeticError):
        ColumnModel.recover(p, box, (5, 3), metal, marked, np.array(b.traces) * 1.1)
    history = list(search_columns(m, depth=2, beam=2))
    assert [r["shapes"] for r in history] == [1, 3, 3]
