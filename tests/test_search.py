import json
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest

from lightcone import Board, Family, Pivots
from lightcone.family import measurements, paired, sweep
from lightcone.planner import estimate, synthesize
from lightcone.search import draws


def test_reverse_tiny_and_large_units():
    for scale in [1e-6, 1.0, 1e8]:
        obj = Pivots(np.array([[2.0, 1.0], [1.0, 3.0]]) * scale, [1, 0], [0, 1], depth=3)
        p = obj.edit([1])
        assert obj.stats["revision"] == 0
        assert abs(p[0] / scale - 5 / 3) < 1e-13
        obj.edit([1], True)
        u, z = obj.edit([1], True)
        assert abs(u / scale - 2) < 1e-13 and abs(z) < 1e-12


def test_stress_indefinite_reversals_and_folds():
    rng = np.random.default_rng(11)
    n = 73
    G = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    G = (G + G.T) / 200 + np.eye(n) * 0.05j
    v = rng.normal(size=n)
    p = rng.normal(size=n) + 1j * rng.normal(size=n)
    obj = Pivots(G, v, p, depth=31)
    active = np.zeros(n, bool)
    for t in range(250):
        ids = np.sort(rng.choice(n, int(rng.integers(1, 9)), False))
        state = active.copy()
        state[ids] ^= True
        j = v.astype(complex)
        j[state] -= np.linalg.solve(G[np.ix_(state, state)], G[state] @ v)
        expected = (v @ G @ j, p @ j)
        before = obj.edit()
        est = obj.edit(ids, t % 3 != 0)
        np.testing.assert_allclose(expected, est, rtol=1e-7, atol=1e-8)
        if t % 3:
            active = state
        else:
            assert before == obj.edit()
    assert obj.stats["folds"] > 0


def test_singular_and_invalid_edits_leave_observations():
    obj = Pivots(np.diag([1.0, 0.0]), [1, 0], [1, 1])
    for ids in [[0, 0], [1, 0], [1], [-1], [1.5], [2]]:
        before = obj.edit()
        with pytest.raises((ValueError, ArithmeticError)):
            obj.edit(ids, True)
        assert obj.edit() == before and obj.stats["revision"] == 0


def test_synthesized_order_beats_all_static_permutations():
    c = np.array([1, 2, 4, 8, 3, 5, 9, 10, 12, 8, 4, 4, 8, 2])
    policy, cost = synthesize(c, 4, 3)
    assert cost == estimate(c, 4, policy, 3)
    for p in permutations(range(4)):
        prog = np.repeat(p, [1, 2, 4, 8])
        assert cost <= estimate(c, 4, prog, 3)


def test_global_exhaustion_of_trajectory_and_rng():
    b = Board()
    r = json.loads(Path("results/antenna.json").read_text())["search"]
    rng = draws()
    rows = b.initial()
    old = r["initial_score"]
    last = -1
    pending = list(range(120))
    accepted = 0
    for x, y, score, accept in r["history"]:
        while pending:
            remaining = len(pending)
            while True:
                product = next(rng) * remaining
                if product % (1 << 32) >= (1 << 32) % remaining:
                    break
            idx = product >> 32
            pick = pending[idx]
            pending[idx] = pending[-1]
            pending.pop()
            if pick != last and pick != 119:
                break
        assert (pick % 11, pick // 11) == (x, y)
        last = pick
        assert accept == (score < old)
        if accept:
            rows = b.flip(rows, x, y)
            accepted += 1
            pending = list(range(120))
            old = score
    assert old == r["score"] and b.rows(rows) == r["tiles"] and accepted == 95
    assert len(set((x, y) for x, y, _, a in r["history"][-119:] if not a)) == 119


def test_shared_edge_pair_preparation():
    b = Board()
    m = b.read("examples/stanford.txt")
    specs, edits = paired(b, m)
    assert len(specs) == 7140
    for i in list(range(119)) + list(range(119, len(specs), 51)):
        trial = m.copy()
        for pos in specs[i]:
            trial = b.flip(trial, *pos)
        np.testing.assert_array_equal(edits[i], np.flatnonzero(b.mask(trial) ^ b.mask(m)))


def test_native_family_and_sweep_agree_with_fresh():
    from lightcone import Box

    b = Board(Box(cells=(15, 15, 5)))
    n = len(b.port)
    rng = np.random.default_rng(7)
    Z = rng.normal(size=(n, n)) * 0.0001 + 1j * rng.normal(size=(n, n)) * 0.0003
    M = Z + Z.T - 0.01 * np.eye(n)
    r = dict(G=M, L=rng.normal(size=n) * 1e-8, ghz=30.0)
    family = Family(b, b.initial(), [(0, 0), (1, 0), (1, 1), (2, 1)])
    root, ctrl = family.compile(r)
    order, cost = synthesize(ctrl, 4)
    vals = family.evaluate(r, (root, ctrl), order)
    for code, row in enumerate(vals):
        full = b.solve(r, family.map(code))[0]
        np.testing.assert_allclose([*full["s11"], full["directivity"], full["objective"]], row)
    independent = sweep(root, [np.flatnonzero(ctrl & i) for i in range(16)], 3)
    np.testing.assert_allclose(vals, measurements(b, 30.0, independent))
    with pytest.raises(ArithmeticError):
        family.evaluate(r, (root, ctrl), np.zeros(15, dtype=int))
    with pytest.raises(ValueError):
        family.evaluate(r, (root, ctrl), [1, 2, 3])
