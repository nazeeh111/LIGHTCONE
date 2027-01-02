"""Use unrelated assembly and exact integer scatter to challenge the acceptance code."""

import struct
from fractions import Fraction as Q
from itertools import product

import numpy as np
import pytest

from lightcone import Board, Box, VolumeSolver
from lightcone.excitation import needed, power_enclosure, probe, rank
from lightcone.yee import DrivenBox
from lightcone.yee_stencil import UNIT, assemble, integers


def small(ground=True):
    box = Box((9, 9, 5), (5, 5, 7), pml=2, ground=ground)
    mask = Board(box).initial()
    cells = np.full(box.cells, 3.5)
    cells[3:6, 3:6] = 2.05
    op = VolumeSolver(box, 25.46, mask)
    return DrivenBox(op), assemble(box, 25.46, mask, cells, (3, 3)), cells


def product_pair(a, b):
    x, y = a
    p, q = b
    return (x * p - y * q, x * q + y * p)


def combine(a, b, s=1):
    return a[0] + s * b[0], a[1] + s * b[1]


def reference(st, x, b):
    """Build each curl row once, then scatter its rounded value to electric edges."""
    X, Y, Z = st.dimensions
    node = [X, Y, Z]
    edge = [X + 1, Y, Z + 1]
    bases = [0, X + 1, X + 1 + Y]
    u = [tuple(map(int, p)) for p in x]
    rhs = [tuple(map(int, p)) for p in b]

    def rounded(pair):
        return tuple((t + UNIT // 2) // UNIT for t in pair)

    rows = {}
    j = 0
    for c in range(3):
        shape = [edge[k] if k == c else node[k] for k in range(3)]
        for z, i, h in product(range(shape[2]), range(shape[0]), range(shape[1])):
            here = [i, h, z]
            # Scatter an electric edge into four incident oriented faces.
            for d in range(3):
                if d == c:
                    continue
                face = 3 - c - d
                sign = 1 if (d + 1) % 3 == c else -1
                for k in (here[d], here[d] + 1):
                    if k >= edge[d]:
                        continue
                    w = here.copy()
                    w[d] = k
                    a = tuple(sign * int(v) for v in st.weights[bases[d] + k, here[d] + 1 - k])
                    rows.setdefault((face, *w), []).append((j, a))
            j += 1
    assert j == len(st.mass)
    y = [(0, 0)] * len(u)
    for row in rows.values():
        acc = (0, 0)
        for idx, a in row:
            acc = combine(acc, product_pair(a, u[idx]))
        h = rounded(acc)
        for idx, a in row:
            y[idx] = combine(y[idx], product_pair(a, h))
    for i, mass in enumerate(st.mass):
        y[i] = combine(y[i], product_pair((int(mass), 0), u[i]), -1)
    for i, face in enumerate(st.metal, j):
        y[face] = combine(y[face], product_pair((UNIT, 0), u[i]), -1)
        a = product_pair((0, int(st.diag[i - j])), u[i])
        y[i] = combine(a, product_pair((UNIT, 0), u[face]), -1)
    return [
        rounded(combine(product_pair((UNIT, 0), v), w, -1)) for v, w in zip(rhs, y, strict=True)
    ]


def test_native_staggered_curl_matches_exact_scatter():
    model, st, _ = small()
    g = np.random.default_rng(6)
    source = (
        g.integers(-(1 << 29), 1 << 29, (st.size, 2)).astype(float).view(complex).ravel() / 2**29
    )
    trial = g.normal(size=(model.size, 2)).view(complex).ravel()
    bits = 49
    result, r = st.evaluate(trial, source, bits=bits, residual=True)
    x, b = integers(trial, bits), integers(source, bits)
    full = reference(st, x, b)
    assert np.array_equal(r, np.array(full))
    for array, key in [(r, "residual_sq"), (x, "field_sq")]:
        assert sum(int(q) ** 2 for q in array.ravel()) == int(result[key])
    y = (0, 0)
    for f, s, v in zip(x, b, full, strict=True):
        y = combine(y, product_pair(tuple(map(int, f)), combine(tuple(map(int, s)), v)))
    assert list(map(str, y)) == result["corrected"]
    assert y[0].bit_length() > 100


def test_probe_against_direct_walsh_formula():
    n = 79
    rng = np.random.default_rng(811)
    packed = rng.bytes(needed(n))
    values = probe(n, packed)
    for i in (0, 1, 15, 30, 53, 78):
        neg = (packed[12 * 32768 + i // 8] >> (i % 8)) & 1
        acc = [0, 0]
        for j, a, b in struct.iter_unpack("<III", packed[: 12 * 32768]):
            sign = (-1) ** (neg + (i & j).bit_count())
            for k, v in enumerate((a, b)):
                acc[k] += sign * (2 * v + 1 - 2**32)
        assert values[i] == complex(*acc) / 2**40
    assert np.array_equal(values, probe(n + 3, packed + b"00")[:n])
    with pytest.raises(ValueError):
        probe(n, packed[:-1])
    with pytest.raises(ValueError):
        needed(2**24 + 1)


@pytest.mark.parametrize("ground", [False, True])
def test_random_and_port_solve_compare_independent_real_space(ground):
    view, st, cells = small(ground)
    ref = view.op.solve(cells, far=False, tol=2e-12)
    z = probe(st.size, np.random.default_rng(472).bytes(needed(st.size)))
    u = view.solve(cells, st.port, tol=1e-9).values
    w = view.solve(cells, z, tol=1e-11).values
    signal = st.evaluate(u, st.port)
    aux = st.evaluate(w, z)
    answer = power_enclosure(st.size, st.zscale, signal, aux, drift=Q(1, 10**13))
    assert answer["status"] == "probabilistic"
    assert Q(answer["probe_residual"]) < Q(1, 10**7)
    assert abs(st.port @ w - z @ u) < 1e-5
    a, b = map(Q, answer["power"])
    measured = abs(complex(*ref.metrics["s11"])) ** 2
    assert float(a) <= measured <= float(b)
    assert b - a < Q(1, 10000)
    assert rank(answer, answer) == dict(status="unresolved")
    bad = st.evaluate(w * 1.0001, z)
    assert power_enclosure(st.size, st.zscale, signal, bad)["status"] == "unresolved"
    assert (
        power_enclosure(st.size, st.zscale, signal, aux, drift=Q(1, 10))["status"] == "unresolved"
    )
    assert rank(answer, dict(status="unresolved"))["status"] == "unresolved"
    assert abs(view.zscale - 1j * st.zscale) < 1e-12
    assert np.max(abs(view.port() - st.port)) < 1e-12


def test_range_checks_fail_closed():
    sim, st, cells = small()
    with pytest.raises(ValueError):
        st.evaluate(st.port, np.full(st.size, 0.1))
    with pytest.raises(ValueError):
        st.evaluate(np.full(st.size, 2**21), st.port)
    with pytest.raises(ValueError):
        sim.solve(cells, st.port[1:])
    with pytest.raises(ValueError):
        st.evaluate(st.port, st.port, bits=32)
    st.metal[0] = st.metal[1]
    with pytest.raises(ArithmeticError):
        st.evaluate(st.port, st.port)


def test_public_probe_and_independent_replay():
    from lightcone.yee_stencil import digest
    from tools.check_forcing import independent_forcing
    from tools.excitation_study import entropy
    from tools.verify_yee import ROOT, audit, budget, read
    from tools.verify_yee_mesh import check

    plan, draw, tables, record = [
        read(ROOT / f"yee-{key}.json") for key in ("plan", "draw", "tables", "nominal")
    ]
    assert budget() < Q(1, 10**7)
    buf = entropy(plan, draw)
    for size in (1, 79, 1024, 1031):
        digest1 = digest(integers(probe(size, buf), 40))
        assert independent_forcing(size, buf) == digest1
    score = audit(plan, draw, tables, record)
    assert [row["winner"] for row in score["real_mesh"]] == ["left", "right"]
    assert Q(score["real_mesh"][0]["lead"]) > Q(67, 10000)
    assert Q(score["real_mesh"][1]["lead"]) > Q(625, 100000)
    assert len(check(plan, tables)) == 10
    # The derivative change is a single unit of 2^-56.
    tables["axes"]["nominal"]["weights"][0][1][0] += 1
    with pytest.raises(ValueError):
        check(plan, tables, "nominal")


def test_level_sets_and_port_diagnostic():
    from tools.verify_yee import ROOT, check, enclosure, holds, interval, read
    from tools.verify_yee_mesh import tag

    plan, tables, record = [read(ROOT / f"yee-{key}.json") for key in ("plan", "tables", "nominal")]
    assert enclosure((Q(0), Q(0)), Q(51)) is None
    assert holds((Q(50), Q(0)), 1, Q(0), False)
    assert not holds((Q(50), Q(0)), 1, Q(1, 100000), False)
    assert holds((Q(50), Q(0)), 1, Q(1, 99**2), True)
    assert not holds((Q(50), Q(0)), 1, Q(1, 100**2), True)
    assert holds((Q(-60), Q(0)), Q(1), Q(12100, 9**2), True)
    saved = read(ROOT / "diagnostic-24.json")
    target = plan["operators"][0]
    row = record["observations"][0]
    bridge = check(plan, tables, "nominal")[0]
    forcing = row["probe"]["integers"]["forcing"]
    assert tag(saved["operator"]) == tag(target)
    for i, item in enumerate(saved["trials"]):
        x = dict(row, signal=item, answer=item["corrected"])
        digital, mesh = interval(target, x, bridge, forcing)
        value = sum(Q(v) ** 2 for v in item["physical"]["s11"])
        assert (digital[0] <= value <= digital[1]) == (i > 0)
        assert mesh[0] <= value <= mesh[1]
    row["answer"]["power"][1] = "0"
    with pytest.raises(ValueError):
        interval(target, row, bridge, forcing)
