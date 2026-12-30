import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone.thermal import solve_heat
from tools import verify_projection as check
from tools.certify_family import condition, product
from tools.verify_heat import verify


def exact(z):
    return Q(float(z.real)), Q(float(z.imag))


def dot(a, b, c=0j):
    x, y = exact(c)
    for u, v in zip(a, b):
        ar, ai = exact(u)
        br, bi = exact(v)
        x += ar * br - ai * bi
        y += ar * bi + ai * br
    return x, y


def test_enclosed_products_and_precision_loss():
    rng = np.random.default_rng(17)
    for e in [0, 25, -37, 46, -55]:
        A = (rng.normal(size=(5, 17)) + 1j * rng.normal(size=(5, 17))) * 2.0**e
        B = (rng.normal(size=(17, 6)) + 1j * rng.normal(size=(17, 6))) * 2.0 ** (-e)
        for C in [None, -A @ B, np.ones((5, 6), complex)]:
            center, radius = product(A, B, C, 2)
            for i, j in np.ndindex(center.shape):
                expected = dot(A[i], B[:, j], C[i, j] if C is not None else 0j)
                assert all(
                    abs(u - v) <= Q(float(radius[i, j]))
                    for u, v in zip(expected, exact(center[i, j]))
                )
    with pytest.raises(ArithmeticError):
        product(np.array([[1.0e240]]), np.eye(1))


def test_exact_defect_bound():
    rng = np.random.default_rng(7)
    for n in [1, 4, 23]:
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        R = np.linalg.inv(A)
        d = check.defect(R, A)
        left = max(
            sum(sum(map(abs, dot(R[i], A[:, j], -int(i == j)))) for j in range(n)) for i in range(n)
        )
        assert left <= d < 1e-8
        assert check.defect(3 * R, A) > 1
    with pytest.raises(ArithmeticError):
        check.defect(np.array([[np.nan]]), np.eye(1))


def test_reject_malformed_measurement_and_false_total():
    row = dict(s11=[0.07, -0.20, 10, 22], directivity=999, objective=999)
    with pytest.raises(ValueError):
        check.named_values(row)
    with pytest.raises(ValueError):
        check.named_values(dict(row, s11=[0.07, True]))
    record = json.loads(Path("results/certificates.json").read_text())
    check.check_total(record["checks"], 98.672836969, 1.0e-7)
    with pytest.raises(ArithmeticError):
        check.check_total(record["checks"], 99, 1.0e-7)


def test_reject_corrupt_heat_input_or_witness():
    doc = json.loads(Path("examples/heat.json").read_text())
    obj = solve_heat(doc)
    assert verify(doc, obj)["status"] == "certified"
    with pytest.raises(ValueError):
        verify(dict(doc, scope="physical"), obj)
    obj["witness"]["values"][0] += 1
    with pytest.raises(ValueError):
        verify(doc, obj)
    physical = dict(doc, scope="physical")
    assert verify(physical, solve_heat(physical))["status"] == "unresolved"


def test_root_interval_on_small_exact_system():
    # Exact complex 2x2 root with a nonempty coupling to the optional coordinates.
    G = np.array([[2, 1, 1j, 2], [1, 3j, 1, 1], [1j, 1, 2, 3], [2, 1, 3, 1]], complex)
    L = np.arange(4, dtype=complex) * 1j
    plan = ([0, 1], [2], [3], np.array([1]), np.array([1]))
    M, rad, _ = condition(G, L, plan)
    for i, row in enumerate(np.vstack((G[2:], L))):
        for j in [2, 3]:
            # Inverse of [[2,1],[1,3i]] is [[3i,-1],[-1,2]]/(-1+6i).
            x, y = dot(row[:2], np.array([[3j, -1], [-1, 2]]) @ G[:2, j])
            a, b = exact(row[j])
            real, imag = a - (-x + 6 * y) / 37, b - (-6 * x - y) / 37
            u, v = exact(M[i, j - 2])
            assert max(abs(real - u), abs(imag - v)) <= Q(float(rad[i, j - 2]))


def test_port_weights_and_relabelled_measurements():
    from lightcone.antenna import Board
    from tools.certify_family import verified_rows

    doc = json.loads(Path("results/antenna.json").read_text())
    candidate = json.loads(Path("results/discovery.json").read_text())
    b = Board()
    ids = np.flatnonzero(b.port)
    assert check.PORT == dict(indices=ids.tolist(), binary64=[float(b.port[i]).hex() for i in ids])
    assert np.array_equal(check.geometry(candidate["tiles"])[2], b.port[ids])
    verified_rows(doc, candidate)
    candidate["full_checks"][0]["measurements"]["ghz"] = 35.0
    with pytest.raises(ValueError):
        verified_rows(doc, candidate)
    with pytest.raises(ValueError):
        check.check_port(dict(port={"indices": [991, 1023], "binary64": [2.0, 1.0]}))


def test_exact_tolerances_in_certified_worlds():
    from lightcone.lattice import solve_lattice
    from lightcone.spectral import solve_spectral
    from tools.verify import replay

    for name, solver in [
        ("heat", solve_heat),
        ("crystal", solve_spectral),
        ("bulk", solve_lattice),
    ]:
        d = json.loads(Path("examples", name + ".json").read_text())
        receipt = json.loads(Path("results", name + "-proof.json").read_text())
        rounded = dict(d, tolerance=float(Q(d["tolerance"])))
        with pytest.raises(ValueError):
            solver(rounded)
        with pytest.raises(ValueError):
            replay(dict(receipt, world=rounded), rounded)
