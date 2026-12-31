import json

import numpy as np
import pytest

from lightcone import Board, Box
from lightcone.dielectric import MaterialPath, compile_material
from lightcone.volume import VolumeSolver


def setup():
    b = Box((9, 9, 5), (5, 5, 7), pml=2)
    q = VolumeSolver(b, 30.0, Board(b).initial())
    ref = q.solve(tol=2e-13, far=False)
    end = np.full(b.cells, b.eps)
    end[3:6, 2:-2, 1:4] = 1.8
    end[1:-1, 1:-1, 0] = 5.25
    return q, ref, end


def test_compact_reciprocal_response_roundtrip_and_gradient():
    q, ref, end = setup()
    path, history = compile_material(q, ref, end, rank=6, tol=2e-13)
    assert len(history) == path.rank == 6
    copy = MaterialPath.read(json.loads(json.dumps(path.describe(), allow_nan=False)))
    t = np.linspace(0, 1, 4097)
    original = path.predict(t)
    response = copy.predict(t)
    for k in response:
        assert np.array_equal(response[k], original[k])
    fd = ref.impedance_gradient.ravel() @ (end - q.box.eps).ravel()
    # At the interval endpoint use a second-order one-sided stencil.
    # A first-order difference loses accuracy to curvature even around 1e-6.
    for h in (1e-4, 1e-5):
        z0, z1, z2 = copy.predict([0, h, 2 * h])["impedance_ohm"]
        np.testing.assert_allclose((-3 * z0 + 4 * z1 - z2) / (2 * h), fd, rtol=1e-7, atol=1e-8)
    raw = []
    corrected = []
    for j in (0, 732, 1829, 3901, 4096):
        result = q.solve(q.box.eps + t[j] * (end - q.box.eps), tol=2e-13, far=False)
        actual = complex(*result.metrics["impedance_ohm"])
        raw.append(abs(response["raw_impedance_ohm"][j] - actual))
        corrected.append(abs(response["impedance_ohm"][j] - actual))
    assert max(corrected) < 1e-6 and max(corrected) < max(raw)
    assert path.describe()["status"] == "estimate"


def test_single_material_change_and_bad_paths():
    q, ref, end = setup()
    one = compile_material(q, ref, end, rank=1)[0]
    for invalid in ([], [1.2], [-0.1], [True], [np.nan], [0.0 + 0.1j], [[0.5]]):
        with pytest.raises(ValueError):
            one.predict(invalid)
    bad = one.describe()
    bad["status"] = "certified"
    with pytest.raises(ValueError):
        MaterialPath.read(bad)
    bad = one.describe()
    del bad["gram"][0]
    with pytest.raises(ValueError):
        MaterialPath.read(bad)
    with pytest.raises(ValueError):
        compile_material(q, ref, np.full(end.shape, 3.5))
    with pytest.raises(ValueError):
        compile_material(q, ref, end, rank=0)
    other = VolumeSolver(q.box, 31.0, Board(q.box).initial())
    with pytest.raises(ValueError):
        compile_material(other, ref, end)
    # Degenerate operator on the excited subspace at strength one.
    stress = one.describe()
    mat = np.asarray(stress["reduced"])
    mat[..., 2, :] = mat[..., 1, :]
    stress["reduced"] = mat.tolist()
    with pytest.raises(ArithmeticError):
        MaterialPath.read(stress).predict([1])
