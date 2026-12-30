from pathlib import Path

import numpy as np
import pytest

from lightcone import CompiledFamily, FrequencyModel, antenna_model, predicted_reflection


def test_analytical_derivative_and_preconditioning():
    x = np.linspace(0.0, 4.0, 15)
    A = np.array([[3, 7], [2, 1]], complex)
    B = np.array([[0.5, 0], [2, 1]], complex)

    def actual(t):
        return A / (t + 1.3j) + B / (t - 2.5 + 1j)

    model = FrequencyModel.fit(x, np.stack([actual(t) for t in x]), 7, [0.07, 0.1])
    for t in [*model.nodes, 1.32, 2.18, 3.88]:
        M, dM = model(t, True)
        np.testing.assert_allclose(M, actual(t), atol=1.0e-11)
        np.testing.assert_allclose(dM, -A / (t + 1.3j) ** 2 - B / (t - 2.5 + 1j) ** 2, atol=1.0e-10)
    with pytest.raises(ValueError):
        model(4.01)
    with pytest.raises(ValueError):
        FrequencyModel.fit(x[::-1], np.ones((len(x), 4, 4)), 5)
    c = FrequencyModel.fit(x, np.ones((len(x), 2, 2)), 3)
    assert len(c.nodes) == 1
    np.testing.assert_array_equal(c(3.0), np.ones((2, 2)))


@pytest.mark.archive
def test_loaded_prediction_and_frequency_derivative():
    path = Path("dist/LIGHTCONE-family.npz")
    if not path.exists():
        pytest.skip("install the optional 41-frequency operator")
    f = CompiledFamily(path)
    model = antenna_model(f)
    s = f.solve(1802, 0.1)
    assert max(x["residual"] for x in s) < 1.0e-9
    for g in (25.75, 30.0, 34.5):
        p = predicted_reflection(f, model, 1802, g, 0.1)
        assert p["status"] == "estimate"
        assert abs(p["reflection_db"] - s[int((g - 25) * 4)]["reflection_db"]) < 1.0e-5

        def power(t):
            return predicted_reflection(f, model, 1802, t, 0.1)["power"]

        fd = (power(g + 1.0e-5) - power(g - 1.0e-5)) / (2.0e-5)
        assert abs(fd - p["slope_per_ghz"]) < 1.0e-7
    for code in (-1, 4096, True):
        with pytest.raises(ValueError):
            f.solve(code)
