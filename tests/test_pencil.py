import json

import numpy as np
import pytest

from lightcone import Board, Box, VolumeSolver
from lightcone.pencil import REFERENCE, PortBuilder, PortPencil, _mass, _scale


def fixture():
    b = Box((9, 9, 5), (5, 5, 7), pml=2)
    mask = Board(b).initial()
    end = np.full(b.cells, b.eps)
    end[3:6, 1:-1, :] = 1.6
    end[1:-1, 3:6, 1:-1] = 4.2
    return PortBuilder(b, mask, end)


def test_recover_full_bilinear_mass_and_derivatives():
    builder = fixture()
    samples = [(25.0, 0.4), (35.0, 0.1), (27.0, 0.3), (32.0, 0.6)]
    fields = [builder.add(g, t, tol=1e-13, far=False) for g, t in samples]
    pencil = builder.finish()
    direct = np.empty((len(fields), len(fields)), complex)
    for i, (g, t) in enumerate(samples):
        for j, (h, _) in enumerate(samples):
            direct[i, j] = (
                _mass(builder.box, fields[i].fields, fields[j].fields)
                * _scale(builder.box)
                * REFERENCE**2
                / (g * h)
            )
        z, dg, dt = pencil.impedance(g, t, slopes=True)
        np.testing.assert_allclose(z, complex(*fields[i].metrics["impedance_ohm"]), rtol=1e-9)
        dz = np.sum((builder.end - builder.box.eps) * fields[i].impedance_gradient)
        np.testing.assert_allclose(dt, dz, rtol=1e-7)

        def actual(freq, t=t):
            op = VolumeSolver(builder.box, freq, builder.mask)
            return complex(
                *op.solve(builder.medium(t), tol=1e-13, far=False).metrics["impedance_ohm"]
            )

        fd = (actual(g + 0.001) - actual(g - 0.001)) / 0.002
        np.testing.assert_allclose(dg, fd, rtol=2e-6)
    np.testing.assert_allclose(pencil.mass, direct, rtol=1e-8)
    clone = PortPencil.read(json.loads(json.dumps(pencil.describe(), allow_nan=False)))
    assert len(builder.traces[0]) < builder.box.unknowns / 10
    x, y = np.linspace(25, 35, 202)[:, None], np.linspace(0, 1, 129)
    z, dg, dt = clone.impedance(x, y, slopes=True)
    assert z.shape == dg.shape == dt.shape == (202, 129)
    assert np.isfinite(z).all()
    assert clone.power(31, 0.27) == pytest.approx(pencil.power(31, 0.27))
    for a, b in [(24.0, 0), (30, 1.1), (27.0, True), (np.nan, 0.2)]:
        with pytest.raises(ValueError):
            clone.power(a, b)
    doc = pencil.describe()
    doc["change"][1][0][0] += 1
    with pytest.raises(ValueError):
        PortPencil.read(doc)
    with pytest.raises(ValueError):
        builder.add(27.0, 0.7)
