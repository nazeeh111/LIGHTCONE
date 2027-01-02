import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone import PowerSurface, band_window
from tools.replay_cosine import expand
from tools.verify_window import prove


def test_toy_window_checks_interior_exterior_and_compression_error():
    # power = (t - 1/2)^2. A spurious interior pole or exterior gap cannot pass.
    p = ({(0, 0): 1, (0, 1): -4, (0, 2): 4}, {(0, 0): 4})
    watch = {"grid": "mock", "ghz": "25"}
    req = dict(
        inner=["1/5", "4/5"],
        outer=["1/10", "9/10"],
        power_limit="1/10",
        band_ghz=["25", "35"],
        exclusions=[[watch], [watch]],
    )
    result = prove({"mock": p}, req, {"mock": Q(1, 200)})
    assert result["strength_half_width"] == ["3/10", "2/5"]
    for adjust in [
        dict(power_limit="1/8", inner=["11/100", "4/5"]),
        dict(power_limit="1/4"),
        dict(outer=["1/5", "1"]),
        dict(band_ghz=["24", "35"]),
        dict(exclusions=[[], [watch]]),
        dict(exclusions=[[watch], [dict(watch, grid="other")]]),
    ]:
        with pytest.raises((ArithmeticError, ValueError)):
            prove({"mock": p}, dict(req, **adjust))
    with pytest.raises((ArithmeticError, ValueError)):
        prove({"mock": p}, req, {"mock": Q(11, 1000)})
    bad = deepcopy(req)
    bad["exclusions"][0] = [dict(watch, ghz="36")]
    with pytest.raises(ValueError):
        prove({"mock": p}, bad)


def test_real_two_grid_material_window():
    tables = [json.loads(Path("results/cosine" + s + ".json").read_text()) for s in ("", "-all")]
    models = list(map(PowerSurface.read, tables))
    request = band_window(models)
    a, b = map(Q, request["inner"])
    assert Q(".23731") < a < Q(".23733") and Q(".25384") < b < Q(".25386")
    result = prove(
        {r["grid"]: expand(r)[:2] for r in tables},
        request,
        {r["grid"]: Q(r["bound"]["power_error"]) for r in tables},
    )
    low, high = map(Q, result["strength_half_width"])
    assert 0 < high - low < Q("0.000001")
    grid = np.linspace(25, 35, 1001)
    assert max(m.sweep(grid, np.linspace(float(a), float(b), 33)).max() for m in models) < 0.1
    with pytest.raises(ValueError):
        band_window(models * 2)
    with pytest.raises(ArithmeticError):
        band_window(models, "0.05")
