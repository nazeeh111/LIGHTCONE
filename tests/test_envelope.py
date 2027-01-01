import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

from lightcone import CosineSurface
from tools.audit_spectra import check_stream
from tools.verify_envelope import collapse, defeat, sampled_minimax
from tools.verify_path import value


def read(key):
    return json.loads(Path("results/" + key + ".json").read_text())


def test_selected_peak_cannot_be_replaced_by_an_arbitrary_valid_point():
    surface, study, record = map(read, ("cosine", "pencil", "peak-stream"))
    corrupt = deepcopy(record)
    row = next(r for r in corrupt["controls"] if r["index"] == corrupt["sampled_best"])
    row.update(
        column=100000,
        ghz="35",
        peak=0.01562229281148762,
        pencil=0.01562229281148762,
        projected_interval=["15622291986707/1000000000000000", "3905573409067/250000000000000"],
    )
    with pytest.raises(ValueError, match="counterexample"):
        check_stream(corrupt, study, surface)
    del corrupt["scan"]
    with pytest.raises((ValueError, KeyError)):
        check_stream(corrupt, study, surface)


def test_sampled_integer_counterexamples_and_sparse_columns():
    surface = read("cosine")
    n = 120
    design = CosineSurface(surface)
    m = design.sweep(np.linspace(25, 35, n + 1), np.linspace(0, 1, n + 1))
    j = int(m.max(axis=1).argmin())
    rows = [dict(index=k, column=int(vals.argmax())) for k, vals in enumerate(m)]
    answer = sampled_minimax(surface, rows, n, j)
    assert answer["unique_best"] == j
    # Using a different legitimate row's own maximum cannot certify it as best.
    with pytest.raises(ValueError, match="counterexample"):
        sampled_minimax(surface, [rows[0], rows[j], rows[n]], n, 0)
    for k in [0, 8, 30, 98, 120]:
        for i in (0, 20, 83, n):
            for fixed, x, r in [(True, i, k), (False, k, i)]:
                p, d = collapse(surface["factors"], Q(x, n), fixed)
                assert value(p, r, n) / value(d, r, n) == pytest.approx(m[k, i], abs=1e-10)
    # A zero at 1/2 is allowed between grid points only.
    assert defeat([[1, -4, 4]], 99, 0, 99) > 0
    with pytest.raises(ValueError):
        defeat([[1, -4, 4]], 100, 0, 100)


def test_second_proof_from_cosine_coefficients_and_a_global_gap():
    from tools.replay_cosine import decision

    chart = read("cosine")
    record = read("peak-stream")
    result = check_stream(record, read("pencil"), chart)
    assert result["certificate"]["unique_best"] == 32246
    assert result["certificate"]["row_coverage"] == 3
    for name in ("band-proof", "continuous-proof"):
        r = read(name)
        fast = decision([chart], r["request"], with_budget=True)
        assert fast["lower_cover"] > 0
        assert fast["charged_error"] == chart["bound"]["power_error"]
        assert fast["worst_power"] == [r["request"]["lower"], r["request"]["upper"]]
        damaged = deepcopy(r["request"])
        damaged["center"] = "1/2"
        with pytest.raises(ValueError):
            decision([chart], damaged, with_budget=True)
    altered = deepcopy(chart)
    altered["factors"]["d"][0][0] *= -1
    with pytest.raises(ValueError):
        decision([altered], read("band-proof")["request"])


def test_omitted_or_invalid_decision_timings_cannot_substantiate_a_comparison():
    from tools.audit_spectra import metrics

    for key in ("continuous", "band-design"):
        doc = read(key)
        stages = ("proposal_cost", "verification_cost")
        assert metrics(doc, stages)["wall_s"] > 0
        with pytest.raises((ValueError, KeyError)):
            metrics(dict(doc, verification_cost={}), stages)
        doc["proposal_cost"]["cpu_s"] = float("nan")
        with pytest.raises(ValueError):
            metrics(doc, stages)
