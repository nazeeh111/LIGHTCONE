from copy import deepcopy
from fractions import Fraction as Q

import pytest

from lightcone import uniform_offsets
from tools.verify import replay
from tools.verify_cutoffs import read
from tools.verify_offsets import verify
from tools.verify_oracle import check


def test_independent_fields_and_changed_assumptions():
    doc = read("examples/periodic.json")
    foil = read("results/periodic-fields.json")
    answer = check(doc, foil)
    assert [row["winner"] for row in answer] == ["left", "right", "left", "right", "right"]
    for row in answer:
        a, b = map(Q, row["gap"])
        assert 0 <= b - a < Q(1, 100000)
    for column in ("interval", "rows", "power"):
        fake = deepcopy(foil)
        row = fake["checks"][1]["left"]
        if column == "rows":
            row["rows"][0][-1] = "1234"
        elif column == "interval":
            row["interval"] = ["0", "1"]
        else:
            row["power"] = 2.0
        with pytest.raises(ValueError):
            check(doc, fake)
    with pytest.raises(ValueError):
        check(dict(doc, loss="0.001"), foil)


def test_uniform_distinct_from_arbitrary_and_reversal():
    doc = read("examples/periodic.json")
    a, b = (read(f"results/bias-{k}.json") for k in [112, 113])
    first = replay(a, dict(doc, cutoff=112))["checked"]
    assert first["kind"] == "preference changes"
    lo, hi = map(Q, first["scale"])
    assert hi - lo == Q(1, 10000)
    second = verify(dict(doc, cutoff=113), b)
    assert second["kind"] == "uniform winner" and second["winner"] == "left"
    assert Q(second["lower"]) > Q(1, 10)
    for change in ("outside", "width", "bound", "winner", "hole", "unpriced"):
        x = deepcopy(a if change in ("outside", "width", "bound") else b)
        w = x["witness"]
        match change:
            case "outside":
                w["point"][2] = "0.1"
            case "width":
                x["claim"]["scale"][1] = "1/3"
            case "bound":
                w["safe_rows"][0][3] = "0"
            case "winner":
                x["claim"]["winner"] = "right"
            case "hole":
                w[1]["common"][0] = "0.01"
            case "unpriced":
                w.pop()
        with pytest.raises(ValueError):
            verify(x["world"], x)


def test_end_to_end_on_constant_pairs():
    doc = read("examples/periodic.json")
    doc.update(
        drive=[[0, 0, 0, 0, 1, 0]],
        left=dict(constant=2, cosines=[]),
        right=dict(constant=1, cosines=[]),
        margin=0,
        loss=1,
        shared=0,
        independent="0.8",
    )
    result = uniform_offsets(doc, bins=1000)
    claim = verify(doc, result)
    a, b = map(Q, claim["scale"])
    assert a < Q(5, 8) < b
    assert claim["nominal"] == "right"
    q = dict(doc, independent="0.01")
    outcome = uniform_offsets(q)
    assert verify(q, outcome)["winner"] == "right"
    tie = dict(q, left=q["right"])
    assert verify(tie, uniform_offsets(tie))["status"] == "unresolved"
    with pytest.raises(ValueError):
        uniform_offsets(q, result)
