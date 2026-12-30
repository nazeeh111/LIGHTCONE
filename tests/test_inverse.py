import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import pytest

from lightcone import InverseSession, Laboratory, compile_inverse, solve_inverse
from tools.verify import replay
from tools.verify_inverse import verify
from tools.verify_spectral import PI


def tiny():
    doc = json.loads(Path("examples/identify.json").read_text())
    doc["world"].update(
        lengths=[1, 1, 1],
        conductivity=[1, 1, 1],
        probe=["1/2"] * 3,
        source=[dict(mode=[1, 1, 1], amplitude=3)],
        reaction=dict(constant=1, cosines=[]),
        max_modes=1,
    )
    doc["harmonic"] = [0, 0, 0]
    doc["observation"] = dict(reading="0.0975", measurement="1e-9", model="2e-9")
    return doc


def test_negative_slope_analytic_bounds_and_both_meter_endpoints():
    doc = tiny()
    curve, _, _ = compile_inverse(doc)
    assert curve.slope_floor > 0 and curve.coefficients[1] < 0
    for i in range(-32, 33):
        t = Q(i, 64)
        lo, hi = curve.at(t)
        for pi in (PI, PI + Q("1e-36")):
            assert lo <= 3 / (3 * pi**2 + 1 + t) <= hi
    with pytest.raises(ValueError):
        curve.at("501/1000")
    clone = solve_inverse(doc)
    check = verify(doc, clone)
    assert check["status"] == "certified"
    a, b = map(Q, check["interval"])
    for y in (Q("0.097499997"), Q("0.097500003")):
        for pi in (PI, PI + Q("1e-36")):
            assert a <= 3 / y - 1 - 3 * pi * pi <= b


def test_reuse_incompatible_large_noise_band_edge_and_budget():
    doc = tiny()
    lab = Laboratory()
    first = lab.run(doc)
    assert replay(first, doc)["status"] == "certified"
    first["evidence"]["witness"]["columns"][0][0] = "0x0.0p+0"
    for k, v, reason, state in [
        ("measurement", "1e-6", "parameter interval exceeds requested width", "unresolved"),
        ("reading", "-1", "incompatible reading", "certified"),
        ("measurement", "0.2", "the range does not enclose every admissible reading", "unresolved"),
    ]:
        change = dict(doc, observation={**doc["observation"], k: v})
        out = lab.run(change)
        assert out["evidence"]["steps"][0]["action"] == "reuse uniform enclosure"
        c = replay(out, change)["checked"]
        assert (c["conclusion"], c["status"]) == (reason, state)
    narrow = dict(doc, tolerance="1e-16")
    assert replay(lab.run(narrow), narrow)["status"] == "unresolved"
    doc["world"]["reaction"]["constant"] = 2
    edited = lab.run(doc)
    assert "action" not in edited["evidence"]["steps"][0]
    assert replay(edited, doc)["checked"]["conclusion"] == "incompatible reading"
    too_small = dict(doc, max_degree=1)
    assert (
        replay(lab.run(too_small), too_small)["checked"]["conclusion"]
        == "forward tolerance not met"
    )
    curve, _, _ = compile_inverse(too_small)
    assert curve.locate(doc["observation"], 1)["status"] == "unresolved"


def test_symmetry_and_identifiability():
    doc = tiny()
    doc["world"]["max_modes"] = 40
    doc["harmonic"] = [1, 0, 0]
    for source in (doc["world"]["source"], []):
        doc["world"]["source"] = source
        answer = verify(doc, solve_inverse(doc))
        assert answer["status"] == "unresolved"
        assert answer["conclusion"] == "strict monotonicity unproved"
    doc["world"]["source"] = [dict(mode=[2, 1, 1], amplitude=5)]
    doc["observation"] = dict(reading=0, measurement=0, model=0)
    inverse = solve_inverse(doc)
    answer = verify(doc, inverse)
    assert answer["status"] == "certified"
    assert Q(answer["interval"][0]) <= 0 <= Q(answer["interval"][1])


def test_uniform_receipt_rejects_alterations_and_binding_mismatch():
    doc = tiny()
    receipt = solve_inverse(doc)
    verify(doc, receipt)
    mutations = [
        (("curve", "parts", "degree"), "0"),
        (("curve", "coefficients", 0), "1/2"),
        (("curve", "slope_error"), "0"),
        (("curve", "half_range"), "1"),
        (("claim", "status"), "unresolved"),
        (("claim", "interval", 0), "1/12"),
        (("claim", "width"), "0"),
        (("witness", "columns", -1, 0), "0x0p+0"),
        (("witness", "columns", 1, 0), "nan"),
        (("witness", "modes", 0, 0), True),
        (("world", "max_degree"), True),
    ]
    for path, value in mutations:
        altered = deepcopy(receipt)
        x = altered
        for key in path[:-1]:
            x = x[key]
        x[path[-1]] = value
        with pytest.raises((ValueError, OverflowError)):
            verify(doc, altered)
    forged = deepcopy(receipt)
    forged["claim"].update(interval=["0", "0"], width="0")
    with pytest.raises(ValueError):
        verify(doc, forged)
    with pytest.raises(ValueError):
        verify(dict(doc, harmonic=[2, 0, 0]), receipt)


def test_invalid_contracts_and_equality_traps():
    doc = tiny()
    session = InverseSession()
    good = session.run(doc)
    for bad in [
        dict(doc, world=dict(doc["world"], max_modes=True)),
        dict(doc, harmonic=[0, 0, False]),
        dict(doc, world=dict(doc["world"], scope="physical")),
        dict(doc, world=dict(doc["world"], wrt=[1, 0, 0])),
        dict(doc, world=dict(doc["world"], uncertainty={"drive": 1})),
        dict(doc, observation=dict(doc["observation"], measurement=-1)),
        dict(doc, observation=dict(doc["observation"], model=2e-9)),
        dict(doc, observation=dict(reading=0)),
        dict(doc, max_degree=17),
        dict(doc, half_range=32),
        dict(doc, tolerance=0),
    ]:
        with pytest.raises((ValueError, ArithmeticError)):
            session.run(bad)
        with pytest.raises(ValueError):
            verify(bad, dict(good, world=bad))


def test_stream_is_bound_ordered_complete_and_portable():
    from lightcone.inverse import readings
    from tools.verify_readings import verify as verify_log

    w = tiny()
    inputs = [
        json.dumps(dict(observation=dict(w["observation"], reading=y), tolerance="5e-5"))
        for y in ("0.0975", "0.098", "0.3")
    ]
    outputs = [json.dumps(x) for x in readings(w, inputs)]
    assert len(outputs) == len(inputs) + 1
    assert verify_log(w, inputs, outputs) == dict(
        status="certified", readings=3, bracketed=2, incompatible=1, unresolved=0
    )
    changed = json.loads(outputs[2])
    changed["claim"] = json.loads(outputs[1])["claim"]
    for bad in (
        outputs[:-1],
        outputs + [outputs[1]],
        outputs[:1] + outputs[:0:-1],
        [outputs[0], outputs[1], json.dumps(changed), outputs[3]],
    ):
        with pytest.raises(ValueError):
            verify_log(w, inputs, bad)
    with pytest.raises(ValueError):
        verify_log(w, [], outputs[:1])
    with pytest.raises(ValueError):
        list(
            readings(w, [json.dumps(dict(observation=w["observation"], tolerance=1, max_degree=2))])
        )
    noisy = [json.dumps(dict(observation=dict(w["observation"], model="0.0002"), tolerance="1e-4"))]
    answers = [json.dumps(x) for x in readings(w, noisy)]
    assert verify_log(w, noisy, answers)["unresolved"] == 1


def test_overflow_in_sparse_proposal_still_has_checkable_evidence():
    doc = json.loads(Path("examples/identify.json").read_text())
    doc["world"]["source"][0]["amplitude"] = "1e310"
    receipt = solve_inverse(doc)
    assert receipt["witness"] == dict(modes=[], columns=[[], []])
    assert receipt["steps"][-1]["action"] == "zero trial after numerical failure"
    parsed = json.loads(json.dumps(receipt, allow_nan=False))
    decision = replay(parsed, doc)
    assert decision["status"] == "unresolved"
    assert decision["checked"]["conclusion"] == "forward tolerance not met"
