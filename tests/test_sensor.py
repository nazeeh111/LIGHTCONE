from copy import deepcopy
from fractions import Fraction as Q

import pytest

from lightcone import design_measurements, next_measurement, plan
from lightcone.sensor import optimize, scenarios
from tools.audit_sensors import audit, load
from tools.verify import replay
from tools.verify_sensor import expand, query, verify


def test_replay_and_single_threshold_limit():
    result = audit()
    a, b = map(Q, result["per_bit_noise_limit"])
    assert Q("0.461180281365794") < a < b < Q("0.461180281365795")
    assert result["nominal_correct"] == [9, 9]
    profiles = result["surveys"]
    assert sum(p["endpoint_tests"] for p in profiles.values()) == 728
    assert profiles["triage"]["paths"]["YZ"] == ["011"]
    assert profiles["revised"]["identification_bits"] == 4
    assert profiles["revised"]["bits"] == 2


def test_generate_from_world_and_change_the_precision():
    doc, saved = load("sensor")
    assert plan(doc)["alternatives"] == 2
    record = design_measurements(doc)
    assert verify(doc, record) == saved["claim"]
    assert next_measurement(record)["test"]["threshold"] == "93/200"
    for bits in ("", "0", "1"):
        assert next_measurement(record, bits) == query(saved, bits)
    for opt in ("2", "11", True):
        with pytest.raises(ValueError):
            next_measurement(saved, opt)
    for change in (dict(limit=1626), dict(noise="0.462")):
        world = dict(doc, **change)
        r = design_measurements(world)
        assert replay(r, world)["status"] == "unresolved"
        assert next_measurement(r)["status"] == "unresolved"
    single = dict(doc, alternatives=doc["alternatives"][:1])
    report = design_measurements(single)
    assert verify(single, report)["maximum_bits"] == 0
    assert next_measurement(report)["winner"] == "right"


def test_incompatible_measurements_and_policy_tampering():
    doc, receipt = load("revised")
    assert expand(doc) == scenarios(doc)
    assert next_measurement(receipt, "10") == {
        "possible": ["XY", "XZ"],
        "status": "certified",
        "winner": "right",
    }
    for kind in ("missing", "coefficient", "alias", "leaf", "coverage", "threshold", "budget"):
        sample = deepcopy(receipt)
        node = sample["tree"]
        match kind:
            case "missing":
                del sample["comparisons"]["YZ"]
            case "coefficient":
                sample["comparisons"]["YX"]["witness"]["rows"][0][4] = "250"
            case "alias":
                node["test"]["row"][0] -= 1
            case "leaf":
                node["below"]["winner"] = "right"
            case "coverage":
                node["below"]["possible"].pop()
            case "threshold":
                node["test"]["threshold"] = "0"
            case "budget":
                sample["claim"]["maximum_bits"] = 1
        with pytest.raises(ValueError):
            verify(doc, sample)
    # A decision certificate cannot be reused when the input budget changes.
    with pytest.raises(ValueError):
        verify(dict(doc, limit=1013), receipt)
    with pytest.raises(ValueError):
        scenarios(dict(doc, noise=-1))
    with pytest.raises(ValueError):
        scenarios(dict(doc, limit=True))
    with pytest.raises(ValueError):
        scenarios(dict(doc, alternatives=doc["alternatives"] * 2))


def test_automatic_counterexample_and_inconclusive_class():
    doc, receipt = load("triage")
    assert verify(doc, receipt)["winners"]["YZ"] == "reversible"
    assert next_measurement(receipt, "011") == query(receipt, "011")
    assert next_measurement(receipt, "011")["status"] == "ambiguous"
    assert next_measurement(receipt, "00")["winner"] == "left"
    data = deepcopy(receipt)
    data["counterexamples"]["YZ"]["right"]["signs"] = [1, -2, 1]
    with pytest.raises(ValueError):
        verify(doc, data)
    item = dict(doc, alternatives=[a for a in doc["alternatives"] if a["name"] == "YZ"])
    alone = design_measurements(item)
    assert verify(item, alone)["maximum_bits"] == 0
    assert next_measurement(alone)["status"] == "ambiguous"
    assert optimize(doc, scenarios(doc), {n: "unresolved" for n in scenarios(doc)}) is None
