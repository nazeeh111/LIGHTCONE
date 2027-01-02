from copy import deepcopy
from fractions import Fraction as Q

import pytest

from lightcone import atlas_query, discover_scales, plan
from lightcone.atlas import _controls
from tools.verify import replay
from tools.verify_atlas import checked_regions, labels, lookup
from tools.verify_atlas_fields import comparison, read, score
from tools.verify_twins import check, load


def test_recover_all_changes_without_supplied_schedule():
    doc = read("examples/moving.json")
    receipt = read("results/moving.json")["evidence"]
    regions = checked_regions(doc, receipt)
    assert [x["first"] for x in labels(regions)] == [113, 179]
    assert plan(doc)["trial_mode_budget"] == 256
    for k in (113, 127, 177, 178, 179, 180, 251, 3325, 10**60):
        for n in (2, 3, k - 2, k - 1, k, k + 1, k + 2, 2 * k - 1, 2 * k, 5 * k, None):
            name = "right" if n is None or n >= k + 1 or n == k - 1 and k <= 178 else "left"
            value = atlas_query(receipt, k, n)
            assert value["winner"] == lookup(regions, k, n)["winner"] == name
            assert Q(value["minimum"]) > 0
    for k, n in ((112, 5), (500, 1), (True, 100), (113, 2.0)):
        with pytest.raises(ValueError):
            atlas_query(receipt, k, n)


def test_restriction_handles_noninteger_and_singleton_intervals():
    def p(z):
        return 3 - 4 * z + 7 * z**2 - 15 * z**3 + 9 * z**4

    values = [p(1 - Q(1, d)) for d in range(1, 6)]
    for a, b in [(113, None), (147, 162), (179, 179), (113, 119), (1228, None)]:
        controls = _controls(values, a, b)
        assert controls[0] == p(1 - Q(113, a))
        assert controls[-1] == p(1 - Q(113, b)) if b else controls[-1] == p(1)
        for n in [a, (a + b) // 2 if b else 10**18]:
            assert min(controls) <= p(1 - Q(113, n)) <= max(controls)


def test_unresolved_regions_and_fresh_generation():
    world = read("examples/twin-b.json")
    record = discover_scales(world)
    assert replay(record, world)["status"] == "certified"
    assert atlas_query(record, 4021)["winner"] == "left"
    q = dict(world, max_nodes=1)
    row = discover_scales(q)
    assert replay(row, q)["status"] == "unresolved"
    assert atlas_query(row, 4000, 2) == {"status": "unresolved"}
    assert atlas_query(row, 4000)["status"] == "certified"
    with pytest.raises(ValueError):
        replay(row, world)
    q["world"] = dict(world["world"], margin=10**6, max_modes=4)
    blocked = discover_scales(q)
    assert replay(blocked, q)["status"] == "unresolved"
    assert atlas_query(blocked, 4000) == {"status": "unresolved"}
    with pytest.raises(ValueError):
        plan(dict(q, max_nodes=True))
    with pytest.raises(ValueError):
        discover_scales(dict(q, world=dict(q["world"], cutoff=5)))
    bad = deepcopy(q)
    bad["world"]["left"]["cosines"][0][0] = 17
    with pytest.raises(ValueError):
        discover_scales(bad)


def test_cover_tampering():
    doc = read("examples/twin-a.json")
    for case in ("hole", "flip", "weights", "unsound", "gap", "alias", "fake", "split"):
        receipt = read("results/twin-a.json")["evidence"]
        t = receipt["tree"]
        match case:
            case "hole":
                del t["rest"]
            case "flip":
                t["winner"] = "left"
            case "weights":
                t["witness"]["majorant"][0][0] = "-1"
            case "unsound":
                t["lower"] -= 1
            case "gap":
                t["minimum"] = "999"
            case "alias":
                t["witness"]["rows"][0][1] = 56
            case "fake":
                t["rest"] = {"unknown": True}
            case "split":
                receipt["tree"] = dict(split=112, before=t, after=t)
        with pytest.raises(ValueError):
            checked_regions(doc, receipt)
    # An omitted test point, inconsistent bound, unknown call and unresolved
    # reference should be distinguished by the score calculation.
    row = dict(pattern=113, cutoff=2, observed="left", gap=["-2", "-1"])
    assert comparison([(113, None, 2, None, "left", Q(5))], row)["result"] == "contradiction"
    assert comparison([(113, None, 2, None, "unresolved", None)], row)["result"] == "abstention"
    row.update(observed="unresolved", gap=["-2", "1"])
    assert comparison([(113, None, 2, None, "left", Q(1))], row)["result"] == "inconclusive"


def test_distinguishable_decisions_and_indistinguishable_inputs():
    worlds, receipts = load()
    data = check(worlds, receipts)
    assert data["continuous_leaders"] == ["right", "left"]
    assert Q(data["worst_case_absolute_error_at_least"]) > Q(4286, 1000)
    with pytest.raises(ValueError):
        check([worlds[0]] * 2, [receipts[0]] * 2)


@pytest.mark.parametrize("name", ["weave", "twin-a", "twin-b"])
def test_fixed_field_challenge(name):
    doc, forecast, data = (
        read(f"examples/{name}.json"),
        read(f"results/{name}.json"),
        read(f"results/{name}-fields.json"),
    )
    summary = score(doc, forecast, data)
    assert summary["counts"]["agreement"] == 20
    assert all(r["mismatches"] == (6 if name == "twin-a" else 0) for r in summary["baselines"])
    data["fields"][0]["right"]["rows"][0][4] = "55555"
    with pytest.raises(ValueError):
        score(doc, forecast, data)
