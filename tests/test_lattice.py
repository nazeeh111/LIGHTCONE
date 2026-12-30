import copy
import json
from fractions import Fraction as F
from pathlib import Path

import pytest

from lightcone import Lattice, green, run
from lightcone.lattice import solve_lattice, walks
from tools.verify_lattice import counts, endpoints, verify


def example():
    return json.loads(Path("examples/bulk.json").read_text())


def test_eight_state_recurrence_and_infinite_operator():
    for r in [(0, 0, 0), (2, 3, 1), (8, 14, 5), (0, 32, 1), (32, 32, 32)]:
        assert walks(r, 640) == counts(*r)
        assert green(r) == endpoints(r)
        lo, hi = green(r)
        assert 0 < lo <= hi and hi - lo <= F(1, 2**69)
    for x in [(0, 0, 0), (0, 1, 0), (4, 3, 2), (30, 31, 30)]:
        lo, hi = green(x)
        for d in range(3):
            for s in [-1, 1]:
                pt = list(x)
                pt[d] += s
                a, b = green(pt)
                lo -= b / 6
                hi -= a / 6
        assert lo <= F(int(not any(x)), 6) <= hi
    assert green([33, 0, 0]) == (0, F(7, 396))


def test_exterior_images_and_refusal():
    d = example()
    r = run(d)["evidence"]
    c = verify(d, r)
    assert c["status"] == "certified"
    assert len(r["steps"]) == 2 and r["steps"][0]["status"] == "unresolved"
    assert F(c["parts"]["without_cancellation"]) > 1000 * F(c["radius"])
    altered = copy.deepcopy(d)
    altered["passive_zones"][0]["lo"][0] = 700000
    assert verify(altered, solve_lattice(altered))["status"] == "unresolved"
    with pytest.raises(ValueError):
        verify(altered, r)
    bad = copy.deepcopy(r)
    bad["witness"]["dyadic_sink_values"][0] += 1
    with pytest.raises(ValueError):
        verify(d, bad)
    r["claim"]["radius"] = "0"
    with pytest.raises(ValueError):
        verify(d, r)
    invalid = copy.deepcopy(d)
    invalid["sinks"][0]["value"] = -1
    with pytest.raises(ValueError):
        Lattice.parse(invalid)


def test_images_at_corner_and_recheck_physical_changes():
    doc = example()
    doc.update(probe=[0, 0, 0], sources=[dict(at=[0, 0, 0], value=1)], sinks=[], passive_zones=[])
    w = Lattice.parse(doc)
    trial = w.check([-1, -1, -1], [])
    assert trial["status"] == "certified"
    # Check a 1-cell domain against its exact scalar solution 1/(6+m).
    for m in (0, 7, 2**24):
        doc.update(shape=[1, 1, 1], sinks=[dict(at=[0, 0, 0], value=m)])
        e = solve_lattice(doc)
        ans = verify(doc, e)
        assert abs(F(ans["center"]) - F(1, 6 + m)) <= F(ans["radius"])
    doc.update(shape=[4, 4, 4], sources=[], sinks=[])
    e = solve_lattice(doc)
    assert verify(doc, e)["radius"] == "0"
