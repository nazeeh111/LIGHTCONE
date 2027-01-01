import json
from copy import deepcopy
from fractions import Fraction as Q
from functools import reduce
from pathlib import Path

import numpy as np
import pytest

from lightcone import Laboratory, Spectroscopy, spin_spectrum
from tools.verify import replay
from tools.verify_spectroscopy import verify


def example():
    return json.loads(Path("examples/spectroscopy.json").read_text())


def dense(doc, g):
    # Independent finite Hilbert space. No Pauli multiplication or moment extrapolation.
    a = doc["chain"]
    n = a["sites"]
    p = dict(
        I=np.eye(2),
        X=np.array([[0, 1], [1, 0]]),
        Y=np.array([[0, -1j], [1j, 0]]),
        Z=np.diag([1, -1]),
    )

    def matrix(i, term):
        word = "I" * i + term + "I" * (n - i - len(term))
        return reduce(np.kron, (p[c] for c in word))

    terms = {(i, k): v for k, v in a["couplings"].items() for i in range(n - len(k) + 1)}
    for e in a["edits"]:
        terms[e["site"], e["term"]] = e["value"]
    H = np.zeros((2**n, 2**n), complex)
    for (i, word), v in terms.items():
        H += v * matrix(i, word) / (2 * a["scale"])
    evals, U = np.linalg.eigh(H)
    x = matrix(a["probe"]["site"], a["probe"]["axis"])
    weights = abs(U.conj().T @ x @ U) ** 2 / 2**n
    delta = evals[:, None] - evals[None, :]
    eta = float(Q(doc["linewidth"]))
    return np.array([np.sum(weights * eta**2 / ((delta - float(w)) ** 2 + eta**2)) for w in g])


@pytest.mark.parametrize("n,axis", [(1, "Y"), (2, "Z"), (4, "X"), (6, "Y")])
def test_all_frequencies_and_small_independent_systems(n, axis):
    d = example()
    d["chain"].update(
        sites=n,
        probe=dict(site=n // 2, axis=axis),
        max_order=9,
        couplings=dict(Y=1, X=2, Z=-1, ZZ=1, XY=-2, YZ=1),
        edits=[dict(site=0, term="X", value=0)],
    )
    session = Spectroscopy()
    for eta in ("1/2", "2"):
        doc = dict(d, linewidth=eta)
        r = session.run(doc)
        assert replay(r, doc)["checked"] == r["claim"]
        g = [Q(k, 16) for k in range(129)]
        truth = dense(doc, g)
        for w, val in zip(g, truth):
            lower, upper = session.response.at(w)
            assert float(lower) - 1e-12 <= val <= float(upper) + 1e-12
        assert max(truth) <= float(Q(r["claim"]["peak_response"][1])) + 1e-12
        assert r["steps"]["reused_moments"] == (eta == "2")


def test_exact_closure_and_shifted_peak():
    q = example()
    q["chain"]["couplings"] = {"Y": 3}
    q["peak_width"] = "1/100"
    s = Spectroscopy()
    receipt = s.run(q)
    claim = verify(q, receipt)
    assert claim["uniform_width"] == "0"
    assert s.response.at("0") == (1, 1)
    assert s.response.at("1/2") == (Q(4, 5), Q(4, 5))
    q["chain"]["couplings"] = {"Z": 8}
    q["band"] = ["1/4", "13/4"]
    q["tolerance"] = "0.0001"
    r = s.run(q)
    verify(q, r)
    assert s.response.gap == 0
    for w in [Q(1, 4), Q(9, 8), Q(2), Q(13, 4)]:
        actual = sum(Q(1, 1) / (1 + (w - x) ** 2) for x in (-2, 2)) / 2
        assert s.response.at(w) == (actual, actual)


def test_frequency_resolution_and_arbitrary_remote_edits():
    q = example()
    lab = Laboratory()
    r = lab.run(q)
    claim = verify(q, r["evidence"])
    assert r["status"] == "certified"
    assert len(claim["protected_sites"]) == 19
    lo, hi = map(Q, claim["peak_band"])
    assert 0 < lo < hi and hi - lo <= Q("1/50")
    assert Q(claim["uniform_width"]) <= Q(q["tolerance"])
    modified = deepcopy(q)
    modified["chain"]["edits"] = [dict(site=9, term="XY", value=999999)]
    later = lab.run(modified)
    assert later["evidence"]["steps"]["reused_moments"]
    assert later["evidence"]["claim"] == claim
    narrow = lab.run(dict(modified, linewidth="1/2"))
    assert narrow["status"] == "unresolved" and narrow["evidence"]["steps"]["reused_moments"]
    assert Q(narrow["evidence"]["claim"]["uniform_width"]) > Q(q["tolerance"])
    modified["chain"]["edits"][0]["site"] = q["chain"]["probe"]["site"]
    local = lab.run(modified)
    assert not local["evidence"]["steps"]["reused_moments"]
    assert local["evidence"]["witness"]["moments"][1] != r["evidence"]["witness"]["moments"][1]


def test_changed_spectrum_coefficients_and_peak_claims_are_rejected():
    q = example()
    q["chain"]["max_order"] = 6
    q["tolerance"] = "0.5"
    q["peak_width"] = "8"
    result = spin_spectrum(q)
    verify(q, result)
    for k in ("low", "denominator"):
        bad = deepcopy(result)
        v = bad["witness"]["curve"][k]
        v[-1] = str(int(v[-1]) + 1)
        with pytest.raises(ValueError):
            verify(q, bad)
    for item in (
        dict(peak_band=["0", "0"]),
        dict(uniform_width="0"),
        dict(peak_response=["0", "0.005"]),
        dict(protected_sites=[]),
        dict(witness_frequency="12"),
    ):
        alt = deepcopy(result)
        alt["claim"].update(item)
        with pytest.raises(ValueError):
            verify(q, alt)
    for v in (False, 0, "0", "-1", 0.3, "NaN", "2e30"):
        with pytest.raises(ValueError):
            spin_spectrum(dict(q, linewidth=v))
    with pytest.raises(ValueError):
        verify(dict(q, band=[0, 9]), result)


def instrument():
    return json.loads(Path("examples/spectral-resolution.json").read_text())


def test_linewidth_target_and_discriminating_corruption():
    from lightcone import resolve_linewidth
    from tools.verify_spectroscopy import verify_resolution

    doc = instrument()
    doc["chain"].update(max_order=7, sites=9, probe={"site": 4, "axis": "Y"})
    result = resolve_linewidth(doc)
    outcome = verify_resolution(doc, result)
    assert outcome["status"] == "certified"
    x, y = map(Q, outcome["interval"])
    assert 0 < x < y and y - x <= Q(doc["precision"])
    for item in [
        dict(interval=[str(x - 1), str(y - 1)]),
        dict(interval=[str(x + 1), str(y + 1)]),
        dict(adverse_frequency="10"),
        dict(order=1),
        dict(interval=[str(x), str(x)]),
    ]:
        changed = deepcopy(result)
        changed["claim"].update(item)
        with pytest.raises(ValueError):
            verify_resolution(doc, changed)


def test_linewidth_degeneracy_budget_and_moment_reuse():
    lab = Laboratory()
    q = instrument()
    q["chain"].update(couplings={"Y": 2}, max_order=8)
    exact = lab.run(q)
    assert replay(exact["evidence"], q)["checked"]["interval"] == ["0", "0"]
    q["chain"].update(couplings={"X": 4, "ZZ": 1, "Z": 1}, max_words=1)
    unknown = lab.run(q)
    assert replay(unknown["evidence"], q)["status"] == "unresolved"
    s = dict(example(), chain=q["chain"])
    r = lab.run(s)
    assert r["status"] == "unresolved" and r["evidence"]["steps"]["reused_moments"]
    assert verify(s, r["evidence"])["uniform_width"] == "1000000000000001/1000000000000000"


@pytest.mark.parametrize("size,site", [(1, 0), (2, 1), (5, 2), (7, 3), (8, 4), (100, 50)])
def test_orbit_multiplicities_and_dependencies_agree_with_plain_operators(size, site):
    from lightcone.spin import _native
    from lightcone.spin_spectrum import _orbits, parse
    from tools.verify_spin import _local, replay_moments

    d = example()
    d["chain"].update(
        sites=size,
        probe=dict(site=site, axis="Z"),
        max_order=6,
        couplings=dict(X=-2, Y=3, Z=5, XX=2, XY=-1, YX=-1, ZZ=3, ZY=1, YZ=1),
    )
    spec = parse(d)[0]
    narrow = _native(*spec)
    raw = _orbits(*spec)
    plain = _orbits(*spec, fold=False)
    assert raw[0] == plain[0] == narrow[0] and raw[1] == plain[1] == narrow[1]
    assert np.array_equal(raw[2], plain[2]) and np.array_equal(plain[2], narrow[2])
    assert raw[-1]["reflection"] == (size not in (2, 8))
    world = dict(d["chain"], schema="lightcone/1", law="spin_chain", horizon=1, tolerance="1/2")
    assert replay_moments(*_local(world)[:4])[:2] == (raw[0], raw[1])
    if size == 7:
        assert raw[-1]["representatives"][-1] < raw[1][-1]
        session = Spectroscopy()
        a = session.run(d)
        assert a["steps"]["reflection"]
        changed = deepcopy(d)
        changed["chain"]["edits"] = [dict(site=4, term="XY", value=7)]
        c = session.run(changed)
        assert not c["steps"]["reflection"] and not c["steps"]["reused_moments"]
        verify(changed, c)


def test_checked_wide_integer_range_and_overflow():
    from lightcone.spin_spectrum import _orbits, parse
    from tools.verify_spin import _local, replay_moments

    d = example()
    d["chain"].update(
        sites=3,
        max_order=20,
        probe=dict(site=1, axis="Y"),
        couplings=dict(X=1000000, ZZ=999999, Z=-999983),
    )
    spec = parse(d)[0]
    short = _orbits(*spec)
    assert short[3] == "integer range"
    assert 128 < short[0][-1].bit_length() <= 256
    world = dict(d["chain"], schema="lightcone/1", law="spin_chain", horizon=1, tolerance="1/2")
    probe, terms, order, budget, *_ = _local(world)
    exact, counts, _ = replay_moments(probe, terms, order, budget)
    assert short[0] == exact[: len(short[0])] and short[1] == counts[: len(short[1])]
    assert exact[len(short[0])].bit_length() > 256


def test_minimal_order_and_unavailable_zero_budget():
    from lightcone.spin_spectrum import _orbits, parse

    s = example()
    s["chain"].update(max_words=2, max_order=12)
    a = _orbits(*parse(s)[0])
    b = _orbits(*parse(s)[0], fold=False)
    assert a[3] == b[3] == "word budget"
    assert a[:2] == b[:2]
    assert np.array_equal(a[2], b[2])
