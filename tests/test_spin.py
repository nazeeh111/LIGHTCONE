import json
from copy import deepcopy
from fractions import Fraction as F
from functools import reduce
from pathlib import Path

import numpy as np
import pytest

from lightcone.spin import SpinSession, solve_spin
from tools.verify_spin import verify


def example():
    return json.loads(Path("examples/spin.json").read_text())


def dense(doc, ts):
    """An independent complex state-space calculation for short chains."""
    n = doc["sites"]
    if n > 10:
        raise ValueError("the dense control is for short chains")
    p = dict(
        I=np.eye(2),
        X=np.array([[0, 1], [1, 0]]),
        Y=np.array([[0, -1j], [1j, 0]]),
        Z=np.diag([1, -1]),
    )

    def matrix(i, code):
        word = "I" * i + code + "I" * (n - len(code) - i)
        return reduce(np.kron, (p[x] for x in word))

    terms = {(i, k): v for k, v in doc["couplings"].items() for i in range(n - len(k) + 1)}
    for e in doc["edits"]:
        terms[e["site"], e["term"]] = e["value"]
    H = np.zeros((2**n, 2**n), complex)
    for (i, k), v in terms.items():
        H += v * matrix(i, k) / (2 * doc["scale"])
    eigen, U = np.linalg.eigh(H)
    P = matrix(doc["probe"]["site"], doc["probe"]["axis"])
    M = abs(U.conj().T @ P @ U) ** 2 / (2**n)
    delta = eigen[:, None] - eigen[None, :]
    return np.array([(M * np.cos(float(t) * delta)).sum() for t in ts])


@pytest.mark.parametrize("n,site,axis", [(1, 0, "Y"), (3, 2, "Z"), (5, 1, "X"), (6, 3, "Y")])
def test_mixed_pauli_terms_match_dense(n, site, axis):
    world = dict(
        example(),
        sites=n,
        probe=dict(site=site, axis=axis),
        max_order=12,
        horizon="3/4",
        couplings=dict(X=2, Y=-1, Z=1, XX=-1, YX=2, XY=2, ZY=-3, ZZ=3),
        edits=[dict(site=0, term="Y", value=0)]
        + ([dict(site=1, term="ZY", value=-1)] if n >= 3 else []),
    )
    s = SpinSession()
    record = s.run(world)
    claim = verify(world, record)
    assert claim["status"] == "certified"
    times = [F(i, 20) for i in range(-15, 16)]
    truth = dense(world, times)
    for x, t in zip(truth, times):
        a, b = s.response.at(t)
        assert float(a) - 2e-13 <= x <= float(b) + 2e-13
    assert max(abs(s.response.sample([float(t) for t in times]) - truth)) < 1e-9
    with pytest.raises(ValueError):
        s.response.at(1)


def test_commuting_neighbor_and_replay_after_support_changes():
    doc = dict(example(), couplings=dict(Z=2, ZZ=1), probe={"site": 0, "axis": "Z"}, max_order=10)
    session = SpinSession()
    a = session.run(doc)
    assert verify(doc, a)["interval"] == ["1", "1"]
    changed = deepcopy(doc)
    changed["couplings"]["ZZ"] = 77
    assert session.run(changed)["steps"]["reused_moments"]
    changed["edits"].append(dict(term="X", site=doc["sites"] - 1, value=12))
    b = session.run(changed)
    assert b["steps"]["reused_moments"] and verify(changed, b)["uniform_radius"] == "0"
    changed["edits"].append(dict(term="X", site=0, value=2))
    changed["horizon"] = "0.05"
    c = session.run(changed)
    assert not c["steps"]["reused_moments"]
    assert verify(changed, c)["interval"] != ["1", "1"]
    changed["scale"] = 8
    latest = session.run(changed)
    assert latest["steps"]["reused_moments"]
    assert verify(changed, latest) == solve_spin(changed)["claim"]
    assert verify(doc, a) == a["claim"]


def test_early_stop_is_checked_and_incomplete_time_is_unresolved():
    for opts in [
        dict(max_order=2),
        dict(max_words=1),
        dict(max_order=30, couplings={"Z": 998244, "YZ": 999983}, max_words=4000),
    ]:
        doc = dict(example(), **opts)
        r = solve_spin(doc)
        assert verify(doc, r)["status"] == "unresolved"
        if "couplings" in opts:
            assert r["steps"]["stop"] == "integer range"
    with pytest.raises(ValueError):
        solve_spin(dict(example(), tolerance=1e-8))


def test_altered_coefficients_and_contracts():
    d = dict(example(), sites=5, probe=dict(site=1, axis="X"), max_order=10)
    r = solve_spin(d)
    verify(d, r)
    for keys, value in [
        (("witness", "moments", 2), "30"),
        (("witness", "norm"), "0"),
        (("witness", "words", 0), True),
        (("witness", "coefficients", 1), "1"),
        (("claim", "parts", "spectral"), "0"),
        (("claim", "uniform_radius"), "1"),
        (("claim", "interval", 0), "0"),
        (("world", "scale"), True),
    ]:
        f = deepcopy(r)
        t = f
        for k in keys[:-1]:
            t = t[k]
        t[keys[-1]] = value
        with pytest.raises(ValueError):
            verify(d, f)
    edit = dict(site=4, term="X", value=1)
    for bad in [
        dict(sites=False),
        dict(probe=dict(site=0, axis="I")),
        dict(couplings=dict(ZZZ=1)),
        dict(edits=[edit, edit]),
        dict(edits=[dict(edit, term="XY")]),
        dict(scale=0),
        dict(horizon="0"),
        dict(max_order=31),
        dict(max_words=True),
    ]:
        invalid = dict(d, **bad)
        with pytest.raises(ValueError):
            solve_spin(invalid)
        with pytest.raises(ValueError):
            verify(invalid, dict(r, world=invalid))


def test_first_crossing_verifies_even_with_unknown_exterior():
    from lightcone.spin import first_crossing
    from tools.verify_spin import verify_crossing

    doc = json.loads(Path("examples/memory.json").read_text())
    proof = first_crossing(doc)
    check = verify_crossing(doc, proof)
    assert check["status"] == "certified" and len(check["protected_sites"]) == 9
    assert proof["steps"][-1]["order"] == 9
    lo, hi = map(F, check["interval"])
    assert hi - lo <= F("1e-8") and F("0.79337") < lo < hi < F("0.79338")
    fixed = check["protected_sites"]
    outside = deepcopy(doc)
    outside["world"]["edits"] = [
        dict(term="X", site=fixed[-1] + 1, value=1000000),
        dict(term="YX", site=fixed[0] - 2, value=-770000),
    ]
    other = first_crossing(outside)
    assert verify_crossing(outside, other) == check
    assert other["evidence"]["witness"]["moments"] == proof["evidence"]["witness"]["moments"]
    changed = deepcopy(doc)
    changed["world"]["edits"] = [dict(term="Z", site=500000000000, value=4)]
    new = verify_crossing(changed, first_crossing(changed))
    assert new["status"] == "certified" and F(new["interval"][1]) < lo
    for amendment in [dict(interval=["0", "1e-10"]), dict(protected_sites=fixed[:-1])]:
        malicious = deepcopy(proof)
        malicious["claim"].update(amendment)
        with pytest.raises(ValueError):
            verify_crossing(doc, malicious)
    shorter = deepcopy(doc)
    shorter["world"]["horizon"] = "0.1"
    assert verify_crossing(shorter, first_crossing(shorter))["status"] == "unresolved"


def test_bound_allows_a_nonlocal_exterior_hamiltonian():
    # Exact first few moments do not require a limit on the strength or
    # range of a term acting outside the reported protected sites.
    from functools import reduce

    n = 7
    d = dict(
        example(),
        sites=n,
        probe=dict(site=0, axis="X"),
        max_order=5,
        horizon="1/2",
        tolerance="1e-5",
    )
    receipt = solve_spin(d)
    c = verify(d, receipt)
    assert c["status"] == "certified"
    protected = set(c["protected_sites"])
    assert not protected.intersection({4, 6})
    X = np.array([[0.0, 1], [1, 0]])
    Z = np.diag([1.0, -1.0])

    def product(term):
        return reduce(np.kron, [term.get(j, np.eye(2)) for j in range(n)])

    H = sum((product({i: X}) + 0.5 * product({i: Z})) for i in range(n))
    H += sum(product({i: Z, i + 1: Z}) for i in range(n - 1))
    # A bond absent from the nominal nearest-neighbour model.
    H = H / 2 + 13.1 * product({4: X, 6: Z}) - 22.5 * product({4: Z, 5: X, 6: Z})
    e, U = np.linalg.eigh(H)
    A = U.T @ product({0: X}) @ U
    truth = np.sum(abs(A) ** 2 * np.cos(0.5 * (e[:, None] - e[None, :]))) / (2**n)
    a, b = map(F, c["interval"])
    assert float(a) - 1e-13 <= truth <= float(b) + 1e-13


def test_unknown_initial_states_and_unsupported_evolution_are_rejected():
    d = example()
    for update in [dict(temperature=2), dict(initial="ground"), dict(drive=[])]:
        with pytest.raises(ValueError):
            solve_spin(dict(d, **update))


def switches():
    return json.loads(Path("examples/switches.json").read_text())


def test_switch_cover_and_refutation():
    from tools.verify import replay

    doc = switches()
    receipt = json.loads(Path("results/switches-proof.json").read_text())
    c = replay(receipt, doc)
    assert c["status"] == "certified" and c["checked"]["configurations"] == 4096
    assert c["checked"]["representatives"] == 49
    current = receipt["records"][0]
    dup = deepcopy(receipt)
    dup["records"].insert(0, current)
    with pytest.raises(ValueError, match="overlapping"):
        replay(dup, doc)
    tampered = deepcopy(receipt)
    tampered["records"] = tampered["records"][1:]
    with pytest.raises((ValueError, KeyError)):
        replay(tampered, doc)
    # Dropping a required switch, even if the masks then cover more values,
    # must fail the independent commutator check before accepting a bracket.
    corrupt = deepcopy(receipt)
    corrupt["records"][0]["fixed"] = "0x0"
    with pytest.raises(ValueError, match="free switch"):
        replay(corrupt, doc)


def test_switch_budget_and_unresolved_branches():
    from lightcone import solve_spin_family
    from tools.verify import replay

    for doc in [
        dict(switches(), max_solves=1),
        dict(switches(), event=dict(switches()["event"], threshold="-1/2")),
    ]:
        answer = solve_spin_family(doc)
        assert replay(answer, doc)["status"] == "unresolved"
    bad = switches()
    bad["switches"].append(bad["switches"][0])
    with pytest.raises(ValueError):
        solve_spin_family(bad)


def test_remote_switches_cover_with_one_decision():
    from lightcone import solve_spin_family
    from tools.verify import replay

    doc = dict(
        switches(), switches=[dict(site=j, term="Y", value=9999) for j in range(52)], max_solves=1
    )
    result = solve_spin_family(doc)
    claim = replay(result, doc)["checked"]
    assert claim["representatives"] == 1 and claim["configurations"] == 2**52
    assert claim["status"] == "certified"


def test_removing_a_capacity_obstruction_retries_the_native_level():
    doc = dict(
        example(),
        sites=1,
        probe=dict(site=0, axis="X"),
        couplings=dict(Y=1, Z=1),
        max_order=2,
        max_words=1,
    )
    session = SpinSession()
    old = session.run(doc)
    assert old["steps"]["stop"] == "word budget"
    assert verify(doc, old)["status"] == "unresolved"
    assert session.run(doc)["steps"]["reused_moments"]
    edit = dict(doc, couplings=dict(Z=1))
    new = session.run(edit)
    assert not new["steps"]["reused_moments"]
    assert new == solve_spin(edit)
    assert new["witness"]["moments"] == ["1", "1", "1"]
    assert verify(edit, new)["status"] == "certified"
