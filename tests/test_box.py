import numpy as np
import pytest

from lightcone import Archive, Board, Box, Compiler, SplitCompiler
from lightcone.check_maxwell import check, sparse_reference
from lightcone.lift import currents, lift


@pytest.mark.parametrize(
    "parity,ground",
    [
        ((-1, 1, 0), True),
        ((1, -1, 0), False),
        ((0, 0, 0), True),
        ((0, 1, 0), False),
        ((-1, 0, 0), True),
    ],
)
def test_cavity_elimination_against_unfolded_yee(parity, ground):
    box = Box((3, 3, 3), (3, 3, 3), pml=1, parity=parity, ground=ground)
    s = SplitCompiler(box)
    f = s.full
    a = f.compile(29, False, True)
    r = s.compile(29, False, True)
    np.testing.assert_allclose(a["G"], r["G"], atol=2e-11)
    j = np.arange(1, f.top + 1) + 0.3j
    q = s.sources(r["lift"], j)
    np.testing.assert_allclose(q, a["equivalent"] @ j, rtol=1e-9, atol=1e-10)
    E = lift(f, 29, q)
    jobs = currents(f, j)
    direct = sparse_reference(box, 29, jobs)
    assert check(box, 29, E, jobs)["relative_rhs"] < 1e-9
    for x, y in zip(E, direct):
        assert np.linalg.norm(x - y) < 1e-9 * np.linalg.norm(y)


def test_grid_and_footprint_model():
    s = SplitCompiler()
    assert (s.box.unknowns, s.full.top, s.full.size) == (3664100, 2016, 7119)
    assert [p.size for p in s.parts] == [3528, 3591]
    assert max(a.defect for a in s.full.air) < 1e-7
    assert Board().mask(Board().initial()).sum() == 10


def test_immutable_grid_contract():
    with pytest.raises(ValueError):
        Box(cells=(2, 3, 3))
    with pytest.raises(ValueError):
        Box(parity=(-1, 1, 1))
    with pytest.raises(ValueError):
        Compiler(Box((5, 5, 3), (3, 3, 3), pml=1)).compile(float("nan"))


def test_tile_conventions_and_shared_edges():
    b = Board()
    m = b.read("examples/stanford.txt")
    assert b.mask(m).sum() == 777
    from tools.verify_projection import geometry

    for a in (m, b.initial(), b.flip(m, 4, 1), b.flip(b.flip(m, 1, 2), 2, 2)):
        active, ports, p = geometry(b.rows(a))
        assert np.flatnonzero(b.mask(a)).tolist() == active
        assert np.flatnonzero(b.port).tolist() == ports
        np.testing.assert_array_equal(b.port[ports], p)
    for coords in [(-1, 0), (10, 10), (11, 10), (9, 10)]:
        with pytest.raises(ValueError):
            b.flip(m, *coords)
    m[0, 1] = not m[0, 1]
    with pytest.raises(ValueError):
        b.validate(m)


def test_archive_keys_change_with_physics_and_reject_corruption(tmp_path):
    # Cavity shape with sufficient air to enclose the Huygens probe.
    b = Box((9, 9, 5), (12, 12, 16), pml=2)
    a = Archive(tmp_path, b)
    assert a.folder(27.0) != a.folder(28.0)
    assert a.folder(27.0) != Archive(tmp_path, Box((9, 9, 5), (12, 12, 16), pml=2, eps=3.0)).folder(
        27.0
    )
    _, used = a.build(27.0, False)
    assert not used
    _, used = a.build(27.0, False)
    assert used
    original = a.load(27.0)["G"].copy()
    _, used = a.build(27.0, True)
    assert not used
    np.testing.assert_allclose(a.load(27.0, True)["G"], original)
    assert not a.load(27.0)["G"].flags.writeable
    f = a.folder(27.0) / "L.npy"
    data = f.read_bytes()
    f.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
    with pytest.raises(ValueError, match="checksum"):
        a.build(27.0)
    assert f.read_bytes() != data


def test_upgrade_reuse_and_manifest_identity(tmp_path, monkeypatch):
    b = Box((3, 3, 3), (3, 3, 3), pml=1, parity=(1, -1, 0))
    a = Archive(tmp_path, b)
    m, reused = a.build(28.0, retain=False)
    assert not reused and m == a.load(28.0)["meta"]
    old = (a.folder(28.0) / "G.npy").read_bytes()
    assert a.build(28.0, retain=False) == (m, True)
    original = SplitCompiler.compile

    def altered(*args, **kwargs):
        r = original(*args, **kwargs)
        r["G"] *= 1.001
        return r

    with monkeypatch.context() as c:
        c.setattr(SplitCompiler, "compile", altered)
        with pytest.raises(ArithmeticError, match="projection differs"):
            a.build(28.0, retain=True)
    assert a.load(28.0)["meta"] == m
    m2, reused = a.build(28.0, retain=True)
    assert not reused and m2 == a.load(28.0, True)["meta"]
    assert m2["files"]["G"] == m["files"]["G"]
    assert (a.folder(28.0) / "G.npy").read_bytes() == old
    assert a.build(28.0, retain=True) == (m2, True)


def test_ephemeral_lifting_does_not_grow_archive(tmp_path):
    b = Box((9, 9, 5), (12, 12, 16), pml=2)
    store = Archive(tmp_path / "compact", b)
    plan = store.plan(27.0)
    whole = store.plan(27.0, True)
    assert whole["additional_array_bytes"] > plan["expected_array_bytes"]
    assert not store.path.exists()
    fresh = store.response(27.0)
    assert not store.path.exists()
    store.build(27.0, False)
    assert not store.plan(27.0)["additional_array_bytes"]
    assert store.plan(27.0, True)["missing"] == ["Y", "even", "odd"]
    preserved = {p.name: p.read_bytes() for p in store.folder(27.0).iterdir()}
    lifted = store.response(27.0)
    assert preserved == {p.name: p.read_bytes() for p in store.folder(27.0).iterdir()}
    assert sum(len(preserved[t + ".npy"]) for t in ("G", "L")) == plan["expected_array_bytes"]
    np.testing.assert_allclose(lifted["G"], fresh["G"], atol=1e-13)
    for a, b in zip(lifted["lift"], fresh["lift"]):
        np.testing.assert_allclose(a, b, atol=1e-12)
