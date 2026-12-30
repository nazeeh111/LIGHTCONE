import json
from pathlib import Path

import numpy as np
import pytest

from lightcone import Board, CompiledFamily, compile_family, family_plan, stream
from lightcone.compile import Archive


def setup(monkeypatch):
    b = Board()
    n = len(b.port)
    a = -0.01 * np.eye(n, dtype=complex)
    a += 1.0e-7j
    calls = []

    def response(self, g, retain):
        assert not retain
        calls.append(g)
        return dict(G=a, L=np.full(n, 1.0e-8 + 1.0e-9j), ghz=g)

    monkeypatch.setattr(Archive, "response", response)
    d = dict(
        schema="lightcone.family/1",
        base=b.rows(b.initial()),
        groups=[[1, 1], [0, 1]],
        frequencies_ghz=[25, 26],
        tolerance=1.0e-7,
    )
    return d, calls


def test_resume_committed_file_without_receipt(tmp_path, monkeypatch):
    d, calls = setup(monkeypatch)
    target = tmp_path / "untouched.npz"
    info = target.with_suffix(".npz.json")
    write = stream._write

    def interrupt(path, cb):
        if path == info and info.exists() and len(calls) == 1:
            raise InterruptedError("test loss after replacing file")
        write(path, cb)

    with monkeypatch.context() as c:
        c.setattr(stream, "_write", interrupt)
        with pytest.raises(InterruptedError):
            compile_family(d, target)
    assert list(CompiledFamily(target).frequencies) == [25]
    assert not json.loads(info.read_text())["panels"]
    result = compile_family(d, target)
    assert result["samples"] == 2 and calls == [25, 25, 26]
    assert json.loads(info.read_text())["panels"][0]["recovered"]
    assert compile_family(d, target) == result and len(calls) == 3
    preserved = target.read_bytes()
    with pytest.raises(ValueError):
        compile_family(dict(d, tolerance=1.0e-6), target)
    assert target.read_bytes() == preserved
    target.write_bytes(preserved + b"changed")
    with pytest.raises(ValueError, match="archive changed"):
        compile_family(d, target)
    assert target.read_bytes() == preserved + b"changed"


def test_no_overwrite_and_size_plan(tmp_path, monkeypatch):
    spec = json.loads(Path("examples/band.json").read_text())
    assert family_plan(spec)["raw_matrix_bytes"] == 23185664
    with pytest.raises(ValueError):
        family_plan(dict(spec, frequencies_ghz=[30, 20]))
    with pytest.raises(ValueError):
        family_plan(dict(spec, groups=[[True, 1]]))
    target = tmp_path / "existing.npz"
    target.write_bytes(b"keep")
    with pytest.raises(ValueError, match="unrecognized"):
        compile_family(spec, target)
    assert target.read_bytes() == b"keep"
