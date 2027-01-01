"""Exercise the actual line protocol in a fresh process, including rejected requests."""

import json
import subprocess
import sys
from pathlib import Path

import pytest


def run(lines, *options):
    process = subprocess.run(
        [sys.executable, "-B", "-m", "lightcone", "agent", *options],
        input="".join(x + "\n" if isinstance(x, str) else json.dumps(x) + "\n" for x in lines),
        text=True,
        capture_output=True,
        check=True,
    )
    rows = [json.loads(line) for line in process.stdout.splitlines()]
    assert len(rows) == len(lines)
    return rows


def test_line_protocol_recovers_and_reuses():
    world = json.loads(Path("examples/crystal.json").read_text())
    case = dict(op="run", world=world)
    answers = run(
        [
            {"op": "list"},
            "invalid",
            case,
            case,
            {"op": "reset"},
            case,
            {"op": "family", "code": 1},
            {"op": "list", "extra": True},
            {"op": "plan", "world": world},
        ]
    )
    assert [r["ok"] for r in answers] == [True, False, True, True, True, True, False, False, True]
    assert answers[3]["result"]["evidence"]["steps"][0]["action"] == "recheck"
    assert answers[5]["result"]["evidence"]["steps"][0]["action"] == "factor"
    assert answers[-1]["result"]["law"] == "sine_diffusion"


@pytest.mark.archive
def test_family_commands_and_malformed_input():
    path = Path("dist/LIGHTCONE-family.npz")
    if not path.exists():
        pytest.skip("install the optional family archive")
    rows = run(
        [
            dict(op="family", code=1802, indices=[3]),
            dict(op="estimate", code=1802, ghz=25.85693),
            dict(op="family", code=True),
            dict(op="family", code=0, indices=[]),
            dict(op="family", code=1046, indices=[20], sheet=0.12),
        ],
        "--family",
        str(path),
    )
    assert [r["ok"] for r in rows] == [True, True, False, False, True]
    assert abs(rows[0]["result"]["observations"][0]["reflection_db"] + 6.01245272) < 1e-7
    assert abs(rows[1]["result"]["reflection_db"] + 5.93898026) < 1e-7
    assert rows[1]["result"]["status"] == "estimate"
    assert rows[4]["result"]["observations"][0]["residual"] < 1e-10


def test_robust_query_is_bound_to_an_installed_pair():
    req = dict(op="robust", allowance="1/25")
    rows = run(
        [
            req,
            dict(req, allowance=0.04),
            dict(req, points=False),
            dict(req, study="missing"),
            dict(req, allowance="1/50"),
        ],
        "--material-pair",
        "results/material.json",
        "results/refined.json",
    )
    assert [r["ok"] for r in rows] == [True, False, False, False, True]
    assert rows[0]["result"]["status"] == "estimate"
    assert abs(rows[0]["result"]["nominal_eps"] - 2.83930249) < 1e-7
    assert rows[4]["result"]["tolerance_eps"] == 0.05
    assert run([req])[0]["ok"] is False


def test_agents_can_retarget_spectra_without_changing_a_study():
    requests = [
        dict(op="sweep", ghz=30, strength=0.25),
        dict(op="sweep", frequencies=501, edits=251),
        dict(op="sweep", edits=1),
        dict(op="sweep", ghz=31),
        dict(op="sweep", ghz=True, strength=0.2),
        dict(op="sweep", grid="all"),
        dict(op="sweep", frequencies=65537),
        dict(op="band-design", allowance="1/25", samples=121),
    ]
    replies = run(requests, "--surfaces", "results/surface.json")
    assert [r["ok"] for r in replies] == [True, True, False, False, False, False, False, True]
    first = replies[0]["result"]
    assert first["status"] == "estimate" and 0 < first["power"] < 0.2
    assert replies[1]["result"]["pairs"] == 501 * 251
    last = replies[-1]["result"]
    assert last["status"] == "estimate" and last["bindings"] == {"nominal": first["binding"]}
    assert 0.318 < last["nominal_strength"] < 0.320
