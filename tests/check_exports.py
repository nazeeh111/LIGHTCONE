"""Pipe numerical exports from the JavaScript laboratory into the standalone checker."""

import json
import sys
from pathlib import Path

from tools.verify_lattice import verify


def check(rows):
    original = json.loads(Path("results/cooling.json").read_text())
    expected = {(a, 350000) for a in range(1, 65)}
    expected.update(
        (45, n)
        for n in (
            1000,
            10000,
            50000,
            100000,
            150000,
            200000,
            250000,
            275000,
            300000,
            325000,
            350000,
            400000,
            450000,
        )
    )
    for row in rows:
        doc = json.loads(row)
        w = doc["world"]
        first = w["sinks"][0]["value"]
        distance = w["passive_zones"][0]["lo"][0] - 500000
        expected.remove((first, distance))
        c = verify(w, doc)
        ref = original["candidates"][first - 1]
        assert ref["witness"] == doc["witness"]
        if distance == 350000:
            assert ref["claim"] == c
    assert not expected
    print("Rechecked 76 exact standalone exports.")


if __name__ == "__main__":
    check(sys.stdin)
