"""Check all 64 positive two-sink splits and compare the winning upper bound."""

import argparse
import json
from copy import deepcopy
from fractions import Fraction as F
from math import prod
from pathlib import Path

if __package__:
    from .verify_lattice import verify as lattice
else:
    from verify_lattice import verify as lattice


def verify(world, report):
    if (
        report["schema"] != "lightcone.budget/1"
        or report["budget"] != 65
        or len(world["sinks"]) != 2
        or json.dumps(world, sort_keys=True) != json.dumps(report["world"], sort_keys=True)
    ):
        raise ValueError("different experiment")
    lows = {}
    highs = {}
    for i, row in zip(range(1, 65), report["candidates"], strict=True):
        if row["left"] != i:
            raise ValueError("different assignment order")
        doc = deepcopy(world)
        doc["sinks"][0]["value"] = i
        doc["sinks"][1]["value"] = 65 - i
        receipt = dict(
            schema="lightcone.sparse-heat-evidence/1",
            world=doc,
            claim=row["claim"],
            grid_points=str(prod(doc["shape"])),
            witness=row["witness"],
        )
        c = lattice(doc, receipt)
        if c["status"] != "certified":
            raise ArithmeticError("unresolved cooling assignment")
        value, r = F(c["center"]), F(c["radius"])
        lows[i] = value - r
        highs[i] = value + r
    best = report["winner"]
    if type(best) is not int or best not in lows:
        raise ValueError("invalid winner")
    closest = min((i for i in lows if i != best), key=lows.get)
    separation = lows[closest] - highs[best]
    if separation <= 0:
        raise ArithmeticError("unresolved ranking")
    decision = dict(
        first=best,
        second=65 - best,
        runner_first=closest,
        lower=str(lows[best]),
        upper=str(highs[best]),
        minimum_gap=str(separation),
    )
    if "ranking" in report and report["ranking"] != decision:
        raise ValueError("different final result")
    return decision


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("report", type=Path)
    a = p.parse_args()
    print(
        json.dumps(
            verify(json.loads(a.world.read_text()), json.loads(a.report.read_text())), indent=2
        )
    )
