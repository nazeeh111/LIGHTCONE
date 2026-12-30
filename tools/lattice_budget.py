"""Choose a certified split of a fixed cooling budget under arbitrary remote losses."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

from lightcone.lattice import solve_lattice
from lightcone.meter import Meter
from tools.verify_budget import verify


def main():
    example = json.loads(Path("examples/bulk.json").read_text())
    t = Meter()
    candidates = []
    for left in range(1, 65):
        doc = deepcopy(example)
        doc["sinks"][0]["value"] = left
        doc["sinks"][1]["value"] = 65 - left
        proof = solve_lattice(doc)
        candidates.append(dict(left=left, claim=proof["claim"], witness=proof["witness"]))
    cost = t.read()
    x = min(candidates, key=lambda row: Q(row["claim"]["center"]))
    output = dict(
        schema="lightcone.budget/1",
        budget=65,
        world=example,
        candidates=candidates,
        winner=x["left"],
    )
    t.reset()
    verdict = verify(example, output)
    output.update(ranking=verdict, solve=cost, verification=t.read())
    Path("results/cooling.json").write_text(json.dumps(output, allow_nan=False, indent=2) + "\n")
    print(verdict, flush=True)


if __name__ == "__main__":
    main()
