"""Generate a synthetic instrument reading by a shifted, independent forward solve."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

from lightcone import solve_spectral
from tools.verify_spectral import verify


def main():
    fixed = json.loads(Path("examples/crystal.json").read_text())
    fixed.pop("uncertainty")
    sample = deepcopy(fixed)
    direction = [1, 0, 0]
    value = "173/1000"
    sample["reaction"]["cosines"].append(dict(mode=direction, amplitude=value))
    sample["tolerance"] = "1e-12"
    witness = solve_spectral(sample)
    v = verify(sample, witness)
    if v["status"] != "certified":
        raise ArithmeticError("unresolved target")
    center = Q(v["center"])
    reading = f"{float(center):.7f}"
    if abs(center - Q(reading)) + Q(v["radius"]) >= Q("0.00000005"):
        raise ArithmeticError("instrument rounding not established")
    inverse = dict(
        schema="lightcone/1",
        law="identify_reaction",
        world=fixed,
        harmonic=direction,
        half_range="1/2",
        observation=dict(reading=reading, measurement="0.00000005", model="0.00000015"),
        tolerance="0.00005",
        max_degree=9,
    )
    Path("results/meter-proof.json").write_text(json.dumps(witness, indent=2) + "\n")
    Path("examples/identify.json").write_text(json.dumps(inverse, indent=2) + "\n")
    print(reading, float(center), float(Q(v["radius"])), len(witness["witness"]["modes"]))


if __name__ == "__main__":
    main()
