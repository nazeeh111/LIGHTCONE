"""Run the previously committed nominal and perturbed probes in material phase coordinates."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from tools.periodic_oracle import solve
from tools.verify_scale_fields import cases, check, verify_case


def run(doc, save, radius):
    data = dict(schema="lightcone.scale-challenge/1", source=doc, records=[], summary=[])
    if save.exists():
        data = json.loads(save.read_text())
        check(doc, data, False)
        if any(
            r[key]["phase_radius"] != radius for r in data["records"] for key in ("left", "right")
        ):
            raise ValueError("different phase lattice")
    for k, cap, choice, leader in cases()[len(data["records"]) :]:
        case = dict(doc, shared=0, independent=0, margin=0)
        for label, sign in [("left", 1), ("right", -1)]:
            waves = [
                [k if v == 113 else v for v in row[:3]] + [row[3]] for row in doc[label]["cosines"]
            ]
            mean = Q(doc[label]["constant"]) + sign * choice * Q(1, 1000)
            case[label] = dict(constant=str(mean), cosines=waves)
        observation = dict(world=case, cutoff=cap)
        for label in ("left", "right"):
            observation[label] = solve(case, label, radius, cap)
        answer = verify_case(doc, (k, cap, choice, leader), observation)
        data["records"].append(observation)
        data["summary"].append(answer)
        print(k, cap, choice, answer["observed"], [float(Q(x)) for x in answer["gap"]], flush=True)
        stage = save.with_suffix(".part")
        with stage.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")
        stage.replace(save)
    return check(doc, data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("--save", type=Path, required=True)
    p.add_argument("--radius", type=int, default=7)
    args = p.parse_args()
    run(json.loads(args.question.read_text()), args.save, args.radius)
