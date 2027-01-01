"""Check the strict pair decision independently with integer arithmetic."""

import argparse
import json
from fractions import Fraction as Q
from math import lcm
from pathlib import Path


def rational(x):
    if type(x) is not str or len(x) > 1024 or str(Q(x)) != x:
        raise ValueError("need a canonical rational")
    return Q(x)


def verify(pair):
    if (
        set(pair)
        != {
            "schema",
            "left",
            "right",
            "shared",
            "differential",
            "smaller",
            "decision",
            "condition",
            "squared_margin",
            "tie_scale_floor",
        }
        or pair["schema"] != "lightcone.pair/1"
        or pair["condition"] != "bounded mean and half-difference errors in complex reflection"
        or any(type(pair[k]) is not list or len(pair[k]) != 2 for k in ("left", "right"))
    ):
        raise ValueError("bad comparison contract")
    values = list(
        map(rational, pair["left"] + pair["right"] + [pair["shared"], pair["differential"]])
    )
    scale = lcm(*(x.denominator for x in values))
    a, b, c, d, r, h = [int(x * scale) for x in values]
    if r < 0 or h < 0:
        raise ValueError("negative budget")
    gap = c * c + d * d - a * a - b * b
    # Four times the inner product of errors on the midpoint and chord.
    danger = (
        4 * r * r * ((c - a) ** 2 + (d - b) ** 2)
        + 4 * h * h * ((c + a) ** 2 + (d + b) ** 2)
        + 16 * r * h * abs(a * d - b * c)
    )
    leader = "right" if gap < 0 else "left" if gap > 0 else "tie"
    status = leader if gap * gap > danger else "unresolved"
    if (
        status != pair["decision"]
        or leader != pair["smaller"]
        or 16 * scale**4 * rational(pair["squared_margin"]) != gap * gap - danger
    ):
        raise ValueError("invalid ordering or margin")
    saved = pair["tie_scale_floor"]
    if danger:
        units = 10**8
        p = rational(saved) * units
        if (
            p < 0
            or p.denominator != 1
            or not p**2 * danger <= gap**2 * units**2 < (p + 1) ** 2 * danger
        ):
            raise ValueError("wrong tolerance factor")
    elif saved != ("0" if not gap else None):
        raise ValueError("wrong zero-budget decision")
    return status


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipt", type=Path)
    args = p.parse_args()
    print(verify(json.loads(args.receipt.read_text())))
