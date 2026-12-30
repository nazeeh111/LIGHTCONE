"""Standard-library checker. Requires the original world and a candidate receipt.

All arithmetic establishing the final decision uses integers and rationals.
Implementation is independent of NumPy, the optimizer, the CPU and GPU kernels.
"""

import argparse
import json
from array import array
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("invalid heat evidence or mismatched inputs")


def triple(a):
    require(type(a) is list and len(a) == 3 and all(type(x) is int for x in a))
    return tuple(a)


def cells(starts, stops):
    return product(*(range(a, b) for a, b in zip(starts, stops)))


def field(a, shape, lo, hi):
    require(type(a) is dict and set(a) <= set(("fill", "blocks")))

    def value(v):
        require(type(v) is int and lo <= v <= hi)
        return v

    out = array("i", [value(a["fill"])]) * prod(shape)
    for box in a.get("blocks", []):
        require(set(box) == {"lo", "hi", "value"})
        start, stop = triple(box["lo"]), triple(box["hi"])
        require(all(0 <= i < j <= n for i, j, n in zip(start, stop, shape)))
        v = value(box["value"])
        for i, j, k in cells(start, stop):
            out[(i * shape[1] + j) * shape[2] + k] = v
    return out


def verify(doc, receipt):
    require(receipt["schema"] == "lightcone.heat-evidence/1")
    require(json.dumps(receipt["world"], sort_keys=True) == json.dumps(doc, sort_keys=True))
    require(
        doc["schema"] == "lightcone/1"
        and doc["law"] == "steady_heat"
        and doc["boundary"] == "dirichlet_zero"
    )
    require(
        not set(doc)
        - {
            "schema",
            "law",
            "boundary",
            "shape",
            "mass",
            "source",
            "probe",
            "scope",
            "tolerance",
            "uncertainty",
        }
    )
    shape = triple(doc["shape"])
    require(min(shape) > 0 and prod(shape) <= 2**24)
    probe = triple(doc["probe"])
    m = field(doc["mass"], shape, 0, 4096)
    f = field(doc["source"], shape, -(2**24), 2**24)
    witness = receipt["witness"]
    start = triple(witness["origin"])
    size = triple(witness["shape"])
    require(all(0 <= i <= p < i + n <= N for i, p, n, N in zip(start, probe, size, shape)))
    stop = tuple(a + b for a, b in zip(start, size))
    values = witness["values"]
    bits = witness["bits"]
    require(type(bits) is int and 1 <= bits <= 58 and len(values) == prod(size))
    require(all(type(v) is int and abs(v) <= 2**58 for v in values))

    def entry(coord):
        x, y, z = (c - a for c, a in zip(coord, start))
        return values[(x * size[1] + y) * size[2] + z]

    den = 1 << bits
    dot = inside = boundary = 0
    # Every exterior node that touches an axis-aligned rectangular patch
    # has exactly one neighbour inside it, so each cut face contributes once.
    for q in cells(start, stop):
        idx = (q[0] * shape[1] + q[1]) * shape[2] + q[2]
        u = entry(q)
        dot += u * f[idx]
        residual = (6 + m[idx]) * u - (den if q == probe else 0)
        for axis in range(3):
            for d in (-1, 1):
                j = q[axis] + d
                if start[axis] <= j < stop[axis]:
                    residual -= entry(q[:axis] + (j,) + q[axis + 1 :])
                elif 0 <= j < shape[axis]:
                    boundary += abs(u)
        inside += abs(residual)
    minimum = min(m)
    maximum = max(max(f), -min(f))

    def inverse_bound(floor):
        barrier = F((min(shape) + 1) ** 2, 8)
        return min(barrier, F(1) / floor) if floor > 0 else barrier

    bound = inverse_bound(minimum) * maximum
    require(all(type(v) in (str, int) for v in doc.get("uncertainty", {}).values()))
    extras = {k: F(str(v)) for k, v in doc.get("uncertainty", {}).items()}
    require(
        set(extras) <= {"source", "mass", "mesh", "model"} and all(v >= 0 for v in extras.values())
    )
    measurement = coefficient = None
    if "mass" in extras and extras["mass"] <= minimum:
        factor = inverse_bound(minimum - extras["mass"])
        coefficient = extras["mass"] * factor * bound
        if "source" in extras:
            measurement = factor * extras["source"]
    terms = dict(
        numerical=bound * inside / den,
        localization=bound * boundary / den,
        coefficient=coefficient,
        measurement=measurement,
        model=extras.get("model"),
        discretization=extras.get("mesh"),
    )
    scope = doc.get("scope", "discrete")
    require(scope in ("discrete", "physical"))
    require(type(doc["tolerance"]) in (str, int))
    tol = F(str(doc["tolerance"]))
    require(tol >= 0)
    if scope == "discrete":
        radius = bound * (inside + boundary) / den
    else:
        radius = None if None in terms.values() else sum(terms.values())
    expected = dict(
        center=str(F(dot, den)),
        scope=scope,
        radius=str(radius) if radius is not None else None,
        status="certified" if radius is not None and radius <= tol else "unresolved",
        parts={k: str(v) if v is not None else None for k, v in terms.items()},
    )
    require(receipt["claim"] == expected)
    return expected


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("evidence", type=Path)
    args = p.parse_args()
    result = verify(json.loads(args.world.read_text()), json.loads(args.evidence.read_text()))
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["status"] == "certified" else 2)
