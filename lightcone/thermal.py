"""Portable integer heat problems and independently replayable evidence."""

import math
from fractions import Fraction as Q

import numpy as np

from .heat import Heat, Patch


def _indices(v):
    return type(v) is list and len(v) == 3 and all(type(x) is int for x in v)


def _field(spec, shape):
    if (
        type(spec) is not dict
        or set(spec) - {"fill", "blocks"}
        or type(spec.get("fill")) is not int
    ):
        raise ValueError("field needs an integer fill and optional blocks")
    a = np.full(shape, spec["fill"], dtype=np.int64)
    for block in spec.get("blocks", []):
        if (
            type(block) is not dict
            or set(block) != {"lo", "hi", "value"}
            or not _indices(block["lo"])
            or not _indices(block["hi"])
            or type(block["value"]) is not int
            or any(not 0 <= left < h <= n for left, h, n in zip(block["lo"], block["hi"], shape))
        ):
            raise ValueError("invalid half-open cuboid")
        a[tuple(slice(i, j) for i, j in zip(block["lo"], block["hi"]))] = block["value"]
    return a


def parse(document):
    required = {"schema", "law", "boundary", "shape", "mass", "source", "probe", "tolerance"}
    if (
        not required <= set(document)
        or set(document) - required - {"scope", "uncertainty"}
        or document["schema"] != "lightcone/1"
        or document["law"] != "steady_heat"
        or document["boundary"] != "dirichlet_zero"
        or document.get("scope", "discrete") not in ("discrete", "physical")
    ):
        raise ValueError("invalid steady_heat world or scope")
    size = document["shape"]
    if (
        not _indices(size)
        or min(size) < 1
        or math.prod(size) > 2**24
        or not _indices(document["probe"])
        or any(not 0 <= p < n for p, n in zip(document["probe"], size))
    ):
        raise ValueError("invalid heat grid or observation")
    if type(document["tolerance"]) not in (str, int):
        raise ValueError("exact tolerance requires an integer or quoted rational")
    if Q(str(document["tolerance"])) < 0:
        raise ValueError("negative tolerance")
    extras = document.get("uncertainty", {})
    if type(extras) is not dict or set(extras) - {"source", "mass", "model", "mesh"}:
        raise ValueError("unknown uncertainty term")
    if any(type(v) not in (str, int) for v in extras.values()):
        raise ValueError("use integers or quoted rationals for uncertainty bounds")
    if any(Q(str(v)) < 0 for v in extras.values()):
        raise ValueError("uncertainty bounds must be nonnegative")
    return Heat(size, _field(document["mass"], size), _field(document["source"], size))


def claim(world, doc, answer):
    terms = {k: Q(str(v)) for k, v in doc.get("uncertainty", {}).items()}
    # Uniform source and reaction perturbations. For all permitted perturbations
    # the perturbed reaction must remain nonnegative.
    floor = int(world.mass.min())
    dm, df = terms.get("mass"), terms.get("source")
    reaction = measurement = None
    if dm is not None and dm <= floor:
        mu = floor - dm
        inverse = Q((min(world.shape) + 1) ** 2, 8)
        if mu > 0:
            inverse = min(inverse, 1 / mu)
        reaction = dm * inverse * world.gain * world.maximum
        if df is not None:
            measurement = df * inverse
    parts = dict(
        numerical=answer.numerical,
        localization=answer.truncation,
        measurement=measurement,
        coefficient=reaction,
        model=terms.get("model"),
        discretization=terms.get("mesh"),
    )
    scope = doc.get("scope", "discrete")
    rad = (
        answer.radius
        if scope == "discrete"
        else (sum(parts.values()) if None not in parts.values() else None)
    )
    return dict(
        scope=scope,
        status="certified" if rad is not None and rad <= answer.tolerance else "unresolved",
        center=str(answer.value),
        radius=str(rad) if rad is not None else None,
        parts={k: str(v) if v is not None else None for k, v in parts.items()},
    )


def solve_heat(doc, backend="auto", prior=None, max_cells=None):
    world = parse(doc)
    answer, w, steps = world.solve(
        doc["probe"], doc["tolerance"], prior=prior, backend=backend, max_cells=max_cells
    )
    return dict(
        schema="lightcone.heat-evidence/1",
        world=doc,
        claim=claim(world, doc, answer),
        steps=steps,
        witness=dict(
            origin=list(w.origin), shape=list(w.z.shape), bits=w.bits, values=w.z.ravel().tolist()
        ),
    )


def read_patch(receipt):
    w = receipt["witness"]
    doc = receipt["world"]
    a = np.array(w["values"], dtype=np.int64).reshape(w["shape"])
    p = Patch(tuple(w["origin"]), a, tuple(doc["probe"]), tuple(doc["shape"]), w["bits"])
    p.validate()
    return p
