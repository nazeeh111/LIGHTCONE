"""Propose a nominal dielectric edit under a bounded error in its applied strength.

A small projected response is used to propose a candidate. Separate rational
inequalities in tools/verify_robust.py determine whether it is acceptable on
the full continuous parameter interval of the stored reduced systems.
"""

import hashlib
import json
import re
from fractions import Fraction as Q

import numpy as np

from .dielectric import MaterialPath, patterned_world
from .refinement import GRIDS


def bilinear_power(model, strengths):
    """Reflected power for the bilinear projection, without solving the volume."""
    t = np.asarray(strengths)
    if (
        t.ndim != 1
        or not len(t)
        or t.dtype.kind not in "fiu"
        or not np.isfinite(t).all()
        or t.min() < 0
        or t.max() > 1
    ):
        raise ValueError("expected a vector of strengths in [0,1]")
    if len(t) > 2048:
        return np.concatenate(
            [bilinear_power(model, x) for x in np.array_split(t, (len(t) + 2047) // 2048)]
        )
    t = t.astype(float, copy=False)
    a = model.gram - t[:, None, None] * model.action
    rhs = np.broadcast_to(model.linear, (len(t), model.rank))
    y = np.linalg.solve(a, rhs[..., None])[..., 0]
    z = model.impedance + t * model.factor * (y @ model.linear)
    power = np.abs((z - 50) / (z + 50)) ** 2
    if not np.isfinite(power).all() or np.max(
        np.abs((a @ y[..., None])[..., 0] - rhs)
    ) > 1e-8 * max(np.linalg.norm(model.linear), 1e-300):
        raise ArithmeticError("unresolved projection")
    return power


def robust_edit(models, allowance, *, points=1025):
    """Minimize the estimated worst power across paths and an entire strength window."""
    if type(allowance) not in (Q, str, int) or (
        type(allowance) is str
        and (
            len(allowance) > 96
            or not re.fullmatch(r"(?:[0-9]+/[0-9]+|[0-9]+(?:[.][0-9]*)?|[.][0-9]+)", allowance)
        )
    ):
        raise ValueError("use a quoted decimal or fraction for the absolute strength allowance")
    e = Q(allowance)
    if (
        not 0 < e < Q(1, 2)
        or type(models) not in (list, tuple)
        or not 1 <= len(models) <= 32
        or type(points) is not int
        or not 9 <= points <= 65537
    ):
        raise ValueError("provide models, a positive allowance below one half and a valid grid")
    if any(not isinstance(m, MaterialPath) for m in models):
        raise ValueError("use MaterialPath objects")
    delta = float(e)
    if not 0 < delta < 0.5:
        raise ArithmeticError("allowance rounds to a degenerate interval")
    axis = np.linspace(0.0, 1.0, points)
    powers = np.vstack([bilinear_power(m, axis) for m in models])
    high = powers.max(axis=0)
    # Seek expensive interior peaks as well as endpoint violations. If the
    # finite search misses one the independent checker can refuse the design.
    peaks = np.flatnonzero((high[1:-1] >= high[:-2]) & (high[1:-1] > high[2:])) + 1

    def envelope(x):
        samples = np.clip(np.concatenate([x - delta, x + delta]), 0.0, 1.0)
        value = np.vstack([bilinear_power(m, samples) for m in models]).max(axis=0)
        worst = np.maximum(value[: len(x)], value[len(x) :])
        for i in peaks:
            worst = np.where(abs(x - axis[i]) <= delta, np.maximum(worst, high[i]), worst)
        return worst

    a, b = delta, 1 - delta
    for _ in range(9):
        t = np.linspace(a, b, points if _ == 0 else 33)
        f = envelope(t)
        i = int(np.argmin(f))
        a, b = t[max(i - 1, 0)], t[min(i + 1, len(t) - 1)]
    nominal = max(e, min(1 - e, Q(round(t[i] * 10**11), 10**11)))
    if float(nominal - e) >= float(nominal) or float(nominal + e) <= float(nominal):
        raise ArithmeticError("endpoints indistinguishable at binary64 precision")
    row_power = [
        bilinear_power(m, list(map(float, (nominal - e, nominal, nominal + e)))).tolist()
        for m in models
    ]
    return dict(
        schema="lightcone.robust-proposal/1",
        status="estimate",
        strength=str(nominal),
        allowance=str(e),
        predicted_worst=float(envelope(np.array([float(nominal)]))[0]),
        endpoint_samples=row_power,
        grid=points,
        interior_peaks=len(peaks),
    )


def mesh_key(projection):
    """Bind one compressed projection to its physical problem and mesh."""
    keys = ("question", "grid", "grid_parameters", "model")
    encoded = json.dumps(
        {k: projection[k] for k in keys}, sort_keys=True, allow_nan=False, separators=(",", ":")
    )
    return hashlib.sha256(encoded.encode()).hexdigest()


def paired_models(study, refined):
    """Load estimates only for the same material, port, layout and frequency."""
    doc = patterned_world(study, study["chosen"])
    grid = refined["grid"]
    if (
        refined.get("schema") != "lightcone.mesh-projection/1"
        or refined.get("complete") is not True
        or refined.get("binding") != mesh_key(refined)
        or refined["question"] != doc
        or type(grid) is not str
        or grid == "nominal"
        or grid not in GRIDS
        or refined["grid_parameters"] != list(GRIDS[grid])
    ):
        raise ValueError("incompatible experiment, grid or incomplete projection")
    models = [MaterialPath.read(r["model"]) for r in (study, refined)]
    if any(m.ghz != doc["ghz"] for m in models) or len(refined["steps"]) != models[1].rank:
        raise ValueError("frequency or rank mismatch")
    return models


def robust_design(study, refined, allowance, *, points=1025):
    """Propose one strength and two runnable nominal experiments. No field solves."""
    models = paired_models(study, refined)
    proposal = robust_edit(models, allowance, points=points)
    t = Q(proposal["strength"])
    e = Q(proposal["allowance"])
    world = patterned_world(study, float(t))
    a, b = map(Q, (world["start_eps"], world["end_eps"]))
    return dict(
        schema="lightcone.robust-design/1",
        status="estimate",
        grid=refined["grid"],
        ghz=world["ghz"],
        bindings=[doc["binding"] for doc in (study, refined)],
        proposal=proposal,
        nominal_eps=float(a + t * (b - a)),
        tolerance_eps=float(e * abs(b - a)),
        experiments=[world, dict(world, grid=refined["grid"])],
    )
