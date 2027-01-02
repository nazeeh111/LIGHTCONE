"""Audit a registered finite-mesh error test using only the standard library.

This reconstructs the matrix and random excitation, checks the probability
budget and replays the integer aggregates. The aggregates are inputs. To check
them in use, rebuild trial fields with tools.yee_study and run the audit again.
"""

import argparse
import base64
import hashlib
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

if __package__:
    from .check_forcing import independent_forcing
    from .verify_yee_mesh import ROOT, check, read, require, tag
else:
    from check_forcing import independent_forcing
    from verify_yee_mesh import ROOT, check, read, require, tag

BETA = Q(1, 8192)
RISK = Q(1, 10_000_000)
UNIT = 10**24


def budget():
    # Bound e^-x by the reciprocal of a positive Taylor partial sum.
    def tail(x):
        return 1 / sum(x**j / factorial(j) for j in range(115))

    total = (
        4 * 2**24 * tail(Q(169, 4))
        + tail(Q(32768, 1352))
        + Q(11, 7) * (2 * BETA + Q(1, 2**24)) ** 2
    )
    require(total < RISK, "risk overrun")
    return total


def root(x):
    y = isqrt(x.numerator * UNIT**2 // x.denominator)
    return Q(y + int(y * y * x.denominator < x.numerator * UNIT**2), UNIT)


def integer(x):
    require(
        type(x) is str and len(x) < 60 and str(int(x)) == x and abs(int(x)) < 2**152,
        "invalid fixed point accumulator",
    )
    return int(x)


def stats(z, n, limit, forcing):
    bits = z["bits"]
    require(
        40 <= bits <= 56
        and type(bits) is int
        and integer(z["derivative_max"]) == limit
        and z["forcing"] == forcing,
        "different source or derivative bound",
    )
    xx, rr = integer(z["field_sq"]), integer(z["residual_sq"])
    require(0 <= xx <= 2 * n * 2**120 and 0 <= rr <= 2 * n * 2**120, "norm range")
    size = root(Q(xx, 4**bits))
    rounding = Q(2**56 + 4 * limit, 2 ** (bits + 57)) * root(Q(2 * n))
    radius = rounding + root(Q(rr, 4**bits))
    v, w = (Q(integer(x), 4**bits) for x in z["corrected"])
    return size, radius, rounding, v, w


def holds(c, r, t, upper):
    """Extremize |Z-50|²-t|Z+50|² on the original impedance disk."""
    x, y = c
    a = 1 - t
    b = 50 * (1 + t)
    # The extremum on the boundary is offset from mid by twice the
    # radius times the distance to the scaled center of the level set.
    mid = a * (x * x + y * y + 2500 + r * r) - 2 * b * x
    grad = (a * x - b) ** 2 + (a * y) ** 2
    # For an interior vertex, check the actual minimum or maximum.
    if grad < (a * r) ** 2 and ((upper and a < 0) or (not upper and a > 0)):
        return t == 0 and not upper
    return (mid <= 0 if upper else mid >= 0) and mid * mid >= 4 * r * r * grad


def enclosure(c, r, precision=10**13):
    """Bound the power using a separate level-set search on the impedance disk."""
    if (c[0] + 50) ** 2 + c[1] ** 2 <= r * r:
        return None
    high = precision
    while not holds(c, r, Q(high, precision), True):
        high *= 2
        require(high <= 10**50, "reflection exceeds search range")

    def boundary(upper):
        a, b = 0, high
        while b - a > 1:
            mid = (a + b) // 2
            if holds(c, r, Q(mid, precision), upper) == upper:
                b = mid
            else:
                a = mid
        return Q(b if upper else a, precision)

    return boundary(False), boundary(True)


def interval(op, row, drifts, probe_digest):
    n = op["unknowns"]
    limit = drifts["derivative_bound"]
    ans = row["answer"]
    w, d, _, _, _ = stats(row["probe"]["integers"], n, limit, probe_digest)
    u, r, eps, x, y = stats(row["signal"]["integers"], n, limit, drifts["port_digest"])
    for key, value in (
        ("signal_norm", u),
        ("probe_norm", w),
        ("drift", 0),
        ("threshold", BETA),
        ("probe_residual", d),
        ("rounding", eps),
        ("signal_residual", r),
    ):
        require(ans[key] == str(value), "inconsistent norm " + key)
    if ans["status"] == "unresolved":
        return None, None
    require(
        ans["status"] == "probabilistic"
        and ans["risk_per_fixed_matrix"] == str(RISK)
        and d < BETA
        and w > 0,
        "unproved inverse test",
    )
    M = w / (BETA - d)
    require(str(M) == ans["inverse_upper"], "unstable inverse")
    lam = Q(op["zscale"])
    center = (-lam * y, lam * x)
    require(ans["impedance"] == list(map(str, center)), "impedance")
    rad = lam * (u * eps + M * r * r)
    require(
        str(rad) == ans["impedance_radius"] and (center[0] + 50) ** 2 + center[1] ** 2 > rad * rad,
        "port pole",
    )
    lft, rgt = map(Q, ans["power"])
    require(
        0 <= lft <= rgt and holds(center, rad, lft, False) and holds(center, rad, rgt, True),
        "nonconservative reflected power",
    )
    # Perturb A, b and the physical impedance conversion factor together.
    tau, xi, s = map(Q, (drifts["drift"], drifts["port"], drifts["scale"]))
    if tau * M >= 1:
        return (lft, rgt), None
    shifted = r + xi + tau * u
    expense = u * (eps + 2 * xi + tau * u) + M * shifted**2 / (1 - tau * M)
    radius = (lam + s) * expense + s * (abs(x) + abs(y))
    return (lft, rgt), enclosure(center, radius)


def verdict(a, b):
    if a is None or b is None or a[1] >= b[0] and b[1] >= a[0]:
        return dict(status="unresolved")
    return dict(
        status="probabilistic",
        winner="right" if b[1] < a[0] else "left",
        lead=str(max(b[0] - a[1], a[0] - b[1])),
        risk_union=str(2 * RISK),
    )


def projection(plan, draw, n):
    raw = base64.b64decode(draw["bits"], validate=True)
    need = 12 * 32768 + (max(v["unknowns"] for v in plan["operators"]) + 7) // 8
    require(
        draw["schema"] == "lightcone.yee-draw/1"
        and draw["plan"] == plan["binding"]
        and len(raw) == draw["bytes"] == need
        and hashlib.sha256(raw).hexdigest() == draw["digest"],
        "draw identity",
    )
    return independent_forcing(n, raw)


def audit(plan, draw, tables, record):
    grid = record["grid"]
    selected = [op for op in plan["operators"] if op["grid"] == grid]
    require(
        selected
        and record["schema"] == "lightcone.yee-checks/1"
        and record["binding"] == tag({k: v for k, v in record.items() if k != "binding"})
        and record["plan"] == plan["binding"]
        and record["draw"] == draw["digest"],
        "unbound observations",
    )
    budget()
    bridges = check(plan, tables, grid)
    n = selected[0]["unknowns"]
    proof = projection(plan, draw, n)
    digital, mesh = [], []
    for entry, drifts, row in zip(selected, bridges, record["observations"], strict=True):
        require(entry["unknowns"] == n and row["operator"] == entry, "matrix order")
        a, b = interval(entry, row, drifts, proof)
        digital.append(a)
        mesh.append(b)

    def rankings(values):
        return [verdict(x, y) for x, y in zip(values[::2], values[1::2], strict=True)]

    require(record["decisions"] == rankings(digital), "stated design ranking")
    return dict(
        grid=grid,
        trial_aggregates="assumed as recorded",
        forcing=proof,
        components=n,
        union_risk_for_registry=str(len(plan["operators"]) * RISK),
        digital=record["decisions"],
        real_mesh=rankings(mesh),
        power=[None if p is None else list(map(str, p)) for p in mesh],
    )


if __name__ == "__main__":
    import json

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    p.add_argument("--plan", type=Path, default=ROOT / "yee-plan.json")
    p.add_argument("--draw", type=Path, default=ROOT / "yee-draw.json")
    p.add_argument("--tables", type=Path, default=ROOT / "yee-tables.json")
    a = p.parse_args()
    answer = audit(*(read(x) for x in (a.plan, a.draw, a.tables, a.record)))
    print(json.dumps(answer, indent=2))
