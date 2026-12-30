"""Standard-library verification of sparse lattice certificates.

No LIGHTCONE, NumPy or solver import. Count 3D walks by interleaving an
independent one-dimensional walk with a 45-degree rotated square lattice.
Use explicit coefficients for the Chebyshev polynomials, rational arithmetic
and a Machin series to enclose pi.
"""

import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor, isqrt, prod
from pathlib import Path


def require(condition):
    if not condition:
        raise ValueError("invalid sparse lattice certificate or different problem")


def triple(x):
    require(type(x) is list and len(x) == 3 and all(type(v) is int for v in x))
    return tuple(x)


STEPS = 640
SCALE = 2**72


@lru_cache(1)
def _pascal():
    rows = [[1]]
    for _ in range(STEPS):
        last = rows[-1]
        rows.append([1] + [i + j for i, j in zip(last, last[1:])] + [1])
    return rows


def counts(x, y, z, length=STEPS):
    """An xy step changes x+y and x-y by two independent signs."""
    ncr = _pascal()
    table = [0] * length
    for j in range(x + y, length, 2):
        p = ncr[j][(j + x + y) // 2] * ncr[j][(j + x - y) // 2]
        for k in range(z, length - j, 2):
            table[j + k] += p * ncr[k][(k + z) // 2] * ncr[k + j][k]
    return table


@lru_cache(1)
def _mix():
    lam = 384
    unit = factorial(STEPS)
    w = [lam**j * (unit // factorial(j)) for j in range(STEPS + 1)]
    # Upper geometric bound on the omitted mass, in unnormalized units.
    tail = ceil(F(w[-1] * lam, STEPS + 1 - lam))
    return w, sum(w), tail


def _early(a, b, c):
    w, W, remainder = _mix()
    A = counts(a, b, c)
    partial = 0
    total = 0
    base = 6**STEPS
    # Integrate the Poisson mixture by conditioning on the total jumps by t=64.
    for j in range(1, STEPS + 1):
        base //= 6
        partial += base * A[j - 1]
        total += partial * w[j]
    lo = F(total, 6**STEPS * (W + remainder))
    hi = F(total, 6**STEPS * W) + 64 * F(w[-1] + remainder, W)
    return lo, hi


@lru_cache(33)
def _polynomial(n):
    t = [F(1)] + [F((-4) ** k * n * comb(n + k, 2 * k), n + k) for k in range(1, n + 1)]
    c = [F(comb(2 * j, j), 4**j) for j in range(18)]
    series = [F(0)] * (n + 18)
    for i, x in enumerate(t):
        for j, y in enumerate(c):
            series[i + j] += x * y
    coeff = [F(prod(range(1, 2 * k, 2)), 512**k) * x for k, x in enumerate(series)]
    over = sum(abs(v) * 2**k for k, v in enumerate(coeff))
    exp = F(3, 8) ** 64
    radius = 2 * F(prod(range(1, 36, 2)), 512**18) + 32 * exp**2 + 2 * exp * over
    return coeff, radius


@lru_cache(1)
def _normalization():
    def atan(d):
        p = sum(F((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(48))
        return p, p + F(1, 97 * d**97)

    a, b = atan(5)
    x, y = atan(239)
    lo, hi = 16 * a - 4 * y, 16 * b - 4 * x
    q = 10**50
    lower = F(floor(lo * q), q)
    upper = F(ceil(hi * q), q)
    require(upper - lower == F(1, q))
    den = 2**180
    return (
        F(isqrt(floor(1024 * lower**3 * den**2)), den),
        F(isqrt(floor(1024 * upper**3 * den**2)) + 1, den),
    )


def _late(x, y, z):
    p = [F(1)]
    magnitude = F(1)
    for n in [x, y, z]:
        series, err = _polynomial(n)
        magnitude *= 2 + err
        dest = [F(0)] * (len(p) + len(series) - 1)
        for i, w in enumerate(p):
            for j, v in enumerate(series):
                dest[i + j] += w * v
        p = dest
    integral = sum(v / (2 * k + 1) for k, v in enumerate(p))
    a, b = _normalization()
    return max(F(0), integral - (magnitude - 8)) / b, (integral + magnitude - 8) / a


@lru_cache(4096)
def endpoints(offset):
    if max(offset) > 32:
        return F(0), F(7, 12 * max(offset))
    a, b = _early(*offset)
    c, d = _late(*offset)
    lo, hi = F(floor((a + c) * SCALE), SCALE), F(ceil((b + d) * SCALE), SCALE)
    require(0 <= lo <= hi <= F(5, 4))
    return lo, hi


def _field(point, charges):
    values = []
    for loc, coeff in charges.items():
        delta = tuple(sorted(abs(a - b) for a, b in zip(point, loc)))
        lo, hi = endpoints(delta)
        values.append(((lo + hi) * coeff / 2, (hi - lo) * abs(coeff) / 2, max(delta) > 32))
    return (
        sum((a for a, _, _ in values), F(0)),
        sum((e for _, e, r in values if not r), F(0)),
        sum((e for _, e, r in values if r), F(0)),
    )


def _region(charges, box):
    if not charges:
        return F(0), F(0)

    def dist(s, t):
        return max(max(c - b, a - d, 0) for a, b, c, d in zip(s, t, *box))

    minimum = tuple(min(p[k] for p in charges) for k in range(3))
    maximum = tuple(max(p[k] for p in charges) for k in range(3))
    distance = dist(minimum, maximum)
    raw = F(0)
    for p, q in charges.items():
        r = dist(p, p)
        raw += abs(q) * (F(7, 12 * r) if r else F(5, 4))
    if not distance:
        return raw, raw
    anchor = [(a + b) // 2 for a, b in zip(minimum, maximum)]
    moment = sum(abs(p[i] - anchor[i]) * abs(q) for p, q in charges.items() for i in range(3))
    monopole = F(7, 12 * distance) * abs(sum(charges.values()))
    corrected = monopole + F(4 + 2 * distance.bit_length(), distance**2) * moment
    return min(raw, corrected), raw


def verify(doc, receipt):
    require(receipt["schema"] == "lightcone.sparse-heat-evidence/1")
    require(json.dumps(doc, sort_keys=True) == json.dumps(receipt["world"], sort_keys=True))
    require(
        set(doc) - {"passive_zones"}
        == {"schema", "law", "sources", "sinks", "shape", "boundary", "probe", "tolerance"}
    )
    require(
        doc["schema"] == "lightcone/1"
        and doc["law"] == "sparse_heat"
        and doc["boundary"] == "dirichlet_zero"
    )
    N = triple(doc["shape"])
    require(all(1 <= i <= 2**52 for i in N) and receipt["grid_points"] == str(prod(N)))

    def inside(x):
        p = triple(x)
        require(all(0 <= a < b for a, b in zip(p, N)))
        return p

    probe = inside(doc["probe"])
    ports = []
    for name in ("sources", "sinks"):
        a = {}
        require(type(doc[name]) is list and len(doc[name]) <= 64)
        for row in doc[name]:
            require(set(row) == {"at", "value"})
            p = inside(row["at"])
            v = row["value"]
            require(
                type(v) is int and abs(v) <= 2**24 and p not in a and (name == "sources" or v >= 0)
            )
            a[p] = v
        ports.append({p: v for p, v in a.items() if v})
    loads, m = ports
    proof = receipt["witness"]
    mirror = triple(proof["faces"])
    require(all(-1 <= s <= 1 for s in mirror))
    stream = proof["dyadic_sink_values"]
    require(type(stream) is list and len(stream) == len(m) and all(type(x) is int for x in stream))
    sink = {p: F(val, 2**56) for p, val in zip(m, stream)}
    for p, w in sink.items():
        loads[p] = loads.get(p, 0) - m[p] * w
    charges = {p: F(q) for p, q in loads.items() if q}
    boxes = []
    for i, side in enumerate(mirror):
        if side:
            for p, v in list(charges.items()):
                point = list(p)
                point[i] = 2 * (-1 if side < 0 else N[i]) - point[i]
                require(tuple(point) not in charges)
                charges[tuple(point)] = -v
        for wall in [-1, 1]:
            if side == wall:
                continue
            a, b = [0] * 3, [n - 1 for n in N]
            a[i] = b[i] = -1 if wall < 0 else N[i]
            boxes.append((a, b))
    for zone in doc.get("passive_zones", []):
        require(set(zone) == {"lo", "hi"})
        lo, hi = inside(zone["lo"]), triple(zone["hi"])
        require(all(a < b <= n for a, b, n in zip(lo, hi, N)))
        boxes.append((lo, tuple(x - 1 for x in hi)))
    bounds = [_region(charges, region) for region in boxes]
    wall = max(x[0] for x in bounds)
    baseline = max(x[1] for x in bounds)
    defect = err = far = F(0)
    for p, u in sink.items():
        v, r, e = _field(p, charges)
        defect = max(defect, abs(v - u))
        err = max(err, r)
        far = max(far, e)
    center, e0, e1 = _field(probe, charges)
    radius = e0 + e1 + max(wall, defect + err + far)
    require(type(doc["tolerance"]) in (str, int))
    tol = F(str(doc["tolerance"]))
    require(tol >= 0)
    result = dict(
        scope="discrete",
        status="certified" if radius <= tol else "unresolved",
        center=str(center),
        radius=str(radius),
        parts=dict(
            kernel_at_probe=str(e0),
            remote_at_probe=str(e1),
            sink_defect=str(defect),
            kernel_at_sinks=str(err),
            remote_at_sinks=str(far),
            boundary_and_zones=str(wall),
            without_cancellation=str(baseline),
        ),
    )
    require(result == receipt["claim"])
    return result


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("world", type=Path)
    arg.add_argument("receipt", type=Path)
    args = arg.parse_args()
    result = verify(json.loads(args.world.read_text()), json.loads(args.receipt.read_text()))
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["status"] == "certified" else 2)
