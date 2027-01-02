"""Reconstruct each registered antenna from the layout and a coefficient dictionary.

Uses no solver headers or numerical libraries. Rebuild every entry in
the operator fingerprint, and bound drift to the stated exact-real Yee
prescription. All arithmetic used for the bounds is rational.
"""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from struct import pack

ROOT = Path(__file__).resolve().parents[1] / "results"
PITCH = {"nominal": (3, 25), "all": (5, 41), "seven": (7, 57)}
ONE = 1 << 56
FEED = 1 << 40
TEN = 10**34
MU = Q("1.25663706127e-6")
EPS = Q("8.8541878188e-12")


def require(condition, message):
    if not condition:
        raise ValueError("invalid Yee record: " + message)


def read(path):
    return json.loads(Path(path).read_text())


def tag(x):
    return hashlib.sha256(
        json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def atan(k):
    # Last included term is negative. The next term bounds the error.
    q = sum(Q((-1) ** i, (2 * i + 1) * k ** (2 * i + 1)) for i in range(32))
    return q, q + Q(1, 65 * k**65)


def pi():
    a, b = atan(5)
    c, d = atan(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def floor_root(u):
    return Q(isqrt(u.numerator * TEN**2 // u.denominator), TEN)


def up(u):
    return Q(-((-u * TEN) // 1), TEN)


def endpoints(x, lo, hi):
    return max(abs(x - lo), abs(x - hi))


def padding(m, base):
    value = Q(1)
    while value < m:
        base += 1
        value *= Q(6, 5)
    return base


def shapes(name):
    a, m = PITCH[name]
    p = padding(Q(a, 3), 24)
    r = padding(Q(m, 25), 38)
    w = 21 * a
    x = w // 2 + p
    z = m - 1 + 2 * r
    return w, m, p, r, x, z


def stretch(pos, n):
    # Distance in half steps from either end of a layer of thickness ten.
    active = max(Q(0), 1 - Q(min(pos, 2 * n - pos), 20))
    return floor_root(10000 * active**7)


def gradients(name, table):
    """Bound complex derivative entries by squaring away the square roots."""
    w, m, px, pz, x, z = shapes(name)
    a = PITCH[name][0]
    require(len(table) == 2 * x + z + 2, "derivative table")
    limit = 0
    error = Q(0)
    i = 0
    for axis in range(3):
        lateral = axis < 2
        nodes = x if lateral else z
        edges = nodes + int(axis != 1)
        n = 2 * x + 1 if lateral else z + 1
        width = Q(3, a) if lateral else Q(25, 3 * m)
        size = w if lateral else m
        widths = [
            min(Q(3), width * Q(6, 5) ** max(0, abs(j - n // 2) - (size + 3) // 2))
            for j in range(n)
        ]
        for j in range(edges):
            left, right = table[i]
            i += 1
            for node, sign, pair in [(j - 1, -1, left), (j, 1, right)]:
                require(
                    len(pair) == 2 and all(type(t) is int and abs(t) <= 2**60 for t in pair),
                    "derivative components",
                )
                if node < 0 or node >= nodes:
                    require(pair == [0, 0], "missing exterior boundary")
                    continue
                limit = max(limit, abs(pair[0]) + abs(pair[1]))
                c, d = (sign * Q(t, ONE) for t in pair)
                require(c > 0 and d >= 0, "principal square root branch")
                h = widths[j] * (widths[node] + widths[node + 1]) / 2
                u, v = stretch(2 * j + 1, n), stretch(2 * node + 2, n)
                mult = 2 if axis == 0 and j == nodes else 1
                # y = h*(1-iu)*(1-iv), ideal t^2=mult/y. Both q and t
                # are in the first quadrant, so |q+t| >= max(Re q, Im q).
                yr, yi = h * (1 - u * v), -h * (u + v)
                rr, ii = c * c - d * d, 2 * c * d
                defect = abs(rr * yr - ii * yi - mult) + abs(rr * yi + ii * yr)
                defect += (c * c + d * d) * h * 203 / TEN
                lower = h * max(1, u) * max(1, v) * max(c, d)
                error = max(error, defect / lower)
    return limit, up(error)


def packlist(seq):
    return pack("<" + str(len(seq)) + "q", *seq)


def head(h, *s):
    h.update(pack("<H", len(s)))
    h.update(packlist(s))


def stable_scales(name):
    p, m = PITCH[name]
    omegas = [2 * x * 25460000000 for x in pi()]
    mass = [MU * EPS * (t / 6000) ** 2 for t in omegas]
    scale = [t * MU / 6000 / (4 * Q(25, 3 * m)) for t in omegas]
    return mass, scale


def masses(doc, grid, levels, ground):
    k, scale = stable_scales(grid)
    ratio = Q(str(doc["strength"]))
    require(
        ratio in (Q(58, 100), Q(63, 100))
        and doc["ghz"] == 25.46
        and doc["start_eps"] == 3.5
        and doc["end_eps"] == 1.0,
        "constitutive law",
    )
    eps = []
    for q in (0, 1, 2, 4):
        for i in range(q + 1):
            eps.append((1 + Q(5, 8) * (q - ratio * i), q, i))
    require(
        len(levels) == len(eps)
        and all(type(x) is int and 0 < x <= 2**60 for x in levels)
        and type(ground) is int
        and 0 < ground <= 2**60,
        "mass table",
    )
    data = {}
    delta = endpoints(Q(ground, ONE), 1 / (10**12 * k[1]), 1 / (10**12 * k[0]))
    for (e, q, i), v in zip(sorted(eps), levels, strict=True):
        delta = max(delta, endpoints(Q(v, ONE), k[0] * e, k[1] * e))
        data[(q, i)] = v
    return data, up(delta), scale


def byte_planes(doc, item, table, levels, limit, derror):
    grid = item["grid"]
    pitch = PITCH[grid][0]
    width, m, p, r, x, z = shapes(grid)
    h = hashlib.sha256()
    head(h, 3)
    h.update(packlist([x, x, z]))
    head(h, len(table["weights"]), 2, 2)
    h.update(packlist([x for pair in table["weights"] for row in pair for x in row]))
    mass, mdiag, zscales = masses(doc, grid, levels, table["ground"])
    air = mass[0, 0]
    total = (x + 1) * x * z + x * x * z + x * x * (z + 1)
    head(h, total)
    bottom = []
    top = []
    expected = []
    weight = Q(3, pitch)
    offset = 0
    initial = (width + 1) // 2

    def covered(field, i, j):
        return doc[field][20 - j // pitch][i // pitch] == "x"

    for c in range(3):
        sx = x + int(c == 0)
        sy = x
        sz = z + int(c == 2)
        z0 = r - int(c != 2)
        lateral_y = initial - int(c == 1)
        planes = [[air] * (sx * sy) for _ in range(2)]
        for i in range(initial):
            for j in range(lateral_y):
                adjacent = [
                    (u, v)
                    for u in range(max(0, i - int(c != 0)), i + 1)
                    for v in range(max(0, j - int(c != 1)), j + 1)
                ]
                changed = sum(covered("pattern", u, v) for u, v in adjacent)
                index = (p + i - int(c != 0)) * sy + p + j - int(c != 1)
                fac = 1 + int(c != 2)
                planes[0][index] = mass[len(adjacent) * fac, changed * fac]
                if c == 2:
                    continue
                bottom.append(offset + z0 * sx * sy + index)
                electrode = offset + (z0 + m) * sx * sy + index
                if any(covered("layout", u, v) for u, v in adjacent):
                    top.append(electrode)
                else:
                    planes[1][index] = mass[len(adjacent), changed]
                if c == 0 and i >= (width - pitch) // 2:
                    sheet = max(
                        Q(0),
                        min(1, (j - Q(width - 1, 2)) * weight)
                        - max(-1, (j - Q(width + 1, 2)) * weight),
                    )
                    if sheet:
                        expected.append((electrode, sheet, i == width // 2))
        if c != 2:
            # At the bottom, ground rows replace all contrast.
            h.update(pack("<q", air) * ((z0 + 1) * sx * sy))
            h.update(packlist(planes[0]) * (m - 1))
            h.update(packlist(planes[1]))
            h.update(pack("<q", air) * ((sz - z0 - m - 1) * sx * sy))
        else:
            h.update(pack("<q", air) * (z0 * sx * sy))
            h.update(packlist(planes[0]) * m)
            h.update(pack("<q", air) * ((sz - z0 - m) * sx * sy))
        offset += sx * sy * sz
    metals = bottom + top
    n = total + len(metals)
    require(n == item["unknowns"], "coordinate count")
    head(h, len(metals))
    h.update(packlist(metals))
    head(h, len(metals))
    h.update(packlist([table["ground"]] * len(bottom) + [0] * len(top)))
    root = floor_root(Q(2))
    source_err = Q(0)
    cursor = 0
    head(h, n, 2)
    sh = hashlib.sha256()
    head(sh, n, 2)

    def both(buf):
        h.update(buf)
        sh.update(buf)

    require(len(expected) == len(table["port"]), "feed width")
    for (idx, sheet, center), (i, q) in zip(expected, table["port"], strict=True):
        require(
            idx == i and i >= cursor and type(q) is int and 0 < q <= 2**60 and idx not in top,
            "sheet location",
        )
        lo, hi = (root, root + Q(1, TEN)) if center else (Q(2), Q(2))
        source_err += endpoints(Q(q, FEED), sheet * lo, sheet * hi)
        both(bytes(16 * (i - cursor)))
        both(packlist([q, 0]))
        cursor = i + 1
    zeros = bytes(16 * 65536)
    while n - cursor >= 65536:
        both(zeros)
        cursor += 65536
    both(bytes(16 * (n - cursor)))
    lam = Q(item["zscale"])
    require(lam == Q(float(lam)) and lam > 0, "impedance constant")
    head(h, 1)
    h.update(pack("<d", float(lam)))
    require(h.hexdigest() == item["matrix"], "reconstructed matrix digest mismatch")
    # Each curl row and column has at most four entries.
    perturb = 4 * derror
    drift = up(perturb * (8 * Q(limit, ONE) + perturb) + mdiag)
    return dict(
        drift=str(drift),
        port=str(up(source_err)),
        scale=str(up(endpoints(lam, *zscales))),
        derivative_bound=limit,
        port_digest=sh.hexdigest(),
    )


def questions():
    a, b = read(ROOT / "pairs.json"), read(ROOT / "transfer-forecast.json")["fresh"]
    masks = {
        "pairs": {
            t[name]["index"]: t[name]["pattern"] for t in a["tests"] for name in ("left", "right")
        },
        "fresh": {r["index"]: r["pattern"] for r in b["layouts"]},
    }
    for grid in PITCH:
        for label, indices in [("pairs", (24, 98)), ("fresh", (22, 189))]:
            if label == "fresh" and grid == "all":
                continue
            for idx in indices:
                doc = dict(
                    (a if label == "pairs" else b)["input"], pattern=masks[label][idx], grid=grid
                )
                for name in ("layout", "pattern"):
                    rows = doc[name]
                    require(
                        len(rows) == 21
                        and rows == rows[::-1]
                        and all(
                            len(row) == 21 and row == row[::-1] and set(row) <= set(".x")
                            for row in rows
                        ),
                        "mirror layout",
                    )
                yield doc, dict(grid=grid, set=label, index=idx)


def check(plan, tables, grid=None):
    require(
        plan["schema"] == "lightcone.yee-plan/1"
        and plan["binding"] == tag(dict(schema=plan["schema"], operators=plan["operators"]))
        and tables["schema"] == "lightcone.yee-tables/1"
        and tables["plan"] == plan["binding"],
        "coefficient bindings",
    )
    memo = {}
    result = []
    for saved, values, (doc, spec) in zip(
        plan["operators"], tables["mass"], questions(), strict=True
    ):
        require(
            spec == {k: saved[k] for k in spec} and saved["question"] == tag(doc),
            "different problem",
        )
        name = saved["grid"]
        if grid is not None and grid != name:
            continue
        table = tables["axes"][name]
        if name not in memo:
            memo[name] = gradients(name, table["weights"])
        result.append(byte_planes(doc, saved, table, values, *memo[name]))
    require(result, "missing geometry")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", choices=tuple(PITCH))
    args = p.parse_args()
    result = check(read(ROOT / "yee-plan.json"), read(ROOT / "yee-tables.json"), args.grid)
    for r in result:
        print({k: float(Q(r[k])) for k in ("drift", "port", "scale")}, r["port_digest"][:16])
