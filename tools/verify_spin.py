"""Independent integer replay of quantum autocorrelation evidence.

Verify the Pauli moments with an X/Z representation, compute Jacobi norms
via exact elimination of the Hankel moment matrix, and check a polynomial
envelope uniformly over the requested time interval. Standard library only.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import factorial


def require(ok, detail="invalid spin evidence"):
    if not ok:
        raise ValueError(detail)


def integer(x, a, b):
    require(type(x) is int and a <= x <= b)
    return x


def rational(x):
    require(type(x) in (str, int))
    return F(str(x))


def _local(doc):
    require(
        type(doc) is dict
        and set(doc)
        == {
            "schema",
            "law",
            "sites",
            "probe",
            "couplings",
            "edits",
            "scale",
            "max_order",
            "max_words",
            "horizon",
            "tolerance",
        }
    )
    require(doc["schema"] == "lightcone/1" and doc["law"] == "spin_chain")
    N = integer(doc["sites"], 1, 2**53 - 1)
    order = integer(doc["max_order"], 1, 30)
    budget = integer(doc["max_words"], 1, 2000000)
    scale = integer(doc["scale"], 1, 10**6)
    T, tol = rational(doc["horizon"]), rational(doc["tolerance"])
    require(0 < T <= 10**6 and 0 < tol < 1)
    p = doc["probe"]
    require(type(p) is dict and set(p) == {"site", "axis"} and p["axis"] in ("X", "Y", "Z"))
    s = integer(p["site"], 0, N - 1)
    background = doc["couplings"]
    edits = {}

    def valid(name):
        require(type(name) is str and 1 <= len(name) <= 2 and set(name) <= set("XYZ"))

    require(type(background) is dict and type(doc["edits"]) is list)
    for k, f in background.items():
        valid(k)
        integer(f, -(10**6), 10**6)
    for e in doc["edits"]:
        require(type(e) is dict and set(e) == {"term", "value", "site"})
        name = e["term"]
        valid(name)
        key = integer(e["site"], 0, N - len(name)), name
        require(key not in edits)
        edits[key] = integer(e["value"], -(10**6), 10**6)
    # An order-k word has support inside [s-k,s+k]. Terms entirely
    # outside commute at each of the preceding k steps.
    left = max(0, s - order)
    right = min(N - 1, s + order)

    def masks(start, name):
        return tuple(
            sum(1 << (start - left + i) for i, P in enumerate(name) if P in group)
            for group in ("XY", "ZY")
        )

    interactions = []
    for key in sorted(set(background) | {k for _, k in edits}):
        for j in range(left, right - len(key) + 2):
            w = edits.get((j, key), background.get(key, 0))
            if w:
                a, b = masks(j, key)
                interactions.append((a, b, (a & b).bit_count(), w))
    return masks(s, p["axis"]), interactions, order, budget, T / scale, tol


def replay_moments(probe, interactions, n, budget, free=()):
    state = {probe: 1}
    mu = [1]
    counts = [1]
    support = 0
    for _ in range(n):
        out = defaultdict(int)
        for (x, z), q in state.items():
            support |= x | z
            for mx, mz in free:
                require(
                    ((x & mz) ^ (z & mx)).bit_count() % 2 == 0,
                    "a free switch acts on the moment prefix",
                )
            # Pauli(x,z) = i^popcount(x&z) X^x Z^z.
            phase0 = (x & z).bit_count() + 1
            for a, b, phase, coef in interactions:
                if not ((a & z) ^ (b & x)).bit_count() & 1:
                    continue
                u, v = x ^ a, z ^ b
                power = phase0 + phase + 2 * (b & x).bit_count() - (u & v).bit_count()
                out[u, v] += (-coef if power % 4 == 2 else coef) * q
                require(len(out) <= budget, "word capacity exceeded")
        state = {k: v for k, v in out.items() if v}
        mu.append(sum(q * q for q in state.values()))
        counts.append(len(state))
    return mu, counts, support


def pivots(mu, n):
    matrix = [
        [F(0 if (i + j) % 2 else mu[(i + j) // 2]) for j in range(n + 1)] for i in range(n + 1)
    ]
    h = []
    for k, row in enumerate(matrix):
        p = row[k]
        require(p > 0 or k == n and p == 0, "nonpositive moment pivot")
        h.append(p)
        for i in range(k + 1, n + 1):
            f = matrix[i][k] / p
            for j in range(k + 1, n + 1):
                matrix[i][j] -= f * row[j]
    return h


def polynomial(h, time, coef, precision, rounding, tail):
    # Independently propagate nonnegative walk weights with an extra 64 bits.
    # Check the proposed coefficient errors against tighter rational enclosures.
    n = len(h) - 1
    require(0 < len(coef) <= 128 and rounding >= 0 and tail >= 0)
    if n == 0:
        require(coef == [0])
        return
    unit = 1 << (precision + 64)
    a = [(unit, unit)] + [(0, 0)] * (n - 1)
    gap = F(0)
    for k in range(2 * len(coef)):
        if k % 2 == 0:
            target = coef[k // 2] * (-1) ** (k // 2) * (1 << 64)
            gap += F(max(abs(target - u) for u in a[0]), unit)
        lower = [F(0)] * n
        upper = [F(0)] * n
        for j, (lj, hj) in enumerate(a):
            if j:
                lower[j - 1] += lj * h[j] / h[j - 1]
                upper[j - 1] += hj * h[j] / h[j - 1]
            if j + 1 < n:
                lower[j + 1] += lj
                upper[j + 1] += hj
        step = time / (k + 1)
        a = [((x * step) // 1, -((-y * step) // 1)) for x, y in zip(lower, upper)]
    require(gap <= rounding and F(a[0][1], unit) <= tail, "insufficient walk or Taylor allowance")


def verify(doc, r, *, free=()):
    require(
        r["schema"] == "lightcone.spin-evidence/1"
        and json.dumps(doc, sort_keys=True, allow_nan=False)
        == json.dumps(r["world"], sort_keys=True, allow_nan=False)
    )
    probe, terms, order, budget, T, tol = _local(doc)
    w = r["witness"]
    require(
        type(w) is dict
        and set(w) == {"moments", "words", "rank", "norm", "coefficients", "precision"}
    )
    raw = w["moments"]
    require(type(raw) is list and 1 <= len(raw) <= order + 1)
    mu, counts, support = replay_moments(probe, terms, len(raw) - 1, budget, free)
    require(
        raw == list(map(str, mu))
        and type(w["words"]) is list
        and all(type(x) is int for x in w["words"])
        and counts == w["words"],
        "incorrect Pauli moments",
    )
    n = integer(w["rank"], 0, len(mu) - 1)
    h = pivots(mu, n)
    require(rational(w["norm"]) == h[-1], "incorrect monic norm")
    spectral = h[-1] * T ** (2 * n) / factorial(2 * n)
    parts = r["claim"]["parts"]
    require(
        set(parts) == {"spectral", "rounding", "tail"} and rational(parts["spectral"]) == spectral
    )
    rounding, tail = rational(parts["rounding"]), rational(parts["tail"])
    bits = integer(w["precision"], 192, 192)
    require(type(w["coefficients"]) is list and all(type(v) is str for v in w["coefficients"]))
    coef = list(map(int, w["coefficients"]))
    polynomial(h, T, coef, bits, rounding, tail)
    mid = F(sum(coef), 1 << bits)
    radius = spectral + rounding + tail
    lo, hi = max(-F(1), mid - radius), min(F(1), mid + radius)
    first = max(0, doc["probe"]["site"] - order)
    protected = [first + j for j in range(support.bit_length()) if (support >> j) & 1]
    require(all(type(i) is int for i in r["claim"]["protected_sites"]))
    truth = dict(
        protected_sites=protected,
        status="certified" if n and radius <= tol else "unresolved",
        scope="normalized infinite-temperature Pauli autocorrelation",
        interval=[str(lo), str(hi)],
        uniform_radius=str(radius),
        parts=dict(spectral=str(spectral), rounding=str(rounding), tail=str(tail)),
    )
    require(lo <= hi and truth == r["claim"], "incorrect time enclosure")
    return truth


def verify_crossing(doc, receipt, *, free=()):
    require(type(doc) is dict and set(doc) == {"schema", "law", "world", "threshold", "tolerance"})
    require(doc["schema"] == "lightcone/1" and doc["law"] == "spin_crossing")
    require(
        receipt["schema"] == "lightcone.spin-crossing/1"
        and json.dumps(doc, sort_keys=True) == json.dumps(receipt["world"], sort_keys=True)
    )
    level, eps = rational(doc["threshold"]), rational(doc["tolerance"])
    original = doc["world"]
    _local(original)
    require(-1 < level < 1 and eps > 0 and original["max_order"] >= 2)
    proof = receipt["evidence"]
    world = proof["world"]
    horizon = rational(world["horizon"])
    require(
        0 < horizon <= rational(original["horizon"])
        and 2 <= world["max_order"] <= original["max_order"]
    )
    check = verify(
        dict(original, horizon=world["horizon"], max_order=world["max_order"]), proof, free=free
    )
    c = receipt["claim"]
    label = "first downward crossing of the normalized Pauli autocorrelation"
    if c["status"] == "unresolved":
        require(c == dict(status="unresolved", scope=label, interval=None))
        return c
    require(
        set(c) == {"status", "scope", "interval", "protected_sites"}
        and c["scope"] == label
        and c["status"] == check["status"] == "certified"
        and type(c["interval"]) is list
        and len(c["interval"]) == 2
    )
    require(json.dumps(c["protected_sites"]) == json.dumps(check["protected_sites"]))
    a, b = map(rational, c["interval"])
    require(0 <= a < b <= horizon and b - a <= eps)
    w = proof["witness"]
    mu = list(map(int, w["moments"]))
    require(
        len(mu) >= 3 and b * b * mu[2] < 6 * mu[1] * world["scale"] ** 2, "strict decrease unproved"
    )

    def at(t):
        if t == 0:
            return F(1), F(1)
        y = (t / horizon) ** 2
        p = sum(int(x) * y**i for i, x in enumerate(w["coefficients"])) / (1 << w["precision"])
        terms = check["parts"]
        r = (
            rational(terms["rounding"])
            + rational(terms["spectral"]) * y ** w["rank"]
            + rational(terms["tail"]) * y ** len(w["coefficients"])
        )
        return p - r, p + r

    require(at(a)[0] > level > at(b)[1], "threshold outside bracket")
    return c


def verify_family(doc, receipt):
    """Reconstruct a disjoint cover and independently test every proposed free term."""
    require(
        type(doc) is dict
        and set(doc) == {"schema", "law", "event", "switches", "max_solves"}
        and doc["schema"] == "lightcone/1"
        and doc["law"] == "spin_family"
    )
    require(
        receipt["schema"] == "lightcone.spin-family/1"
        and json.dumps(doc, sort_keys=True) == json.dumps(receipt["world"], sort_keys=True)
    )
    switches = doc["switches"]
    event = doc["event"]
    world = event["world"]
    _local(world)
    require(type(switches) is list and 1 <= len(switches) <= 52)
    limit = integer(doc["max_solves"], 1, 65536)
    expected = 1 << len(switches)
    seen = {(e["site"], e["term"]) for e in world["edits"]}
    for e in switches:
        require(type(e) is dict and set(e) == {"site", "term", "value"})
        t = e["term"]
        require(type(t) is str and len(t) in (1, 2) and set(t) <= set("XYZ"))
        j = integer(e["site"], 0, world["sites"] - len(t))
        require(
            (j, t) not in seen
            and integer(e["value"], -(10**6), 10**6) != world["couplings"].get(t, 0)
        )
        seen.add((j, t))
    rows = receipt["records"]
    require(type(rows) is list and len(rows) <= limit)

    def question(code):
        changes = world["edits"] + [x for i, x in enumerate(switches) if (code >> i) & 1]
        return dict(event, world=dict(world, edits=changes))

    def check_code(x):
        require(type(x) is str and x == hex(int(x, 16)))
        return integer(int(x, 16), 0, expected - 1)

    groups = []
    bounds = []
    coverage = 0
    for row in rows:
        require(
            set(row) == {"horizon", "order", "witness", "observation", "crossing", "fixed", "code"}
        )
        code = check_code(row["code"])
        fixed = check_code(row["fixed"])
        require(all((code ^ x) & fixed & mask for x, mask in groups), "overlapping switch classes")
        groups.append((code, fixed))
        coverage += 1 << (len(switches) - fixed.bit_count())
        q = question(code)
        n = integer(row["order"], 2, world["max_order"])
        center = world["probe"]["site"]
        left = max(0, center - n)
        right = min(world["sites"] - 1, center + n)
        free = []
        for i, item in enumerate(switches):
            if (fixed >> i) & 1:
                continue
            a = b = 0
            for j, p in enumerate(item["term"], item["site"]):
                if not left <= j <= right:
                    continue
                if p != "Z":
                    a |= 1 << (j - left)
                if p != "X":
                    b |= 1 << (j - left)
            if a or b:
                free.append((a, b))
        cert = dict(
            schema="lightcone.spin-evidence/1",
            witness=row["witness"],
            claim=row["observation"],
            world=dict(q["world"], max_order=n, horizon=row["horizon"]),
        )
        result = dict(
            schema="lightcone.spin-crossing/1", world=q, evidence=cert, claim=row["crossing"]
        )
        claim = verify_crossing(q, result, free=free)
        require(claim["status"] == "certified")
        bounds.append(tuple(map(F, claim["interval"])))
    if coverage == expected:
        truth = dict(
            status="certified",
            configurations=expected,
            representatives=len(groups),
            interval=[str(min(a for a, b in bounds)), str(max(b for a, b in bounds))],
            scope="all first crossings in the binary spin family",
        )
    elif len(groups) == limit:
        truth = dict(status="unresolved", reason="solve budget exhausted")
    else:
        code = integer(receipt["claim"]["code"], 0, expected - 1)
        require(all((code ^ x) & mask for x, mask in groups))
        require(verify_crossing(question(code), receipt["failed"])["status"] == "unresolved")
        truth = dict(
            status="unresolved", reason="a representative lacked a crossing bound", code=code
        )
    require(json.dumps(truth, sort_keys=True) == json.dumps(receipt["claim"], sort_keys=True))
    return truth
