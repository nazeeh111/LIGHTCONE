"""Independent local spectral bounds. No time integration or eigensolver.

Replay the Pauli algebra, project monomial resolvents by exact elimination
of their moment Gram matrix and test the whole requested band with integers.
"""

import json
import re
from fractions import Fraction as F
from functools import lru_cache
from math import lcm

if __package__:
    from .verify_path import interpolate, require, value
    from .verify_robust import segment, strictly_positive
    from .verify_spin import _local, replay_moments
else:
    from verify_path import interpolate, require, value
    from verify_robust import segment, strictly_positive
    from verify_spin import _local, replay_moments


def scalar(x):
    require(
        type(x) in (int, str)
        and len(str(x)) <= 200
        and re.fullmatch(r"-?(?:[0-9]+/[0-9]+|[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", str(x)),
        "malformed rational",
    )
    return F(x)


def same(x, y):
    require(
        json.dumps(x, sort_keys=True, allow_nan=False)
        == json.dumps(y, sort_keys=True, allow_nan=False),
        "input or support mismatch",
    )


def factor(moments):
    # Row k is the monic polynomial orthogonal to monomials of smaller degree.
    n = (len(moments) + 1) // 2
    H = [[moments[i + j] for j in range(n)] for i in range(n)]
    R = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(n):
        pivot = H[k][k]
        require(pivot >= 0, "indefinite moment matrix")
        if pivot == 0:
            return R[: k + 1], None
        for i in range(k + 1, n):
            f = H[i][k] / pivot
            if not f:
                continue
            for j in range(k, n):
                H[i][j] -= f * H[k][j]
            for j in range(k + 1):
                R[i][j] -= f * R[k][j]
    return R, [H[k][k] for k in range(n)]


def identity(moments, width, curve):
    """At enough distinct w^2 values to determine every polynomial uniquely."""
    R, h = factor(moments)
    n = len(R) - 1
    require(
        set(curve) == {"low", "denominator", "gap"}
        and len(curve["low"]) == len(curve["denominator"]) == n + 1,
        "wrong spectral degree",
    )
    P, D = [[int(v) for v in curve[k]] for k in ("low", "denominator")]
    gap = int(curve["gap"])
    same(curve, dict(low=list(map(str, P)), denominator=list(map(str, D)), gap=str(gap)))
    require((gap == 0 if h is None else gap > 0), "wrong moment closure")
    for w in range(2 * n + 1):
        # Monomial resolvent x^k/(x-z) has integral a*G(z)+b.
        # The recurrence for b uses the original moments directly.
        a, b, c, d = [F(1)], [F(0)], [F(0)], [F(0)]
        for i in range(n):
            x, y = a[-1], b[-1]
            a.append(w * x - width * y)
            b.append(width * x + w * y)
            x, y = c[-1], d[-1]
            c.append(moments[i] + w * x - width * y)
            d.append(width * x + w * y)
        A = B = C = E = F(0)
        for i, row in enumerate(R):
            if h is None and i != n:
                continue
            x, y, u, v = [sum(q * r for q, r in zip(row, col) if q) for col in (a, b, c, d)]
            norm = h[i] if h is not None else F(1)
            A += (x * x + y * y) / norm
            B += (x * u + y * v) / norm
            C += (x * v - y * u) / norm
            E += (u * u + v * v) / norm
        if h is not None:
            # B+iC is the complex cross coefficient. Verify the disk
            # radius reduction as a polynomial identity, not an assumption.
            require(B * B + C * C - C / width == A * E, "disk identity")
            require(
                value(D, w * w) == gap * A and value(P, w * w) == -gap * width * C,
                "incorrect moment-disk polynomial",
            )
        else:
            require(
                A > 0 and A * value(P, w * w) == -width * C * value(D, w * w),
                "incorrect finite closure",
            )
    return P, D, gap


def positive(row, a, b):
    if a == b:
        return value(row, a.numerator**2, a.denominator**2) > 0
    return strictly_positive(segment(row, a * a, b * b))


def check_claim(P, D, gap, band, tol, resolution, claim):
    require(
        set(claim)
        == {
            "status",
            "scope",
            "protected_sites",
            "peak_response",
            "peak_band",
            "witness_frequency",
            "uniform_width",
        }
        and claim["scope"]
        == "unit-height Lorentzian response of the normalized infinite-temperature Pauli spectrum",
        "invalid claim",
    )
    a, b = band
    start, r = map(scalar, claim["peak_band"])
    L, U = map(scalar, claim["peak_response"])
    w, W = map(scalar, (claim["witness_frequency"], claim["uniform_width"]))
    require(a <= start <= w <= r <= b and L < U and W >= 0, "invalid extremum interval")
    require(positive(D, a, b), "singular spectral denominator")
    if gap:
        width = [x * W.numerator for x in D]
        width[0] -= gap * W.denominator
        require(positive(width, a, b), "uniform bandwidth unresolved")
    else:
        require(W == 0, "wrong exact width")

    def difference(q):
        return [q.numerator * y - q.denominator * x for x, y in zip(P, D, strict=True)]

    require(positive([-x for x in difference(L)], w, w), "bad peak witness")
    upper = difference(U)
    upper[0] -= gap * U.denominator
    require(positive(upper, a, b), "peak cap violated")
    outside = difference(L)
    outside[0] -= gap * L.denominator
    if start > a:
        require(positive(outside, a, start), "possible earlier peak")
    if r < b:
        require(positive(outside, r, b), "possible later peak")
    state = "certified" if W <= tol and U - L <= tol and r - start <= resolution else "unresolved"
    require(claim["status"] == state, "incorrect spectral status")


@lru_cache(maxsize=1)
def _prefix(probe, terms, n, budget):
    mu, words, support = replay_moments(probe, terms, n, budget)
    return tuple(mu), tuple(words), support


def verify(doc, receipt):
    require(receipt["schema"] == "lightcone.spin-spectrum/1", "invalid spectrum schema")
    same(receipt["world"], doc)
    require(
        set(doc) == {"schema", "law", "chain", "band", "linewidth", "tolerance", "peak_width"}
        and doc["law"] == "spin_spectrum"
        and doc["schema"] == "lightcone/1"
        and type(doc["band"]) is list
        and len(doc["band"]) == 2
        and set(doc["chain"])
        == {"sites", "probe", "couplings", "scale", "edits", "max_order", "max_words"},
        "wrong spin spectrum question",
    )
    world = dict(doc["chain"], schema="lightcone/1", law="spin_chain", horizon=1, tolerance="1/2")
    probe, terms, order, budget, _, _ = _local(world)
    band = tuple(map(scalar, doc["band"]))
    width, tol, resolution = map(scalar, (doc["linewidth"], doc["tolerance"], doc["peak_width"]))
    require(
        0 <= band[0] < band[1] <= 10**6
        and 0 < width <= 10**6
        and 0 < tol < 1
        and 0 < resolution <= band[1] - band[0],
        "invalid requested resolution",
    )
    witness = receipt["witness"]
    require(
        set(witness) == {"moments", "words", "curve"}
        and type(witness["moments"]) is list
        and 1 <= len(witness["moments"]) <= order + 1,
        "invalid moment count",
    )
    mu, counts, support = _prefix(probe, tuple(terms), len(witness["moments"]) - 1, budget)
    same(witness["moments"], list(map(str, mu)))
    same(witness["words"], counts)
    start = max(0, world["probe"]["site"] - order)
    active = [j + start for j in range(support.bit_length()) if (support >> j) & 1]
    same(receipt["claim"]["protected_sites"], active)
    moments = [
        F(0) if i % 2 else F(mu[i // 2], world["scale"] ** i) for i in range(2 * len(mu) - 1)
    ]
    P, D, gap = identity(moments, width, witness["curve"])
    check_claim(P, D, gap, band, tol, resolution, receipt["claim"])
    return receipt["claim"]


def _radius_test(R, h, fixed, threshold, frequency_axis):
    """Interpolate A*threshold-1 by elimination in the monomial Gram matrix.

    No orthogonal recurrence, extremum search or floating arithmetic is used.
    Either frequency or instrument linewidth varies on the real axis.
    """
    samples = []
    n = len(h) - 1
    for k in range(2 * n + 1):
        x, y = (F(k), fixed) if frequency_axis else (fixed, F(k))
        a, b = [F(1)], [F(0)]
        for _ in range(n):
            u, v = a[-1], b[-1]
            a.append(x * u - y * v)
            b.append(y * u + x * v)
        scale = F(0)
        for row, p in zip(R, h, strict=True):
            aa = sum(c * f for c, f in zip(row, a) if c)
            bb = sum(c * f for c, f in zip(row, b) if c)
            scale += (aa * aa + bb * bb) / p
        samples.append(scale * threshold - 1)
    denominator = lcm(*(s.denominator for s in samples))
    poly = interpolate([int(f * denominator) for f in samples])
    require(not any(poly[1::2]), "response bound lost symmetry")
    return poly[::2]


def verify_resolution(doc, receipt):
    """No linewidth below the left limit meets this width test. The right one does."""
    require(receipt["schema"] == "lightcone.spin-resolution/1", "bad sensor certificate")
    same(doc, receipt["world"])
    require(
        set(doc) == {"schema", "law", "chain", "tolerance", "precision", "band"}
        and doc["schema"] == "lightcone/1"
        and doc["law"] == "spin_resolution"
        and type(doc["band"]) is list
        and len(doc["band"]) == 2
        and type(doc["chain"]) is dict
        and set(doc["chain"])
        == {"sites", "probe", "couplings", "scale", "edits", "max_order", "max_words"},
        "bad sensor question",
    )
    start, end = map(scalar, doc["band"])
    tol, precision = map(scalar, (doc["tolerance"], doc["precision"]))
    require(
        0 <= start < end <= 10**6 and 0 < tol < 1 and F(1, 10**12) <= precision < 1,
        "invalid resolution domain",
    )
    world = dict(doc["chain"], schema="lightcone/1", law="spin_chain", horizon=1, tolerance="1/2")
    probe, terms, order, budget, _, _ = _local(world)
    witness = receipt["witness"]
    require(
        set(witness) == {"moments", "words"}
        and type(witness["moments"]) is list
        and 1 <= len(witness["moments"]) <= order + 1,
        "bad prefix",
    )
    mu, counts, support = _prefix(probe, tuple(terms), len(witness["moments"]) - 1, budget)
    same(witness, dict(moments=list(map(str, mu)), words=counts))
    first = max(0, world["probe"]["site"] - order)
    protected = [j + first for j in range(support.bit_length()) if (support >> j) & 1]
    moments = [
        F(0) if i % 2 else F(mu[i // 2], world["scale"] ** i) for i in range(2 * len(mu) - 1)
    ]
    R, h = factor(moments)
    claim = receipt["claim"]
    fields = dict(
        scope="infimum linewidth for the stated uniform moment-disk width",
        protected_sites=protected,
        order=len(mu) - 1,
    )
    if h is None:
        expected = dict(**fields, status="certified", kind="finite closure", interval=["0", "0"])
    elif len(h) == 1:
        expected = dict(**fields, status="unresolved", kind="insufficient moments", interval=None)
    else:
        lo, hi = map(scalar, claim["interval"])
        require(0 <= lo < hi and hi - lo <= precision, "requested resolution not achieved")
        v = _radius_test(R, h, hi, tol, True)
        require(positive(v, start, end), "upper linewidth fails at some frequency")
        adverse = None
        if lo:
            w = scalar(claim["adverse_frequency"])
            require(start <= w <= end, "invalid witness frequency")
            # A fixed w fails for *all* linewidths in (0,lo]. This does
            # not require trusting the monotonicity argument used in search.
            v = _radius_test(R, h, w, tol, False)
            require(positive([-x for x in v], F(0), lo), "no lower exclusion")
            adverse = str(w)
        expected = dict(
            **fields,
            status="certified",
            kind="moment disk",
            interval=[str(lo), str(hi)],
            adverse_frequency=adverse,
        )
    same(expected, claim)
    return expected
