"""Finite random forcing and a posteriori power bounds for symmetric Yee systems.

The risk bound requires that the matrix be fixed before independent uniform
bits are drawn. Replaying a stored draw reproduces one test. It does not
establish randomness or authorize reuse on a matrix chosen from its results.
"""

import os
from fractions import Fraction as Q
from math import isqrt

import numpy as np

DRAWS = 1 << 15
MAX_SIZE = 1 << 24
THRESHOLD = Q(1, 8192)
PER_TEST = Q(1, 10_000_000)


def needed(size):
    if type(size) is not int or not 1 <= size <= MAX_SIZE:
        raise ValueError("expected between one and 2^24 coordinates")
    return DRAWS * 12 + (size + 7) // 8


def draw(size):
    """Sample once after fixing the experiment or a finite list of experiments."""
    return os.urandom(needed(size))


def probe(size, entropy):
    """Apply a transposed, sampled Walsh transform with independent random signs.

    A saved bit string can be shared across a list of fixed matrices. Each
    one uses the low index bits and a prefix of the same vector of signs.
    Duplicate sampled rows are intentional and their coefficients add.
    """
    if not isinstance(entropy, bytes) or len(entropy) < needed(size):
        raise ValueError("incomplete excitation")
    length = 1 << (size - 1).bit_length()
    words = np.frombuffer(entropy, dtype="<u4", count=DRAWS * 3).reshape(-1, 3)
    values = words[:, 1:].astype(np.int64) * 2 + 1 - (1 << 32)
    table = np.zeros((length, 2), np.int64)
    np.add.at(table, words[:, 0] & (length - 1), values)
    h = 1
    while h < length:
        pairs = table.reshape(-1, 2, h, 2)
        a, b = pairs[:, 0], pairs[:, 1]
        # For each signed sum no summand participates more than once.
        # The exact intermediate products here fit in 48 signed bits.
        tmp = a.copy()
        a += b
        np.subtract(tmp, b, out=b)
        del tmp
        h *= 2
    packed = np.frombuffer(entropy, dtype=np.uint8, count=(size + 7) // 8, offset=12 * DRAWS)
    sign = 1 - 2 * np.unpackbits(packed, bitorder="little")[:size].astype(np.int8)
    table[:size] *= sign[:, None]
    out = table[:size].astype(float)
    out *= 2.0**-40
    return out.view(np.complex128).ravel()


def _up(v):
    if v < 0:
        raise ValueError("negative square")
    n = v.numerator * 10**48
    return Q(1 + isqrt((n - 1) // v.denominator), 10**24) if n else Q(0)


def _norms(d, n):
    scale = 1 << d["bits"]
    norm = _up(Q(int(d["field_sq"]), scale**2))
    estimated = _up(Q(int(d["residual_sq"]), scale**2))
    deriv = Q(int(d["derivative_max"]), 1 << 56)
    # Each component of the first rounded curl incurs at most .5 ulp.
    # At most four complex derivative entries reach each second curl row.
    rounding = _up(Q(2 * n)) * (1 + 4 * deriv) / (2 * scale)
    return norm, estimated + rounding, rounding


def power_enclosure(size, zscale, signal, challenge, *, drift=Q(0)):
    """Bound reflected power for the given digital system and a symmetric perturbation.

    signal and challenge must be measurements from the integer checker,
    with its prescribed port and independent random forcing, respectively.
    """
    needed(size)
    if not isinstance(drift, (Q, int)) or drift < 0 or not Q(zscale) > 0:
        raise ValueError("choose nonnegative rational operator drift and a positive port scale")
    if signal["derivative_max"] != challenge["derivative_max"]:
        raise ValueError("inconsistent derivative scales")
    u, r, rounding = _norms(signal, size)
    v, delta, _ = _norms(challenge, size)
    result = dict(
        status="unresolved",
        threshold=str(THRESHOLD),
        signal_residual=str(r),
        probe_residual=str(delta),
        signal_norm=str(u),
        probe_norm=str(v),
        rounding=str(rounding),
        drift=str(Q(drift)),
    )
    if delta >= THRESHOLD or not v:
        return dict(result, reason="probe residual too large")
    inverse = v / (THRESHOLD - delta)
    result.update(inverse_upper=str(inverse))
    if inverse * drift >= 1:
        return dict(result, reason="unresolved stability under operator change")
    # E = b - A u. The transpose pairing is bilinear, not Hermitian.
    # b^T A^-1 b = b^T u + u^T E + E^T A^-1 E.
    error = u * rounding + drift * u**2 + inverse / (1 - inverse * drift) * (r + drift * u) ** 2
    q = Q(zscale)
    a, b = (Q(int(i), 1 << (2 * signal["bits"])) for i in signal["corrected"])
    z0, z1 = -q * b, q * a
    rad = error * q
    result.update(impedance=[str(z0), str(z1)], impedance_radius=str(rad))
    # Exact image of a disk under S = 1 - 100/(Z+50).
    denom = (z0 + 50) ** 2 + z1**2 - rad**2
    if denom <= 0:
        return dict(result, reason="port disk contains the reflection pole")
    c, d, s = 1 - 100 * (z0 + 50) / denom, 100 * z1 / denom, 100 * rad / denom
    upper = _up(c * c + d * d)
    lo = max(Q(0), upper - Q(1, 10**24) - s) ** 2
    hi = (upper + s) ** 2
    den = 10**16
    bounds = [Q(lo * den // 1, den), Q(-((-hi * den) // 1), den)]
    return dict(
        result,
        status="probabilistic",
        power=list(map(str, bounds)),
        risk_per_fixed_matrix=str(PER_TEST),
    )


def rank(left, right):
    """A decision is released only for disjoint power intervals."""
    if any(d["status"] != "probabilistic" for d in (left, right)):
        return dict(status="unresolved")
    a, b = map(Q, left["power"])
    c, d = map(Q, right["power"])
    if a < 0 or c < 0 or b < a or d < c:
        raise ValueError("invalid reflected power interval")
    if a <= d and c <= b:
        return dict(status="unresolved")
    return dict(
        status="probabilistic",
        winner="left" if b < c else "right",
        lead=str(max(c - b, a - d)),
        risk_union=str(2 * PER_TEST),
    )
