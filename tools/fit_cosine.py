"""Find the smallest common coefficient rectangle within a certified power budget."""

from fractions import Fraction as Q

from tools.cosine import audit, scale_floor, transform
from tools.verify_path import require


def prefix_gain(raw, rounded, shift):
    """Saved absolute error for every prefix rectangle, counting quantization."""
    ny, nx = len(raw), len(raw[0])
    total = 0
    saved = [[0] * (nx + 1) for _ in range(ny + 1)]
    for j in range(ny):
        partial = 0
        for i in range(nx):
            value = raw[j][i]
            total += abs(value)
            partial += abs(value) - abs(value - (rounded[j][i] << shift))
            saved[j + 1][i + 1] = saved[j][i + 1] + partial
    return [[total - x for x in row] for row in saved]


def fit_cosine(A, B, budget):
    require(
        all(d > abs(p) for a, b in zip(A, B) for p, d in zip(a, b)), "strict passivity unresolved"
    )
    floor = 1 << scale_floor(B)
    tables = [transform(A), transform(B)]
    largest = max(abs(v) for table in tables for row in table for v in row)
    # Reserve one guard bit so even an upward tie fits in an exact binary64 integer.
    shift = max(0, largest.bit_length() - 52)

    def quantize(v):
        if not shift:
            return v
        n = (abs(v) + (1 << (shift - 1))) >> shift
        return -n if v < 0 else n

    rounded = [[[quantize(v) for v in row] for row in table] for table in tables]
    ep, ed = [prefix_gain(x, y, shift) for x, y in zip(tables, rounded)]
    scale = 10**15
    cap = max((abs(p) * scale + d - 1) // d for a, b in zip(A, B) for p, d in zip(a, b))
    best = None
    trials = 0

    def ceil(v):
        return (v * scale + floor - 1) // floor

    for ny in range(1, len(A) + 1):
        for nx in range(1, len(A[0]) + 1):
            if best and ny * nx >= best[0]:
                break
            trials += 1
            p, d = ceil(ep[ny][nx]), ceil(ed[ny][nx])
            if d >= scale:
                continue
            if (scale * p + cap * d) * budget.denominator <= scale * (scale - d) * budget.numerator:
                best = (ny * nx, ny, nx)
                break
    if best is None:
        raise ArithmeticError("requested accuracy unresolved at available quantization")
    _, ny, nx = best
    P, D = [[row[:nx] for row in table[:ny]] for table in rounded]
    factors = dict(shift=shift, p=P, d=D)
    proof = audit(A, B, factors)
    require(Q(proof["power_error"]) <= budget, "error budget exceeded")
    return factors, proof, trials
