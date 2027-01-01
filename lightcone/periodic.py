"""Goal-directed Fourier solves for a pair of lossy periodic Maxwell systems.

The numerical optimizer proposes two real functions. Exact convolution
over their full image support checks a lower bound on the power gap.
"""

import math
import re
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as Q

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, cg

ZERO = (0, 0, 0)
NAMES = ("left", "right")
QUANTUM = 10**16
CONTRACT = "greater normalized dissipated power for every permitted real permittivity error"


def _number(x):
    if (
        type(x) not in (int, str)
        or len(str(x)) > 48
        or not re.fullmatch(r"-?(?:[0-9]+/[0-9]+|[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", str(x))
    ):
        raise ValueError("use integers or exact decimal or fraction strings")
    try:
        q = Q(x)
    except ZeroDivisionError as e:
        raise ValueError("zero denominator") from e
    if abs(q) > 10**8 or q.denominator > 10**12:
        raise ValueError("excessive input scale")
    return q


def _negative(k):
    return tuple(-x for x in k)


def _extent(modes):
    return max(max(map(abs, k)) for k in modes)


def _sum(k, j):
    return k[0] + j[0], k[1] + j[1], k[2] + j[2]


def _norm(x):
    return sum(j * j for j in x)


def _ceilroot(n, d):
    # Upper endpoint on a 10^-16 lattice, including the exact zero case.
    z = math.isqrt(n * QUANTUM**2)
    r = z // d
    return Q(r + (r * r * d * d < n * QUANTUM**2), QUANTUM)


def _inputs(rows, drive=False):
    if type(rows) is not list or len(rows) > 64 or (drive and not rows):
        raise ValueError("expected up to 64 nonduplicate cosine terms")
    out = {}
    for row in rows:
        if (
            type(row) is not list
            or len(row) != (6 if drive else 4)
            or any(type(k) is not int or abs(k) > 10**6 for k in row[:3])
        ):
            raise ValueError("expected a wave vector and the cosine amplitude")
        k = tuple(row[:3])
        if k in out or k < ZERO or (not drive and k == ZERO):
            raise ValueError("use a unique cosine with first nonzero coordinate positive")
        values = tuple(_number(x) / (1 if k == ZERO else 2) for x in row[3:])
        if not any(values):
            raise ValueError("omit zero amplitudes")
        out[k] = out[_negative(k)] = values if drive else values[0]
    return out


@dataclass(frozen=True)
class PeriodicPair:
    loss: Q
    shared: Q
    independent: Q
    margin: Q
    drive: dict
    media: tuple
    limit: int
    bits: int
    cutoff: int | None

    @staticmethod
    def read(doc):
        if (
            type(doc) is not dict
            or set(doc) - {"cutoff"}
            != {
                "schema",
                "law",
                "loss",
                "drive",
                "left",
                "right",
                "shared",
                "independent",
                "margin",
                "max_modes",
                "bits",
            }
            or doc["schema"] != "lightcone/1"
            or doc["law"] != "periodic_maxwell"
        ):
            raise ValueError("expected a periodic_maxwell comparison")
        loss, shared, local, margin = (
            _number(doc[k]) for k in ("loss", "shared", "independent", "margin")
        )
        drive = _inputs(doc["drive"], True)
        limit, bits = doc["max_modes"], doc["bits"]
        if (
            loss <= 0
            or min(shared, local, margin) < 0
            or type(limit) is not int
            or not len(drive) <= limit <= 50000
            or type(bits) is not int
            or not 16 <= bits <= 80
        ):
            raise ValueError(
                "require positive loss, nonnegative errors, 16..80 bits and a valid mode budget"
            )
        media = []
        for label in NAMES:
            data = doc[label]
            if type(data) is not dict or set(data) != {"constant", "cosines"}:
                raise ValueError("expected a material constant and cosine table")
            mean = _number(data["constant"])
            shifts = _inputs(data["cosines"])
            if mean <= shared + local + sum(map(abs, shifts.values())):
                raise ValueError("unable to establish positive permittivity")
            media.append((mean, shifts))
        cutoff = doc.get("cutoff")
        if "cutoff" in doc and (type(cutoff) is not int or not _extent(drive) <= cutoff <= 10**11):
            raise ValueError("a finite cutoff must contain the entire drive")
        return PeriodicPair(loss, shared, local, margin, drive, tuple(media), limit, bits, cutoff)

    def _proposal(self, modes, material):
        """Minimize two complementary real quadratic bounds on a sparse support.

        H = curl curl - eps. For the chosen support S, form H restricted
        on the right only. The output includes every one-hop neighbor.
        The homogeneous longitudinal and transverse eigenvalues provide
        a local graph-norm scaling. Floating point cannot approve a result.
        """
        mean, shifts = material
        trial = set(modes)
        extra = sorted({_sum(k, j) for k in modes for j in shifts} - trial)
        if self.cutoff is not None:
            extra = [k for k in extra if max(map(abs, k)) <= self.cutoff]
        full = modes + extra
        size = len(modes)
        index = {k: i for i, k in enumerate(full)}
        rows, cols, values = [], [], []
        for k, i in index.items():
            for j, x in shifts.items():
                slot = index.get(_sum(k, j))
                if slot is not None:
                    rows.append(i)
                    cols.append(slot)
                    values.append(float(x))
        perturbation = csr_matrix((values, (rows, cols)), shape=(len(full), len(full)))
        n = np.asarray(full, dtype=float)
        n2 = (n * n).sum(axis=1, keepdims=True)
        s = float(self.loss)
        source = np.zeros_like(n)
        for k, b in self.drive.items():
            source[index[k]] = b
        a = -float(mean)
        t = n2 + a
        longitudinal = 1 / np.hypot(a, s)
        transverse = 1 / np.hypot(t, s)
        unit = n / np.sqrt(np.maximum(1, n2))

        def scale(v, symbol=False):
            axis = unit[: len(v)]
            e = transverse[: len(v)]
            c = longitudinal
            if symbol:
                e = e * t[: len(v)]
                c = c * a
            return e * v + (c - e) * axis * (axis * v).sum(axis=1, keepdims=True)

        restrict = perturbation[:, :size]

        def forward(v):
            # H B v with B=(H0^2 + loss^2)^(-1/2).
            y = -(restrict @ scale(v))
            y[:size] += scale(v, True)
            return y

        def back(r):
            return scale(r[:size], True) - scale(restrict.T @ r)

        def apply(z):
            y = z.reshape(-1, 3)
            return (back(forward(y)) + s * s * scale(scale(y))).ravel()

        A = LinearOperator((3 * size, 3 * size), matvec=apply, dtype=float)

        def solve(rhs, upper):
            y, info = cg(A, rhs.ravel(), rtol=1e-12, atol=0, maxiter=400)
            if info < 0 or not np.isfinite(y).all():
                raise ArithmeticError("nonfinite variational proposal")
            y = y.reshape(size, 3)
            x = scale(y)
            residual = -forward(y)
            if upper:
                residual += source
            # Rank candidates by squared unrepresented normal-equation
            # gradient in the homogeneous graph norm. New columns need
            # only the defect on the known one-hop support.
            gradient = scale(residual, True) - scale(perturbation @ residual)
            priorities = (gradient[size:] ** 2).sum(axis=1)
            field = {}
            for i, k in enumerate(modes):
                if k < ZERO:
                    continue
                v = (x[i] + x[index[_negative(k)]]) / 2
                field[k] = field[_negative(k)] = tuple(
                    round(float(q) * (1 << self.bits)) for q in v
                )
            return field, {k: float(w) for k, w in zip(extra, priorities, strict=True) if k >= ZERO}

        return solve(back(source), True), solve(s * scale(source[:size]), False)

    def _image(self, field, material, upper):
        """Scatter the exact residual of one real trial onto the full mode lattice."""
        mean, shifts = material
        factor = math.lcm(
            mean.denominator,
            *(v.denominator for v in shifts.values()),
            *(v.denominator for b in self.drive.values() for v in b),
        )
        scale = 1 << self.bits
        unit = scale * factor
        source = {k: tuple(int(q * unit) for q in b) for k, b in self.drive.items()}
        # Upper certificate uses b-Hu. Lower certificate uses H l.
        sign = -1 if upper else 1
        residual = {k: list(v) for k, v in source.items()} if upper else {}
        mass = int(mean * factor)
        kernel = [(k, -sign * int(q * factor)) for k, q in shifts.items()]
        for k, x in field.items():
            kd = sum(k[j] * x[j] for j in range(3))
            f = residual.setdefault(k, [0, 0, 0])
            for j in range(3):
                f[j] += sign * ((factor * _norm(k) - mass) * x[j] - k[j] * kd * factor)
            for offset, coeff in kernel:
                target = _sum(k, offset)
                if self.cutoff is not None and max(map(abs, target)) > self.cutoff:
                    continue
                f = residual.setdefault(target, [0, 0, 0])
                for j in range(3):
                    f[j] += coeff * x[j]
        work = sum(
            sum(x * y for x, y in zip(field.get(k, ZERO), b, strict=True))
            for k, b in source.items()
        )
        return (field, scale), (residual, unit), Q(work, scale * unit)

    def _judge(self, loser, winner, u, v):
        a, b, _ = self._image(u, self.media[loser], True)
        c, d, w = self._image(v, self.media[winner], False)
        vectors = (a, b, c, d)
        G = [[_product(x, y) for x in vectors] for y in vectors]
        side = _majorant(G)
        common = sum(side[i][j] * G[i][j] for i in range(4) for j in range(4))
        independent = 2 * sum(_root(G[k][k] * G[k + 1][k + 1]) for k in (0, 2))
        common = min(common, independent)
        W = G[0][0] + G[2][2]
        baseline = 2 * w - self.loss * W - (G[1][1] + G[3][3]) / self.loss
        q = self.shared + self.independent
        lower = (
            baseline
            - (self.shared * common + self.independent * independent + q * q * W) / self.loss
        )
        reference = baseline - (q * independent + q * q * W) / self.loss
        decision = NAMES[winner]
        success = lower > self.margin
        claim = dict(
            status="certified" if success else "unresolved",
            scope=CONTRACT,
            cutoffs=[
                max(_extent(u), _extent(v), _extent(self.drive)),
                self.cutoff if self.cutoff is not None else "continuum",
            ],
            direction=decision,
            winner=decision if success else "unresolved",
            lower=str(lower),
            nominal_lower=str(baseline),
            independent_lower=str(reference),
            shared_linear=str(common / self.loss),
            independent_linear=str(independent / self.loss),
            quadratic=str(W / self.loss),
        )
        return lower, claim, side

    def run(self, doc):
        modes = set(self.drive)
        history = []
        while True:
            support = sorted(modes)
            options = [self._proposal(support, mat) for mat in self.media]

            def evaluate(winner, options=options):
                other = 1 - winner
                (u, first), (v, second) = options[other][0], options[winner][1]
                lower, claim, side = self._judge(other, winner, u, v)
                return lower, claim, side, first, second, u, v

            choices = [evaluate(0), evaluate(1)]
            _, claim, side, first, second, u, v = max(choices, key=lambda t: t[0])
            history.append(dict(modes=len(modes), lower=[str(x[0]) for x in choices]))
            if claim["status"] == "certified" or len(modes) >= self.limit:
                break
            weights = {}
            for _, _, _, f, g, _, _ in choices:
                for scores in (f, g):
                    for k, w in scores.items():
                        weights[k] = weights.get(k, 0) + w * (
                            8 if scores is first or scores is second else 1
                        )
            budget = min(self.limit - len(modes), max(6, len(modes)))
            expanded = set(modes)
            for k in sorted(weights, key=lambda k: (-weights[k], k)):
                cost = 1 + int(k != ZERO)
                if cost <= budget and weights[k] > 0:
                    expanded.update([k, _negative(k)])
                    budget -= cost
                if budget == 0:
                    break
            if expanded == modes:
                break
            modes = expanded
        # Try to include smaller Galerkin grids in the same proof. This is
        # only a search heuristic. Each shortened trial gets a full recheck.
        if claim["status"] == "certified":
            win = NAMES.index(claim["direction"])
            shells = sorted(
                {max(map(abs, k)) for k in support if max(map(abs, k)) >= _extent(self.drive)}
            )
            left, right = -1, len(shells) - 1
            while right > left + 1:
                j = (left + right) // 2
                subset = [k for k in support if max(map(abs, k)) <= shells[j]]
                a, b = ({k: c[k] for k in subset} for c in (u, v))
                low, trial, matrix = self._judge(1 - win, win, a, b)
                if low > self.margin:
                    support, u, v, claim, side = subset, a, b, trial, matrix
                    right = j
                else:
                    left = j
        witness = dict(
            # The first vector proves an upper bound on the other design.
            # The second proves a lower bound on the proposed winner.
            rows=[[*k, *map(str, u[k]), *map(str, v[k])] for k in support if k >= ZERO],
            majorant=[[str(q) for q in row] for row in side],
        )
        return dict(
            schema="lightcone.periodic-pair/1",
            world=deepcopy(doc),
            steps=history,
            witness=witness,
            claim=claim,
        )


def _product(x, y):
    a, s = x
    b, t = y
    return Q(
        sum(sum(u * v for u, v in zip(row, b[k], strict=True)) for k, row in a.items() if k in b),
        s * t,
    )


def _root(q):
    return _ceilroot(q.numerator * q.denominator, q.denominator)


def _positive(A):
    """Exact symmetric elimination. Only strictly positive pivots are accepted."""
    B = [list(row) for row in A]
    for i in range(4):
        if B[i][i] <= 0:
            return False
        for j in range(i + 1, 4):
            f = B[j][i] / B[i][i]
            for k in range(i + 1, 4):
                B[j][k] -= f * B[i][k]
    return True


def _majorant(G):
    """A 4 by 4 rational certificate for the cost of a common perturbation.

    Columns are [u, b-Hu, l, Hl]. J pairs the first two positively and
    the last two negatively. Minimize tr(G P) subject to P >= +/- J.
    Eigenvectors only suggest P. Check both inequalities exactly.
    """
    gram = np.array(G, dtype=float)
    J = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, -1, 0]], dtype=int)
    identity = np.eye(4, dtype=int)
    eig, Q0 = np.linalg.eigh(gram)
    v = np.sqrt(np.maximum(eig, 1e-13 * max(1, float(eig.max()))))
    u = (Q0 * v) @ Q0.T
    inv = (Q0 / v) @ Q0.T
    s, W = np.linalg.eigh(u @ J @ u)
    P = inv @ ((W * abs(s)) @ W.T) @ inv
    P = (P + P.T) / 2
    scale = 1 << 40
    raw = [[Q(round(float(x) * scale), scale) for x in row] for row in P]
    for step in range(0, 56, 2):
        M = [
            [raw[i][j] + int(identity[i, j]) * Q(1 << step, scale) for j in range(4)]
            for i in range(4)
        ]
        if all(
            _positive([[M[i][j] + sign * int(J[i, j]) for j in range(4)] for i in range(4)])
            for sign in (-1, 1)
        ):
            return M
    # Always a strict majorant, also in degenerate zero-response cases.
    return [[Q(2 * int(identity[i, j])) for j in range(4)] for i in range(4)]


def compare_periodic(doc):
    """Decide which periodic medium dissipates more power under one drive."""
    return PeriodicPair.read(doc).run(doc)
