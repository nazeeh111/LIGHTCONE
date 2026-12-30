"""Sparse, verified sine series for a continuous three-dimensional elliptic PDE.

User programs specify lengths, diagonal conductivity, reaction harmonics,
driving harmonics and a rational probe position. A tangent program requests the
derivative with respect to one cosine coefficient. Linear algebra proposes a
finite series. Only rational residuals and analytic bounds decide acceptance.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, prod

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

PI = Q(3141592653589793238462643383279502884, 10**36)
PI2_LO = PI * PI
PI2_HI = (PI + Q(1, 10**36)) ** 2
TICK = 10**28
SINE = 10**25


def _q(x):
    if type(x) not in (int, str):
        raise ValueError("use an integer, quoted decimal or fraction for an exact scalar")
    return Q(str(x))


def _upper(x):
    return Q(-((-x * TICK) // 1), TICK)


def _triple(v):
    if type(v) not in (list, tuple) or len(v) != 3:
        raise ValueError("expected three coordinates")
    return tuple(map(_q, v))


def _index(x, low=0):
    if type(x) not in (tuple, list) or len(x) != 3 or any(type(k) is not int or k < low for k in x):
        raise ValueError("invalid spatial frequency")
    return tuple(x)


def _rows(a, minimum):
    if type(a) is not list or len(a) > 256:
        raise ValueError("expected a list of at most 256 harmonic terms")
    d = defaultdict(Q)
    for row in a:
        if type(row) is not dict or set(row) != {"mode", "amplitude"}:
            raise ValueError("each harmonic needs a mode and amplitude")
        k = _index(row["mode"], minimum)
        d[k] += _q(row["amplitude"])
    return {k: v for k, v in d.items() if v}


@lru_cache(2048)
def _sine(q):
    """sin(pi q) in units of 10^-25, with absolute error < 2e-25."""
    if q >= 1:
        return -_sine(q - 1)
    if q > Q(1, 2):
        q = 1 - q
    if q == 0 or q == Q(1, 2):
        return int(2 * q * SINE)
    x = PI * q
    # Alternating series through degree 39 on [0,pi/2].
    assert Q(11, 7) ** 41 / factorial(41) + Q(1, 10**36) < Q(1, SINE)
    v = Q(0)
    for j in reversed(range(20)):
        v = 1 - v * x * x / ((2 * j + 2) * (2 * j + 3))
    return min(SINE, max(0, int(v * x * SINE)))


def _probe(coefs, point):
    center = error = Q(0)
    for k, v in coefs.items():
        w = [_sine((i * p) % 2) for i, p in zip(k, point)]
        center += v * Q(prod(w), SINE**3)
        if any((2 * i * p).denominator != 1 for i, p in zip(k, point)):
            error += abs(v) * Q(6, SINE)
    return center, error


@lru_cache(262144)
def _cos(k, h):
    """Expand one sine product times a cosine product, respecting signs."""
    axes = [(x,) if q == 0 else (x + q, x - q) for x, q in zip(k, h)]
    factor = Q(1, prod(map(len, axes)))
    return tuple(
        (tuple(map(abs, a)), factor * (-1) ** sum(x < 0 for x in a))
        for a in product(*axes)
        if 0 not in a
    )


def _add(out, k, v, terms):
    for h, q in terms.items():
        for i, s in _cos(k, h):
            out[i] += q * s * v


@dataclass(frozen=True)
class SineLaw:
    metric: tuple
    base: Q
    modes: dict
    drives: dict
    point: tuple
    tangent: tuple | None
    tol: Q
    scope: str
    uncertainty: dict
    budget: int

    @classmethod
    def parse(cls, doc):
        required = {
            "schema",
            "law",
            "lengths",
            "conductivity",
            "boundary",
            "reaction",
            "source",
            "probe",
            "tolerance",
        }
        if (
            not required <= set(doc)
            or set(doc) - required - {"wrt", "scope", "uncertainty", "max_modes"}
            or doc["schema"] != "lightcone/1"
            or doc["law"] != "sine_diffusion"
            or doc["boundary"] != "dirichlet_zero"
            or set(doc["reaction"]) != {"constant", "cosines"}
        ):
            raise ValueError("invalid sine_diffusion world")
        L = _triple(doc["lengths"])
        k = _triple(doc["conductivity"])
        probe = _triple(doc["probe"])
        if min(*L, *k) <= 0 or any(x < 0 or x > 1 for x in probe):
            raise ValueError(
                "positive lengths and conductivities, relative probe coordinates required"
            )
        metric = tuple(a / (b * b) for a, b in zip(k, L))
        base = _q(doc["reaction"]["constant"])
        modes = _rows(doc["reaction"]["cosines"], 0)
        base += modes.pop((0, 0, 0), Q(0))
        drives = _rows(doc["source"], 1)
        tangent = _index(doc["wrt"]) if "wrt" in doc else None
        err = {k: _q(v) for k, v in doc.get("uncertainty", {}).items()}
        scope = doc.get("scope", "continuum")
        budget = doc.get("max_modes", 1024)
        tol = _q(doc["tolerance"])
        if (
            scope not in ("continuum", "physical")
            or set(err) - {"drive", "reaction", "measurement", "model"}
            or any(x < 0 for x in err.values())
            or tol < 0
            or type(budget) is not int
            or not 1 <= budget <= 8192
        ):
            raise ValueError("invalid scope, uncertainty or solver budget")
        obj = cls(metric, base, modes, drives, probe, tangent, tol, scope, err, budget)
        if obj.margin <= 0:
            raise ArithmeticError("this verifier needs diagonal dominance in the sine basis")
        return obj

    @property
    def minimum(self):
        return PI2_LO * sum(self.metric) + self.base

    @property
    def margin(self):
        return self.minimum - sum(map(abs, self.modes.values()))

    def visible(self):
        # A nodal sine sector remains invisible only if every applicable
        # harmonic shift preserves its zero at the chosen observation.
        shifts = list(self.modes)
        if self.tangent is not None:
            shifts.append(self.tangent)
        fixed = [
            (i, p.denominator)
            for i, p in enumerate(self.point)
            if all(h[i] % p.denominator == 0 for h in shifts)
        ]
        return {k: v for k, v in self.drives.items() if all(k[i] % d for i, d in fixed)}

    def diagonal(self, k):
        c = sum(q * n * n for q, n in zip(self.metric, k))
        return self.base + PI2_LO * c, self.base + PI2_HI * c

    def _residual(self, series, rhs):
        discrepancy = defaultdict(Q)
        for k, v in rhs.items():
            discrepancy[k] -= v
        for k, v in series.items():
            _add(discrepancy, k, v, self.modes)
        inside = Q(0)
        frontier = {}
        for k in set(discrepancy) | set(series):
            low, high = self.diagonal(k)
            z = series.get(k, 0)
            worst = max(abs(discrepancy[k] + z * low), abs(discrepancy[k] + z * high))
            bound = _upper(worst / low)
            if k in series:
                inside += bound
            elif bound:
                frontier[k] = bound
        amp = self.minimum / self.margin
        return _upper(inside * amp), _upper(sum(frontier.values()) * amp), frontier

    def check(self, u, w):
        """Absolute bounds on the continuum solution or its parameter derivative."""
        if self.tangent is None and w is not None or w is not None and u.keys() != w.keys():
            raise ValueError("unexpected tangent certificate")
        if self.tangent is not None and w is None:
            raise ValueError("missing tangent series")
        if len(u) > self.budget:
            raise ValueError("witness exceeds mode budget")
        f = self.visible()
        numeric, mesh, frontier = self._residual(u, f)
        if w is not None:
            rhs = defaultdict(Q)
            for k, v in u.items():
                _add(rhs, k, -v, {self.tangent: Q(1)})
            dn, dm, other = self._residual(w, rhs)
            numeric = dn + _upper(numeric / self.margin)
            mesh = dm + _upper(mesh / self.margin)
            frontier = {k: v / self.margin for k, v in frontier.items()}
            for k, y in other.items():
                frontier[k] = frontier.get(k, 0) + y
        center, point_error = _probe(w if w is not None else u, self.point)
        e = self.uncertainty
        df, da = e.get("drive"), e.get("reaction")
        coefficient = data = None
        # Include nominally invisible modes in perturbation terms. Unknown
        # harmonics can destroy exact parity.
        if da is not None and da < self.margin:
            gap = self.margin - da
            F = sum(map(abs, self.drives.values()))
            coefficient = da * F / (gap * self.margin)
            if df is not None:
                data = df / gap
            if w is not None:
                coefficient = (coefficient + da * F / self.margin**2) / gap
                if data is not None:
                    data /= gap
        parts = dict(
            numerical=numeric,
            discretization=mesh,
            observation=point_error,
            drive=data,
            coefficient=coefficient,
            measurement=e.get("measurement"),
            model=e.get("model"),
        )
        radius = numeric + mesh + point_error
        if self.scope == "physical":
            radius = None if None in parts.values() else sum(parts.values())
        claim = dict(
            status="certified" if radius is not None and radius <= self.tol else "unresolved",
            scope=self.scope,
            quantity="derivative" if w is not None else "point",
            center=str(center),
            radius=None if radius is None else str(radius),
            parts={k: str(v) if v is not None else None for k, v in parts.items()},
        )
        return claim, frontier


class SpectralSession:
    """A thread-confined adaptive solver. Every cache hit is re-certified."""

    def __init__(self):
        self.factor_key = self.factor = self.previous = None

    def _proposal(self, law, support):
        modes = tuple(sorted(support))
        table = {k: i for i, k in enumerate(modes)}
        key = (law.metric, law.base, tuple(sorted(law.modes.items())), modes)
        n = len(modes)
        if not n:
            return {}, None if law.tangent is None else {}, False
        reuse = key == self.factor_key
        if not reuse:
            rows = []
            cols = []
            values = []
            for j, k in enumerate(modes):
                column = defaultdict(Q)
                _add(column, k, Q(1), law.modes)
                column[k] += law.diagonal(k)[0]
                for p, value in column.items():
                    if value and p in table:
                        rows.append(table[p])
                        cols.append(j)
                        values.append(float(value))
            A = sparse.csc_matrix((values, (rows, cols)), shape=(n, n))
            self.factor = splu(A)
            self.factor_key = key

        def trial(rhs):
            z = self.factor.solve(np.array([float(rhs.get(k, 0)) for k in modes]))
            if not np.isfinite(z).all():
                raise ArithmeticError("non-finite harmonic solve")
            return dict(zip(modes, map(Q.from_float, z.tolist())))

        u = trial(law.visible())
        w = None
        if law.tangent is not None:
            b = defaultdict(Q)
            for k, v in u.items():
                _add(b, k, -v, {law.tangent: Q(1)})
            w = trial(b)
        return u, w, reuse

    def run(self, doc):
        law = SineLaw.parse(doc)
        source = law.visible()
        ranked = sorted(source, key=lambda k: -abs(source[k]) / law.diagonal(k)[0])
        active = set(ranked[: law.budget])
        steps = []

        def assess(u, w, action):
            receipt, frontier = law.check(u, w)
            steps.append(
                dict(
                    action=action,
                    modes=len(u),
                    omitted_neighbours=len(frontier),
                    radius=receipt["radius"],
                    status=receipt["status"],
                )
            )
            return receipt, frontier

        def finish(u, w, claim):
            self.previous = (law, u, w)

            def pack(v):
                return [float(value).hex() for value in v.values()]

            return dict(
                schema="lightcone.spectral-evidence/1",
                world=doc,
                claim=claim,
                steps=steps,
                omitted_source_modes=[list(k) for k in law.drives if k not in source],
                witness=dict(
                    modes=[list(k) for k in u],
                    values=pack(u),
                    tangent=pack(w) if w is not None else None,
                ),
            )

        if self.previous:
            last, u, w = self.previous
            if len(u) <= law.budget and law.tangent == last.tangent:
                claim, _ = assess(u, w, "recheck")
                if claim["status"] == "certified":
                    return finish(u, w, claim)
                if (law.metric, law.base, law.modes) == (
                    last.metric,
                    last.base,
                    last.modes,
                ) and len(active | set(u)) <= law.budget:
                    active.update(u)
        while True:
            u, w, reuse = self._proposal(law, active)
            claim, fr = assess(u, w, "reuse factor" if reuse else "factor")
            if claim["status"] == "certified" or not fr or len(active) >= law.budget:
                return finish(u, w, claim)
            if law.scope == "physical":
                if claim["radius"] is None:
                    return finish(u, w, claim)
                noise = sum(
                    Q(claim["parts"][k]) for k in ("drive", "coefficient", "model", "measurement")
                )
                if noise >= law.tol:
                    return finish(u, w, claim)
            remaining = min(law.budget - len(active), max(8, len(active)))
            # Bulk marking. Include enough omitted modes to account for at
            # least 80% of the visible frontier, subject to the growth cap.
            target = sum(fr.values()) * Q(4, 5)
            acc = Q(0)
            for k in sorted(fr, key=lambda key: (-fr[key], key))[:remaining]:
                active.add(k)
                acc += fr[k]
                if acc >= target:
                    break


def solve_spectral(doc):
    return SpectralSession().run(doc)
