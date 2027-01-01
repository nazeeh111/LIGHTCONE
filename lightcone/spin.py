"""Local quantum autocorrelations in an open chain at infinite temperature.

Compile integer moments in the Heisenberg picture, then compress them to a
Jacobi chain. A monic orthogonal polynomial norm controls the effect of every
omitted spectral component on this particular observation.
"""

import ctypes as ct
import math
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, gcd
from pathlib import Path

import numpy as np

from .spectral import _q

AXES = "XYZ"
TERMS = tuple(AXES) + tuple(u + v for u in AXES for v in AXES)
RADIUS = 30
PRECISION = 192


def _int(x, lo, hi):
    if type(x) is not int or not lo <= x <= hi:
        raise ValueError(f"expected an integer in [{lo},{hi}]")
    return x


def _problem(doc):
    if (
        type(doc) is not dict
        or doc.get("schema") != "lightcone/1"
        or doc.get("law") != "spin_chain"
        or set(doc)
        != {
            "schema",
            "law",
            "sites",
            "couplings",
            "scale",
            "probe",
            "edits",
            "horizon",
            "tolerance",
            "max_order",
            "max_words",
        }
    ):
        raise ValueError("expected a spin_chain experiment")
    sites = _int(doc["sites"], 1, 2**53 - 1)
    probe = doc["probe"]
    if (
        type(probe) is not dict
        or set(probe) != {"site", "axis"}
        or probe["axis"] not in tuple(AXES)
    ):
        raise ValueError("specify a local X, Y or Z probe")
    site = _int(probe["site"], 0, sites - 1)
    order = _int(doc["max_order"], 1, RADIUS)
    budget = _int(doc["max_words"], 1, 2_000_000)
    scale = _int(doc["scale"], 1, 10**6)
    T, tol = _q(doc["horizon"]), _q(doc["tolerance"])
    if not 0 < T <= 10**6 or not 0 < tol < 1:
        raise ValueError("a positive horizon at most 10^6 and tolerance in (0,1) are required")
    terms = doc["couplings"]
    if type(terms) is not dict or set(terms) - set(TERMS):
        raise ValueError("use one- and nearest-neighbour two-spin Pauli terms")
    coeff = np.zeros((2 * RADIUS + 1, len(TERMS)), np.int32)
    start = site - RADIUS
    for name, v in terms.items():
        c = _int(v, -(10**6), 10**6)
        for i in range(len(coeff)):
            if 0 <= start + i <= sites - len(name):
                coeff[i, TERMS.index(name)] = c
    seen = set()
    if type(doc["edits"]) is not list:
        raise ValueError("edits must be a list")
    for e in doc["edits"]:
        if type(e) is not dict or set(e) != {"term", "site", "value"} or e["term"] not in TERMS:
            raise ValueError("each edit replaces a term at its left site")
        name = e["term"]
        left = _int(e["site"], 0, sites - len(name))
        c = _int(e["value"], -(10**6), 10**6)
        if (left, name) in seen:
            raise ValueError("duplicate spin edit")
        seen.add((left, name))
        if 0 <= left - start < len(coeff):
            coeff[left - start, TERMS.index(name)] = c
    return coeff, AXES.index(probe["axis"]) + 1, order, budget, T, tol, scale


@lru_cache(1)
def _library():
    path = Path(__file__).resolve().parents[1] / "build" / "spin.so"
    if not path.exists():
        path = next(Path(__file__).parent.glob("_spin*.so"), None)
        if path is None:
            raise RuntimeError("build the spin kernel with make")
    return ct.CDLL(str(path))


@lru_cache(1)
def _kernel():
    f = _library().lc_spin_moments
    i, p = ct.c_int, ct.c_void_p
    f.argtypes = [p, i, i, i, p, p, ct.POINTER(i)]
    f.restype = i
    return f


def _native(coeff, axis, order, budget):
    # Divide out a common factor before integer growth. Restore its exact
    # power in the moments so the witness remains in the input units.
    g = gcd(*map(int, coeff.ravel())) or 1
    coeff = coeff // g
    moments = np.zeros((order + 1, 3), np.uint64)
    touched = np.zeros(len(coeff), np.uint32)
    reason = ct.c_int()
    n = _kernel()(
        coeff.ctypes.data,
        axis,
        order,
        budget,
        moments.ctypes.data,
        touched.ctypes.data,
        ct.byref(reason),
    )
    if n <= 0:
        raise ArithmeticError("native spin moment generation failed")
    used = (touched[:, None] & (1 << np.arange(len(TERMS)))) != 0
    return (
        [(int(a) + (int(b) << 64)) * g ** (2 * j) for j, (a, b, _) in enumerate(moments[:n])],
        moments[:n, 2].tolist(),
        used,
        ["order", "word budget", "integer range"][reason.value],
    )


def _jacobi(mu, time):
    """Monic norms via orthogonality against the highest power."""
    previous, current = [], [Q(1)]
    norms = [Q(1)]
    ratios = [Q(0)]
    for n in range(1, len(mu)):
        nxt = [Q(0), *current]
        for i, v in enumerate(previous):
            nxt[i] -= ratios[-1] * v
        norm = sum(x * mu[(n + i) // 2] for i, x in enumerate(nxt) if x)
        if norm < 0:
            raise ArithmeticError("invalid spectral moments")
        ratios.append(norm / norms[-1])
        norms.append(norm)
        previous, current = current, nxt
        if norm == 0:
            break
    bounds = [x * time ** (2 * j) / factorial(2 * j) for j, x in enumerate(norms)]
    rank = min(range(len(norms)), key=lambda i: bounds[i])
    return rank, ratios[:rank], bounds[rank], norms[rank]


def _series(ratios, time, tol):
    """Nonnegative walks on a Jacobi matrix with directed fixed-point arithmetic."""
    n = len(ratios)
    unit = 1 << PRECISION
    if n == 0:
        return [0], 0, 0
    low = [unit] + [0] * (n - 1)
    high = low.copy()
    coef = [unit]
    rounding = 0
    best = None
    for step in range(1, 257):
        lows, highs = [], []
        for j in range(n):
            b = ratios[j + 1] if j + 1 < n else Q(0)
            u = b.denominator
            a = b.numerator
            den = u * time.denominator * step
            x = (low[j - 1] * u if j else 0) + (low[j + 1] * a if a else 0)
            y = (high[j - 1] * u if j else 0) + (high[j + 1] * a if a else 0)
            lows.append(x * time.numerator // den)
            highs.append(-((-y * time.numerator) // den))
        low, high = lows, highs
        if step % 2:
            continue
        if best is None or rounding + high[0] < best[1] + best[2]:
            best = coef.copy(), rounding, high[0]
        if (rounding + high[0]) * tol.denominator * 32 <= unit * tol.numerator:
            break
        c = (low[0] + high[0]) // 2
        rounding += high[0] - c
        coef.append(-c if step % 4 else c)
    return best


@dataclass(frozen=True)
class SpinResponse:
    """Uniformly bounded response on the entire requested time interval."""

    horizon: Q
    degree: int
    coefficients: tuple
    spectral: Q
    rounding: Q
    tail: Q

    @property
    def radius(self):
        return self.spectral + self.rounding + self.tail

    def at(self, t):
        t = t if type(t) is Q else _q(t)
        if abs(t) > self.horizon:
            raise ValueError("time is outside the checked interval")
        if t == 0:
            return Q(1), Q(1)
        u = (t / self.horizon) ** 2
        y = Q(0)
        for c in reversed(self.coefficients):
            y = y * u + c
        y /= 1 << PRECISION
        e = self.spectral * u**self.degree + self.rounding + self.tail * u ** len(self.coefficients)
        return max(Q(-1), y - e), min(Q(1), y + e)

    def sample(self, times):
        """Approximate centers for plotting. Use at() for exact rational bounds."""
        t = np.asarray(times)
        if (
            t.dtype.kind not in "fiu"
            or not np.isfinite(t).all()
            or float(self.horizon) == 0
            or np.any(np.abs(t.astype(float)) > float(self.horizon))
        ):
            raise ValueError("expected times within the checked interval")
        coefs = [c / (1 << PRECISION) for c in self.coefficients]
        if math.fsum(map(abs, coefs)) * len(coefs) * 2**-51 > 1e-6:
            # Avoid a plausible-looking trace after catastrophic cancellation.
            raise ArithmeticError("use exact at() evaluation for this time scale")
        return np.polynomial.polynomial.polyval((t / float(self.horizon)) ** 2, coefs)


class SpinSession:
    """Keep exact moments while every contributing commutator stays unchanged."""

    def __init__(self):
        self.cache = None
        self.response = None
        self._curve_cache = None

    def run(self, doc):
        coeff, axis, order, budget, T, tol, scale = _problem(doc)
        reuse = False
        if self.cache is not None:
            base, axis0, order0, budget0, record = self.cache
            # A failed attempt may depend on terms absent from the last
            # completed layer's mask. Only reuse that prefix for an identical
            # local operator. An edit can remove the original obstruction.
            unchanged = (
                np.array_equal(base, coeff)
                if record[3] != "order"
                else not np.any((base != coeff) & record[2])
            )
            reuse = (axis, order, budget) == (axis0, order0, budget0) and unchanged
        if not reuse:
            record = _native(coeff, axis, order, budget)
            self.cache = coeff, axis, order, budget, record
        mu, counts, used, stop = record
        time = T / scale
        key = (tuple(mu), time, tol)
        if self._curve_cache and self._curve_cache[0] == key:
            _, rank, bound, norm, coef, error, last = self._curve_cache
        else:
            rank, ratios, bound, norm = _jacobi(mu, time)
            coef, error, last = _series(ratios, time, tol)
            self._curve_cache = key, rank, bound, norm, coef, error, last
        unit = 1 << PRECISION
        result = SpinResponse(T, rank, tuple(coef), bound, Q(error, unit), Q(last, unit))
        self.response = result
        lo, hi = result.at(T)
        # A site is active iff at least one on-site Pauli anticommutes.
        protected = [
            int(i) + doc["probe"]["site"] - RADIUS for i in np.flatnonzero(used[:, :3].any(axis=1))
        ]
        return dict(
            schema="lightcone.spin-evidence/1",
            world=deepcopy(doc),
            steps=dict(reused_moments=reuse, terms_consulted=int(used.sum()), stop=stop),
            witness=dict(
                moments=list(map(str, mu)),
                words=counts,
                rank=rank,
                norm=str(norm),
                coefficients=list(map(str, coef)),
                precision=PRECISION,
            ),
            claim=dict(
                status="certified" if rank and result.radius <= tol else "unresolved",
                scope="normalized infinite-temperature Pauli autocorrelation",
                protected_sites=protected,
                interval=[str(lo), str(hi)],
                uniform_radius=str(result.radius),
                parts=dict(
                    spectral=str(bound), rounding=str(result.rounding), tail=str(result.tail)
                ),
            ),
        )


def solve_spin(doc):
    return SpinSession().run(doc)


def first_crossing(doc, *, _trace=None):
    """Find the first downward crossing, growing only the required moments."""
    if (
        type(doc) is not dict
        or doc.get("schema") != "lightcone/1"
        or doc.get("law") != "spin_crossing"
        or set(doc) != {"schema", "law", "world", "threshold", "tolerance"}
    ):
        raise ValueError("expected a spin_crossing experiment")
    world = doc["world"]
    _, _, limit, _, T, _, scale = _problem(world)
    threshold, width = _q(doc["threshold"]), _q(doc["tolerance"])
    if not -1 < threshold < 1 or not width > 0 or limit < 2:
        raise ValueError("need an interior threshold, positive width and two or more moments")
    history = []
    label = "first downward crossing of the normalized Pauli autocorrelation"
    result = dict(status="unresolved", scope=label, interval=None)
    cap = T
    session = SpinSession()
    # The second and fourth moments bound the whole derivative. The search
    # horizon can be shortened. No statement is made about later crossings.
    for k in range(2, limit + 1):
        problem = dict(world, max_order=k, horizon=str(cap))
        proof = session.run(problem)
        mu = list(map(int, proof["witness"]["moments"]))
        if k == 2 and len(mu) >= 3 and mu[1] > 0:
            scale_bits = 1 << 64
            safe = math.isqrt((6 * mu[1] * scale**2 * scale_bits**2 - 1) // mu[2])
            if safe > 0 and cap > Q(safe, scale_bits):
                cap = Q(safe, scale_bits)
                proof = session.run(dict(problem, horizon=str(cap)))
        history.append(
            dict(
                order=k,
                sites=len(proof["claim"]["protected_sites"]),
                radius=proof["claim"]["uniform_radius"],
            )
        )
        if len(mu) <= k or not mu[1] or mu[2] * cap**2 >= 6 * mu[1] * scale**2:
            break
        curve = session.response
        if curve.at(cap)[0] >= threshold:
            break
        if proof["claim"]["status"] != "certified" or curve.at(cap)[1] >= threshold:
            continue
        left, right = Q(0), cap
        for _ in range(128):
            if right - left <= width:
                break
            c = (left + right) / 2
            lo, hi = curve.at(c)
            if threshold < lo:
                left = c
            elif hi < threshold:
                right = c
            else:
                a, b = (left + c) / 2, (c + right) / 2
                L = a if curve.at(a)[0] > threshold else left
                R = b if curve.at(b)[1] < threshold else right
                if (L, R) == (left, right):
                    break
                left, right = L, R
        if right - left <= width:
            result = dict(
                status="certified",
                scope=label,
                interval=[str(left), str(right)],
                protected_sites=proof["claim"]["protected_sites"],
            )
            break
    if _trace is not None:
        _trace["used"] = session.cache[-1][2]
    return dict(
        schema="lightcone.spin-crossing/1",
        world=deepcopy(doc),
        steps=history,
        evidence=proof,
        claim=result,
    )
