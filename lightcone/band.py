"""Adversarial frequency and material search. Verify its suggestions independently."""

from fractions import Fraction as Q

import numpy as np
from scipy.optimize import minimize_scalar

from .surface import PowerSurface


def _maxima(v):
    return list(np.flatnonzero((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:])) + 1)


def _peaks(surf, gs, t):
    vals = surf.power(gs, t)
    out = [(float(vals[i]), float(gs[i])) for i in (0, -1)]
    for i in _maxima(vals):
        result = minimize_scalar(
            lambda f: -float(surf.power(f, t)),
            bounds=(gs[i - 1], gs[i + 1]),
            method="bounded",
            options={"xatol": 1e-11},
        )
        if not result.success:
            raise ArithmeticError("peak search failed")
        out.append((-float(result.fun), float(result.x)))
    return sorted(out, reverse=True)


def band_design(surfaces, allowance, *, samples=1001, places=7):
    """Propose a center and a lower-bound witness for a continuous common band.

    A grid and univariate searches can miss narrow peaks. Only a separate
    proof against the original pencils can promote the projected decision.
    """
    if not (
        type(surfaces) in (list, tuple)
        and 1 <= len(surfaces) <= 7
        and all(isinstance(v, PowerSurface) for v in surfaces)
        and len({s.grid for s in surfaces}) == len(surfaces)
        and len({s.band for s in surfaces}) == 1
    ):
        raise ValueError("need distinct grids on one frequency band")
    if (
        type(allowance) not in (str, int, Q)
        or len(str(allowance)) > 96
        or "e" in str(allowance).lower()
    ):
        raise ValueError("use a fraction or decimal string")
    e = Q(allowance)
    if not (
        0 <= e < Q(1, 2)
        and (e == 0 or 1e-12 <= float(e) < 0.5)
        and type(samples) is int
        and 33 <= samples <= 2048
        and type(places) is int
        and 4 <= places <= 10
    ):
        raise ValueError("invalid tolerance or sampling count")
    domain = surfaces[0].band
    lo, hi = domain
    gs = np.linspace(lo, hi, samples)
    ts = np.linspace(0, 1, samples)
    profile = np.maximum.reduce([s.sweep(gs, ts).max(axis=1) for s in surfaces])
    centers = np.linspace(float(e), 1 - float(e), samples)

    def coarse(c):
        a, b = c - float(e), c + float(e)
        i, j = np.searchsorted(ts, [a, b])
        edges = np.interp([a, b], ts, profile)
        return np.max(profile[i:j], initial=max(edges))

    scores = np.array([coarse(v) for v in centers])
    js = sorted({0, len(scores) - 1, *_maxima(-scores)}, key=lambda j: scores[j])[:4]

    # A surviving interior maximum gives a constant constraint while it lies
    # in a proposed window. Endpoints require a new search at every center.
    small = np.linspace(lo, hi, min(samples, 257))

    def at(t):
        t = min(max(t, 0.0), 1.0)
        return max(_peaks(s, small, t)[0][0] for s in surfaces)

    peaks = []
    for i in _maxima(profile):
        result = minimize_scalar(
            lambda t: -at(t),
            bounds=(ts[i - 1], ts[i + 1]),
            method="bounded",
            options={"xatol": 1e-12},
        )
        peaks.append((float(result.x), float(-result.fun)))

    def worst(c):
        x = max(at(c - float(e)), at(c + float(e))) if e else at(c)
        return max([x] + [p for t, p in peaks if abs(c - t) <= float(e)])

    proposals = []
    for j in js:
        a, b = centers[max(j - 2, 0)], centers[min(j + 2, len(centers) - 1)]
        if b > a:
            result = minimize_scalar(
                worst, bounds=(a, b), method="bounded", options={"xatol": 1e-12}
            )
            proposals.append((result.fun, result.x))
        proposals.append((worst(centers[j]), centers[j]))
    _, center = min(proposals)
    center = max(e, min(1 - e, Q(round(float(center) * 10**11), 10**11)))
    offsets = {-e, e}
    for strength, _ in peaks:
        v = Q(round(strength * 10**11), 10**11) - center
        if abs(v) <= e:
            offsets.add(v)
    witnesses = []
    for s in surfaces:
        for delta in sorted(offsets):
            for power, freq in _peaks(s, gs, float(center + delta)):
                witnesses.append(
                    (
                        power,
                        dict(
                            grid=s.grid,
                            ghz=str(Q(round(freq * 10**8), 10**8)),
                            sign=1 if delta >= 0 else -1,
                            offset_magnitude=str(abs(delta)),
                        ),
                    )
                )
    witnesses.sort(key=lambda x: -x[0])
    power = Q(str(witnesses[0][0]))
    scale = 10**places
    lower = Q((power * scale) // 1 - 2, scale)
    upper = Q((power * scale) // 1 + 3, scale)
    if not 0 < lower < upper < 1:
        raise ArithmeticError("proposal outside admissible power range")
    # An active resonance can move when the design changes. A witness
    # frequency near the best design can be harmless elsewhere. Find the
    # center least challenged by the current witness set, then search for
    # its own adverse frequency. This grid merely proposes constraints.
    trials = np.unique(np.r_[centers, float(center)])
    challenged = np.zeros(len(trials))
    chosen = []
    by_grid = {s.grid: s for s in surfaces}
    active = [w for p, w in witnesses if p > float(lower)]

    def challenge(w):
        if w not in chosen:
            chosen.append(w)
            t = np.clip(trials + w["sign"] * float(Q(w["offset_magnitude"])), 0.0, 1.0)
            v = by_grid[w["grid"]].power(float(Q(w["ghz"])), t)
            np.maximum(challenged, v, out=challenged)

    for w in active[:32]:
        challenge(w)
    missed = []
    for _ in range(32):
        j = int(np.argmin(challenged))
        if challenged[j] > float(lower):
            break
        trial = Q(round(float(trials[j]) * 10**11), 10**11)
        trial = min(1 - e, max(e, trial))
        offsets = {-e, e}
        for strength, _ in peaks:
            delta = Q(round(strength * 10**11), 10**11) - trial
            if abs(delta) <= e:
                offsets.add(delta)
        candidates = []
        for s in surfaces:
            for delta in sorted(offsets):
                v, f = _peaks(s, gs, float(trial + delta))[0]
                candidates.append(
                    (
                        v,
                        dict(
                            grid=s.grid,
                            ghz=str(Q(round(f * 10**8), 10**8)),
                            sign=1 if delta >= 0 else -1,
                            offset_magnitude=str(abs(delta)),
                        ),
                    )
                )
        v, w = max(candidates, key=lambda item: item[0])
        if w in chosen or v <= float(lower):
            raise ArithmeticError("insufficient frequency coverage for the requested precision")
        missed.append(dict(center=str(trial), prior_worst=float(challenged[j]), new_worst=v))
        challenge(w)
    if min(challenged) <= float(lower):
        raise ArithmeticError("incomplete frequency coverage")
    request = dict(
        band_ghz=[str(Q(str(f))) for f in domain],
        center=str(center),
        allowance=str(e),
        lower=str(lower),
        upper=str(upper),
        witnesses=chosen,
    )
    return dict(
        status="estimate",
        schema="lightcone.band-design/1",
        bindings={s.grid: s.binding for s in surfaces},
        request=request,
        worst_estimate=float(power),
        nominal_strength=float(center),
        grid_samples=samples,
        counterexamples=missed,
        interior_peaks=len(peaks),
    )
