"""Check a uniform continuum response and an interval inversion using only fractions.

The solver's adaptive history is telemetry. The only inputs to the mathematical
check are the requested experiment, a finite polynomial field and its claims.
"""

import json
from fractions import Fraction as F
from math import prod

if __package__:
    from . import verify_spectral as v
else:
    import verify_spectral as v


def require(ok):
    if not ok:
        raise ValueError("invalid inverse evidence or mismatched experiment")


def verify(doc, r):
    checked_response(doc, r)
    return r["claim"]


def checked_response(doc, r):
    """Validate one witness and return a checker for fresh meter rows at this fixed probe."""

    require(r["schema"] == "lightcone.inverse-evidence/1")
    require(
        json.dumps(doc, sort_keys=True, allow_nan=False)
        == json.dumps(r["world"], sort_keys=True, allow_nan=False)
    )
    require(
        set(doc)
        == {
            "schema",
            "law",
            "world",
            "harmonic",
            "half_range",
            "observation",
            "max_degree",
            "tolerance",
        }
    )
    require(doc["schema"] == "lightcone/1" and doc["law"] == "identify_reaction")
    fixed = doc["world"]
    require(
        set(fixed) - {"scope", "max_modes", "uncertainty"}
        == {
            "schema",
            "law",
            "boundary",
            "lengths",
            "conductivity",
            "reaction",
            "source",
            "probe",
            "tolerance",
        }
    )
    require(
        fixed["schema"] == "lightcone/1"
        and fixed["law"] == "sine_diffusion"
        and fixed["boundary"] == "dirichlet_zero"
        and fixed.get("scope", "continuum") == "continuum"
        and fixed.get("uncertainty", {}) == {}
    )
    require(set(fixed["reaction"]) == {"cosines", "constant"})
    reaction = v.series(fixed["reaction"]["cosines"], False)
    base = v.rational(fixed["reaction"]["constant"]) + reaction.pop((0, 0, 0), 0)
    drive = v.series(fixed["source"], True)
    direction = {v.index(doc["harmonic"], False): F(1)}
    length, kappa, point = (
        v.row(fixed[x], v.rational) for x in ("lengths", "conductivity", "probe")
    )
    require(min(length) > 0 and min(kappa) > 0 and 0 <= min(point) and max(point) <= 1)
    R, tol = map(v.rational, (doc["half_range"], fixed["tolerance"]))
    require(R > 0 and tol >= 0)

    def diagonal(k, pi):
        return base + sum(x * (pi * m / L) ** 2 for x, m, L in zip(kappa, k, length))

    alpha = diagonal((1, 1, 1), v.PI)
    gap = alpha - sum(map(abs, reaction.values())) - R
    require(gap > 0)
    proof = r["witness"]
    require(set(proof) == {"modes", "columns"} and type(proof["modes"]) is list)
    modes = [v.index(x, True) for x in proof["modes"]]
    n = v.integer(fixed.get("max_modes", 1024))
    require(1 <= n <= 8192 and len(set(modes)) == len(modes) <= n)
    rows = proof["columns"]
    require(type(rows) is list and 2 <= len(rows) <= v.integer(doc["max_degree"]) + 1 <= 17)
    basis = {}
    weights = {}
    for k in modes:
        angles = [m * x for m, x in zip(k, point)]
        basis[k] = prod(v.evaluation(t) for t in angles)
        weights[k] = F(6, v.SCALE) if any((2 * t).denominator != 1 for t in angles) else F(0)
    # Convolve the entire polynomial with [A, C], including C times the last
    # column. The diagonal is enclosed on each retained and omitted index.
    shift = {k: -a for k, a in drive.items()}
    parts = dict.fromkeys(("algebra", "spatial", "probe", "degree"), F(0))
    poly = []
    slope = F(0)
    for j in range(len(rows) + 1):
        local = dict.fromkeys(parts, F(0))
        col = {}
        if j < len(rows):
            raw = rows[j]
            require(type(raw) is list and all(type(x) is str for x in raw))
            col = {k: F(float.fromhex(z)) for k, z in zip(modes, raw, strict=True)}
            poly.append(sum((x * basis[k] for k, x in col.items()), F(0)))
            local["probe"] = sum((abs(x) * weights[k] for k, x in col.items()), F(0))
        residual = v.multiply(col, reaction)
        for k, a in shift.items():
            residual[k] += a
        for k in residual.keys() | col.keys():
            lo = diagonal(k, v.PI)
            hi = diagonal(k, v.PI + F(1, 10**36))
            worst = max(abs(residual[k] + d * col.get(k, 0)) for d in (lo, hi))
            name = "degree" if j == len(rows) else "algebra" if k in col else "spatial"
            local[name] += v.up(worst / lo) * alpha / gap
        shift = v.multiply(col, direction)
        for name, z in local.items():
            parts[name] += z * R**j
        if j:
            slope += j * sum(local.values()) * R ** (j - 1)

    curve = r["curve"]
    require(
        set(curve)
        == {"coefficients", "half_range", "parts", "radius", "slope_error", "slope_floor"}
    )
    require(v.rational(curve["half_range"]) == R and curve["coefficients"] == list(map(str, poly)))
    offered = {name: v.rational(z) for name, z in curve["parts"].items()}
    require(set(parts) == set(offered) and all(offered[n] >= parts[n] for n in parts))
    radius, slope_error, floor = (
        v.rational(curve[x]) for x in ("radius", "slope_error", "slope_floor")
    )
    require(radius == sum(offered.values()) and slope_error >= slope + radius / gap)
    loss = sum(j * abs(x) * R ** (j - 1) for j, x in enumerate(poly) if j > 1)
    require(floor == abs(poly[1]) - loss - slope_error)

    sign = 1 if poly[1] > 0 else -1

    def response(t):
        return sign * sum(x * t**i for i, x in enumerate(poly))

    left, right = response(-R), response(R)

    def check(obs, width, claim):
        # Check endpoint inequalities directly. No dependence on how the two
        # endpoints were obtained or on the solver's root-finding precision.
        width = v.rational(width)
        require(width > 0 and type(obs) is dict and set(obs) == {"reading", "measurement", "model"})
        reading, noise, model = (v.rational(obs[x]) for x in ("reading", "measurement", "model"))
        require(min(noise, model) >= 0)
        require(set(claim) == {"status", "conclusion", "interval", "width"})
        low = sign * reading - noise - model - radius
        high = sign * reading + noise + model + radius

        if claim["interval"] is None:
            require(radius <= tol and floor > 0 and (left > high or right < low))
            require(
                claim
                == dict(
                    status="certified", conclusion="incompatible reading", interval=None, width=None
                )
            )
            return claim
        require(type(claim["interval"]) is list and len(claim["interval"]) == 2)
        a, b = map(v.rational, claim["interval"])
        require(-R <= a <= b <= R and v.rational(claim["width"]) == b - a)
        state = "unresolved"
        if radius > tol:
            reason = "forward tolerance not met"
        elif floor <= 0:
            reason = "strict monotonicity unproved"
        elif left > low or right < high:
            require(left <= high and right >= low)
            reason = "the range does not enclose every admissible reading"
        else:
            require(response(a) <= low and response(b) >= high)
            if b - a > width:
                reason = "parameter interval exceeds requested width"
            else:
                state = "certified"
                reason = "unique root for each admissible reading"
        if reason not in (
            "parameter interval exceeds requested width",
            "unique root for each admissible reading",
        ):
            require(a == -R and b == R)
        require(claim["status"] == state and claim["conclusion"] == reason)
        return claim

    check(doc["observation"], doc["tolerance"], r["claim"])
    return check
