"""Factored rational surfaces for large simultaneous frequency and edit sweeps.

A fast screen is always an estimate. A separate integer verifier checks a
compression bound against the source pencil and encloses requested values.
"""

from fractions import Fraction as Q

import numpy as np


def _points(values, domain):
    a = np.asarray(values)
    if (
        a.dtype.kind not in "fiu"
        or not a.size
        or not np.isfinite(a).all()
        or (a.min() < domain[0] or a.max() > domain[1])
    ):
        raise ValueError("query outside the power surface")
    return (a.astype(float, copy=False) - domain[0]) / (domain[1] - domain[0])


def _basis(t, exponents, derivative):
    """Evaluate degree-n homogeneous weights, including both endpoints."""
    t = t[..., None]
    n = len(exponents) - 1
    i = np.arange(n + 1)
    w = np.exp2(exponents - exponents.max())
    # Cumulative products can be reused in the derivative and at 0 or 1.
    shape = (*t.shape[:-1], n + 1)
    a, b = np.empty(shape), np.empty(shape)
    a[..., 0] = b[..., 0] = 1
    a[..., 1:] = t
    b[..., 1:] = 1 - t
    a = np.cumprod(a, axis=-1)
    b = np.cumprod(b, axis=-1)[..., ::-1]
    val = a * b * w
    if not derivative:
        return val, None
    slope = np.zeros_like(val)
    slope[..., 1:] = i[1:] * a[..., :-1] * b[..., 1:]
    slope[..., :-1] -= (n - i[:-1]) * a[..., :-1] * b[..., 1:]
    return val, slope * w


class PowerSurface:
    """Query an estimated power fraction for one fixed geometry, port and edit mask."""

    @classmethod
    def read(cls, doc):
        if doc.get("schema") == "lightcone.cosine-surface/1":
            return CosineSurface(doc)
        return cls(doc)

    def __init__(self, doc):
        if (
            type(doc) is not dict
            or doc.get("schema") != "lightcone.power-surface/1"
            or doc.get("scope") != "uniform compression of the stored reciprocal pencil"
            or len(doc["band_ghz"]) != 2
        ):
            raise ValueError("invalid surface")
        self.band = tuple(float(Q(v)) for v in doc["band_ghz"])
        self.binding = doc["binding"]
        self.grid = doc["grid"]
        f = doc["factors"]
        self.rank = r = f["rank"]
        bits = f["bits"]
        if not (
            0 < self.band[0] < self.band[1] < np.inf
            and type(r) is int
            and 1 <= r <= 129
            and type(bits) is int
            and 8 <= bits <= 48
        ):
            raise ValueError("invalid factor dimensions")

        def powers(k):
            a = np.asarray(f[k])
            if (
                a.dtype.kind not in "iu"
                or a.ndim != 1
                or not 1 <= len(a) <= 129
                or a.min() < -100000
                or a.max() > 100000
                or int(a.max()) - int(a.min()) > 512
            ):
                raise ValueError("invalid exponents")
            return a.astype(float)

        def matrix(k, exp):
            a = np.asarray(f[k])
            if (
                a.shape != (len(exp), r)
                or a.dtype.kind not in "iu"
                or a.min() <= -(2**53)
                or a.max() >= 2**53
            ):
                raise ValueError("invalid factors")
            return np.ldexp(a.astype(float), -bits)

        self.xp = powers("x_exp")
        self.yp = powers("y_exp")
        self.x = matrix("x", self.xp)
        self.p = matrix("p", self.yp)
        self.d = matrix("d", self.yp)
        for a in (self.xp, self.yp, self.p, self.d, self.x):
            a.flags.writeable = False

    @staticmethod
    def _ratio(p, d):
        if not np.isfinite(p).all() or not np.isfinite(d).all() or not (d > 0).all():
            raise ArithmeticError("unresolved compressed power")
        val = p / d
        if not np.isfinite(val).all():
            raise ArithmeticError("invalid surface")
        return val

    def sweep(self, ghz, strengths):
        """One row per edit, one column per frequency. Stream larger scans via blocks."""
        g, t = _points(ghz, self.band), _points(strengths, (0, 1))
        if g.ndim != 1 or t.ndim != 1 or g.size * t.size > 2**22 or max(g.size, t.size) > 65536:
            raise ValueError("use two vectors up to 65,536 samples and 4,194,304 pairs per block")
        x = _basis(g, self.xp, False)[0] @ self.x
        y = _basis(t, self.yp, False)[0]
        p = (y @ self.p) @ x.T
        d = (y @ self.d) @ x.T
        return self._ratio(p, d)

    def power(self, ghz, strength, *, slopes=False):
        """Broadcast paired queries. Return optional derivatives per GHz and per unit edit."""
        g, t = np.broadcast_arrays(_points(ghz, self.band), _points(strength, (0, 1)))
        if g.size > 8192:
            count = (g.size + 8191) // 8192
            parts = [
                self.power(x, y, slopes=slopes)
                for x, y in zip(
                    np.array_split(np.broadcast_to(ghz, g.shape).ravel(), count),
                    np.array_split(np.broadcast_to(strength, g.shape).ravel(), count),
                )
            ]
            if slopes:
                return tuple(np.concatenate(a).reshape(g.shape) for a in zip(*parts))
            return np.concatenate(parts).reshape(g.shape)
        a, ax = _basis(g, self.xp, slopes)
        b, by = _basis(t, self.yp, slopes)
        x, y, z = a @ self.x, b @ self.p, b @ self.d

        def dot(q, r):
            return (q * r).sum(axis=-1)

        p, d = dot(y, x), dot(z, x)
        v = self._ratio(p, d)
        if not slopes:
            return v
        dx = (ax @ self.x) / (self.band[1] - self.band[0])
        slope_f = (dot(y, dx) - v * dot(z, dx)) / d
        slope_t = (dot(by @ self.p, x) - v * dot(by @ self.d, x)) / d
        if not np.isfinite(slope_f).all() or not np.isfinite(slope_t).all():
            raise ArithmeticError("unresolved derivative")
        return v, slope_f, slope_t

    def observation(self, *, ghz=None, strength=None, frequencies=None, edits=None, stream=False):
        """One paired query or a sampled minimax scan, with no matrix in the reply."""
        from .meter import Meter

        meter = Meter()
        result = dict(status="estimate", binding=self.binding, grid=self.grid, rank=self.rank)
        if type(stream) is not bool or (stream and not isinstance(self, CosineSurface)):
            raise ValueError("streamed reductions require a cosine surface")
        if ghz is not None or strength is not None:
            if (
                type(ghz) not in (int, float)
                or type(strength) not in (int, float)
                or frequencies is not None
                or edits is not None
                or stream
            ):
                raise ValueError("use ghz and strength together, separate from scan counts")
            val, dg, dt = self.power(ghz, strength, slopes=True)
            result.update(
                ghz=ghz,
                strength=strength,
                power=float(val),
                power_per_ghz=float(dg),
                power_per_strength=float(dt),
            )
        else:
            nx = 1025 if frequencies is None else frequencies
            ny = 1025 if edits is None else edits
            limit = 1048576 if stream else 65536
            if not (type(nx) is int and type(ny) is int and 2 <= nx <= limit and 2 <= ny <= limit):
                raise ValueError(f"request 2..{limit} samples per axis")
            if not stream and nx * ny > 2**22:
                raise ValueError("use a cosine surface with --stream for more than 4194304 pairs")
            gs, ts = np.linspace(*self.band, nx), np.linspace(0, 1, ny)
            if stream:
                worst, indices = self.peaks(gs, ts)
                j = int(worst.argmin())
                i = int(indices[j])
                peak = worst[j]
            else:
                values = self.sweep(gs, ts)
                j = int(values.max(axis=1).argmin())
                i = int(values[j].argmax())
                peak = values[j, i]
            result["streamed"] = stream
            result.update(
                frequencies=nx,
                edits=ny,
                pairs=nx * ny,
                sampled_minimax=dict(
                    strength=float(ts[j]), peak_ghz=float(gs[i]), power=float(peak)
                ),
            )
        result["counters"] = meter.read()
        return result


class CosineSurface(PowerSurface):
    """Evaluate a common rectangular Chebyshev expansion of a numerator and denominator."""

    def __init__(self, doc):
        if (
            type(doc) is not dict
            or doc.get("schema") != "lightcone.cosine-surface/1"
            or doc.get("scope") != "uniform compression of the stored reciprocal pencil"
            or len(doc["band_ghz"]) != 2
        ):
            raise ValueError("invalid cosine surface")
        self.band = tuple(float(Q(v)) for v in doc["band_ghz"])
        self.binding = doc["binding"]
        self.grid = doc["grid"]
        f = doc["factors"]
        p, d = np.asarray(f["p"]), np.asarray(f["d"])
        if (
            not 0 < self.band[0] < self.band[1] < np.inf
            or p.ndim != 2
            or d.shape != p.shape
            or not 1 <= p.shape[0] <= 65
            or not 1 <= p.shape[1] <= 129
            or type(f["shift"]) is not int
            or not 0 <= f["shift"] <= 100000
            or any(
                a.dtype.kind not in "iu" or a.min() <= -(2**53) or a.max() >= 2**53 for a in (p, d)
            )
        ):
            raise ValueError("invalid coefficient table")
        self.rank = min(p.shape)
        self.p, self.d = p.astype(float), d.astype(float)
        self.p.flags.writeable = False
        self.d.flags.writeable = False
        self.shape = p.shape

    def sweep(self, ghz, strengths):
        g, t = _points(ghz, self.band), _points(strengths, (0, 1))
        if g.ndim != 1 or t.ndim != 1 or g.size * t.size > 2**22 or max(g.size, t.size) > 65536:
            raise ValueError("use two vectors up to 65,536 samples and 4,194,304 pairs per block")
        ny, nx = self.shape
        x = np.polynomial.chebyshev.chebvander(2 * g - 1, nx - 1)
        y = np.polynomial.chebyshev.chebvander(2 * t - 1, ny - 1)
        if ny <= nx:
            p = y @ (self.p @ x.T)
            d = y @ (self.d @ x.T)
        else:
            p = (y @ self.p) @ x.T
            d = (y @ self.d) @ x.T
        if d.min() <= 0:
            raise ArithmeticError("unresolved Chebyshev denominator")
        p /= d
        if not np.isfinite(p).all() or not np.isfinite(d.max()):
            raise ArithmeticError("unresolved Chebyshev sweep")
        return p

    def power(self, ghz, strength, *, slopes=False):
        g, t = np.broadcast_arrays(_points(ghz, self.band), _points(strength, (0, 1)))
        if g.size > 8192:
            count = (g.size + 8191) // 8192
            parts = [
                self.power(x, y, slopes=slopes)
                for x, y in zip(
                    np.array_split(np.broadcast_to(ghz, g.shape).ravel(), count),
                    np.array_split(np.broadcast_to(strength, g.shape).ravel(), count),
                )
            ]
            if slopes:
                return tuple(np.concatenate(a).reshape(g.shape) for a in zip(*parts))
            return np.concatenate(parts).reshape(g.shape)
        ny, nx = self.shape
        x = np.polynomial.chebyshev.chebvander(2 * g - 1, nx - 1).reshape((*g.shape, nx))
        y = np.polynomial.chebyshev.chebvander(2 * t - 1, ny - 1).reshape((*t.shape, ny))

        def at(a):
            return ((y[..., : a.shape[0]] @ a) * x[..., : a.shape[1]]).sum(axis=-1)

        p, d = at(self.p), at(self.d)
        value = self._ratio(p, d)
        if not slopes:
            return value

        def slope(axis):
            u, v = [at(np.polynomial.chebyshev.chebder(a, axis=axis)) for a in (self.p, self.d)]
            return 2 * (u - value * v) / d

        return value, slope(1) / (self.band[1] - self.band[0]), slope(0)

    def peaks(self, ghz, strengths):
        """Return sampled peak power and first peak column for each strength.

        Python normalizes the frequency and strength axes. Direct C callers
        supply normalized coordinates in [0,1].
        """
        import ctypes as ct

        from .search import library

        g = np.ascontiguousarray(_points(ghz, self.band))
        t = np.ascontiguousarray(_points(strengths, (0.0, 1.0)))
        if np.ndim(ghz) != 1 or np.ndim(strengths) != 1 or max(g.size, t.size) > 1048576:
            raise ValueError("expected frequency and strength vectors with 1..1048576 values")
        lib = library()
        pointer, integer = ct.c_void_p, ct.c_int
        fn = lib.lc_spectral_peaks
        fn.argtypes = [
            integer,
            integer,
            pointer,
            pointer,
            integer,
            pointer,
            integer,
            pointer,
            pointer,
            pointer,
        ]
        fn.restype = integer
        out = np.empty(t.size)
        where = np.empty(t.size, dtype=np.intc)
        if fn(
            *self.shape,
            self.p.ctypes.data,
            self.d.ctypes.data,
            len(g),
            g.ctypes.data,
            len(t),
            t.ctypes.data,
            out.ctypes.data,
            where.ctypes.data,
        ):
            raise ArithmeticError(lib.lc_error().decode())
        return out, where
