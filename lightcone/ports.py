"""Reusable linear responses, exact implicit sensitivities, and unilateral contacts."""

import warnings
from dataclasses import dataclass

import numpy as np
import scipy.linalg as la
from scipy.optimize import nnls
from scipy.sparse import csc_matrix, issparse
from scipy.sparse.linalg import splu


def _dense(x):
    return x.toarray() if issparse(x) else np.asarray(x)


def _freeze(a):
    a = np.ascontiguousarray(a).copy()
    if not np.isfinite(a).all():
        raise ArithmeticError("nonfinite system data")
    a.flags.writeable = False
    return a


def _factor(A):
    if issparse(A):
        return splu(csc_matrix(A)).solve
    with warnings.catch_warnings():
        warnings.simplefilter("error", la.LinAlgWarning)
        try:
            F = la.lu_factor(A)
        except la.LinAlgWarning as exc:
            raise ArithmeticError("singular base system") from exc
    return lambda b: la.lu_solve(F, b)


@dataclass(frozen=True)
class Response:
    """H=VᵀK⁻¹U and readout P=CK⁻¹U, with their fixed-load offsets z and p."""

    H: np.ndarray
    z: np.ndarray
    P: np.ndarray
    p: np.ndarray

    def __post_init__(self):
        for key in ("H", "z", "P", "p"):
            object.__setattr__(self, key, _freeze(getattr(self, key)))
        n = len(self.z)
        if (
            self.z.shape != (n,)
            or self.H.shape != (n, n)
            or self.P.shape != (len(self.p), n)
            or self.p.ndim != 1
            or n == 0
        ):
            raise ValueError("inconsistent port dimensions")

    def solve(self, change, forcing=0, derivative=False):
        """Return output and port loads for K+U diag(change) Vᵀ. Batched on leading axes."""
        a = np.asarray(change)
        g = np.broadcast_to(forcing, a.shape)
        n = len(self.z)
        if a.ndim < 1 or a.shape[-1] != n or not np.isfinite(a).all() or not np.isfinite(g).all():
            raise ValueError("invalid port edit")
        matrix = np.eye(n) + a[..., None] * self.H
        rhs = g - a * self.z
        try:
            c = np.linalg.solve(matrix, rhs[..., None])[..., 0]
        except np.linalg.LinAlgError as e:
            raise ArithmeticError("unresolved resonance or rank loss") from e
        if not np.isfinite(c).all():
            raise ArithmeticError("nonfinite response")
        y = self.p + c @ self.P.T
        if derivative:
            # For complex data this is the complex analytic Jacobian. Use the
            # real chain rule on the final objective, e.g. 2 Re(conj(y) dy).
            J = -np.linalg.solve(
                matrix.swapaxes(-1, -2), np.broadcast_to(self.P.T, a.shape[:-1] + self.P.T.shape)
            ).swapaxes(-1, -2)
            J *= (self.z + c @ self.H.T)[..., None, :]
            return y, c, J
        return y, c

    def compress(self, tolerance):
        """Trial SVD on the readout only. Return a posteriori norm estimate metadata."""
        if tolerance < 0 or not np.isfinite(tolerance):
            raise ValueError("invalid truncation tolerance")
        U, s, V = la.svd(self.P, full_matrices=False)
        k = int(np.count_nonzero(s > tolerance))
        return Readout(
            _freeze(U[:, :k] * s[:k]), _freeze(V[:k]), self.p, float(s[k]) if k < len(s) else 0.0
        )


@dataclass(frozen=True)
class Readout:
    left: np.ndarray
    right: np.ndarray
    offset: np.ndarray
    discarded: float

    def apply(self, loads):
        c = np.asarray(loads)
        return (
            self.offset + (c @ self.right.T) @ self.left.T,
            self.discarded * np.linalg.norm(c, axis=-1),
        )


class LinearWorld:
    """Compile localized coefficient and forcing changes on a fixed linear system."""

    def __init__(self, K, load, U, C, V=None):
        V = U if V is None else V
        dtype = np.result_type(K.dtype, np.asarray(load).dtype, U.dtype, V.dtype, C.dtype, float)
        self.K = K.astype(dtype, copy=True)
        if issparse(self.K):
            self.K = self.K.tocsc()
            if not np.isfinite(self.K.data).all():
                raise ValueError("nonfinite sparse coefficients")
        else:
            self.K = _freeze(self.K)
        self.b = _freeze(np.asarray(load, dtype=dtype))
        self.U = _freeze(_dense(U).astype(dtype))
        self.V = self.U if V is U else _freeze(_dense(V).astype(dtype))
        self.C = _freeze(np.atleast_2d(_dense(C).astype(dtype)))
        n = self.K.shape[0]
        if (
            self.K.shape != (n, n)
            or self.b.shape != (n,)
            or self.U.ndim != 2
            or self.U.shape[0] != n
            or self.V.shape != self.U.shape
            or self.C.shape[1] != n
            or self.C.ndim != 2
        ):
            raise ValueError("inconsistent world dimensions")
        self._solver = None

    def inverse(self, rhs):
        if self._solver is None:
            self._solver = _factor(self.K)
        return self._solver(rhs)

    def compile(self, batch=32):
        if batch <= 0:
            raise ValueError("positive column batch required")
        z = self.inverse(self.b)
        n = self.U.shape[1]
        H = np.empty((n, n), self.U.dtype)
        P = np.empty((len(self.C), n), self.U.dtype)
        for k in range(0, n, batch):
            sl = slice(k, k + batch)
            panel = self.inverse(self.U[:, sl].copy(order="F"))
            H[:, sl] = self.V.T @ panel
            P[:, sl] = self.C @ panel
        return Response(H, self.V.T @ z, P, self.C @ z)

    def recover(self, coefficients):
        return self.inverse(self.b + self.U @ coefficients)

    def residual(self, x, change, forcing=0):
        rhs = self.b + self.U @ np.broadcast_to(forcing, self.U.shape[1])
        r = self.K @ x + self.U @ (change * (self.V.T @ x)) - rhs
        return float(la.norm(r) / max(la.norm(rhs), 1e-30))

    def fresh(self, change, forcing=0):
        a = np.asarray(change)
        if a.shape != (self.U.shape[1],):
            raise ValueError("expect one edit vector")
        if issparse(self.K):
            delta = csc_matrix(self.U * a) @ csc_matrix(self.V.T)
        else:
            delta = (self.U * a) @ self.V.T
        return _factor(self.K + delta)(self.b + self.U @ np.broadcast_to(forcing, a.shape))

    def evaluate(self, response, change, forcing=0, tolerance=1e-9):
        """Monitor amplification and fall back on a global solve when necessary."""
        a = np.asarray(change)
        matrix = np.eye(len(a)) + a[:, None] * response.H
        route = "reuse"
        gain = float(la.svdvals(matrix)[-1])
        if gain < 1e-7:
            route = "global"
        else:
            _, c = response.solve(a, forcing)
            x = self.recover(c)
            if not self.residual(x, a, forcing) <= tolerance:
                route = "global"
        if route == "global":
            x = self.fresh(a, forcing)
        residual = self.residual(x, a, forcing)
        return dict(
            value=self.C @ x,
            field=x,
            route=route,
            smallest_singular_value=gain,
            residual=residual,
            status="checked" if residual <= tolerance else "unresolved",
        )


def contact(response, gap, active=(), tol=1e-10):
    """Frictionless Signorini contact on compliant linear bodies. Gap positive is open."""
    H = response.H
    a = response.z + np.asarray(gap)
    if (
        a.shape != response.z.shape
        or not np.isfinite(a).all()
        or np.iscomplexobj(a)
        or not np.allclose(H, H.T, rtol=1e-9, atol=1e-12)
    ):
        raise ValueError("expected real reciprocal compliance and finite gaps")
    L = la.cholesky(H, lower=True)
    chosen = set(active)
    if any(i < 0 or i >= len(a) for i in chosen):
        raise ValueError("invalid active set")
    seen = set()
    fallback = False
    for step in range(4 * len(a) + 1):
        ids = tuple(sorted(chosen))
        if ids in seen:
            fallback = True
            break
        seen.add(ids)
        f = np.zeros_like(a)
        indices = list(ids)
        if indices:
            f[indices] = la.solve(H[np.ix_(indices, indices)], -a[indices], assume_a="pos")
        if f.min() < -tol:
            chosen.remove(int(np.argmin(f)))
            continue
        g = a + H @ f
        if g.min() >= -tol:
            break
        chosen.add(int(np.argmin(g)))
    else:
        fallback = True
    if fallback:
        f = nnls(L.T, -la.solve_triangular(L, a, lower=True))[0]
    g = a + H @ f
    error = max(float(-min(f)), float(-min(g)), float(np.max(abs(g * f))))
    if not error <= tol * max(1.0, max(abs(f))):
        raise ArithmeticError("unresolved unilateral contact")
    return dict(
        value=response.p + response.P @ f,
        force=f,
        gap=g,
        active=tuple(map(int, np.flatnonzero(f > tol))),
        fallback=fallback,
        complementarity=error,
        iterations=step + 1,
    )
