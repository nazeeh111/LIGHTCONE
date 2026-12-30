"""Barycentric approximation of a reusable matrix, before switching its edges.

The fit is an entry-scaled set-valued AAA variant. QR reduces the empirical
channel space without changing the Euclidean residuals. A fixed artificial
termination can be applied during fitting, then undone at query time. The
approximant is an experimental proposal, never an error certificate.
"""

from dataclasses import dataclass

import numpy as np
from scipy import linalg as la


def _terminate(M, load):
    """Drive M by u + diag(load) y, with y its output."""
    if load is None:
        return M
    K = np.eye(len(load)) - M * load
    B = np.linalg.solve(K, M)
    if not np.isfinite(B).all() or np.max(abs(K @ B - M)) > 1e-8 * max(np.max(abs(M)), 1e-30):
        raise ArithmeticError("ill-conditioned auxiliary termination")
    return B


def _weights(t, nodes, w):
    exact = np.flatnonzero(t == nodes)
    if len(exact):
        j = int(exact[0])
        a = np.zeros(len(w), complex)
        a[j] = 1
        other = np.arange(len(w)) != j
        slope = np.zeros_like(a)
        if w[j] == 0:
            raise ArithmeticError("defective support node")
        slope[other] = (w[other] / w[j]) / (nodes[j] - nodes[other])
        slope[j] = -sum(slope[other])
        return a, slope
    d = t - nodes
    b = w / d
    z = b.sum()
    if abs(z) <= 1.0e-13 * abs(b).sum():
        raise ArithmeticError("barycentric denominator is unresolved")
    b /= z
    return b, b * ((b / d).sum() - 1 / d)


@dataclass(frozen=True)
class FrequencyModel:
    """Interpolant for a square complex response. Frequencies retain input units."""

    nodes: np.ndarray
    weights: np.ndarray
    coefficients: np.ndarray
    domain: tuple
    load: object

    @classmethod
    def fit(cls, frequencies, operators, supports, feedback=None):
        t = np.asarray(frequencies, dtype=float)
        A = np.asarray(operators, dtype=complex)
        if (
            t.ndim != 1
            or len(t) < 3
            or A.ndim != 3
            or A.shape[0] != len(t)
            or A.shape[1] != A.shape[2]
            or not A.shape[1]
            or not np.isfinite(A).all()
            or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)
            or type(supports) is not int
            or supports < 1
            or supports >= len(t)
        ):
            raise ValueError(
                "expected ordered distinct samples, finite square operators and fewer supports than samples"
            )
        load = None
        if feedback is not None:
            load = np.asarray(feedback, complex).copy()
            if load.shape != (A.shape[-1],) or not np.isfinite(load).all():
                raise ValueError("expected one finite feedback gain per coordinate")
            load.flags.writeable = False
        B = _terminate(A, load)
        a = B.reshape(len(t), -1)
        rms = np.linalg.norm(a, axis=0) / np.sqrt(len(t))
        a = a / np.maximum(max(1.0e-280, 1.0e-10 * rms.max()), rms)
        # Each sample is a row. If a.T=Q R, a=R.T Q.T. Multiplication
        # on the right by Q.T is an isometry even for complex data.
        small = la.qr(a.T, mode="economic", overwrite_a=True)[1].T
        x = (t - t[0]) / (t[-1] - t[0]) * 2.0 - 1.0
        error = la.norm(small - small.mean(0), axis=1)
        subset = []
        for step in range(1, supports + 1):
            subset.append(int(np.argmax(error)))
            j = np.setdiff1d(np.arange(len(t)), subset)
            C = 1.0 / (x[j, None] - x[subset])
            L = C[:, :, None] * (small[j, None, :] - small[subset])
            L = L.transpose(0, 2, 1).reshape(-1, step)
            # Full right basis only when there are fewer equations than unknowns.
            w = la.svd(L, full_matrices=L.shape[0] < step)[2][-1].conj()
            coeff = C * w
            denom = coeff.sum(1)
            if np.any(abs(denom) <= 1.0e-13 * abs(coeff).sum(axis=1)):
                raise ArithmeticError("singular rational fit")
            error[:] = -1
            error[j] = la.norm((coeff / denom[:, None]) @ small[subset] - small[j], axis=1)
            if max(error) < 1.0e-13 * max(1, la.norm(small, axis=1).max()):
                break
        nodes = t[subset].copy()
        basis = B[subset].copy()
        for array in (nodes, w, basis):
            array.flags.writeable = False
        return cls(nodes, w, basis, (float(t[0]), float(t[-1])), load)

    def __call__(self, frequency, derivative=False):
        """Predict an operator and optionally its exact interpolant derivative."""
        if not self.domain[0] <= frequency <= self.domain[1]:
            raise ValueError("frequency outside the fitted band")
        a, da = _weights(frequency, self.nodes, self.weights)
        n = self.coefficients.shape[-1]
        ce = self.coefficients.reshape(len(a), -1)
        B = (a @ ce).reshape(n, n)
        M = _terminate(B, None if self.load is None else -self.load)
        if not np.isfinite(M).all():
            raise ArithmeticError("non-finite interpolation")
        if not derivative:
            return M
        dB = (da @ ce).reshape(n, n)
        if self.load is not None:
            eye = np.eye(n)
            dB = la.solve(eye + B * self.load, dB @ (eye - self.load[:, None] * M))
        if not np.isfinite(dB).all():
            raise ArithmeticError("non-finite frequency derivative")
        return M, dB


def antenna_model(compiled, supports=17, loading=30.0, stride=2):
    """Fit a held-out band. Only the strided frequencies are used in the fit."""
    if type(stride) is not int or stride < 1 or (len(compiled.frequencies) - 1) % stride:
        raise ValueError("stride must include both endpoints")
    if not 0 <= loading <= 1000:
        raise ValueError("invalid artificial load")
    load = None
    if loading:
        load = np.full(len(compiled.controls) + 2, float(loading))
        load[-2:] = [90, 0]
    return FrequencyModel.fit(
        compiled.frequencies[::stride], compiled.matrices[::stride], supports, load
    )


def predicted_reflection(compiled, model, code, frequency, sheet=0.0):
    """Reflection, power and its derivative per GHz for a proposed assignment.

    The derivative includes both the changed current and the frequency model.
    No inference about the true Maxwell derivative follows from this value.
    """
    if type(code) is not int or not 0 <= code < 1 << len(compiled.family.locations):
        raise ValueError("invalid code")
    if not 0 <= sheet <= 100:
        raise ValueError("sheet resistance outside 0..100 ohms per square")
    a = np.flatnonzero(code & compiled.controls)
    M, dM = model(frequency, derivative=True)
    v, dv = M[-2, -2], dM[-2, -2]
    if len(a):
        K = M[np.ix_(a, a)]
        K.ravel()[:: len(a) + 1] -= sheet / 18000
        lu = la.lu_factor(K)
        j = la.lu_solve(lu, -M[a, -2])
        dj = la.lu_solve(lu, -dM[a, -2] - dM[np.ix_(a, a)] @ j)
        v += M[-2, a] @ j
        dv += dM[-2, a] @ j + M[-2, a] @ dj
    dx = compiled.board.box.dx
    zscale = -1 / (4 * dx * compiled.board.box.step[2])
    z, dz = v * zscale, dv * zscale
    s = (z - 50) / (z + 50)
    ds = 100 * dz / (z + 50) ** 2
    if not (np.isfinite(s) and np.isfinite(ds) and z.real > 0):
        raise ArithmeticError("non-passive interpolant")
    return dict(
        status="estimate",
        ghz=float(frequency),
        s11=[float(s.real), float(s.imag)],
        reflection_db=float(20 * np.log10(max(abs(s), np.finfo(float).tiny))),
        power=float(abs(s) ** 2),
        slope_per_ghz=float(2 * (s.conjugate() * ds).real),
    )
