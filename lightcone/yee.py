"""Field proposals for arbitrary excitations of a mirror-reduced Yee box.

Keep the surface currents as explicit unknowns so the same independent
residual check covers both the dielectric and conducting constraints.
The proposal tolerances never decide whether an output is accepted.
"""

from dataclasses import dataclass

import numpy as np
from scipy import linalg as la
from scipy.sparse.linalg import LinearOperator, gmres

from .volume import VolumeSolver, _Lines, _zapply


@dataclass
class Trial:
    values: np.ndarray
    iterations: int
    estimated_relative: float


class DrivenBox:
    """Augmented, complex-symmetric field and current system in normalized units."""

    def __init__(self, op: VolumeSolver):
        if not isinstance(op, VolumeSolver):
            raise ValueError("expected a VolumeSolver")
        self.op = op
        x, y, n = op.box.shape
        self.shapes = [(n - 1, x // 2 + 1, y // 2), (n - 1, x // 2, y // 2), (n, x // 2, y // 2)]
        self.counts = np.cumsum([np.prod(shape) for shape in self.shapes])
        self.size = int(self.counts[-1] + len(op.metal))

        # Restrict the orthogonal parity bases to their independent coordinates.
        def restrict(matrix, length):
            a = matrix[:length].copy() * np.sqrt(2.0)
            if len(matrix) == 2 * length - 1:
                a[-1] = matrix[length - 1]
            return a

        self.transforms = [
            (restrict(X, shape[1]), restrict(Y, shape[2]))
            for (X, Y), shape in zip(op.full, self.shapes, strict=True)
        ]
        self.slices = [
            (
                op.slices[j == 2],
                slice(op.box.padding[0] - int(j != 0), op.box.padding[0] - int(j != 0) + shape[1]),
                slice(op.box.padding[1] - int(j != 1), op.box.padding[1] - int(j != 1) + shape[2]),
            )
            for j, shape in enumerate(op.shapes)
        ]
        box = op.box
        self.zscale = -box.dx * box.step[0] * op.scale / (4 * box.dx**2 * box.step[1] * box.step[2])

    def unpack(self, v):
        parts = np.split(v, self.counts)
        return [a.reshape(shape) for a, shape in zip(parts[:3], self.shapes, strict=True)], parts[
            -1
        ]

    def port(self):
        v = np.zeros(self.size, complex)
        a, _ = self.unpack(v)
        local = [f[r] for f, r in zip(a, self.slices, strict=True)]
        for arr, p in zip(local, self.op._planes(np.r_[np.zeros(self.op.N), self.op.port])):
            arr[-1] = p[1]
        return v

    def _air(self, source):
        """Invert the empty stretched box on an arbitrary volume source."""
        op = self.op
        px, py = op.p
        x, y, z = (X.T @ f @ Y for f, (X, Y) in zip(source, self.transforms, strict=True))
        zero, one = [_Lines(M, op.shift, 0, len(M)) for M in op.regular]
        psi = zero.solve(px * x + py * y + _zapply(op.D.T, z)) / op.k2
        modal = [
            zero.solve(x) - px * psi,
            zero.solve(y) - py * psi,
            one.solve(z) - _zapply(op.D, psi),
        ]
        return [X @ a @ Y.T for a, (X, Y) in zip(modal, self.transforms, strict=True)]

    def _local(self, a):
        op = self.op
        modal = op._air(op._project(a))
        return op._flatten([X @ f @ Y.T for (X, Y), f in zip(op.bases, modal, strict=True)])

    def _current(self, field, target):
        op = self.op
        j = np.zeros(2 * op.N, complex)
        if op.factor is not None:
            traces = [a[[0, -1]].reshape(2, -1) for a in op._unpack(field)[:2]]
            f = np.concatenate(traces, axis=1).ravel()
            j[op.metal] = la.lu_solve(op.factor, -f[op.metal] - target, check_finite=False)
        return j

    def _add(self, a, j):
        for f, h in zip(a, self.op._planes(j)):
            f[0] += h[0]
            f[-1] += h[-1]

    def solve(self, cells, source, *, tol=1e-10, restart=80, cycles=8):
        """Propose x, j in (C^t C - k^2 eps)x - P j = b, -P^t x + D j = h."""
        op = self.op
        if not 0 < tol < 1 or not 1 <= restart <= 150 or not 1 <= cycles <= 32:
            raise ValueError("invalid iteration budget")
        source = np.asarray(source, dtype=complex)
        if source.shape != (self.size,) or not np.isfinite(source).all():
            raise ValueError("expected a finite full source")
        rho = op.k2 * op.contrast(cells)
        drive, target = self.unpack(source)
        incident = self._air(drive)
        first = op._flatten([e[s] for e, s in zip(incident, self.slices, strict=True)])
        response = [np.zeros(s, complex) for s in op.shapes]
        self._add(response, self._current(first, target))
        rhs = first + self._local(response)

        def action(v):
            return v - op._constrained(op._unpack(rho * v))

        A = LinearOperator((op.size, op.size), matvec=action, dtype=complex)
        history = []
        x, status = gmres(
            A,
            rhs,
            rtol=tol,
            atol=0.0,
            restart=restart,
            maxiter=cycles,
            callback=history.append,
            callback_type="pr_norm",
        )
        if status < 0 or not np.isfinite(x).all():
            raise ArithmeticError("invalid polarization proposal")
        polarization = op._unpack(rho * x)
        j = self._current(first + self._local(polarization), target)
        self._add(polarization, j)
        lift = op._air(op._project(polarization), True)
        for e, (X, Y), a in zip(incident, self.transforms, lift, strict=True):
            e += X @ a @ Y.T
        return Trial(
            op._flatten([*incident, j[op.metal]]),
            len(history),
            float(history[-1]) if history else 0.0,
        )
