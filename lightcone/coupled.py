"""An illustrative radio-frequency contact, thermal conduction and elastic feedback loop.

The loss and expansion model is deliberately separable from the validated
perfect-conductor benchmark. This is a model experiment, not material data.
"""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from .antenna import Board
from .mechanics import _sum_operator
from .ports import LinearWorld


def _chain(n):
    a = np.full(n, 2.0)
    a[[0, -1]] = 1.0
    return sparse.diags([-np.ones(n - 1), a, -np.ones(n - 1)], [-1, 0, 1])


class CoupledContact:
    def __init__(
        self,
        response,
        tiles,
        sheet=0.12,
        conductivity=0.46,
        expansion=17e-6,
        tempco=0.0039,
        gap=2e-6,
    ):
        if min(sheet, conductivity, expansion, gap) <= 0:
            raise ValueError("expected positive contact and substrate parameters")
        board = Board()
        self.board = board
        self.r = response
        self.tiles = tiles.copy()
        self.sheet = sheet
        self.alpha = tempco
        self.gap = gap
        self.active = np.flatnonzero(board.mask(tiles))
        # Six folded x edges on the two feed pads. The x and y mirror orbits
        # each have size four. Each edge's power is deposited on the two
        # adjacent substrate cells in equal parts.
        contact = np.array([32 * x + y for x in (27, 28, 29) for y in (30, 31)])
        idx = np.searchsorted(self.active, contact)
        if not np.array_equal(self.active[idx], contact):
            raise ValueError("feed contacts must be metal")
        self.idx = idx
        G = response["G"]
        p = board.port
        active = self.active
        U = np.zeros((len(active), len(idx)))
        U[idx, np.arange(len(idx))] = 1.0
        A = G[np.ix_(active, active)]
        self.electrical = LinearWorld(
            A, -(G[active] @ p), U, np.vstack((p @ G[:, active], response["L"][active]))
        )
        self.fixed = np.array([p @ G @ p, response["L"] @ p])
        self.rf = self.electrical.compile()

        # Finite-volume slab with a fixed-temperature base, insulated sides
        # and top, one steady source distribution for each folded contact.
        n, nz = 63, 5
        h = board.box.dx
        self.h = h
        self.dz = h / 3
        self.height = height = 25 * self.dz
        dz = height / nz
        L = _chain(n)
        Z = _chain(nz).tolil()
        Z[0, 0] += 2.0  # half cell to the ground plane
        self.K = _sum_operator(
            [
                L * (conductivity * dz),
                L * (conductivity * dz),
                Z.tocsc() * (conductivity * h * h / dz),
            ]
        )
        self.sink = 2 * conductivity * h * h / dz
        Q = np.zeros((n, n, nz, len(idx)))
        for k, e in enumerate(contact):
            x, y = divmod(e, 32)
            for i in (x, n - 1 - x):
                for j in (y, n - y):
                    Q[i, j - 1 : j + 1, -1, k] += 0.125
        self.Q = Q.reshape(-1, len(idx))
        if not np.all(self.Q.sum(axis=0) == 1.0):
            raise ArithmeticError("contact-to-slab transfer must conserve power")
        self.T = splu(self.K).solve(self.Q)
        self.temperature = self.Q.T @ self.T
        # Discrete elastic foundation. Unit vertical springs prefer the free
        # thermal expansion, in-plane coupling penalizes displacement gradients.
        self.free = expansion * height * self.T.reshape(n * n, nz, -1).mean(axis=1)
        self.S = sparse.eye(n * n, format="csc") + _sum_operator([L * 2.0, L * 2.0])
        self.U = splu(self.S).solve(self.free)
        self.deflection = Q[:, :, -1, :].reshape(n * n, -1).T @ self.U

    def _feedback(self, R, peak_ampere, mechanical=True):
        y, c = self.rf.solve(-self.dz * R)
        dens = self.rf.z + self.rf.H @ c
        power = 0.5 * R * abs(dens * peak_ampere / (2 * self.h)) ** 2 * self.h**2
        temp = self.temperature @ power
        u = self.deflection @ power
        # A strain-sensitive contact increases sheet resistance on opening.
        if np.max(abs(u / self.gap)) > 1 or np.max(temp) > 150:
            raise ArithmeticError("outside the illustrative constitutive range")
        factor = np.exp(u / self.gap) if mechanical else 1.0
        return self.sheet * (1 + self.alpha * temp) * factor, power, temp, u, y + self.fixed, c

    def solve(self, peak_ampere, mechanical=True, tolerance=1e-10, verify=False):
        if not 0 <= peak_ampere <= 1 or not 0 < tolerance < 1:
            raise ValueError("expected a bounded drive and tolerance")
        R = np.full(len(self.idx), self.sheet)
        for iteration in range(120):
            new, P, T, u, out, c = self._feedback(R, peak_ampere, mechanical)
            diff = np.max(abs(new - R))
            if diff < tolerance:
                break
            R = 0.5 * (R + new)
        else:
            raise ArithmeticError("coupled equilibrium unresolved")
        z = -out[0] / (4 * self.dz)
        s = (z - 50) / (z + 50)
        info = dict(
            peak_A=float(peak_ampere),
            iterations=iteration + 1,
            resistance_residual_ohm=float(diff),
            contact_W=float(P.sum()),
            folded_power_W=P.tolist(),
            max_temperature_rise_K=float(T.max()),
            max_displacement_nm=float(u.max() * 1e9),
            max_sheet_ohm=float(R.max()),
            reflection_db=float(20 * np.log10(abs(s))),
            s11=[float(s.real), float(s.imag)],
            impedance_ohm=[float(z.real), float(z.imag)],
        )
        if verify:
            j = self.electrical.fresh(-self.dz * R)
            temp = self.T @ P
            displ = self.U @ P
            original = self.fixed + self.electrical.C @ j
            tests = dict(
                electrical=self.electrical.residual(j, -self.dz * R),
                measurement=float(np.max(abs((original - out) / original))),
                thermal=float(
                    np.linalg.norm(self.K @ temp - self.Q @ P)
                    / max(1e-24, np.linalg.norm(self.Q @ P))
                ),
                force=float(
                    np.linalg.norm(self.S @ displ - self.free @ P)
                    / max(1e-24, np.linalg.norm(self.free @ P))
                ),
                heat_balance=float(
                    abs(self.sink * temp[::5].sum() - P.sum()) / max(P.sum(), 1e-24)
                ),
            )
            if not all(0 <= v <= 1e-7 for v in tests.values()):
                raise ArithmeticError(f"unresolved coupled checks {tests}")
            info["checks"] = tests
            info["temperature_slice_K"] = temp.reshape(63, 63, 5)[:, :, -1].T.tolist()
            info["displacement_nm"] = (displ.reshape(63, 63).T * 1e9).tolist()
        return info
