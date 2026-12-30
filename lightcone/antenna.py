"""Mirror-symmetric tiled sheet experiments and independent fresh solves."""

from pathlib import Path

import numpy as np
from scipy import linalg as la

from .box import C0, ETA0, Box, faces, outer

FREQUENCIES = (25.0, 27.5, 30.0, 32.5, 35.0)
SEED = -514213645


class Board:
    """Full Boolean tile array in (row y, column x) order. Physical y points up."""

    def __init__(self, box=Box()):
        n = box.cells[0]
        if (
            box.cells[1] != n
            or n % 3
            or n < 9
            or box.parity != (-1, 1, 0)
            or box.step[0] != 1.0
            or box.step[1] != 1.0
        ):
            raise ValueError("requires a square 3x3 tile array with x-port symmetry")
        self.box = box
        self.n = n // 3
        self.mid = self.n // 2
        self.top = list(faces(box))[:2]
        x, y, _ = self.top[0].indices
        center = n // 2
        self.port = np.zeros(self.top[-1].span.stop)
        mask = (abs(x[:, None] - center) <= 1) & (
            (y[None, :] == center) | (y[None, :] == center + 1)
        )
        self.port[self.top[0].span] = outer(self.top[0].weights).ravel() * mask.ravel()
        if abs(self.port @ self.port - 6) > 1e-12:
            raise ArithmeticError("port projection failed")

    def initial(self):
        a = np.zeros((self.n, self.n), bool)
        a[self.mid, [self.mid - 1, self.mid + 1]] = True
        return a

    def read(self, path):
        return self.parse(Path(path).read_text().strip().splitlines())

    def parse(self, rows):
        if len(rows) != self.n or any(len(x) != self.n or set(x) - set("x.") for x in rows):
            raise ValueError("expected a complete map of x and . tiles")
        a = np.array([[ch == "x" for ch in row] for row in rows[::-1]])
        self.validate(a)
        return a

    def validate(self, tiles):
        m = self.mid
        if (
            tiles.shape != (self.n, self.n)
            or tiles.dtype != bool
            or tiles[m, m]
            or not tiles[m, m - 1]
            or not np.array_equal(tiles, tiles[::-1])
            or not np.array_equal(tiles, tiles[:, ::-1])
        ):
            raise ValueError("map breaks the port constraint or reflection symmetry")

    def rows(self, tiles):
        self.validate(tiles)
        return ["".join("x" if b else "." for b in row) for row in tiles[::-1]]

    def flip(self, tiles, x, y):
        if type(x) is not int or type(y) is not int or not (0 <= x < self.n and 0 <= y < self.n):
            raise ValueError("integer tile coordinates outside board")
        a = tiles.copy()
        a[np.ix_([y, self.n - 1 - y], [x, self.n - 1 - x])] = not a[y, x]
        self.validate(a)
        return a

    def mask(self, tiles):
        self.validate(tiles)
        cells = tiles.T.repeat(3, 0).repeat(3, 1)
        out = []
        for f in self.top:
            axis = 1 - f.component
            a = np.pad(cells, [(0, 0) if i != axis else (1, 1) for i in range(2)])
            full = np.take(a, range(a.shape[axis] - 1), axis) | np.take(
                a, range(1, a.shape[axis]), axis
            )
            out.append(full[np.ix_(*f.indices[:2])].ravel())
        return np.concatenate(out)

    def metrics(self, ghz, voltage, far):
        dx = self.box.dx
        current = 2 * dx**2 * self.box.step[2]
        V = -voltage * 0.5 * dx
        Z = V / current
        s = (Z - 50) / (Z + 50)
        pin = 0.5 * current * V.real
        if not (np.isfinite(s) and np.isfinite(far) and pin > 0):
            raise ArithmeticError("non-passive or non-finite antenna response")
        k = 2 * np.pi * ghz * 1e9 / C0
        D = k * k * abs(far) ** 2 / (8 * np.pi * ETA0 * pin)
        return dict(
            ghz=float(ghz),
            impedance_ohm=[float(Z.real), float(Z.imag)],
            s11=[float(s.real), float(s.imag)],
            reflection_db=float(20 * np.log10(abs(s))),
            directivity=float(D),
            objective=float(200 * abs(s) ** 2 + (15 - D) ** 2),
        )

    def solve(self, r, tiles):
        """Constrain conductor edges to zero electric field by induced currents."""
        ids = np.flatnonzero(self.mask(tiles))
        G = r["G"]
        j = self.port.astype(complex)
        j[ids] = -la.solve(G[np.ix_(ids, ids)], G[ids] @ j, assume_a="gen")
        e = G @ j
        return self.metrics(r["ghz"], self.port @ e, r["L"] @ j), j, e
