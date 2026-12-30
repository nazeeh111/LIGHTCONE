"""Break a mirror without assembling the 8,064 by 8,064 full Green matrix."""

from dataclasses import replace

import numpy as np
from scipy import linalg as la
from scipy import sparse

from .antenna import Board
from .box import Box, faces, outer
from .check_maxwell import check
from .compile import Archive, SplitCompiler
from .lift import lift

SECTORS = ((-1, 1, 0), (-1, -1, 0), (1, 1, 0))


def prepare(path, ghz, log=None, retain=True):
    """Three tensors cover four lateral sectors via x/y permutation."""
    return [Archive(path, replace(Box(), parity=p)).build(ghz, retain, log) for p in SECTORS]


def expansion(box):
    """Map one normalized parity sector into physical tangential components."""
    n = box.cells[0]
    records = list(faces(box))[:2]
    rows = []
    cols = []
    weights = []
    for f in records:
        c = f.component
        p = box.parity[0] * (-1 if not c else 1)
        q = box.parity[1] * (-1 if c else 1)
        norm = outer(f.weights)
        for i, x in enumerate(f.indices[0]):
            for j, y in enumerate(f.indices[1]):
                idx = f.span.start + i * f.shape[1] + j
                xx = n - int(not c) - x
                yy = n - c - y
                for u, a in [(x, 1), (xx, p)] if x != xx else [(x, 1)]:
                    for v, b in [(y, 1), (yy, q)] if y != yy else [(y, 1)]:
                        rows.append(c * n * (n + 1) + u * (n + 1 - c) + v)
                        cols.append(idx)
                        weights.append(a * b / norm[i, j, 0])
    return sparse.csr_matrix(
        (weights, (rows, cols)), shape=(2 * n * (n + 1), records[-1].span.stop)
    )


def exchange(n):
    a = np.arange(n * (n + 1)).reshape(n, n + 1)
    b = np.arange(n * (n + 1), 2 * n * (n + 1)).reshape(n + 1, n)
    return np.r_[b.T.ravel(), a.T.ravel()]


def support(tiles):
    if (
        tiles.shape != (21, 21)
        or tiles.dtype != bool
        or tiles[10, 10]
        or not tiles[10, 9]
        or not tiles[10, 11]
    ):
        raise ValueError("expected a 21x21 layout with the original port")
    cells = tiles.T.repeat(3, axis=0).repeat(3, axis=1)
    x = np.pad(cells, ((0, 0), (1, 1)))
    y = np.pad(cells, ((1, 1), (0, 0)))
    return np.r_[(x[:, 1:] | x[:, :-1]).ravel(), (y[1:] | y[:-1]).ravel()]


def drive():
    p = np.zeros(8064)
    for x in range(30, 33):
        for y in (31, 32):
            p[64 * x + y] = 1
    return p


class SharedBoard:
    """A symmetric reference conductor with independently editable physical tiles."""

    def __init__(self, archive, ghz, reference):
        self.ghz = ghz
        self.board = Board()
        self.board.validate(reference)
        self.reference = reference.copy()
        self.mask = support(reference)
        self.p = drive()
        self.sectors = []
        for parity in SECTORS:
            box = replace(Box(), parity=parity)
            r = Archive(archive, box).response(ghz, lifting=True)
            G = r["G"]
            P = expansion(box)
            J = P[exchange(63)] if parity == SECTORS[0] else None
            for invert, W in [(False, P), (True, J)]:
                if W is None:
                    continue
                ids = np.flatnonzero(abs(W).T @ self.mask.astype(float))
                lu = la.lu_factor(G[np.ix_(ids, ids)])
                self.sectors.append((box, r, W, invert, ids, lu))
        if sum(s[2].shape[1] for s in self.sectors) != len(self.mask):
            raise ArithmeticError("incomplete parity decomposition")

    def _assemble(self, tiles):
        target = support(tiles)
        changes = np.flatnonzero(self.mask ^ target)
        k = len(changes)
        if k > 512:
            return self._global(tiles), k, "global"
        added = ~self.mask[changes]
        M = np.zeros((k, k + 1), complex)
        maps = []
        for box, r, P, swap, active, lu in self.sectors:
            G = r["G"]
            drive = P.T @ self.p
            delta = P[changes].T.toarray()
            z = np.column_stack((drive, delta * added)).astype(complex)
            used = np.flatnonzero(np.any(z != 0, axis=1))
            rhs = G[np.ix_(active, used)] @ z[used]
            rhs[:, 1:] += delta[active] * (~added)
            z[active] = -la.lu_solve(lu, rhs)
            exposed = np.flatnonzero(np.any(delta != 0, axis=1))
            m = delta.T @ z
            m[added] = delta[np.ix_(exposed, added)].T @ (G[exposed] @ z)
            M += m
            maps.append(z)
        if k and np.linalg.cond(M[:, 1:]) > 1e11:
            return self._global(tiles), k, "global"
        solution = la.solve(M[:, 1:], -M[:, 0]) if k else np.empty(0)
        return [z @ np.r_[1.0, solution] for z in maps], k, "local"

    def _global(self, tiles):
        j = self.fresh(tiles, return_currents=True)
        return [W.T @ j for _, _, W, _, _, _ in self.sectors]

    def solve(self, tiles, verify=False):
        js, k, route = self._assemble(tiles)
        total = np.zeros(8064, complex)
        etop = np.zeros_like(total)
        far = np.zeros(2, complex)
        E = None
        energies = []
        for j, (box, r, P, swapped, _, _) in zip(js, self.sectors):
            total += P @ j
            etop += P @ (r["G"] @ j)
            energies.append(float(la.norm(j)))
            if box.parity == SECTORS[0]:
                far[int(swapped)] = (-1 if swapped else 1) * (r["L"] @ j)
            if verify:
                split = SplitCompiler(box)
                field = lift(split.full, self.ghz, split.sources(r["lift"], j))
                if swapped:
                    field = [field[i].swapaxes(0, 1) for i in (1, 0, 2)]
                if E is None:
                    E = field
                else:
                    for a, b in zip(E, field):
                        a += b
        active = support(tiles)
        error = float(np.max(abs(total[~active] - self.p[~active])))
        if error > 1e-7:
            raise ArithmeticError("spurious currents on released edges")
        report = dict(
            route=route,
            changed_edges=k,
            sector_current_norms=energies,
            free_current_error=error,
            relative_metal_field=float(np.max(abs(etop[active])) / abs(self.p @ etop)),
            measurements=self.board.metrics(self.ghz, self.p @ etop, la.norm(far)),
            cross_fraction=float(abs(far[1]) ** 2 / np.sum(abs(far) ** 2)),
        )
        if report["relative_metal_field"] > 1e-7:
            raise ArithmeticError("metal boundary failed")
        if verify:
            jobs = []
            for idx in np.flatnonzero(active | (self.p != 0)):
                c, z = divmod(int(idx), 4032)
                x, y = divmod(z, 64 - c)
                jobs.append(((c, x + 24, y + 24, 63), total[idx]))
            checks = check(Box(), self.ghz, E, jobs, True)
            F = checks.pop("far")
            checks.update(far_relative=float(la.norm(far - F) / la.norm(F)))
            if not all(0 <= v < 1e-7 for v in checks.values()):
                raise ArithmeticError(checks)
            report["checks"] = checks
        return report

    def fresh(self, tiles, return_currents=False):
        """Independent, expensive reference for the physical active submatrix."""
        ids = np.flatnonzero(support(tiles) | (self.p != 0))
        mask = self.p[ids] == 0
        G = np.zeros((len(ids), len(ids)), complex)
        L = np.zeros((2, len(ids)), complex)
        for box, r, P, swapped, _, _ in self.sectors:
            small = P[ids]
            G += small @ (r["G"] @ small.T)
            if box.parity == SECTORS[0]:
                L[int(swapped)] = (-1 if swapped else 1) * (small @ r["L"])
        j = self.p[ids].astype(complex)
        j[mask] = -la.solve(G[np.ix_(mask, mask)], G[mask] @ j)
        if return_currents:
            out = np.zeros_like(self.p, dtype=complex)
            out[ids] = j
            return out
        return self.board.metrics(self.ghz, self.p[ids] @ G @ j, la.norm(L @ j))
