"""Small reproducible mechanics domains for the shared port compiler."""

import numpy as np
from scipy import sparse

from .ports import LinearWorld


def _sum_operator(axes):
    out = 0
    for i, op in enumerate(axes):
        term = sparse.csr_matrix([[1.0]])
        for j, axis in enumerate(axes):
            term = sparse.kron(term, op if i == j else sparse.eye(axis.shape[0]), format="csr")
        out = out + term
    return out.tocsc()


def stokes(shape=(12, 9, 7), count=12):
    """Closed cavity, unit grid, steady incompressible Stokes, local Darcy drag.

    Face velocities and cell pressures on a MAC grid, viscosity 1. The
    tangential ghost is odd across each wall. One pressure fixes the gauge.
    """
    if len(shape) != 3 or min(shape) < 4 or count <= 0:
        raise ValueError("a three-dimensional cavity with at least 4 cells per side is required")
    fields = []
    cells = np.arange(np.prod(shape)).reshape(shape)
    divergences = []
    velocity = []
    for i in range(3):
        dims = list(shape)
        dims[i] -= 1
        v = np.arange(np.prod(dims)).reshape(dims) + sum(A.shape[0] for A in velocity)
        fields.append(v)
        axes = []
        for j, n in enumerate(dims):
            diag = np.full(n, 2.0)
            if j != i:
                diag[[0, -1]] = 3.0
            axes.append(sparse.diags([-np.ones(n - 1), diag, -np.ones(n - 1)], [-1, 0, 1]))
        velocity.append(_sum_operator(axes))
        lower = cells.take(range(shape[i] - 1), axis=i).ravel()
        h = cells.take(range(1, shape[i]), axis=i).ravel()
        idx = np.arange(v.size)
        divergences.append(
            sparse.coo_matrix(
                (np.r_[np.ones(v.size), -np.ones(v.size)], (np.r_[lower, h], np.r_[idx, idx])),
                shape=(cells.size, v.size),
            )
        )
    L = sparse.block_diag(velocity, format="csc")
    D = sparse.hstack(divergences, format="csr")
    K = sparse.bmat([[L, D[:-1].T], [D[:-1], None]], format="csc")
    nx, ny, nz = shape
    rhs = np.zeros(K.shape[0])
    rhs[fields[0][:, ny - 2, :]] = 1.0
    slots = fields[0][nx // 2, ny // 2 :, :].ravel()
    if count > len(slots):
        raise ValueError("too many drag locations")
    chosen = slots[np.linspace(0, len(slots) - 1, count, dtype=int)]
    U = np.zeros((len(rhs), count))
    U[chosen, np.arange(count)] = 1.0
    C = np.zeros((3, len(rhs)))
    C[0, fields[0][nx // 2, ny - 2, :]] = 1 / nz
    C[1, fields[1][nx - 2, ny // 2, :]] = 1 / nz
    C[2, L.shape[0] + cells[nx - 2, ny - 2, nz // 2]] = 1.0
    return LinearWorld(K, rhs, U, C), D


def truss(shape=(13, 5, 5), count=16, contact_face=False):
    """Clamped 3D cubic lattice of central-force bars with bracing.

    Coordinates, lengths, axial rigidity and forces are nondimensional.
    Adjacent lattice points at distance 1, sqrt(2) or sqrt(3) share a bar.
    """
    if len(shape) != 3 or min(shape) < 2 or count <= 0:
        raise ValueError("invalid truss")
    xyz = np.indices(shape).reshape(3, -1).T
    nodes = np.arange(len(xyz)).reshape(shape)
    rows = []
    cols = []
    vals = []
    stiffness = []
    centers = []
    for offset in np.ndindex((3, 3, 3)):
        d = np.asarray(offset) - 1
        if tuple(d) <= (0, 0, 0):
            continue
        length = np.linalg.norm(d)
        a = nodes[tuple(slice(max(0, -u), n - max(0, u)) for u, n in zip(d, shape))].ravel()
        b = nodes[tuple(slice(max(0, u), n - max(0, -u)) for u, n in zip(d, shape))].ravel()
        idx = np.arange(len(a)) + len(stiffness)
        for i in range(3):
            if d[i]:
                rows.extend([idx, idx])
                cols.extend([3 * a + i, 3 * b + i])
                vals.extend([np.full(len(a), -d[i] / length), np.full(len(a), d[i] / length)])
        stiffness.extend([1 / length] * len(a))
        centers.extend((xyz[a] + xyz[b]) / 2)
    B = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(stiffness), 3 * len(xyz)),
    ).tocsc()
    fixed = 3 * shape[1] * shape[2]
    B = B[:, fixed:]
    K = (B.T @ sparse.diags(stiffness) @ B).tocsc()
    tip = nodes[-1].ravel() * 3 + 2 - fixed
    b = np.zeros(K.shape[0])
    C = np.zeros((3, len(b)))
    C[0, tip] = 1 / len(tip)
    C[1, tip[0]] = 1
    C[2, tip[-1] - 2] = 1
    if contact_face:
        U = np.zeros((len(b), len(tip)))
        U[tip - 2, np.arange(len(tip))] = 1.0
        C[1, tip[0]] = 0.0
        C[1, tip - 2] = 1 / len(tip)
    else:
        b[tip] = -1 / len(tip)
        candidates = np.flatnonzero(
            (np.asarray(centers)[:, 2] >= shape[2] - 1.5) & (np.asarray(centers)[:, 0] > 0.1)
        )
        if count > len(candidates):
            raise ValueError("too many design bars")
        idx = candidates[np.linspace(0, len(candidates) - 1, count, dtype=int)]
        U = B[idx].T
    return LinearWorld(K, b, U, C)
