"""Recover all three physical electric-field components from surface sources."""

import numpy as np

from .box import EPS0, MU0, XYZ, momenta, outer, tensor


def lift(compiler, ghz, q):
    """Return unpadded Yee arrays, excluding exterior tangential boundary zeros."""
    box = compiler.box
    k2 = (2 * np.pi * ghz * 1e9 * box.dx) ** 2 * EPS0 * MU0

    def project(axes, samples, magnetic):
        table = [np.zeros(tuple(len(a.p) for a in axes), complex) for _ in XYZ]
        for f in compiler.faces:
            c, m = f.traces(axes, box, magnetic)
            table[c] += tensor(
                [a.T for a in m],
                samples[f.span].reshape(f.shape),
                sorted(XYZ, key=lambda i: len(axes[i].p) / f.shape[i]),
            )
        return table

    def reconstruct(axes, comp, field):
        mats = []
        for i, axis in enumerate(axes):
            edge = int(i == comp)
            lengths = axis.lengths[edge]
            stretch = lengths / np.diff(axis.points[0]) if edge else 1.0
            mats.append(axis.basis[edge] * (stretch / np.sqrt(lengths / box.step[i]))[:, None])
        return tensor(mats, field)

    P = momenta(compiler.air)
    b = project(compiler.air, q, False)
    long = sum(p * f for p, f in zip(P, b)) / k2
    den = sum(p * p for p in P) - k2
    field = [reconstruct(compiler.air, i, (b[i] - P[i] * long) / den) for i in XYZ]
    # Pull the boundary values back into the cavity and replace the interior.
    surface = np.empty(compiler.size, complex)
    for f in compiler.faces:
        ix = np.ix_(*(x + p for x, p in zip(f.indices, box.padding)))
        surface[f.span] = (field[f.component][ix] * outer(f.weights)).ravel()
    P = momenta(compiler.cavity)
    H = project(compiler.cavity, surface, True)
    den = sum(p * p for p in P) - k2 * box.eps
    for i in XYZ:
        j, other_axis = (i + 1) % 3, (i + 2) % 3
        interior = reconstruct(
            compiler.cavity, i, (P[j] * H[other_axis] - P[other_axis] * H[j]) / den
        )
        sub = tuple(slice(None) if i == a else slice(1, -1) for a in XYZ)
        region = tuple(
            slice(p, p + n) if i == a else slice(p + 1, p + n)
            for a, (p, n) in enumerate(zip(box.padding, box.cells))
        )
        field[i][region] = interior[sub]
        field[i] = field[i][sub].copy()
    return field


def currents(compiler, j):
    """Expand a folded top-plane source into physical grid indices."""
    from itertools import product

    box = compiler.box
    jobs = []
    for f in compiler.faces[:2]:
        values = j[f.span].reshape(f.shape) / outer(f.weights)
        for ijk in np.argwhere(values != 0):
            choices = []
            for a, index in enumerate(ijk):
                x = int(f.indices[a][index])
                y = box.cells[a] - int(f.component == a) - x
                p = box.parity[a] * (-1 if f.component == a else 1)
                options = [(x + box.padding[a], 1)]
                if x != y and p:
                    options.append((y + box.padding[a], p))
                choices.append(options)
            for mirror in product(*choices):
                coord, sign = zip(*mirror)
                jobs.append(((f.component, *coord), values[tuple(ijk)] * np.prod(sign)))
    return jobs
