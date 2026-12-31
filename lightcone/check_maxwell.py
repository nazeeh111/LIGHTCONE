"""Independent real-space checks. No modal basis, surface matrix or LU is used."""

import numpy as np
from scipy import sparse
from scipy.integrate import simpson
from scipy.interpolate import RegularGridInterpolator

DIMS = range(3)
MU = 1.25663706127e-6
EPS = 8.8541878188e-12
ETA = 376.7303134118051


def grid(box):
    coords, steps, stretch = [], [], []
    for n, m, h in zip(box.shape, box.cells, box.step):
        ds = [h]
        for j in range(1, n // 2 + 1):
            ds.append(min(max(3.0, h), ds[-1] * (1.2 if j > (m + 3) // 2 else 1)))
        widths = np.array(ds[:0:-1] + ds)
        x = np.r_[0, widths.cumsum()]
        x -= x[-1] / 2
        coords.append([x[1:-1], (x[1:] + x[:-1]) / 2])
        steps.append([(widths[1:] + widths[:-1]) / 2, widths])

        def damping(t, n=n):
            z = np.ones_like(t, dtype=complex)
            if box.pml:
                d = np.minimum(t, n - t)
                active = d < box.pml
                z[active] -= 100j * ((box.pml - d[active]) / box.pml) ** 3.5
            return z

        stretch.append([damping(np.arange(1, n)), damping(np.arange(n) + 0.5)])
    return coords, steps, stretch


def vec(x, i):
    return x.reshape(tuple(-1 if j == i else 1 for j in DIMS))


def material(box, coords, stretch, i, mag=False):
    j, k = (i + 1) % 3, (i + 2) % 3
    m = int(mag)
    factor = vec(stretch[j][m], j) * vec(stretch[k][m], k) / vec(stretch[i][1 - m], i)
    if mag:
        return factor
    fill = 1.0
    for a in DIMS:
        x = coords[a][int(a == i)]
        inside = (
            sum(
                (
                    abs(x + s * box.step[a] / 3) <= 0.5 * box.cells[a] * box.step[a] + 1e-8 / box.dx
                ).astype(float)
                for s in (-1, 1)
            )
            * 0.5
        )
        fill = fill * vec(inside, a)
    er = 1.0 + (box.eps - 1) * fill
    if box.ground and i < 2:
        p = box.padding
        er[
            tuple(
                slice(p[a] - int(a != i), p[a] + box.cells[a]) if a != 2 else p[a] - 1 for a in DIMS
            )
        ] = 1.0
        er = er.astype(complex)
        er[
            tuple(
                slice(p[a] - int(a != i), p[a] + box.cells[a]) if a != 2 else p[a] - 1 for a in DIMS
            )
        ] -= 1j * 1e12
    return er * factor


def curl(fields, steps, mag=False):
    def diff(a, d):
        if not mag:
            a = np.pad(a, [(1, 1) if j == d else (0, 0) for j in DIMS])
        return np.diff(a, axis=d) / vec(steps[d][int(not mag)], d)

    return [
        diff(fields[(i + 2) % 3], (i + 1) % 3) - diff(fields[(i + 1) % 3], (i + 2) % 3)
        for i in DIMS
    ]


def rhs_field(box, jobs):
    shape = box.shape
    rhs = [np.zeros(tuple(n - int(i != d) for d, n in enumerate(shape)), complex) for i in DIMS]
    for (c, x, y, z), val in jobs:
        rhs[c][x - int(c != 0), y - int(c != 1), z - int(c != 2)] += val
    return rhs


def _cell_correction(box, i, er, cell_eps):
    """Scatter the four adjacent cell contributions to every physical edge."""
    if cell_eps is None:
        return er
    if (
        cell_eps.shape != box.cells
        or cell_eps.dtype.kind not in "fiu"
        or not np.isfinite(cell_eps).all()
        or cell_eps.min() <= 0
    ):
        raise ValueError("expected one positive permittivity per cell")
    correction = (cell_eps - box.eps) / 4
    for a in range(2):
        for b in range(2):
            offset = [p - int(j != i) for j, p in enumerate(box.padding)]
            offset[(i + 1) % 3] += a
            offset[(i + 2) % 3] += b
            sl = tuple(slice(p, p + n) for p, n in zip(offset, box.cells))
            er[sl] += correction
    if box.ground and i != 2:
        u, v, w = box.padding
        nx, ny, _ = box.cells
        er[u - int(i != 0) : u + nx, v - int(i != 1) : v + ny, w - 1] = 1.0 - 1j * 1e12
    return er


def check(box, ghz, E, jobs, probe=False, *, cell_eps=None):
    coords, steps, stretch = grid(box)
    w = ghz * 2 * np.pi * 1e9
    J = rhs_field(box, jobs)
    H = curl(E, steps)
    for i in DIMS:
        H[i] /= (-1j * w * MU * box.dx) * material(box, coords, stretch, i, True)
    R = curl(H, steps, True)
    num = den = ref = 0.0
    for i in DIMS:
        er = _cell_correction(box, i, material(box, coords, stretch, i), cell_eps)
        # Same row normalization as ACMEFDFD, including the 10^12 ground.
        residual = E[i] + (J[i] - R[i] / box.dx) / (1j * w * EPS * er)
        num += np.sum(abs(residual) ** 2)
        den += np.sum(abs(J[i] / (1j * w * EPS * er)) ** 2)
        ref += np.sum(abs(E[i]) ** 2)
    metrics = dict(relative_rhs=float(np.sqrt(num / den)), relative_field=float(np.sqrt(num / ref)))
    if probe:
        r = int(round((box.cells[0] * box.step[0] + 9) / 2))
        x = np.arange(-r, r + 1) * box.dx
        ff = np.zeros(2, complex)
        for d in DIMS:
            for sign in [-1, 1]:
                points = np.zeros((len(x), len(x), 3))
                points[..., d] = sign * x[-1] / box.dx
                points[..., (d + 1) % 3] = x[:, None] / box.dx
                points[..., (d + 2) % 3] = x[None, :] / box.dx
                normal = np.eye(3)[d] * sign

                def interp(field, m, d=d, points=points):
                    vals = np.zeros_like(points, dtype=complex)
                    for c in DIMS:
                        if c != d:
                            gridpoints = [coords[t][int((t == c) != m)] for t in DIMS]
                            vals[..., c] = RegularGridInterpolator(gridpoints, field[c])(points)
                    return vals

                M = -np.cross(normal, interp(E, False))
                A = np.cross(normal, interp(H, True))
                for pol, integrand in enumerate(
                    [M[..., 1] + ETA * A[..., 0], M[..., 0] - ETA * A[..., 1]]
                ):
                    F = integrand * np.exp(1j * w / 2.997924579998211e8 * points[..., 2] * box.dx)
                    ff[pol] += simpson(simpson(F, x=x), x=x)
        metrics.update(far=ff)
    return metrics


def sparse_reference(box, ghz, jobs, *, cell_eps=None):
    """Assemble the original sparse curl equations for small independent oracles."""
    coords, steps, stretch = grid(box)
    if box.unknowns > 30000:
        raise ValueError("direct sparse oracle is for small grids only")

    def operator(mag):
        def deriv(i, j):
            if i == j:
                return None
            t = 3 - i - j
            fac = []
            for a, n in enumerate(box.shape):
                if a == t:
                    D = sparse.diags([-1.0, 1.0], [0, 1], shape=(n - 1, n))
                    op = D if mag else -D.T
                    fac.append(sparse.diags(1 / steps[a][int(not mag)]) @ op)
                else:
                    fac.append(sparse.eye(n - int((a != j) != mag)))
            return (1 if j == (i + 2) % 3 else -1) * sparse.kron(
                sparse.kron(fac[0], fac[1]), fac[2]
            )

        return sparse.bmat([[deriv(i, j) for j in DIMS] for i in DIMS], format="csr")

    w = 2 * np.pi * ghz * 1e9
    er = np.concatenate(
        [
            _cell_correction(box, i, material(box, coords, stretch, i), cell_eps).ravel()
            for i in DIMS
        ]
    )
    mu = np.concatenate([material(box, coords, stretch, i, True).ravel() for i in DIMS])
    K = operator(True) @ sparse.diags(1 / mu) @ operator(False) - sparse.diags(
        er * EPS * MU * (w * box.dx) ** 2
    )
    J = rhs_field(box, jobs)
    b = -1j * w * MU * box.dx**2 * np.concatenate([a.ravel() for a in J])
    y = sparse.linalg.spsolve(K.tocsc(), b)
    return [a.reshape(j.shape) for a, j in zip(np.split(y, np.cumsum([x.size for x in J])[:-1]), J)]
