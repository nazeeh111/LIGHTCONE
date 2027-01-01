"""Recover separate material controls after a single common-direction training run.

On an edge touching several columns, ownership is fractional. A stored
trace already incorporates the square root of the *total* perturbation.
Dividing by the number of marked neighbors avoids counting an interface twice.
"""

from dataclasses import dataclass

import numpy as np

from .pencil import REFERENCE, PortPencil
from .volume import _source


def ownership(box, pitch, metal, marked):
    """Construct support coordinates and group fractions in folded field order."""
    nx, ny, nz = box.cells
    if (
        type(pitch) not in (list, tuple)
        or len(pitch) != 2
        or any(type(x) is not int or x < 3 or x % 2 == 0 for x in pitch)
    ):
        raise ValueError("invalid column pitch")
    a, b = pitch
    metal = np.asarray(metal)
    marked = np.asarray(marked)
    if (
        marked.dtype != bool
        or metal.shape != marked.shape
        or marked.shape != (ny // b, nx // a)
        or not marked.any()
        or not np.array_equal(marked, marked[::-1])
        or not np.array_equal(marked, marked[:, ::-1])
        or box.parity != (-1, 1, 0)
        or nx % a
        or ny % b
    ):
        raise ValueError("need a common symmetric conductor and nonempty edit layout")
    top, _ = _source(metal, box, pitch)
    h, w = marked.shape
    labels = np.full((nx, ny), -1, int)
    groups = []
    for y, x in np.argwhere(marked[: (h + 1) // 2, : (w + 1) // 2]):
        group = sorted({(int(i), int(j)) for j in (y, h - 1 - y) for i in (x, w - 1 - x)})
        for i, j in group:
            labels[i * a : (i + 1) * a, j * b : (j + 1) * b] = len(groups)
        groups.append(tuple(group))
    weights = []
    ids = []
    base = 0
    for c in range(3):
        hx, hy = (nx + 1) // 2, (ny + 1) // 2 - int(c == 1)
        depth = nz + int(c != 2)
        # For an extruded column all adjacent z layers have the same
        # label. A half-weight at the top or bottom cancels in the ratio.
        links = np.zeros((hx, hy, len(groups)), float)
        for sx in [0] if c == 0 else [0, -1]:
            for sy in [0] if c == 1 else [0, -1]:
                x, y = np.indices((hx, hy))
                i, j = x + sx, y + sy
                group = labels[i, j]
                ok = (i >= 0) & (j >= 0) & (group >= 0)
                links[x[ok], y[ok], group[ok]] += 1
        total = links.sum(axis=2)
        links /= np.maximum(total, 1)[:, :, None]
        active = np.broadcast_to(total > 0, (depth, hx, hy)).copy()
        if c != 2:
            if box.ground:
                active[0] = False
            active[-1] &= ~top[c][:hx, :hy]
        _, x, y = np.nonzero(active)
        weights.append(links[x, y])
        ids.append(base + np.flatnonzero(active))
        base += active.size
    return tuple(groups), np.concatenate(ids), np.vstack(weights)


@dataclass(frozen=True)
class ColumnModel:
    source: PortPencil
    groups: tuple
    operators: np.ndarray

    @classmethod
    def recover(cls, pencil, box, pitch, metal, marked, traces):
        """The input vectors must come from this exact pencil in its node order."""
        groups, ids, W = ownership(box, pitch, metal, marked)
        H = np.asarray(traces)
        if H.shape != (pencil.rank, len(ids)) or not np.isfinite(H).all():
            raise ValueError("edge trace shape or contents changed")
        small = []
        for w in W.T:
            keep = np.flatnonzero(w)
            a = H[:, keep]
            local = (a * w[keep]) @ a.T
            small.append((local + local.T) * 0.5)
        operators = np.stack(small)
        gap = np.max(abs(operators.sum(axis=0) - pencil.change))
        if not np.isfinite(gap) or gap > 5e-11 * max(1, np.max(abs(pencil.change))):
            raise ArithmeticError("traces do not reconstruct the material operator")
        operators.flags.writeable = False
        return cls(pencil, groups, operators)

    def indicator(self, removed=()):
        v = np.ones(len(self.groups))
        for i in removed:
            if type(i) is not int or not 0 <= i < len(v) or v[i] == 0:
                raise ValueError("invalid or repeated material column group")
            v[i] = 0
        return v

    def subset(self, removed=()):
        v = self.indicator(removed)
        p = self.source
        D = p.change - self.operators[v == 0].sum(axis=0)
        return PortPencil(p.source, p.stiffness, p.mass, D, p.band)

    def mask(self, shape, removed=()):
        result = np.zeros(shape, bool)
        for weight, group in zip(self.indicator(removed), self.groups):
            if weight:
                for x, y in group:
                    result[y, x] = True
        return result

    def gradient(self, ghz, strength):
        """Derivative per unit change of a single group's absolute edit strength."""
        p = self.source
        z = p.impedance(ghz, strength)
        r = ghz / REFERENCE
        v = np.linalg.solve(p.stiffness - r**2 * (p.mass + strength * p.change), p.source)
        dz = r**3 * ((self.operators @ v) @ v)
        s = (z - 50) / (z + 50)
        return (200 * s.conjugate() * dz / (z + 50) ** 2).real


def prefix(model, rank):
    """Keep columns computed at only the first rank training frequencies."""
    if type(rank) is not int or not 2 <= rank <= model.source.rank:
        raise ValueError("invalid snapshot prefix")
    m = model.source
    p = PortPencil(
        m.source[:rank],
        m.stiffness[:rank, :rank],
        m.mass[:rank, :rank],
        m.change[:rank, :rank],
        m.band,
    )
    return ColumnModel(p, model.groups, model.operators[:, :rank, :rank])


def _batch_score(model, sets, centers, adversaries, delta):
    """Lower screen on a small active set of frequencies and offsets."""
    p = model.source
    operators = model.operators.reshape(len(model.groups), -1)
    v = np.array([1 - model.indicator(removed) for removed in sets])
    change = p.change - (v @ operators).reshape(-1, p.rank, p.rank)
    score = np.zeros_like(centers)
    for ghz, offset in adversaries:
        f = ghz / REFERENCE
        mass = p.stiffness - f * f * p.mass
        for j in range(centers.shape[1]):
            t = centers[:, j] + offset * delta
            a = mass - (f * f * t[:, None, None]) * change
            b = np.broadcast_to(p.source, (len(t), p.rank))
            y = np.linalg.solve(a, b[..., None])[..., 0]
            z = f * (y @ p.source)
            q = np.abs((z - 50) / (z + 50)) ** 2
            score[:, j] = np.maximum(q, score[:, j])
    if not np.isfinite(score).all():
        raise ArithmeticError("nonfinite shape screen")
    return score


def scan(model, sets, adversaries, delta, low=0.14, high=0.82):
    """Rough common center, then narrow twice for each discrete shape."""
    if not 0 < delta <= low < high <= 1 - delta or not sets:
        raise ValueError("invalid design range")
    interval = np.broadcast_to([low, high], (len(sets), 2))
    index = np.arange(len(sets))
    for count in (12, 5, 5):
        centers = np.linspace(*interval.T, count, axis=-1)
        scores = _batch_score(model, sets, centers, adversaries, delta)
        j = scores.argmin(axis=1)
        interval = centers[
            index[:, None], np.stack([np.maximum(j - 1, 0), np.minimum(j + 1, count - 1)], axis=1)
        ]
    return [(float(scores[i, k]), float(centers[i, k]), sets[i]) for i, k in enumerate(j)]


def search_columns(model, *, depth=12, beam=12, delta=0.04):
    """Remove one symmetry group at a time. This is a heuristic over a huge discrete set."""
    if not (
        type(depth) is int
        and 0 <= depth < len(model.groups)
        and type(beam) is int
        and 1 <= beam <= 32
        and model.source.band[0] <= 25
        and model.source.band[1] >= 35
        and 0 < delta <= 0.1
    ):
        raise ValueError("invalid subset search")
    queued = [()]
    active = [(25.0, 1), (27.45, -1), (31.0, -1), (31.5, 1), (35.0, 1)]
    g = np.linspace(25, 35, 161)
    for level in range(depth + 1):
        frontier = []
        for i in range(0, len(queued), 192):
            frontier.extend(scan(model, queued[i : i + 192], active, delta))
        frontier.sort()
        screened = []
        for _, c, keys in frontier[: 2 * beam]:
            p = model.subset(keys)
            points = c + np.array([-delta, 0.0, delta])
            values = p.power(g[None, :], points[:, None])
            i, j = np.unravel_index(values.argmax(), values.shape)
            screened.append((float(values[i, j]), c, keys, float(g[j]), int(i) - 1))
        screened.sort()
        score, c, remove, f, s = screened[0]
        if not any(offset == s and abs(ghz - f) < 0.15 for ghz, offset in active):
            active.append((f, s))
        entry = dict(
            depth=level,
            removed=list(remove),
            columns_left=sum(len(group) for j, group in enumerate(model.groups) if j not in remove),
            shapes=len(queued),
            strength=c,
            max_power=score,
            peak_ghz=f,
            offset=s,
        )
        yield entry
        queued = sorted(
            {
                tuple(sorted((*removed, j)))
                for _, _, removed, _, _ in screened[:beam]
                for j in range(len(model.groups))
                if j not in removed
            }
        )
