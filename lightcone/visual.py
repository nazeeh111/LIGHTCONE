"""Views derived from physical fields. Rendering is a separate approximation."""

import base64

import numpy as np
from scipy.ndimage import map_coordinates

from .check_maxwell import grid


def sample_volume(box, E):
    """Sample at 1 A peak drive. Return log magnitudes and instantaneous field lines."""
    coords = grid(box)[0]
    h = box.dx
    feed_current = 2 * h * h * box.step[2]
    # Physical coordinates in cell widths. Sample a frustum-independent box.
    axes = (np.arange(-36, 37), np.arange(-36, 37), np.arange(-24, 37))
    shape = tuple(len(a) for a in axes)
    values = np.empty((3,) + shape, dtype=complex)
    for c in range(3):
        ix = [
            np.interp(a, coords[i][int(i == c)], np.arange(E[c].shape[i]))
            for i, a in enumerate(axes)
        ]
        values[c] = map_coordinates(E[c], np.meshgrid(*ix, indexing="ij"), order=1) / feed_current
    magnitude = np.linalg.norm(values, axis=0)
    data = np.uint8(np.clip(np.rint((np.log10(np.maximum(magnitude, 1.0)) + 0) * 255 / 7), 0, 255))
    # Trace instantaneous E, not trajectories of radiation or energy flux.
    # Pick the phase of the central feed field and integrate the 3D unit
    # vector with a midpoint step until the next conductor or box edge.
    phase = float(np.angle(values[0, 36, 36, 29]))
    v = np.real(values * np.exp(-1j * phase))

    def field(points):
        pos = (points + [36, 36, 24]).T
        z = np.column_stack([map_coordinates(arr, pos, order=1, mode="nearest") for arr in v])
        return z / np.maximum(1.0e-16, np.linalg.norm(z, axis=1)[:, None])

    x, y = np.meshgrid(np.arange(-28, 29, 4), np.arange(-24, 25, 8))
    seeds = np.column_stack([x.ravel(), y.ravel(), np.full(x.size, 6.0)])
    paths = []
    for direction in (-1.0, 1.0):
        p = seeds.copy()
        history = [p]
        for _ in range(65):
            slope = field(p)
            p = p + direction * field(p + direction * 0.5 * slope)
            history.append(p)
        pts = np.stack(history, axis=1)
        ok = (np.max(abs(pts), axis=-1) < 35.8) & (
            pts[..., 2] > box.cells[2] * box.step[2] * 0.5 + 0.13
        )
        paths.append([a[np.logical_and.accumulate(mask)] for a, mask in zip(pts, ok)])
    lines = [np.vstack((a[::-1], b[1:])) for a, b in zip(*paths)]
    return dict(
        shape=shape,
        log_V_per_m=base64.b64encode(data.tobytes()).decode(),
        scale=[0, 7],
        phase_rad=phase,
        peak_V_per_m=float(magnitude.max()),
        lines=[np.round(p[::2], 2).tolist() for p in lines if len(p) >= 12],
    )


def feed_residual(box, j, board, combined):
    # Every covered top edge is in uniform grid spacing. The relative
    # permittivity varies only at substrate ridges. The six feed points
    # are all in the interior of the upper surface.
    er = np.concatenate([1.0 + f.fraction * (box.eps - 1.0) for f in board.top])
    return float(combined * np.linalg.norm(j / er) / np.linalg.norm(board.port / er))
