"""Reconstruction and operator checks distinct from the optimization path."""

from itertools import product

import numpy as np

from .antenna import Board
from .check_maxwell import check
from .compile import SplitCompiler
from .lift import currents, lift


def full_check(response, tiles, box, return_field=False):
    board = Board(box)
    compiler = SplitCompiler(box)
    ghz = response["ghz"]
    metrics, j, trace = board.solve(response, tiles)
    q = compiler.sources(response["lift"], j)
    E = lift(compiler.full, ghz, q)
    jobs = currents(compiler.full, j)
    # Build PEC support explicitly from all tiles in the unreduced grid.
    support = set()
    px, py, pz = box.padding
    z = pz + box.cells[2]
    for y, x in np.argwhere(tiles):
        for a, b in product(range(3), range(4)):
            support.add((0, px + 3 * x + a, py + 3 * y + b, z))
            support.add((1, px + 3 * x + b, py + 3 * y + a, z))
    x, y, _ = box.shape
    port = {
        (0, i, jj, z) for i in range(x // 2 - 1, x // 2 + 2) for jj in range(y // 2, y // 2 + 2)
    }
    sources = dict(jobs)
    if (
        len(sources) != len(jobs)
        or set(sources) - (port | support)
        or any(abs(sources.get(i, 0) - 1) > 1e-14 for i in port)
        or port & support
    ):
        raise ArithmeticError("source support or orientation mismatch")

    def read(entry):
        c, a, b, k = entry
        return E[c][a - int(c != 0), b - int(c != 1), k - 1]

    port_sum = sum(map(read, port))
    m = check(box, ghz, E, jobs, True)
    far, cross = m.pop("far")
    m.update(
        far_relative=float(abs(far / (response["L"] @ j) - 1)),
        cross_relative=float(abs(cross / far)),
        voltage_relative=float(abs(port_sum / (board.port @ trace) - 1)),
        pec_max_over_port=float(max(abs(read(i)) for i in support) / abs(port_sum)),
    )
    if not all(0 <= val <= 1e-7 for val in m.values()):
        raise ArithmeticError(f"unresolved full-grid check {m}")
    m.update(measurements=metrics, active_edges=len(support))
    return (m, E) if return_field else m
