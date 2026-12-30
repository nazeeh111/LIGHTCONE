"""Synthesize an elimination program from a symbolic set of switched edges.

States are ternary per tile. An undecided tile is 0, a decided empty one
is 1 and a decided conductor is 2. The output is a breadth-first sequence
of decisions. Sibling subtrees are allowed to choose different variables.
"""

import math

import numpy as np


def edge_counts(controls, bits):
    """F[S] counts rows untouched by the conductors in S."""
    c = np.asarray(controls)
    if (
        type(bits) is not int
        or not 1 <= bits <= 20
        or c.ndim != 1
        or c.dtype.kind not in "iu"
        or len(c) > 4096
        or np.any(c < 1)
        or np.any(c >= 1 << bits)
    ):
        raise ValueError("invalid symbolic controls")
    f = np.bincount(c.astype(np.int64), minlength=1 << bits)
    for i in range(bits):
        rows = f.reshape(-1, 2, 1 << i)
        rows[:, 1] += rows[:, 0]
    return f[::-1].copy()


def costs(f, on, free, bit, copy_cost):
    """Dense elimination cost plus a weighted copying cost for the two children."""
    k = f[on] - f[on | bit]
    keep = 2 + f[on | bit] - f[on | free]
    off = 2 + f[on] - f[on | (free ^ bit)]
    return (k + keep) ** 3 - keep**3 + copy_cost * (keep**2 + off**2)


def synthesize(controls, bits, copy_cost=0.0):
    """Minimize the exact chosen additive cost over all conditional variable orders.

    For more than 13 binary decisions, use a bounded greedy heuristic to
    avoid constructing the 3^d dynamic program.
    """
    if not math.isfinite(copy_cost) or not 0 <= copy_cost <= 1000:
        raise ValueError("invalid copy weight")
    f = edge_counts(controls, bits)
    full = (1 << bits) - 1
    program = np.empty(full, np.uint8)
    if bits > 13:
        impact = f[0] - f[1 << np.arange(bits)]
        order = np.argsort(-impact, kind="stable")
        for depth, choice in enumerate(order):
            program[2**depth - 1 : 2 ** (depth + 1) - 1] = choice
        return program, None
    count = 3**bits
    idx = np.arange(count, dtype=np.int32)
    chosen = np.zeros(count, np.int32)
    free = np.zeros_like(chosen)
    height = np.zeros(count, np.uint8)
    for j in range(bits):
        trit = (idx // (3**j)) % 3
        chosen |= (trit == 2).astype(np.int32) << j
        free |= (trit == 0).astype(np.int32) << j
        height += trit == 0
    best = np.zeros(count, float)
    policy = np.zeros(count, np.uint8)
    for depth in range(1, bits + 1):
        nodes = idx[height == depth]
        best[nodes] = np.inf
        for j in range(bits):
            bit = 1 << j
            s = nodes[(free[nodes] & bit) != 0]
            cost = (
                costs(f, chosen[s], free[s], bit, copy_cost) + best[s + 3**j] + best[s + 2 * 3**j]
            )
            better = cost < best[s]
            best[s[better]] = cost[better]
            policy[s[better]] = j
    frontier = np.zeros(1, np.int32)
    for level in range(bits):
        picked = policy[frontier]
        program[2**level - 1 : 2 ** (level + 1) - 1] = picked
        jump = 3 ** picked.astype(np.int32)
        frontier = np.column_stack((frontier + jump, frontier + 2 * jump)).ravel()
    return program, float(best[0])


def estimate(controls, bits, program=None, copy_cost=0.0):
    """Independent forward cost simulation on the emitted program."""
    rows = np.asarray(controls)

    def visit(rows, level, node, remaining):
        if level == bits:
            if len(rows):
                raise ArithmeticError("unresolved controls")
            return 0
        bit = 1 << int(program[node] if program is not None else level)
        if not bit & remaining:
            raise ValueError("a tile was tested twice")
        off = rows[rows != bit] & ~bit
        yes = rows[(rows & bit) == 0]
        r = len(yes) + 2
        local = (len(rows) + 2) ** 3 - r**3 + copy_cost * ((len(off) + 2) ** 2 + r**2)
        return (
            local
            + visit(off, level + 1, node * 2 + 1, remaining ^ bit)
            + visit(yes, level + 1, node * 2 + 2, remaining ^ bit)
        )

    return visit(rows.astype(np.int64), 0, 0, (1 << bits) - 1)
