"""Generate polynomial iteration programs from the actual operator and enforce a residual contract."""

from time import perf_counter

import numpy as np

from .heat import _stencil, quantize, relax, schedule


def ritz_program(mass, seed, degree, cycles):
    """Probe a Krylov subspace, then order its Ritz roots by a greedy growth criterion."""
    basis = []
    v = seed / np.linalg.norm(seed)
    for _ in range(degree):
        basis.append(v)
        v = _stencil(v, mass)
        for b in basis:
            v -= np.sum(b * v) * b
        size = np.linalg.norm(v)
        if size < 1e-12:
            break
        v /= size
    V = np.array([b.ravel() for b in basis])
    H = V @ np.array([_stencil(b, mass).ravel() for b in basis]).T
    roots = list(np.linalg.eigvalsh(H))
    if min(roots) <= 0:
        raise ArithmeticError("nonpositive trial root")
    spectrum = np.linspace(0.0, 12.0 + float(mass.max()), 192)[1:]
    gain = np.ones_like(spectrum)
    program = []
    while roots:
        # Control amplification of the unobserved high frequency modes as well.
        idx = int(np.argmin([np.max(abs(gain * (1 - spectrum / r))) for r in roots]))
        weight = 1 / roots.pop(idx)
        gain *= 1 - weight * spectrum
        program.append(weight)
    return np.tile(program, cycles)


def discover(world, probe, tolerance, radius=8, backend="cpu"):
    """Finite search with execution feedback. The checker never accepts on speed."""
    if (
        len(probe) != 3
        or any(type(p) is not int or not 0 <= p < n for p, n in zip(probe, world.shape))
        or type(radius) is not int
        or not 0 < radius <= 64
    ):
        raise ValueError("invalid search region")
    probe = tuple(probe)
    start = perf_counter()
    lo = tuple(max(0, x - radius) for x in probe)
    region = tuple(slice(i, min(x + radius + 1, n)) for i, x, n in zip(lo, probe, world.shape))
    m = world.mass[region]
    b = np.zeros(m.shape)
    b[tuple(p - i for p, i in zip(probe, lo))] = 1.0
    trials = []
    best = None
    for kind, degree in [
        ("bit_reverse", 1),
        ("paired", 4),
        ("bit_reverse", 8),
        ("ascending", 16),
        ("ritz", 8),
        ("ritz", 12),
    ]:
        make = perf_counter()
        block = ritz_program(m, b, degree, 1) if kind == "ritz" else schedule(m, degree, kind, 1)
        compilation = perf_counter() - make
        # Search first-success length by doubling, then bisect. The accepted
        # length is checked even for nonmonotone finite-precision trajectories.
        lower, upper, c = 0, None, 1
        while c * len(block) <= 256:
            weights = np.tile(block, c)
            tick = perf_counter()
            try:
                z, info = relax(m, b, weights, backend)
                elapsed = perf_counter() - tick
                patch = quantize(z, lo, probe, world.shape)
                ans = world.check(patch, tolerance)
                elapsed_check = perf_counter() - tick - elapsed
                trials.append(
                    dict(
                        strategy=kind,
                        degree=degree,
                        cycles=c,
                        generate_s=compilation,
                        execute_s=elapsed,
                        check_s=elapsed_check,
                        ok=ans.resolved,
                        radius=float(ans.radius),
                        **info,
                    )
                )
                if ans.resolved:
                    upper = c
                    if best is None or len(weights) < len(best[0]):
                        best = weights, patch, ans, kind
                else:
                    lower = c
            except ArithmeticError as exc:
                trials.append(
                    dict(strategy=kind, degree=degree, cycles=c, ok=False, error=str(exc))
                )
                break
            if upper is None:
                c *= 2
            elif upper - lower > 1:
                c = (upper + lower) // 2
            else:
                break
    report = dict(status="unresolved", trials=trials, training_s=perf_counter() - start)
    if best is not None:
        weights, patch, answer, label = best
        report.update(
            status="certified", strategy=label, program=weights.tolist(), accepted=answer.report()
        )
        return report, patch
    return report, None
