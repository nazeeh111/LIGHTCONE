"""Finite-horizon nonlinear acoustic experiments on a volume with an internal baffle."""

import json
from pathlib import Path

import numpy as np

from lightcone.meter import Meter
from lightcone.wave import WaveWorld


def run():
    timer = Meter()
    shape = (149, 123, 101)
    ports = [(46, 61, 50), (66, 60, 49), (71, 64, 52), (90, 61, 50)]
    T, P = 96, len(ports)
    speed = np.full(shape, 0.265)
    speed[73:75, 23:100, 19:85] = 0.0
    speed[73:75, 56:67, 45:56] = 0.265
    w = WaveWorld(shape, ports, T, speed, damping=0.018)
    world_cost = timer.read()
    timer.reset()
    r = w.compile()
    compile_cost = timer.read()
    print("compiled", r.updates, r.dense_updates, flush=True)
    timer.reset()
    dense = w.compile(prune=False)
    dense_compile = timer.read()
    difference = float(np.max(abs(dense.G - r.G)))
    if difference > 1e-13:
        raise ArithmeticError("cone truncation changed a port")
    # Change a point outside the support of every source for this horizon.
    speed[0, 0, 0] = 0.18
    far = WaveWorld(shape, ports, T, speed, damping=0.018)
    unused = far.compile(previous=(w, r))
    if unused.columns:
        raise ArithmeticError("distant edit was not reused")
    # Move one coefficient close enough to affect the transfer function.
    speed[65, 60, 49] = 0.12
    near = WaveWorld(shape, ports, T, speed, damping=0.018)
    updated = near.compile(previous=(far, unused))
    fresh = near.compile()
    if not np.array_equal(updated.G, fresh.G):
        raise ArithmeticError("invalid reuse")
    force = np.zeros((T, P))
    t = np.arange(T)
    force[:, 0] = np.sin(0.62 * t) * np.exp(-(((t - 9) / 5) ** 2))
    rng = np.random.default_rng(1103)
    B = 4096
    k = rng.uniform(0.0, 0.6, (1, P, B))
    k[:, 0] = 0
    nonlin = rng.uniform(0, 1.2, (1, P, B))
    nonlin[:, 0] = 0.15
    timer.reset()
    batch = r.solve(force[..., None], k, nonlin, workers=4)
    ensemble = timer.read()
    energy = np.sum(batch[:, -1] ** 2, axis=0)
    ids = [0, 42, 845, B - 1, int(energy.argmin()), int(energy.argmax())]
    timer.reset()
    errors = []
    for j in ids:
        y = w.direct(force, k[0, :, j], nonlin[0, :, j])
        errors.append(float(np.max(abs(batch[:, :, j] - y))))
    full = timer.read()
    idx = 15
    a, b = k[0, :, idx], nonlin[0, :, idx]

    def controller(t, history):
        previous = history[-1] if t else np.zeros(P)
        return force[t] - (a + b * previous**2) * previous

    feedback = r.program(controller)
    error_program = float(np.max(abs(feedback - batch[:, :, idx])))
    cot = np.zeros_like(force)
    cot[:, -1] = 2 * feedback[:, -1]
    deriv = r.backward(force, a, b, cot)[1]
    step = 1e-5
    direction = np.array([0.0, 0.2, 0.8, -0.4])

    def value(x):
        return np.sum(r.solve(force, x, b)[:, -1] ** 2)

    fd = (value(a + step * direction) - value(a - step * direction)) / (2 * step)
    gradient_gap = float(abs((deriv * direction).sum() - fd) / max(1e-16, abs(fd)))
    if max(errors + [error_program]) > 1e-10 or gradient_gap > 1e-5:
        raise ArithmeticError((errors, error_program, gradient_gap))
    result = dict(
        shape=shape,
        ports=ports,
        steps=T,
        world=world_cost,
        compile=compile_cost,
        full_compile=dense_compile,
        pruned_updates=r.updates,
        full_updates=r.dense_updates,
        max_impulse_gap=difference,
        far_rebuilt=unused.columns,
        near_rebuilt=updated.columns,
        changed_response=float(np.max(abs(updated.G - r.G))),
        batch=B,
        ensemble=ensemble,
        direct_indices=ids,
        direct_cost=full,
        errors=errors,
        controller_error=error_program,
        derivative_relative_error=gradient_gap,
        received_energy=[float(np.min(energy)), float(np.max(energy))],
        best=dict(
            index=int(energy.argmax()),
            linear=k[0, :, energy.argmax()].tolist(),
            cubic=nonlin[0, :, energy.argmax()].tolist(),
            samples=batch[:, :, energy.argmax()].tolist(),
        ),
    )
    print({key: val for key, val in result.items() if key != "best"}, flush=True)
    Path("results/wave.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
