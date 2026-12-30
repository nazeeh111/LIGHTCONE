"""Transfer the same two-sided projected response to three mechanics cases and a coupled slab."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import least_squares, minimize
from scipy.sparse.linalg import spsolve

from lightcone.antenna import Board
from lightcone.compile import Archive
from lightcone.coupled import CoupledContact
from lightcone.mechanics import stokes, truss
from lightcone.meter import Meter
from lightcone.ports import contact


def simulate(world, edits, divergence=None):
    timer = Meter()
    response = world.compile()
    setup = timer.read()
    timer.reset()
    y, c = response.solve(edits)
    projected = timer.read()
    ids = np.linspace(0, len(edits) - 1, 12, dtype=int)
    timer.reset()
    fresh = [world.fresh(edits[i]) for i in ids]
    baseline = timer.read()
    errors = []
    residual = []
    conservation = []
    for i, x in zip(ids, fresh):
        errors.append(np.max(abs(y[i] - world.C @ x)))
        rec = world.recover(c[i])
        residual.append(world.residual(rec, edits[i]))
        if divergence is not None:
            conservation.append(np.max(abs(divergence @ rec[: divergence.shape[1]])))
    a = edits[0]
    _, _, J = response.solve(a, derivative=True)
    eps = 1e-5
    direction = np.cos(np.arange(len(a)))
    fd = (response.solve(a + eps * direction)[0] - response.solve(a - eps * direction)[0]) / (
        2 * eps
    )
    gradient = float(np.max(abs(fd - J @ direction)))
    if max(max(errors), max(residual), max(conservation, default=0), gradient) > 1e-7:
        raise ArithmeticError("projection validation failed")
    return dict(
        dof=len(world.b),
        rank=len(a),
        experiments=len(edits),
        compile=setup,
        batch=projected,
        fresh_count=len(fresh),
        fresh=baseline,
        max_observable_error=float(max(errors)),
        max_relative_residual=float(max(residual)),
        max_divergence=float(max(conservation)) if conservation else None,
        gradient_error=gradient,
        first_sensor_range=[float(y[:, 0].min()), float(y[:, 0].max())],
    ), response


def mechanics(rng):
    data = {}
    w = truss((18, 7, 6), 24)
    s, r = simulate(w, rng.uniform(-0.35, 1.5, (4096, 24)))

    def objective(x):
        y, _, J = r.solve(x, derivative=True)
        return -y[0], -J[0]

    x0 = np.full(24, 0.25)
    opt = minimize(
        objective,
        x0,
        method="SLSQP",
        jac=True,
        bounds=[(0, 1)] * 24,
        constraints=dict(type="ineq", fun=lambda x: 6 - x.sum()),
        tol=1e-10,
    )
    if not opt.success or opt.x.sum() > 6.000001:
        raise ArithmeticError(opt.message)
    s["allocation"] = dict(
        budget=6,
        uniform=objective(x0)[0],
        optimized=float(-w.C[0] @ w.fresh(opt.x)),
        changes=opt.x.tolist(),
    )
    data["elastic_cantilever"] = s
    print("cantilever", s["max_observable_error"], flush=True)
    w, D = stokes((16, 11, 8), 16)
    s, r = simulate(w, rng.uniform(0, 80, (4096, 16)), D)
    # Blind recovery of one drag coefficient from a newly refactored observation.
    shape = np.linspace(0.3, 1.0, 16)
    sensor = w.C @ w.fresh(13.75 * shape)
    fit = least_squares(
        lambda x: r.solve(x[0] * shape)[0] - sensor,
        np.array([4.0]),
        jac=lambda x: (r.solve(x[0] * shape, derivative=True)[2] @ shape)[:, None],
        bounds=(0.0, 100.0),
        gtol=1e-14,
        xtol=1e-14,
        ftol=1e-14,
    )
    if abs(fit.x[0] - 13.75) > 1e-6:
        raise ArithmeticError("inverse identification failed")
    s["inverse_drag"] = dict(true=13.75, estimate=float(fit.x[0]), evaluations=fit.nfev)
    data["stokes"] = s
    print("stokes", s["max_divergence"], flush=True)
    return data


def pad():
    w = truss((12, 7, 7), contact_face=True)
    meter = Meter()
    r = w.compile()
    setup = meter.read()
    active = ()
    t = np.linspace(0, 2 * np.pi, 241)
    y, z = np.mgrid[-1:1:7j, -1:1:7j].reshape(2, -1)
    records = []
    nstates = set()
    meter.reset()
    for i, angle in enumerate(t):
        gap = (
            0.003 * (z * z + y * y)
            + 0.008 * np.sin(angle) * y
            + 0.005 * np.cos(2 * angle) * z
            + 0.01
            - 0.085 * np.sin(0.5 * angle) ** 2
        )
        v = contact(r, gap, active)
        active = v["active"]
        nstates.add(active)
        records.append(
            dict(
                step=i,
                force=v["force"].tolist(),
                count=len(active),
                gap=v["gap"].tolist(),
                complementarity=v["complementarity"],
                iterations=v["iterations"],
                fallback=v["fallback"],
            )
        )
    timed = meter.read()
    error = []
    for i in range(0, len(t), 20):
        f = np.array(records[i]["force"])
        g = np.array(records[i]["gap"])
        active_ids = np.flatnonzero(f > 1e-10)
        if not len(active_ids):
            continue
        angle = t[i]
        initial = (
            0.003 * (z * z + y * y)
            + 0.008 * np.sin(angle) * y
            + 0.005 * np.cos(2 * angle) * z
            + 0.01
            - 0.085 * np.sin(0.5 * angle) ** 2
        )
        U = sparse.csc_matrix(w.U[:, active_ids])
        A = sparse.bmat([[w.K, -U], [U.T, None]], format="csc")
        x = spsolve(A, np.r_[w.b, -initial[active_ids]])
        error.append(
            max(
                np.max(abs(x[len(w.b) :] - f[active_ids])),
                np.max(abs(w.U.T @ x[: len(w.b)] + initial - g)),
            )
        )
    if max(error) > 1e-7:
        raise ArithmeticError("contact validation failed")
    return dict(
        dof=len(w.b),
        constraints=len(y),
        states=len(nstates),
        compile=setup,
        path=timed,
        max_kkt_error=float(max(error)),
        frames=records,
    )


def feedback(archive):
    b = Board()
    timer = Meter()
    obj = CoupledContact(Archive(archive).load(30.0), b.read("examples/stanford.txt"))
    setup = timer.read()
    timer.reset()
    points = []
    for current in np.linspace(0.001, 0.32, 65):
        try:
            points.append(obj.solve(current))
        except ArithmeticError as e:
            print("stopping coupled continuation", e, flush=True)
            break
    timed = timer.read()
    if len(points) < 3:
        raise ArithmeticError("coupled branch too short")
    v = points[-1]["peak_A"]
    verified = obj.solve(v, verify=True)
    off = obj.solve(v, mechanical=False)
    return dict(
        frequency_GHz=30.0,
        compile=setup,
        path=timed,
        points=points,
        temperature_map=obj.T.reshape(63, 63, 5, 6)[:, :, -1, :].transpose(1, 0, 2).tolist(),
        motion_map=(1e9 * obj.U.reshape(63, 63, 6).transpose(1, 0, 2)).tolist(),
        final=verified,
        fixed_gap=off,
        requested_max_A=0.32,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--output", default="results/transfer.json")
    args = p.parse_args()
    report = mechanics(np.random.default_rng(143))
    report["contact"] = pad()
    print("pad", report["contact"]["states"], flush=True)
    report["feedback"] = feedback(args.archive)
    print("feedback", report["feedback"]["points"][-1], flush=True)
    Path(args.output).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
