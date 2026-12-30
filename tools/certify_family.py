"""Bound an entire ranking against the archived G and far row, independently of tree order.

The checker uses direct submatrix inverses as untrusted witnesses. It first
encloses the fixed-material Schur complement and then each remaining leaf.
"""

import argparse
import ctypes as ct
import json
import math
import time
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy.linalg as la

if __package__:
    from .verify_projection import (
        ROOT,
        bounds,
        check_port,
        defect,
        geometry,
        integers,
        interval,
        metrics,
        mul,
        named_values,
    )
else:
    from verify_projection import (
        ROOT,
        bounds,
        check_port,
        defect,
        geometry,
        integers,
        interval,
        metrics,
        mul,
        named_values,
    )


@lru_cache(maxsize=1)
def kernel():
    lib = ct.CDLL(str(ROOT / "build/product.so"))
    f = lib.lc_product
    f.argtypes = (
        [ct.c_int] * 3 + [ct.c_void_p] * 3 + [ct.c_int, ct.c_void_p, ct.POINTER(ct.c_double)]
    )
    f.restype = ct.c_int
    return f


# No chain of rounded nonnegative sums or products in a single inflation
# stage has depth > 131072. 1e-10 exceeds its gamma bound in binary64.
def up(x):
    v = np.asarray(x)
    if not np.all((v >= 0) & np.isfinite(v)):
        raise ArithmeticError("invalid nonnegative error bound")
    return v * (1 + 1e-10) + 1e-280


def absolute(x):
    return up(abs(x.real) + abs(x.imag))


def rounding(x):
    return up(8 * np.finfo(float).eps * np.maximum(abs(x.real), abs(x.imag)))


def product(A, B, C=None, threads=1):
    a, b = [np.require(x, dtype=complex, requirements=["C", "A"]) for x in (A, B)]
    m, k = a.shape
    n = b.shape[1]
    if b.shape[0] != k or (C is not None and C.shape != (m, n)):
        raise ValueError("mismatched product")
    c = None if C is None else np.require(C, dtype=complex, requirements=["C", "A"])
    z = np.empty((m, n), complex)
    err = ct.c_double()
    code = kernel()(
        m,
        n,
        k,
        a.ctypes.data,
        b.ctypes.data,
        None if c is None else c.ctypes.data,
        threads,
        z.ctypes.data,
        ct.byref(err),
    )
    if code:
        raise ArithmeticError(f"unresolved product ({code})")
    return z, up(err.value + rounding(z))


def controls(rows, locations):
    """Explicit union of tiles. Compile controller masks without reading the optimizer."""
    base = [list(a) for a in rows]
    if len(locations) != 12 or len({tuple(x) for x in locations}) != 12:
        raise ValueError("expected 12 distinct choices")

    def setbit(rows, x, y, state):
        if not (0 <= x <= 10 and 0 <= y <= 10):
            raise ValueError("expected canonical tile")
        for i in {x, 20 - x}:
            for j in {y, 20 - y}:
                rows[j][i] = state

    for x, y in locations:
        setbit(base, x, y, ".")
    fixed, pids, p = geometry(["".join(row) for row in base])
    bits = {}
    for i, (x, y) in enumerate(locations):
        setbit(base, x, y, "x")
        chosen, _, _ = geometry(["".join(row) for row in base])
        setbit(base, x, y, ".")
        for j in set(chosen) - set(fixed):
            bits[j] = bits.get(j, 0) | (1 << i)
    optional = sorted(bits)
    return fixed, optional, pids, p, np.array([bits[j] for j in optional], dtype=int)


def condition(G, L, plan, threads=4):
    fixed, optional, pids, _, _ = plan
    ids = optional + pids
    A = G[np.ix_(fixed, fixed)]
    B = G[np.ix_(fixed, ids)]
    C = np.vstack([G[np.ix_(ids, fixed)], L[fixed]])
    D = np.vstack([G[np.ix_(ids, ids)], L[ids]])
    lu = la.lu_factor(A)
    R = la.lu_solve(lu, np.eye(len(A)))
    X = la.lu_solve(lu, -B)
    d = up(float(defect(R, A, threads)))
    if not d < 0.5:
        raise ArithmeticError("root inverse inconclusive")
    r, dr = product(A, X, B, threads)
    W, dw = product(R, r, threads=threads)
    dw = up(dw + absolute(R) @ dr)
    # X_true = X - W + h, where h is bounded per right-hand side.
    size = up(np.max(np.maximum(abs(W.real), abs(W.imag)) + dw, axis=0))
    error = up(dw + d * size / (1 - d))
    T, dt = product(C, X, D, threads)
    U, du = product(C, W, threads=threads)
    M = T - U
    radius = up(dt + du + rounding(M) + absolute(C) @ error)
    return (
        M,
        radius,
        dict(
            n=len(A),
            inverse_defect=float(d),
            max_radius=float(radius.max()),
            max_far_radius=float(radius[-1].max()),
        ),
    )


def leaf(M, radius, active, p, ghz):
    ids = np.r_[active, len(M) - 3, len(M) - 2]
    rows = np.r_[ids, len(M) - 1]
    block = M[np.ix_(rows, ids)]
    error = radius[np.ix_(rows, ids)]
    k = len(active)
    if k:
        A = block[:k, :k]
        R = la.inv(A, check_finite=True)
        d = up(float(defect(R, A, 1)))
        Rnorm = up(absolute(R).sum(axis=1).max())
        d = up(d + Rnorm * up(2 * error[:k, :k].sum(axis=1).max()))
        if not d < 0.5:
            raise ArithmeticError("leaf inverse inconclusive")
        current = -R @ (block[:k, k:] @ p)
    else:
        current = np.empty(0, complex)
        d = 0.0
    j = np.r_[current, p]
    v, dv = product(block, j[:, None])
    v = v[:, 0]
    dv = up(dv[:, 0] + error @ absolute(j))
    if k:
        rnorm = up((np.maximum(abs(v[:k].real), abs(v[:k].imag)) + dv[:k]).max())
        current_error = up(Rnorm * rnorm / (1 - d))
        dv[k:] = up(
            dv[k:] + up((absolute(block[k:, :k]) + 2 * error[k:, :k]).sum(1)) * current_error
        )
    V = interval(
        mul(integers(p), integers(v[k : k + 2])), Q(float(up(absolute(p) @ dv[k : k + 2])))
    )
    x, y, e = integers(v[-1:])
    F = interval((int(x[0]), int(y[0]), e), Q(float(dv[-1])))
    bracket = metrics(ghz, V, F)
    if not all(map(math.isfinite, bracket["objective"])):
        raise ArithmeticError("unresolved goal")
    return bracket["objective"], float(d)


def load(path, rec):
    import hashlib

    tag = rec["key"]
    if len(tag) != 64 or set(tag) - set("0123456789abcdef"):
        raise ValueError("invalid operator key")

    def get(key):
        p = path / tag / (key + ".npy")
        with p.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != rec["files"][key]:
                raise ValueError("operator digest differs from record")
        return np.load(p, allow_pickle=False, mmap_mode="r")

    G, L = get("G"), get("L")
    if G.shape != (2016, 2016) or L.shape != (2016,) or G.dtype != complex or L.dtype != complex:
        raise ValueError("wrong matrix")
    return G, L


def verified_rows(data, candidate):
    check_port(data)
    records = [x["object"] for x in data["compiles"]]
    rows = [x["measurements"] for x in candidate["full_checks"]]
    target = [25, 27.5, 30, 32.5, 35]
    if [r["ghz"] for r in records] != target or [r["ghz"] for r in rows] != target:
        raise ValueError("incomplete or relabeled frequency set")
    total = sum(named_values(r)["objective"] for r in rows)
    if not abs(total - candidate["final"]) <= 1e-8:
        raise ValueError("inconsistent objective total")
    return records, rows


def run(args):
    start = time.perf_counter()
    data = json.loads(Path(args.record).read_text())
    candidate = json.loads(Path(args.discovery).read_text())
    fam = candidate["family"]
    plan = controls(fam["base"], fam["locations"])
    winner = fam["best_code"]
    permanent, optional, u, p, masks = plan
    actual = sorted(permanent + [idx for idx, mask in zip(optional, masks) if mask & winner])
    if actual != geometry(candidate["tiles"])[0] or not 0 <= winner < 4096:
        raise ValueError("claimed assignment differs from reported layout")
    records, rows = verified_rows(data, candidate)
    intervals = []
    log = []
    for r, item in zip(records, rows, strict=True):
        ghz = r["ghz"]
        t = time.perf_counter()
        M, rad, meta = condition(*load(Path(args.archive), r), plan)
        meta["condition_s"] = time.perf_counter() - t
        t = time.perf_counter()
        codes = [winner, 0, 1044, 4095, 25, 123, 999, 3048] if args.pilot else range(4096)
        values = []
        worst = 0.0
        for code in codes:
            bracket, d = leaf(M, rad, np.flatnonzero(masks & code), p, ghz)
            if code == winner:
                obj = item["objective"]
                if not bracket[0] - 1e-8 <= obj <= bracket[1] + 1e-8:
                    raise ArithmeticError((ghz, obj, bracket))
            values.append(bracket)
            worst = max(worst, d)
            if args.pilot:
                print(code, bracket, d, flush=True)
            elif (code + 1) % 512 == 0:
                print(ghz, code + 1, round(time.perf_counter() - t, 2), flush=True)
        meta.update(ghz=ghz, max_leaf_defect=worst, leaves_s=time.perf_counter() - t)
        log.append(meta)
        intervals.append(values)
        print(meta, flush=True)
        if args.pilot:
            return
    totals = [bounds([sum(Q(e[j]) for e in row) for j in range(2)]) for row in zip(*intervals)]
    lower, other = min((e[0], code) for code, e in enumerate(totals) if code != winner)
    gap = math.nextafter(lower - totals[winner][1], -math.inf)
    if not 0 < gap < math.inf:
        raise ArithmeticError("ranking unresolved")
    report = dict(
        port=check_port(data),
        operator_files=[{k: r["files"][k] for k in ["G", "L"]} for r in records],
        scope="12 mirrored groups on the stored binary64 Green operators",
        base=fam["base"],
        locations=fam["locations"],
        candidate=winner,
        candidate_interval=totals[winner],
        nearest_lower_index=other,
        other_lower_bound=lower,
        certified_gap_at_least=gap,
        wall_s=time.perf_counter() - start,
        checks=log,
        intervals=totals,
    )
    print(report["candidate_interval"], gap, flush=True)
    Path(args.output).write_text(json.dumps(report, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", default="results/antenna.json")
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--discovery", default="results/discovery.json")
    p.add_argument("--output", default="results/family-certificate.json")
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args())
