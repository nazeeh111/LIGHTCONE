"""Independent fixed-grid certificate. Requires NumPy, SciPy and build/defect.so.

The candidate factors and current may be arbitrary, including GPU-produced.
Only the checker, the archived binary64 operator and geometry are trusted.
"""

import argparse
import ctypes as ct
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy.linalg as la

ROOT = Path(__file__).resolve().parents[1]
PORT = {"indices": [991, 1023], "binary64": ["0x1.0000000000001p+1", "0x1.6a09e667f3bcdp+0"]}


def check_port(record):
    if record.get("port", PORT) != PORT:
        raise ValueError("unexpected folded port")
    return PORT


def defect(R, A, threads=4):
    """Exact integer numerator and denominator including input quantization."""
    R, A = [np.require(x, dtype=np.complex128, requirements=["C", "A"]) for x in (R, A)]
    if R.shape != A.shape or R.ndim != 2 or len(R) != R.shape[1]:
        raise ValueError("inconsistent inverse witness")
    f = ct.CDLL(str(ROOT / "build/defect.so")).lc_defect
    f.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int, ct.POINTER(ct.c_uint64)]
    out = (ct.c_uint64 * 3)()
    status = f(len(A), R.ctypes.data, A.ctypes.data, threads, out)
    if status:
        raise ArithmeticError(f"unresolved fixed-point range or invalid inputs ({status})")
    return Q(out[0] + (out[1] << 64), 1 << out[2])


def integers(a):
    """Exact complex dyadics as two arrays of arbitrary integers and a scale."""
    a = np.asarray(a, dtype=complex)
    if not np.isfinite(a).all():
        raise ArithmeticError("nonfinite witness")
    shift = max(0, 53 - min(int(np.min(np.frexp(x)[1])) for x in (a.real, a.imag)))

    def encode(x):
        with np.errstate(over="raise"):
            z = np.ldexp(x, shift)
        return np.frompyfunc(int, 1, 1)(z)

    return encode(a.real), encode(a.imag), shift


def mul(a, b):
    x, y, e = a
    u, v, f = b
    return x @ u - y @ v, x @ v + y @ u, e + f


def sub(a, b):
    x, y, e = a
    u, v, f = b
    g = max(e, f)
    return x * (1 << (g - e)) - u * (1 << (g - f)), y * (1 << (g - e)) - v * (1 << (g - f)), g


def take(a, idx):
    return a[0][idx], a[1][idx], a[2]


def norm(a, mode):
    x, y, e = a
    number = sum(abs(x) + abs(y)) if mode == "row" else max(max(abs(x)), max(abs(y)))
    return Q(int(number), 1 << e)


def interval(a, rad):
    return tuple((Q(v, 1 << a[2]) - rad, Q(v, 1 << a[2]) + rad) for v in a[:2])


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def product(a, b):
    c = [x * y for x in a for y in b]
    return min(c), max(c)


def scale(a, b):
    return product(a, (b, b))


def square(a):
    return (0 if a[0] <= 0 <= a[1] else min(x * x for x in a), max(x * x for x in a))


def divide(a, b):
    if b[0] <= 0:
        raise ArithmeticError("nonpositive denominator or unresolved interval")
    return product(a, (1 / b[1], 1 / b[0]))


def bounds(a):
    return [math.nextafter(float(x), direction) for x, direction in zip(a, [-math.inf, math.inf])]


def metrics(ghz, voltage, far):
    # Here dx = 1/6000 m and dz = dx/3, so -1/(4 dz) = -4500.
    x, y = [scale(t, -4500) for t in voltage]
    den = plus(square(plus(x, (50, 50))), square(y))
    re = plus((1, 1), scale(divide(plus(x, (50, 50)), den), -100))
    im = scale(divide(y, den), 100)
    # Decimal enclosure of pi. The reference speed and impedance are fixed inputs.
    pi = (Q("3.14159265358979323846264338327950288"), Q("3.14159265358979323846264338327950289"))
    k = Q(str(ghz)) * 10**9 / Q("299792457.9998211")
    current = Q(2, 6000 * 18000)
    factor = scale(pi, k * k / (Q("376.7303134118051") * current**2))
    D = divide(product(factor, plus(*map(square, far))), x)
    objective = plus(scale(plus(square(re), square(im)), 200), square(plus((15, 15), scale(D, -1))))
    return dict(
        s11_real=bounds(re), s11_imag=bounds(im), directivity=bounds(D), objective=bounds(objective)
    )


def geometry(rows):
    """Independent explicit tiling, including folded central edges."""
    if len(rows) != 21 or any(len(row) != 21 or set(row) - set("x.") for row in rows):
        raise ValueError("invalid tile geometry")
    if rows != rows[::-1] or any(row != row[::-1] for row in rows) or rows[10][9:12] != "x.x":
        raise ValueError("invalid mirrored port")
    ids = set()
    for y, row in enumerate(rows[::-1]):
        for x, cell in enumerate(row):
            if cell == ".":
                continue
            for i in range(3 * x, 3 * x + 4):
                for j in range(3 * y, 3 * y + 4):
                    if i <= 31 and j <= 31 and i < 3 * x + 3:
                        ids.add(i * 32 + j)
                    if i <= 31 and j <= 30 and j < 3 * y + 3:
                        ids.add(1024 + i * 31 + j)
    return (
        sorted(ids),
        PORT["indices"].copy(),
        np.array([float.fromhex(s) for s in PORT["binary64"]], complex),
    )


def certify(A, B, T, P, L, p, current=None, R=None, threads=4):
    """A=Gaa, B=Gap, T=Gpa, P=Gpp. Current contains only active edges."""
    n = len(A)
    if R is None:
        R = la.solve(A, np.eye(n), assume_a="gen")
    if current is None:
        current = la.solve(A, -B @ p, assume_a="gen")
    if np.shape(current) != (n,):
        raise ValueError("invalid current size")
    delta = defect(R, A, threads)
    if delta >= 1:
        raise ArithmeticError("inverse witness does not prove contraction")
    # r = A j + B p. All products after this point are exact integer products.
    e = integers(np.r_[current, p])
    r = mul(integers(np.column_stack([A, B])), e)
    w = mul(integers(R), r)
    error = norm(w, "vector") * delta / (1 - delta)

    def quantity(row):
        restricted = take(row, slice(0, n))
        value = sub(mul(row, e), mul(restricted, w))
        return interval(value, norm(restricted, "row") * error)

    V = quantity(mul(integers(p), integers(np.column_stack([T, P]))))
    F = quantity(integers(L))
    return (
        V,
        F,
        dict(
            active=n,
            defect_upper=bounds((0, delta))[1],
            preconditioned_residual_upper=bounds((0, norm(w, "vector")))[1],
            corrected_current_radius=bounds((0, error))[1],
        ),
    )


def scalar(x):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError("expected a finite real JSON number")
    return x


def named_values(row):
    s = row["s11"]
    if type(s) is not list or len(s) != 2:
        raise ValueError("s11 must have two real components")
    return dict(
        s11_real=scalar(s[0]),
        s11_imag=scalar(s[1]),
        directivity=scalar(row["directivity"]),
        objective=scalar(row["objective"]),
    )


def check_total(checks, total, tol):
    total = scalar(total)
    if len(checks) != 5:
        raise ValueError("expected all five certificates")
    low, high = (sum(Q(c["intervals"]["objective"][i]) for c in checks) for i in (0, 1))
    gap = max(abs(Q(total) - x) for x in (low, high))
    if gap > Q(tol):
        raise ArithmeticError("total objective outside acceptance tolerance")
    return bounds((low, high))


def verify(archive, record, rows, reported, threads=4, tol=1e-7):
    values = named_values(reported)
    if not 0 < tol < 1:
        raise ValueError("invalid tolerance")
    meta = record["object"]
    key = meta["key"]
    if len(key) != 64 or set(key) - set("0123456789abcdef"):
        raise ValueError("invalid archive identifier")
    root = Path(archive) / key

    def get(tag):
        path = root / (tag + ".npy")
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != meta["files"][tag]:
                raise ValueError("operator differs from recorded bytes")
        return np.load(path, mmap_mode="r", allow_pickle=False)

    G, L = get("G"), get("L")
    if G.shape != (2016, 2016) or L.shape != (2016,) or G.dtype != complex or L.dtype != complex:
        raise ValueError("expected the full mirrored substrate projection")
    a, u, p = geometry(rows)
    V, F, report = certify(
        G[np.ix_(a, a)],
        G[np.ix_(a, u)],
        G[np.ix_(u, a)],
        G[np.ix_(u, u)],
        L[a + u],
        p,
        threads=threads,
    )
    ghz = meta["ghz"]
    if reported["ghz"] != ghz:
        raise ValueError("frequency mismatch")
    bracket = metrics(ghz, V, F)
    exact_gap = max(abs(Q(v) - Q(end)) for name, v in values.items() for end in bracket[name])
    gap = math.nextafter(float(exact_gap), math.inf)
    if not math.isfinite(gap) or gap > tol:
        raise ArithmeticError(f"reported observables unresolved at {tol:g}, gap {gap:g}")
    return dict(ghz=ghz, **report, intervals=bracket, max_endpoint_gap=gap)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--record", default="results/antenna.json")
    p.add_argument("--output", default="results/certificates.json")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--tol", type=float, default=1e-7)
    p.add_argument("--discovery", help="verify the follow-up map using the same Green matrices")
    args = p.parse_args()
    if not 0 < args.tol < 1:
        p.error("choose a finite tolerance between zero and one")
    doc = json.loads(Path(args.record).read_text())
    check_port(doc)
    total = doc["search"]["score"]
    rows = doc["search"]["tiles"]
    results = doc["search"]["final"]
    if args.discovery:
        candidate = json.loads(Path(args.discovery).read_text())
        total = candidate["final"]
        rows = candidate["tiles"]
        results = [m["measurements"] for m in candidate["full_checks"]]
    if [m["ghz"] for m in results] != [25, 27.5, 30, 32.5, 35] or len(doc["compiles"]) != 5:
        raise ValueError("incomplete frequency set")
    start = perf_counter()
    checks = []
    for rec, metrics_row in zip(doc["compiles"], results):
        item = verify(args.archive, rec, rows, metrics_row, args.threads, args.tol)
        print(item, flush=True)
        checks.append(item)
    summary = dict(
        port=PORT,
        scope="Exact solutions of the stored binary64 conductor systems",
        operator_keys=[r["object"]["key"] for r in doc["compiles"]],
        tiles=rows,
        tolerance=args.tol,
        checks=checks,
        total_objective=check_total(checks, total, args.tol),
        wall_s=perf_counter() - start,
    )
    Path(args.output).write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
