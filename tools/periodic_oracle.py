"""Challenge the paired variational bounds with independent complex Fourier solves.

Each input wave lives on a translated material reciprocal lattice. Use
padded Fourier transforms in three phase variables, with an explicit
physical cutoff when requested. No adaptive trial or claim enters GMRES.
"""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.sparse.linalg import LinearOperator, gmres

from tools.verify_oracle import bounds, check


def scalar(value):
    return float(Q(value))


def problem(doc, side, radius, cutoff):
    material = doc[side]
    directions = np.array([r[:3] for r in material["cosines"]], dtype=int)
    if directions.shape != (3, 3) or abs(np.linalg.det(directions)) < 0.5:
        raise ValueError("three independent grating directions are required")
    roots = {}
    for x, y, z, *v in doc["drive"]:
        for j in (1, -1):
            k = (j * x, j * y, j * z)
            roots[k] = np.array(list(map(scalar, v))) / (2 if any(k) else 1)
    for i, v in enumerate(roots):
        for w in list(roots)[:i]:
            q = np.linalg.solve(directions.T, np.subtract(v, w))
            # Coefficients live in disjoint affine reciprocal lattices.
            if np.max(abs(q - np.rint(q))) < 1e-8:
                raise ValueError("overlapping excitation lattices")
    if type(radius) is not int or not 1 <= radius <= 24:
        raise ValueError("choose a phase radius from 1 through 24")
    n = 2 * radius + 3
    axes = np.arange(n)
    a = np.where(axes > radius + 1, axes - n, axes)
    exponents = np.stack(np.meshgrid(a, a, a, indexing="ij"), axis=-1)
    harmonics = exponents @ directions
    samples = sum(
        scalar(row[-1])
        * np.cos(2 * np.pi * axes / n).reshape(tuple(-1 if j == k else 1 for k in range(3)))
        for j, row in enumerate(material["cosines"])
    )
    vectors = np.array(list(roots))[:, None, None, None, :] + harmonics[None]
    valid = np.broadcast_to(np.max(abs(exponents), axis=-1) <= radius, vectors.shape[:-1]).copy()
    if cutoff is not None:
        valid &= np.max(abs(vectors), axis=-1) <= cutoff
    if not valid[:, 0, 0, 0].all():
        raise ValueError("cutoff removes a driving mode")
    q = vectors[valid]
    source = np.zeros(vectors.shape, complex)
    source[:, 0, 0, 0, :] = list(roots.values())
    b = source[valid]
    coords = q.astype(float)
    squared = np.sum(coords**2, axis=-1, keepdims=True)
    normal = coords / np.sqrt(np.maximum(1, squared))
    shift = complex(-scalar(material["constant"]), scalar(doc["loss"]))

    def inverse(u):
        long = np.sum(normal * u, axis=1, keepdims=True) * normal
        return long / shift + (u - long) / (shift + squared)

    def multiply(E):
        grid = np.zeros(vectors.shape, dtype=complex)
        grid[valid] = E
        u = ifftn(grid, axes=(1, 2, 3), workers=1, overwrite_x=True)
        u *= samples[None, ..., None]
        return fftn(u, axes=(1, 2, 3), workers=1, overwrite_x=True)[valid]

    def action(z):
        return z - multiply(inverse(z.reshape(-1, 3))).ravel()

    def residual(e):
        return -np.cross(coords, np.cross(coords, e)) + shift * e - multiply(e) - b

    return q, b, inverse, action, residual


def solve(doc, side, radius, cutoff):
    t0, c0 = perf_counter(), process_time()
    coordinates, b, inverse, action, residual = problem(doc, side, radius, cutoff)
    A = LinearOperator((b.size, b.size), matvec=action, dtype=complex)
    history = []
    z, fail = gmres(
        A,
        b.ravel(),
        rtol=5e-12,
        atol=0,
        restart=40,
        maxiter=12,
        callback=history.append,
        callback_type="pr_norm",
    )
    if fail:
        raise ArithmeticError("unresolved independent field")
    field = inverse(z.reshape(-1, 3))
    defect = np.linalg.norm(residual(field)) / np.linalg.norm(b)
    power = -float(np.vdot(b, field).imag)
    heating = scalar(doc["loss"]) * float(np.vdot(field, field).real)
    if not (0 <= defect <= 1e-7 and 0 < power and abs(power - heating) < 1e-7):
        raise ArithmeticError("inconsistent complex field")
    # The independent certificate can discard small coefficients. Keep
    # significant curl-curl components as well as large field values.
    second = np.cross(coordinates, np.cross(coordinates, field))
    importance = np.max(abs(field) + abs(second), axis=1)
    by_wave = {tuple(map(int, k)): v for k, v in zip(coordinates, field, strict=True)}
    if len(by_wave) != len(coordinates):
        raise ArithmeticError("different phase modes map to one wave vector")
    ids = [
        i
        for i in np.argsort(-importance)
        if tuple(coordinates[i]) >= (0, 0, 0) and importance[i] > 1e-11
    ]
    packed = []
    for i in ids:
        k = tuple(map(int, coordinates[i]))
        w = (by_wave[k] + by_wave[tuple(-x for x in k)]) / 2
        packed.append(
            [*k, *[str(round(float(x) * 2**58)) for array in (w.real, -w.imag) for x in array]]
        )
    result = dict(
        phase_radius=radius,
        components=int(b.size),
        iterations=len(history),
        truncated_residual=float(defect),
        power=power,
        heating=heating,
    )
    result["solve"] = {"wall_s": perf_counter() - t0, "cpu_s": process_time() - c0}
    for count in [96, 256, 512, 1024, 2048]:
        result["rows"] = packed[:count]
        interval = bounds(doc, side, result, cutoff)
        result["interval"] = list(map(str, interval))
        if interval[1] - interval[0] < Q(1, 50000) or len(packed) <= count:
            break
    return result


def run(doc, where, radius):
    data = dict(schema="lightcone.periodic-oracle/1", world=doc, checks=[])
    if where.exists():
        data = json.loads(where.read_text())
        check(doc, data, complete=False)
        if any(
            item[side]["phase_radius"] != radius
            for item in data["checks"]
            for side in ("left", "right")
        ):
            raise ValueError("phase order changed on resume")
    for k in [111, 112, 113, 114, None][len(data["checks"]) :]:
        item = dict(cutoff="continuum" if k is None else k)
        for side in ("left", "right"):
            row = solve(doc, side, radius, k)
            print(
                item["cutoff"],
                side,
                row["components"],
                row["iterations"],
                row["power"],
                [float(Q(x)) for x in row["interval"]],
                row["solve"]["cpu_s"],
                flush=True,
            )
            item[side] = row
        data["checks"].append(item)
        check(doc, data, complete=False)
        tmp = where.with_suffix(".part")
        with tmp.open("x") as f:
            f.write(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
        tmp.replace(where)
    return check(doc, data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("--radius", type=int, default=7)
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    print(run(json.loads(args.question.read_text()), args.save, args.radius))
