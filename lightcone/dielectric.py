"""Small response models for a line segment of three-dimensional material edits.

The reduced fit uses a Euclidean minimum residual. The port output uses a
stationary bilinear correction. Every prediction remains an estimate until
tested by a full solve.
"""

import hashlib
import json
from dataclasses import dataclass

import numpy as np
from scipy import linalg as la


@dataclass(frozen=True)
class MaterialPath:
    """Freestanding compressed model for a single geometry, band point and edit direction."""

    ghz: float
    impedance: complex
    factor: complex
    reduced: np.ndarray
    linear: np.ndarray
    gram: np.ndarray
    action: np.ndarray

    @property
    def rank(self):
        return len(self.linear)

    def predict(self, strengths):
        """Evaluate a list of fractional edits between two specified media."""
        values = np.asarray(strengths)
        if (
            values.ndim != 1
            or values.dtype.kind not in "fiu"
            or not len(values)
            or not np.isfinite(values).all()
            or values.min() < 0
            or values.max() > 1
        ):
            raise ValueError("expected a list of edit strengths in [0,1]")
        if len(values) > 4096:
            parts = [self.predict(q) for q in np.array_split(values, (len(values) + 4095) // 4096)]
            return {k: np.concatenate([x[k] for x in parts]) for k in parts[0]}
        t = values.astype(float)
        r = self.rank
        b = self.reduced[:, 0]
        A = self.reduced[None, :, 1 : r + 1] - t[:, None, None] * self.reduced[None, :, r + 1 :]
        # Least squares via QR. Never use normal equations near a resonance.
        q, R = np.linalg.qr(A)
        sigma = np.linalg.svd(R, compute_uv=False)
        if np.any(sigma[:, -1] <= 1e-11 * np.maximum(1.0, sigma[:, 0])):
            raise ArithmeticError("unresolved path projection")
        c = np.linalg.solve(R, (q.conj().transpose(0, 2, 1) @ b)[..., None])[..., 0]
        res = b - (A @ c[..., None])[..., 0]
        rel = np.linalg.norm(res, axis=1) / la.norm(b)
        linear = c @ self.linear
        quadratic = np.sum((c @ self.gram) * c, axis=1) - t * np.sum((c @ self.action) * c, axis=1)
        raw = self.impedance + self.factor * t * linear
        corrected = self.impedance + self.factor * t * (2 * linear - quadratic)
        refl = (corrected - 50) / (corrected + 50)
        if not all(np.isfinite(x).all() for x in (raw, corrected, refl, rel)):
            raise ArithmeticError("nonfinite response")
        return dict(
            impedance_ohm=corrected,
            raw_impedance_ohm=raw,
            s11=refl,
            power=np.abs(refl) ** 2,
            relative_residual=rel,
        )

    def describe(self):
        def encode(a):
            return np.stack((a.real, a.imag), axis=-1).tolist()

        return dict(
            schema="lightcone.material-path/1",
            status="estimate",
            ghz=self.ghz,
            **{
                k: encode(np.asarray(getattr(self, k)))
                for k in ("impedance", "factor", "reduced", "linear", "gram", "action")
            },
        )

    @classmethod
    def read(cls, doc):
        keys = ("impedance", "factor", "reduced", "linear", "gram", "action")
        if (
            set(doc) != set(keys) | {"schema", "status", "ghz"}
            or doc["schema"] != "lightcone.material-path/1"
            or doc["status"] != "estimate"
            or type(doc["ghz"]) not in (float, int)
            or not 0 < doc["ghz"] < np.inf
        ):
            raise ValueError("expected an estimated material path")

        def load(name):
            a = np.asarray(doc[name])
            if (
                a.dtype.kind not in "fiu"
                or not a.ndim
                or a.shape[-1] != 2
                or not np.isfinite(a).all()
            ):
                raise ValueError("invalid material path coefficient")
            return a[..., 0] + 1j * a[..., 1]

        z, k, R, j, M, H = map(load, keys)
        r = j.size
        if (
            not 1 <= r <= 32
            or z.ndim
            or k.ndim
            or j.shape != (r,)
            or M.shape != (r, r)
            or H.shape != (r, r)
            or R.ndim != 2
            or not r <= len(R) <= 2 * r + 1
            or R.shape[1] != 2 * r + 1
            or la.norm(R[:, 0]) == 0
        ):
            raise ValueError("invalid material path dimensions")
        return cls(doc["ghz"], complex(z), complex(k), R, j, M, H)


def compile_material(solver, start, end, *, rank=6, tol=2e-11, progress=None):
    """Compress a material edit, retaining only the observations and small residual matrices."""
    history = []
    for model, event in material_sequence(solver, start, end, rank=rank, tol=tol):
        history.append(event)
        if progress:
            progress(event)
    return model, history


def material_sequence(solver, start, end, *, rank=6, tol=2e-11):
    """Apply the background inverse to a sequence of changing polarization sources."""
    if (
        start._owner is not solver._owner
        or type(rank) is not int
        or not 1 <= rank <= 32
        or type(tol) not in (int, float)
        or not 0 < tol <= 1e-7
    ):
        raise ValueError(
            "expected a solved background from this solver, rank 1..32 and a valid tolerance"
        )
    delta = solver.k2 * (solver.contrast(np.asarray(end)) - start._contrast)
    ids = np.flatnonzero(delta)
    if not len(ids):
        raise ValueError("the path makes no material change")
    root = np.sqrt(delta[ids].astype(complex))
    b = root * start.state[ids]
    if not np.isfinite(b).all() or la.norm(b) == 0:
        raise ArithmeticError("no usable contrast in the excited field")
    rank = min(rank, len(ids))
    W = np.zeros((len(ids), rank), complex, order="F")
    BW = np.empty_like(W)
    v = b / la.norm(b)
    dx = solver.box.dx
    current = 2 * dx**2 * solver.box.step[1] * solver.box.step[2]
    z = complex(*start.metrics["impedance_ohm"])
    factor = -dx * solver.box.step[0] / (2 * current * solver.scale)
    for j in range(rank):
        W[:, j] = v
        src = np.zeros(solver.size, complex)
        src[ids] = root * v
        x, it, rel = solver._iterate(start._contrast, solver._unpack(src), tol, 80, 8)
        y = root * x[ids]
        BW[:, j] = y
        # Hermitian orthogonality for basis construction only.
        q = W[:, : j + 1]
        v = y.copy()
        for _ in range(2):
            v -= q @ (q.conj().T @ v)
        norm = la.norm(v)
        event = dict(rank=j + 1, iterations=it, relative=rel, next_norm=float(norm))
        Z = BW[:, : j + 1]
        reduced = np.linalg.qr(np.column_stack([b, q, Z]), mode="r")
        model = MaterialPath(solver.ghz, z, factor, reduced, q.T @ b, q.T @ q, q.T @ Z)
        yield model, event
        if norm <= 1e-12 * max(la.norm(y), 1.0):
            break
        v /= norm


def fabric(box, rows, start, end, strength, *, cells_per_tile=(3, 3)):
    """Extrude a printed tile mask into the substrate, altering only relative permittivity."""
    a, b = cells_per_tile
    n = box.cells[0] // a
    if n * a != box.cells[0] or n * b != box.cells[1]:
        raise ValueError("mask and grid mismatch")
    if (
        type(rows) is not list
        or len(rows) != n
        or any(type(row) is not str or len(row) != n or set(row) - {"x", "."} for row in rows)
    ):
        raise ValueError("expected 21 rows of x and . for a substrate mask")
    columns = np.array([[x == "x" for x in row] for row in rows[::-1]]).T
    if not np.array_equal(columns, columns[::-1]) or not np.array_equal(columns, columns[:, ::-1]):
        raise ValueError("the material pattern must have both lateral mirrors")
    if (
        not all(type(x) in (int, float) and np.isfinite(x) for x in (start, end, strength))
        or not 0 <= strength <= 1
        or min(start, end) <= 0
    ):
        raise ValueError("expected positive permittivities and strength in [0,1]")
    cells = np.full(box.cells, start, dtype=float)
    cells[columns.repeat(a, 0).repeat(b, 1)] = start + strength * (end - start)
    return cells


def study_key(study):
    """Detect an edit to the experiment behind a published proposal."""
    keys = ("tiles", "boxes", "ghz", "depth_cells", "base_eps", "end_eps", "model")
    payload = {k: study[k] for k in keys}
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    ).hexdigest()


def patterned_world(study, strength, tolerance=1e-7):
    if study.get("schema") != "lightcone.material-study/1" or study.get("complete") is not True:
        raise ValueError("expected a complete material study")
    from .antenna import Board
    from .box import Box

    if study.get("binding") != study_key(study):
        raise ValueError("medium, geometry or model changed since material compilation")
    if (
        type(study["depth_cells"]) is not int
        or study["depth_cells"] != 25
        or study["ghz"] != study["model"]["ghz"]
    ):
        raise ValueError("unsupported substrate depth or frequency mismatch")
    Board().parse(study["tiles"])
    end = fabric(Box(), study["boxes"], study["base_eps"], study["end_eps"], 1)
    count = int(np.count_nonzero(end != study["base_eps"]))
    if (
        not count
        or count != study["changed_cells"]
        or count != 225 * study["changed_columns"]
        or study["end_eps"] == study["base_eps"]
    ):
        raise ValueError("empty or inconsistent material path")
    if type(strength) not in (float, int) or not 0 <= strength <= 1:
        raise ValueError("expected a strength in [0,1]")
    return dict(
        schema="lightcone/1",
        law="patterned_substrate",
        layout=study["tiles"],
        ghz=study["ghz"],
        pattern=study["boxes"],
        start_eps=study["base_eps"],
        end_eps=study["end_eps"],
        strength=strength,
        tolerance=tolerance,
    )


def screen(study, count=4097, strength=None):
    """A proposal on one modeled path. A fresh volume solve is a separate operation."""
    if (
        type(count) is not int
        or not 2 <= count <= 1000001
        or (strength is not None and (type(strength) not in (int, float) or not 0 <= strength <= 1))
    ):
        raise ValueError("use a sample count in 2..1000001 or one strength in [0,1]")
    if study.get("complete") is not True or study.get("schema") != "lightcone.material-study/1":
        raise ValueError("expected a complete material study")
    model = MaterialPath.read(study["model"])
    if study["ghz"] != model.ghz:
        raise ValueError("frequency mismatch")
    grid = np.linspace(0.0, 1.0, count) if strength is None else np.array([strength])
    result = model.predict(grid)
    i = int(np.argmin(result["power"]))
    t = float(grid[i])
    cfg = patterned_world(study, t)
    z = result["impedance_ohm"][i]
    power = float(result["power"][i])
    return dict(
        status="estimate",
        rank=model.rank,
        ghz=model.ghz,
        states=len(grid),
        strength=t,
        impedance_ohm=[float(z.real), float(z.imag)],
        power=power,
        reflection_db=float(10 * np.log10(power)) if power else None,
        relative_residual=float(result["relative_residual"][i]),
        full_experiment=cfg,
    )
