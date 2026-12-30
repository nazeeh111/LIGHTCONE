"""Compile Maxwell operator families one frequency at a time with bounded disk use."""

import fcntl
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from .antenna import Board
from .compile import Archive, digest
from .family import CompiledFamily, Family
from .meter import Meter


def specification(doc):
    if (
        type(doc) is not dict
        or set(doc) != {"schema", "base", "groups", "frequencies_ghz", "tolerance"}
        or doc["schema"] != "lightcone.family/1"
    ):
        raise ValueError("expected a lightcone.family/1 description")
    b = Board()
    coordinates = doc["groups"]
    if type(coordinates) is not list or any(
        type(row) is not list or len(row) != 2 or any(type(n) is not int for n in row)
        for row in coordinates
    ):
        raise ValueError("expected a list of integer tile coordinate pairs")
    fam = Family(b, b.parse(doc["base"]), list(map(tuple, coordinates)))
    gs = doc["frequencies_ghz"]
    if (
        type(gs) is not list
        or not gs
        or len(gs) > 512
        or any(type(g) not in (int, float) or not np.isfinite(g) or g <= 0 for g in gs)
        or any(q >= r for q, r in zip(gs, gs[1:]))
    ):
        raise ValueError("use a strictly increasing list of 1..512 frequencies in GHz")
    tol = doc["tolerance"]
    if type(tol) not in (int, float) or not 0 < tol < 1:
        raise ValueError("expected tolerance between zero and one")
    return b, fam, list(map(float, gs)), tol


def family_plan(doc):
    _, fam, gs, _ = specification(doc)
    d = int(np.count_nonzero(fam.bits)) + 2
    k = len(fam.locations)
    return dict(
        layouts=1 << k,
        stored_coordinates=d,
        frequencies=len(gs),
        raw_matrix_bytes=16 * d * d * len(gs),
        checkpoints="temporary compact file updated after each verified frequency",
        writes_bulk_cache=False,
    )


def _check_rows(compiled, source, codes, tolerance):
    worst = 0.0
    g = source["ghz"]
    index = np.flatnonzero(compiled.frequencies == g)
    if len(index) != 1:
        raise ValueError("compiled file does not contain the test frequency")
    for code in codes:
        expected = compiled.board.solve(source, compiled.family.map(code))[0]
        row = compiled.solve(code, indices=index)[0]
        err = max(
            abs(row["directivity"] - expected["directivity"]),
            abs(row["objective"] - expected["objective"]),
            max(abs(a - b) for a, b in zip(row["s11"], expected["s11"])),
        )
        if not err <= tolerance:
            raise ArithmeticError("compact archive disagrees with the original principal system")
        worst = max(worst, err)
    return worst


def _write(path, callback):
    temp = None
    try:
        with NamedTemporaryFile(dir=path.parent, delete=False, prefix=".build-") as f:
            temp = Path(f.name)
            result = callback(f)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temp, path)
        return result
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


def _identity(doc):
    return hashlib.sha256(
        json.dumps(doc, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    ).hexdigest()


def compile_family(doc, destination, archive="work/greens", progress=None):
    """Use read-only existing projections or compile transiently in memory.

    The sidecar is the commit record. Each completed panel has an independent
    checksum. A newly written panel without a sidecar is verified before use.
    """
    b, fam, gs, tol = specification(doc)
    out = Path(destination)
    if out.suffix != ".npz":
        raise ValueError("family output must end in .npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    info = out.with_suffix(".npz.json")
    with out.with_suffix(".npz.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _build(doc, b, fam, gs, tol, out, info, Archive(archive), progress)


def _build(doc, b, fam, gs, tol, out, info, cache, progress):
    control = fam.bits[fam.bits > 0]
    notes = dict(
        schema="lightcone.family-build/1",
        specification=_identity(doc),
        plan=family_plan(doc),
        panels=[],
    )
    if info.exists():
        old = json.loads(info.read_text())
        if any(old[k] != v for k, v in notes.items() if k != "panels") or (
            old.get("panels") and not out.exists()
        ):
            raise ValueError("different build or missing prior result, use another destination")
        notes = old
    codes = sorted({0, fam.initial_code, (1 << len(fam.locations)) - 1})
    ops = []

    def record(g, step):
        notes["panels"].append(dict(ghz=g, **step))
        notes["archive_sha256"] = digest(out)
        _write(
            info, lambda f: f.write((json.dumps(notes, indent=2, allow_nan=False) + "\n").encode())
        )
        if progress:
            progress(notes["panels"][-1])

    if out.exists():
        if not info.exists():
            raise ValueError("an unrecognized output already exists. Use a new destination")
        prev = CompiledFamily(out)
        n = len(prev.frequencies)
        if (
            n not in (len(notes["panels"]), len(notes["panels"]) + 1)
            or not np.array_equal(gs[:n], prev.frequencies)
            or fam.locations != prev.family.locations
            or fam.initial_code != prev.family.initial_code
            or not np.array_equal(fam.tiles, prev.family.tiles)
        ):
            raise ValueError("prior output does not match this family")
        for i, row in enumerate(notes["panels"]):
            if (
                row["ghz"] != gs[i]
                or hashlib.sha256(prev.matrices[i].tobytes()).hexdigest() != row["sha256"]
            ):
                raise ValueError("a previously verified panel changed")
        if len(notes["panels"]) == n and digest(out) != notes.get("archive_sha256"):
            raise ValueError("previous archive changed")
        ops.extend(prev.matrices)
        if n > len(notes["panels"]):
            # Interrupted after replacing the compact file and before saving
            # its receipt. Verify that one panel against the original world.
            g = gs[n - 1]
            t = Meter()
            check = _check_rows(prev, cache.response(g, False), codes, tol)
            record(
                g,
                dict(
                    recovered=True,
                    max_error=check,
                    sha256=hashlib.sha256(ops[-1].tobytes()).hexdigest(),
                    resources=t.read(),
                ),
            )
    elif not info.exists():
        # Pin this build's identity before the first atomic publication.
        _write(info, lambda f: f.write((json.dumps(notes, indent=2) + "\n").encode()))
    for g in gs[len(ops) :]:
        t = Meter()
        existing = (cache.folder(g) / "manifest.json").is_file()
        source = cache.response(g, False)
        M, ctrl = fam.compile(source)
        if not np.array_equal(control, ctrl) or not np.isfinite(M).all():
            raise ArithmeticError("unresolved family trace")
        ops.append(M)

        def emit(f, source=source):
            np.savez(
                f,
                operators=np.stack(ops),
                controls=control,
                frequencies=np.array(gs[: len(ops)]),
                tiles=np.array(doc["base"]),
                locations=doc["groups"],
            )
            f.flush()
            candidate = CompiledFamily(f.name)
            if not all(np.array_equal(a, b) for a, b in zip(ops, candidate.matrices, strict=True)):
                raise ArithmeticError("compact write did not round-trip")
            return _check_rows(candidate, source, codes, tol)

        gap = _write(out, emit)
        del emit, source
        record(
            g,
            dict(
                reused_projection=existing,
                max_error=gap,
                sha256=hashlib.sha256(M.tobytes()).hexdigest(),
                resources=t.read(),
            ),
        )
    return dict(
        status="checked",
        path=str(out),
        archive_sha256=notes["archive_sha256"],
        samples=len(ops),
        bytes=out.stat().st_size,
        checks_per_sample=len(codes),
        max_error=max(row["max_error"] for row in notes["panels"]),
    )
