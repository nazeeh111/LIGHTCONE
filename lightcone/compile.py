"""Split thickness parity, then close one asymmetric boundary on the smaller map."""

import fcntl
import hashlib
import json
import os
import resource
import sys
from dataclasses import asdict, replace
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy import linalg as la

from .box import EPS0, Box, Compiler, faces

SCHEMA = "lightcone.green/1"


def peak_bytes():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )


def identifier(box, ghz):
    obj = dict(
        schema=SCHEMA,
        box=asdict(box),
        ghz=float(ghz),
        probe="co-polar-simpson-1" if box.parity == (-1, 1, 0) else "trace",
    )
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


class SplitCompiler:
    """A board need not be reflection symmetric in z after recompilation."""

    def __init__(self, box=Box()):
        if box.parity[2]:
            raise ValueError("expected no pre-existing thickness projection")
        self.box = box
        self.full = Compiler(box)
        self.parts = tuple(
            Compiler(replace(box, ground=False, parity=(*box.parity[:2], p))) for p in (1, -1)
        )

    def compile(self, ghz, far=True, retain=False, log=None):
        start, cpu = perf_counter(), process_time()
        stats = {}
        parts = []
        for label, compiler in zip(("even", "odd"), self.parts):
            result = compiler.compile(ghz, far, retain, log)
            stats[label] = result["seconds"]
            parts.append(result)
        t = perf_counter()
        A = (parts[0]["G"] + parts[1]["G"]) * 0.5
        B = (parts[0]["G"] - parts[1]["G"]) * 0.5
        L = None
        if self.box.ground:
            w = 2 * np.pi * ghz * 1e9
            f = np.concatenate([a.fraction for a in self.full.faces[:2]])
            impedance = (-1j / (w * EPS0)) / (1j * 1e12 + f * (self.box.eps - 1))
            D = A.copy()
            D.ravel()[:: len(D) + 1] += impedance
            Y = la.solve(D, -B, assume_a="gen", check_finite=False, overwrite_a=True)
            G = A + B @ Y
        else:
            Y = np.zeros_like(A)
            G = A
        if far:
            plus, minus = (a["L"] for a in parts)
            L = ((plus - minus) + (plus + minus) @ Y) / np.sqrt(2.0)
        stats["ground"] = perf_counter() - t
        reciprocity = float(la.norm(G - G.T) / la.norm(G))
        if not np.isfinite(reciprocity) or reciprocity > 1e-7 or (far and not np.isfinite(L).all()):
            raise ArithmeticError("reflection closure failed")
        return dict(
            G=G,
            L=L,
            ghz=float(ghz),
            seconds=stats,
            reciprocity=reciprocity,
            sectors=[p.size for p in self.parts],
            cpu_s=process_time() - cpu,
            wall_s=perf_counter() - start,
            peak_bytes=peak_bytes(),
            lift=(Y, parts[0]["equivalent"], parts[1]["equivalent"]) if retain else None,
        )

    def sources(self, lifting, current):
        """Undo the two thickness projections for a single experiment."""
        Y, plus, minus = lifting
        bottom = Y @ current
        out = np.zeros(self.full.size, complex)
        for p, part, q in zip((1, -1), self.parts, (plus, minus)):
            sector = q @ ((bottom + p * current) / np.sqrt(2.0))
            for f in part.faces:
                block = sector[f.span].reshape(f.shape) / f.weights[2]
                for g in self.full.faces:
                    if (g.normal, g.component) != (f.normal, f.component):
                        continue
                    if g.normal != 2 and g.high != f.high:
                        # Without a lateral symmetry each side is independent.
                        continue
                    if g.normal == 2:
                        out[g.span] += (p if g.high else 1) * block.ravel()
                    else:
                        a = out[g.span].reshape(g.shape)
                        L = self.box.cells[2] - int(g.component == 2)
                        for k, z in enumerate(f.indices[2]):
                            a[:, :, k] += block[:, :, k]
                            if 2 * z != L:
                                a[:, :, -k - 1] += (
                                    p * (-1 if g.component == 2 else 1) * block[:, :, k]
                                )
        return out


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class Archive:
    """Read-only mmap on reuse. The manifest is the final commit point."""

    def __init__(self, path, box=Box()):
        if box.parity[2]:
            raise ValueError("storage requires a complete thickness basis")
        self.path = Path(path)
        self.box = box

    def folder(self, ghz):
        if not np.isfinite(ghz) or ghz <= 0:
            raise ValueError("expected positive frequency")
        return self.path / identifier(self.box, ghz)

    def load(self, ghz, lifting=False, verify=True):
        folder = self.folder(ghz)
        meta = json.loads((folder / "manifest.json").read_text())
        if (
            meta["key"] != folder.name
            or meta["ghz"] != ghz
            or meta["schema"] != SCHEMA
            or meta["box"] != json.loads(json.dumps(asdict(self.box)))
        ):
            raise ValueError("archive metadata mismatch")
        top = list(faces(self.box))[1].span.stop
        sizes = [
            list(faces(replace(self.box, ground=False, parity=(*self.box.parity[:2], p))))[
                -1
            ].span.stop
            for p in (1, -1)
        ]
        shapes = {
            "G": (top, top),
            "L": (top,),
            "Y": (top, top),
            "even": (sizes[0], top),
            "odd": (sizes[1], top),
        }
        arrays = {}
        tags = ["G", "L"] if self.box.parity == (-1, 1, 0) else ["G"]
        for tag in tags + (["Y", "even", "odd"] if lifting else []):
            path = folder / (tag + ".npy")
            if verify and digest(path) != meta["files"][tag]:
                raise ValueError("archive checksum mismatch: " + tag)
            arrays[tag] = np.load(path, mmap_mode="r", allow_pickle=False)
            if arrays[tag].dtype != np.complex128 or arrays[tag].shape != shapes[tag]:
                raise ValueError("invalid operator layout: " + tag)
        return dict(
            G=arrays["G"],
            L=arrays.get("L"),
            ghz=ghz,
            meta=meta,
            lift=tuple(arrays[k] for k in ("Y", "even", "odd")) if lifting else None,
        )

    def plan(self, ghz, lifting=False):
        """Estimate new array bytes. Reading the plan creates no cache files."""
        folder = self.folder(ghz)
        top = list(faces(self.box))[1].span.stop
        sizes = [
            list(faces(replace(self.box, ground=False, parity=(*self.box.parity[:2], p))))[
                -1
            ].span.stop
            for p in (1, -1)
        ]
        entries = {"G": top * top}
        if self.box.parity == (-1, 1, 0):
            entries["L"] = top
        if lifting:
            entries.update(Y=top * top, even=sizes[0] * top, odd=sizes[1] * top)
        sizes = {tag: 16 * count + 128 for tag, count in entries.items()}
        exists = (folder / "manifest.json").exists()
        info = self.load(ghz)["meta"] if exists else None
        if info and lifting and "Y" in info["files"]:
            self.load(ghz, True)
        missing = [tag for tag in entries if not info or tag not in info["files"]]
        return dict(
            ghz=float(ghz),
            key=folder.name,
            parity=list(self.box.parity),
            fields=lifting,
            expected_array_bytes=sum(sizes.values()),
            additional_array_bytes=sum(sizes[k] for k in missing),
            missing=missing,
            action="reuse" if not missing else "upgrade" if exists else "compile",
        )

    @staticmethod
    def _compare(saved, key, value):
        norm = max(la.norm(saved[key]), 1.0e-30)
        if not la.norm(saved[key] - value) <= 1e-8 * norm:
            raise ArithmeticError("recomputed projection differs, preserve previous archive")

    def response(self, ghz, lifting=True):
        """Read or compute in memory. Corrupt committed objects fail closed.

        A projection-only store can support full-field observations without
        permanently growing the archive. The original G and L remain authoritative.
        """
        folder = self.folder(ghz)
        saved = None
        if (folder / "manifest.json").exists():
            saved = self.load(ghz)
            if not lifting:
                return saved
            if "Y" in saved["meta"]["files"]:
                return self.load(ghz, True)
        r = SplitCompiler(self.box).compile(ghz, self.box.parity == (-1, 1, 0), lifting)
        if saved is None:
            return r
        for key in ("G", "L"):
            if saved[key] is not None:
                self._compare(saved, key, r[key])
        saved["lift"] = r["lift"]
        return saved

    def build(self, ghz, retain=True, log=None):
        folder = self.folder(ghz)
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / ".writer").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            return self._build(ghz, folder, retain, log)

    def _build(self, ghz, folder, retain, log):
        manifest = folder / "manifest.json"
        saved = None
        if manifest.exists():
            saved = self.load(ghz, False)
            if not retain or "Y" in saved["meta"]["files"]:
                if retain:
                    self.load(ghz, True)
                return saved["meta"], True
        t0 = perf_counter()
        obj = SplitCompiler(self.box).compile(ghz, self.box.parity == (-1, 1, 0), retain, log)
        arrays = {tag: obj.pop(tag) for tag in ["G", "L"]}
        if arrays["L"] is None:
            arrays.pop("L")
        lift = obj.pop("lift")
        if retain:
            arrays.update(zip(("Y", "even", "odd"), lift))
        hashes = {}
        if saved is not None:
            # A projection-only archive may be upgraded with lifting factors.
            # Never replace the bytes used by earlier experiments or witnesses.
            for key in ("G", "L"):
                if key not in arrays:
                    continue
                self._compare(saved, key, arrays[key])
                hashes[key] = saved["meta"]["files"][key]
                del arrays[key]
        for tag, arr in arrays.items():
            path = folder / (tag + ".npy")
            temp = folder / (tag + f".{os.getpid()}.tmp")
            with open(temp, "wb") as output:
                np.save(output, arr, allow_pickle=False)
            hashes[tag] = digest(temp)
            os.replace(temp, path)
        obj.update(
            files=hashes,
            key=folder.name,
            schema=SCHEMA,
            box=asdict(self.box),
            peak_bytes=peak_bytes(),
            with_io_s=perf_counter() - t0,
        )
        pending = folder / f"manifest.{os.getpid()}.tmp"
        pending.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
        os.replace(pending, manifest)
        return json.loads(manifest.read_text()), False
