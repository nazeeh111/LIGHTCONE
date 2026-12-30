"""Export only the five measured G/L matrices needed to replay and certify designs."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from lightcone.antenna import FREQUENCIES
from lightcone.compile import Archive


def export(path, destination, run):
    cache = Archive(path)
    original = json.loads(Path(run).read_text())
    dest = Path(destination)
    dest.parent.mkdir(exist_ok=True, parents=True)
    pending = dest.with_suffix(".partial")
    hashes = {}
    with ZipFile(pending, "w") as bundle:

        def add(name, blob):
            info = ZipInfo(name, (2026, 12, 30, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            bundle.writestr(info, blob, compress_type=ZIP_DEFLATED, compresslevel=1)
            hashes[name] = hashlib.sha256(blob).hexdigest()

        for g, run in zip(FREQUENCIES, original["compiles"], strict=True):
            obj = cache.load(g)
            meta = obj["meta"]
            if any(meta["files"][key] != run["object"]["files"][key] for key in ("G", "L")):
                raise ValueError("archive differs from reference run")
            prefix = "greens/" + meta["key"] + "/"
            for tag in ("G", "L"):
                add(prefix + tag + ".npy", (cache.folder(g) / (tag + ".npy")).read_bytes())
            meta["files"] = {tag: meta["files"][tag] for tag in ("G", "L")}
            meta["projection_only"] = True
            add(prefix + "manifest.json", (json.dumps(meta, indent=2) + "\n").encode())
            print(g, flush=True)
        add(
            "greens/README.txt",
            b"""LIGHTCONE / 0.1.0
These are the exact five binary64 design responses of the recorded CPU run.
Extract this directory next to the engine or use its full path. No Python
pickle or executable code is included. To replay and certify from the source
tree, build with make and enter

PYTHONPATH=. python3 tools/replay.py --archive greens --output build/replay.json
python3 tools/verify_projection.py --archive greens --output build/check.json
python3 tools/certify_family.py --archive greens --output build/rank.json

Array order is documented in papers/01-surface.md. Volume lifting is omitted.
Use ./lc compile --archive greens to rebuild missing lifting factors locally.
The first compiler will compare against the existing response before saving.
""",
        )
    with ZipFile(pending) as bundle:
        if set(bundle.namelist()) != set(hashes):
            raise ValueError("archive folder mismatch")
        for name, want in hashes.items():
            with bundle.open(name) as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != want:
                    raise ValueError("readback differs: " + name)
    pending.replace(dest)
    print(dest, dest.stat().st_size, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--run", default="results/antenna.json")
    p.add_argument("--output", default="dist/LIGHTCONE-Green.zip")
    args = p.parse_args()
    export(args.archive, args.output, args.run)
