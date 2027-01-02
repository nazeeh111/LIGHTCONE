"""Assemble a Python-ABI-independent wheel from the tested C ABI libraries.

Useful on offline machines. No Python development headers or editable installs.
"""

import csv
import gzip
import hashlib
import io
import platform
import re
import subprocess
import sysconfig
import tarfile
import tomllib
from base64 import urlsafe_b64encode
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]


def metadata(project):
    requires = "".join("Requires-Dist: " + value + "\n" for value in project["dependencies"])
    for extra, deps in project.get("optional-dependencies", {}).items():
        requires += "Provides-Extra: " + extra + "\n"
        requires += "".join(f'Requires-Dist: {dep}; extra == "{extra}"\n' for dep in deps)
    return f"""Metadata-Version: 2.4
Name: {project["name"]}
Version: {project["version"]}
Summary: {project["description"]}
Requires-Python: {project["requires-python"]}
License-Expression: AGPL-3.0-or-later
License-File: LICENSE
License-File: NOTICE.md
Project-URL: Repository, https://github.com/nazeeh111/LIGHTCONE
Description-Content-Type: text/markdown
{requires}
{(ROOT / "README.md").read_text()}
"""


def source_files():
    names = ["LICENSE", "NOTICE.md", "README.md", "pyproject.toml", "Makefile", "lc"]
    names.extend(name for name in ("CONTRIBUTING.md", "CITATION.cff") if (ROOT / name).exists())
    suffixes = {
        "include": {".h", ".hpp", ".modulemap"},
        "src": {".cpp", ".mm"},
        "examples": {".txt", ".json", ".jsonl", ".cpp", ".py", ".swift"},
        "tests": {".py", ".c", ".cpp", ".cjs"},
        "tools": {".py"},
        "docs": {".md", ".png"},
        "proofs": {".lean", ".sh"},
        "papers": {".md", ".pdf"},
        "results": {".txt", ".json"},
        "lightcone": {".py", ".js", ".css", ".html", ".svg", ".txt", ".ttf", ".json"},
    }
    for folder, extensions in suffixes.items():
        for path in sorted((ROOT / folder).rglob("*")):
            if (
                path.is_file()
                and not path.is_symlink()
                and path.suffix in extensions
                and path.name not in {"brief.md", "lab-design.md"}
                and not any(k.startswith(".") for k in path.relative_to(ROOT).parts)
            ):
                names.append(path.relative_to(ROOT).as_posix())
    return names


def build_sdist(sdist_directory, config_settings=None):
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    base = project["name"].replace("-", "_") + "-" + project["version"]
    dest = Path(sdist_directory)
    dest.mkdir(exist_ok=True, parents=True)
    out = dest / (base + ".tar.gz")
    with (
        gzip.GzipFile(str(out), "wb", mtime=0) as stream,
        tarfile.open(fileobj=stream, mode="w", format=tarfile.PAX_FORMAT) as archive,
    ):
        for name in ["PKG-INFO", *source_files()]:
            b = metadata(project).encode() if name == "PKG-INFO" else (ROOT / name).read_bytes()
            entry = tarfile.TarInfo(base + "/" + name)
            entry.mode = 0o755 if name == "lc" or name.endswith(".sh") else 0o644
            entry.size = len(b)
            archive.addfile(entry, io.BytesIO(b))
    return out.name


def build(dest=None):
    subprocess.run(["make", "engine"], cwd=ROOT, check=True)
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    version = project["version"]
    package = project["name"].replace("-", "_") + "-" + version
    files = {
        "engine": "liblightcone.so",
        "wave": "wave.so",
        "spin": "spin.so",
        "cpu": "relax.so",
        "yee": "yee.so",
    }
    if platform.system() == "Darwin":
        files.update(meter="meter.dylib", metal="metal.dylib")
        target = []
        for filename in files.values():
            cmds = subprocess.check_output(
                ["otool", "-l", str(ROOT / "build" / filename)], text=True
            )
            target.extend(map(int, re.findall(r"minos (\d+)", cmds)))
        major = max(target)
        tag = f"macosx_{major}_0_{platform.machine()}"
    else:
        tag = sysconfig.get_platform().replace("-", "_").replace(".", "_")
    tag = "py3-none-" + tag
    dest = Path(dest) if dest is not None else ROOT / "dist"
    dest.mkdir(exist_ok=True, parents=True)
    wheel = dest / (package + "-" + tag + ".whl")
    dist = package + ".dist-info/"
    ledger = io.StringIO()
    writer = csv.writer(ledger, lineterminator="\n")
    with ZipFile(wheel, "w") as z:

        def add(name, data, mode=0o644):
            if isinstance(data, str):
                data = data.encode()
            info = ZipInfo(name, date_time=(2026, 12, 30, 0, 0, 0))
            info.external_attr = (0o100000 | mode) << 16
            z.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=6)
            if name != dist + "RECORD":
                digest = urlsafe_b64encode(hashlib.sha256(data).digest()).decode().rstrip("=")
                writer.writerow((name, "sha256=" + digest, len(data)))

        for pattern in ["lightcone/*.py", "lightcone/web/*"]:
            for p in sorted(ROOT.glob(pattern)):
                if p.is_file() and p.suffix in [
                    ".py",
                    ".js",
                    ".css",
                    ".html",
                    ".svg",
                    ".txt",
                    ".ttf",
                    ".json",
                ]:
                    add(str(p.relative_to(ROOT)), p.read_bytes())
        for key, file in files.items():
            add("lightcone/_" + key + ".so", (ROOT / "build" / file).read_bytes(), 0o755)
        add(dist + "METADATA", metadata(project))
        add(
            dist + "WHEEL",
            f"Wheel-Version: 1.0\nGenerator: lightcone-offline\nRoot-Is-Purelib: false\nTag: {tag}\n",
        )
        add(
            dist + "entry_points.txt",
            "[console_scripts]\n"
            + "".join(k + " = " + v + "\n" for k, v in project["scripts"].items()),
        )
        for filename in ("LICENSE", "NOTICE.md"):
            add(dist + "licenses/" + filename, (ROOT / filename).read_bytes())
        writer.writerow((dist + "RECORD", "", ""))
        add(dist + "RECORD", ledger.getvalue())
    with ZipFile(wheel) as z:
        if z.testzip() is not None:
            raise ValueError("wheel failed integrity check")
    print(wheel)
    return wheel.name


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    return build(wheel_directory)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sdist", action="store_true", help="write a portable source archive instead"
    )
    if parser.parse_args().sdist:
        print(build_sdist(ROOT / "dist"))
    else:
        build()
