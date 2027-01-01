"""Local simulator and machine-readable experiment protocol."""

import argparse
import json
import os
import platform
import sys
from pathlib import Path
from zipfile import BadZipFile

from . import Box, Compiler, __version__
from .antenna import FREQUENCIES, SEED, Board
from .compile import Archive
from .discovery import discover
from .meter import Meter
from .program import LAWS, Laboratory, plan
from .search import search
from .thermal import parse


def _load(name):
    return json.loads(sys.stdin.read() if name == "-" else Path(name).read_text())


def _options(p, output=True, archive=False):
    if output:
        p.add_argument("-o", "--output", type=Path, help="save JSON here in place of stdout")
    if archive:
        p.add_argument("--archive", default=os.environ.get("LIGHTCONE_ARCHIVE", "work/greens"))


def parser():
    p = argparse.ArgumentParser(prog="lc", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    subs = p.add_subparsers(dest="command", required=True)
    _options(subs.add_parser("doctor", help="inspect the host and perform a small solve"))
    for key, helptext in [
        ("plan", "inspect the mathematical model and strategy"),
        ("run", "execute a portable experiment"),
        ("discover", "synthesize a heat iteration program"),
    ]:
        cmd = subs.add_parser(key, help=helptext)
        cmd.add_argument("file", help="world JSON path or - for stdin")
        _options(cmd, archive=key == "run")
        if key == "run":
            cmd.add_argument("--workers", type=int, default=4)
            cmd.add_argument(
                "--evidence-only",
                action="store_true",
                help="write just the independent heat, inverse, sine-series or spin evidence",
            )
        if key == "discover":
            cmd.add_argument("--backend", choices=["cpu", "metal"], default="cpu")
            cmd.add_argument("--radius", type=int, default=8)
    cmd = subs.add_parser("compile", help="precompute or reopen the antenna Green operators")
    cmd.add_argument(
        "--with-fields", action="store_true", help="also retain reconstruction factors on disk"
    )
    cmd.add_argument(
        "--dry-run", action="store_true", help="check existing objects and estimate disk use"
    )
    cmd.add_argument(
        "--asymmetric", action="store_true", help="prepare three tensors for off-axis edits"
    )
    cmd.add_argument("--ghz", type=float, choices=FREQUENCIES, nargs="+", default=FREQUENCIES)
    _options(cmd, archive=True)
    cmd = subs.add_parser("optimize", help="search for a five-frequency antenna layout")
    cmd.add_argument("--seed", type=int, default=SEED)
    cmd.add_argument("--limit", type=int, default=10000)
    _options(cmd, archive=True)
    cmd = subs.add_parser("compile-family", help="stream a compact band with no new bulk cache")
    cmd.add_argument("file")
    cmd.add_argument("destination", type=Path)
    cmd.add_argument("--dry-run", action="store_true")
    _options(cmd, False, True)
    cmd = subs.add_parser(
        "material", help="screen a reusable material path, optionally checking the selected volume"
    )
    cmd.add_argument("study", type=Path)
    options = cmd.add_mutually_exclusive_group()
    options.add_argument("--count", type=int, default=4097)
    options.add_argument("--strength", type=float)
    cmd.add_argument("--check", action="store_true", help="solve Maxwell at the selected parameter")
    _options(cmd)
    cmd = subs.add_parser(
        "robust", help="propose a dielectric change across two grids with a bounded setting error"
    )
    cmd.add_argument("study", type=Path)
    cmd.add_argument("refined", type=Path)
    cmd.add_argument(
        "--allowance",
        required=True,
        help="absolute strength error, given as a decimal or a fraction",
    )
    cmd.add_argument("--points", type=int, default=1025)
    _options(cmd)
    cmd = subs.add_parser("family", help="solve or optimize a portable multi-frequency operator")
    cmd.add_argument("path", type=Path)
    cmd.add_argument("--code", type=int)
    cmd.add_argument("--sheet", type=float, default=0.0)
    cmd.add_argument(
        "--estimate-ghz",
        type=float,
        help="estimate reflection and frequency derivative between samples",
    )
    cmd.add_argument("--ceiling-db", type=float)
    cmd.add_argument("--weight", type=float, default=200.0)
    cmd.add_argument("--target", type=float, default=15.0)
    cmd.add_argument("--fixed-order", action="store_true")
    _options(cmd)
    cmd = subs.add_parser("lab", help="run the loopback lab and numerical API")
    _options(cmd, False, True)
    cmd.add_argument("--port", type=int, default=8765)
    cmd = subs.add_parser(
        "readings", help="stream bounded material estimates from a JSONL sensor log"
    )
    cmd.add_argument("file")
    cmd.add_argument("measurements", type=Path)
    cmd = subs.add_parser(
        "sweep", help="evaluate a continuous compressed frequency and material model"
    )
    cmd.add_argument("surface", type=Path)
    cmd.add_argument("--ghz", type=float, help="single evaluation frequency in GHz")
    cmd.add_argument("--strength", type=float, help="single material setting")
    cmd.add_argument("--frequencies", type=int)
    cmd.add_argument("--edits", type=int)
    cmd.add_argument(
        "--stream",
        action="store_true",
        help="retain only worst cases using the native cosine kernel",
    )
    _options(cmd)
    cmd = subs.add_parser(
        "band-design", help="propose a common material for a frequency band with bounded error"
    )
    cmd.add_argument("surfaces", nargs="+", type=Path)
    cmd.add_argument("--allowance", required=True)
    cmd.add_argument("--samples", type=int, default=1001)
    _options(cmd)
    cmd = subs.add_parser("agent", help="read and write one JSON object per line")
    cmd.add_argument(
        "--surfaces", type=Path, nargs="+", help="preload frequency and material surfaces"
    )
    cmd.add_argument(
        "--material-pair",
        type=Path,
        nargs=2,
        metavar=("STUDY", "REFINED"),
        help="use a preselected pair of material projections for robust proposals",
    )
    cmd.add_argument(
        "--family", type=Path, help="load a single compact operator for repeated calls"
    )
    _options(cmd, False, True)
    return p


def doctor():
    import numpy as np
    import scipy

    from .heat import relax
    from .wave import WaveWorld

    meter = Meter()
    c = Compiler(Box(cells=(3, 3, 3), padding=(3, 3, 3), pml=1))
    result = c.compile(30, far=False)
    w = WaveWorld((7, 7, 7), [(2, 3, 3), (4, 3, 3)], 7)
    trace = w.compile()
    force = np.eye(7, 2)
    discrepancy = float(np.max(abs(trace.solve(force) - w.direct(force))))
    CPU, _ = relax(np.ones((3, 3, 3)), np.ones((3, 3, 3)), [1 / 7])
    if discrepancy > 1e-12 or not np.allclose(CPU, 1 / 7):
        raise ArithmeticError("native smoke test failed")
    return dict(
        version=__version__,
        system=platform.system(),
        architecture=platform.machine(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        status="checked",
        small_reciprocity=result["reciprocity"],
        wave_gap=discrepancy,
        metal=meter.lib.lc_device().decode() if meter.lib else "unavailable",
        laws=sorted(LAWS),
        counters=meter.read(),
    )


def agent(archive, family_path=None, material_pair=None, surfaces=None):
    from .family import CompiledFamily
    from .frequency import antenna_model, predicted_reflection

    session = Laboratory(archive)
    from .surface import PowerSurface

    spectra = [PowerSurface.read(_load(p)) for p in surfaces or []]
    if len({v.grid for v in spectra}) != len(spectra):
        raise ValueError("select one surface per grid")
    pair = [_load(p) for p in material_pair] if material_pair else None
    family = CompiledFamily(family_path) if family_path else None
    model = None
    for line in sys.stdin:
        try:
            request = json.loads(line)
            if not isinstance(request, dict):
                raise ValueError("expected a request object")
            op = request["op"]
            expected = {
                "list": set(),
                "plan": {"world"},
                "reset": set(),
                "run": {"world"},
                "family": {"code", "sheet", "indices"},
                "estimate": {"code", "sheet", "ghz"},
                "optimize": {"weight", "target", "ceiling_db", "adaptive"},
                "discover": {"world", "radius"},
                "robust": {"allowance", "points"},
                "sweep": {"grid", "ghz", "strength", "frequencies", "edits", "stream"},
                "band-design": {"allowance", "samples"},
            }
            if op not in expected or set(request) - {"op"} - expected[op]:
                raise ValueError("unknown operation or argument")
            if op in ("family", "estimate", "optimize") and family is None:
                raise ValueError("start lc agent with --family PATH")
            if op == "family":
                result = dict(
                    status="checked",
                    code=request["code"],
                    observations=family.solve(
                        request["code"], request.get("sheet", 0.0), request.get("indices")
                    ),
                )
            elif op == "estimate":
                if model is None:
                    model = antenna_model(family)
                result = predicted_reflection(
                    family, model, request["code"], request["ghz"], request.get("sheet", 0.0)
                )
            elif op == "optimize":
                result = family.optimize(**{k: v for k, v in request.items() if k != "op"})
            elif op in ("sweep", "band-design"):
                from .band import band_design

                if not spectra:
                    raise ValueError("start lc agent with --surfaces PATH")
                if op == "band-design":
                    result = band_design(
                        spectra, request["allowance"], samples=request.get("samples", 1001)
                    )
                else:
                    name = request.get("grid", spectra[0].grid)
                    item = next((q for q in spectra if q.grid == name), None)
                    if item is None:
                        raise ValueError("unavailable grid")
                    result = item.observation(
                        **{k: v for k, v in request.items() if k not in ("op", "grid")}
                    )
            elif op == "robust":
                from .robust import robust_design

                if pair is None:
                    raise ValueError("start lc agent with --material-pair STUDY REFINED")
                result = robust_design(
                    *pair, request["allowance"], points=request.get("points", 1025)
                )
            elif op == "discover":
                doc = request["world"]
                result = discover(
                    parse(doc), doc["probe"], doc["tolerance"], request.get("radius", 8)
                )[0]
            elif op == "run":
                result = session.run(request["world"])
            elif op == "plan":
                result = plan(request["world"])
            elif op == "list":
                result = LAWS
            elif op == "reset":
                session = Laboratory(archive)
                model = None
                result = {"reset": True}
            else:
                raise ValueError("unknown operation")
            response = json.dumps(
                dict(ok=True, result=result), allow_nan=False, separators=(",", ":")
            )
        except (
            ValueError,
            KeyError,
            RuntimeError,
            OSError,
            ArithmeticError,
            TypeError,
            IndexError,
            AttributeError,
            BadZipFile,
        ) as exc:
            response = json.dumps(dict(ok=False, error=str(exc)))
        print(response, flush=True)


def execute(a):
    if a.command == "doctor":
        return doctor()
    if a.command == "plan":
        return plan(_load(a.file))
    if a.command == "run":
        result = Laboratory(a.archive, a.workers).run(_load(a.file))
        if a.evidence_only and "evidence" not in result:
            raise ValueError("this law does not produce a standalone interval witness")
        return result["evidence"] if a.evidence_only else result
    if a.command == "discover":
        doc = _load(a.file)
        return discover(parse(doc), doc["probe"], doc["tolerance"], a.radius, a.backend)[0]
    if a.command == "compile":
        from dataclasses import replace

        from .asymmetric import SECTORS

        if len(set(a.ghz)) != len(a.ghz):
            raise ValueError("choose distinct frequencies")
        sectors = SECTORS if a.asymmetric else SECTORS[:1]
        if a.dry_run:
            plans = [
                Archive(a.archive, replace(Box(), parity=p)).plan(g, a.with_fields)
                for g in a.ghz
                for p in sectors
            ]
            return dict(
                objects=plans,
                additional_array_bytes=sum(q["additional_array_bytes"] for q in plans),
            )
        result = []
        for g in a.ghz:

            def report(name, t, g=g):
                print(f"{g:g} GHz {name} {t:.3f} s", file=sys.stderr, flush=True)

            if a.asymmetric:
                from .asymmetric import prepare

                objects = prepare(a.archive, g, report, a.with_fields)
            else:
                objects = [Archive(a.archive).build(g, retain=a.with_fields, log=report)]
            for obj, reused in objects:
                result.append(dict(ghz=g, key=obj["key"], reused=reused))
        return dict(objects=result)
    if a.command == "optimize":
        if not 1 <= a.limit <= 100000:
            raise ValueError("choose a positive trial limit at most 100000")
        records = [Archive(a.archive).load(g) for g in FREQUENCIES]
        return search(records, Board(), a.seed, 1280, a.limit, 20)
    if a.command == "compile-family":
        from .stream import compile_family, family_plan

        doc = _load(a.file)
        if a.dry_run:
            return family_plan(doc)
        return compile_family(
            doc,
            a.destination,
            a.archive,
            lambda m: print(
                f"{m['ghz']:g} GHz, gap {m['max_error']:.3g}", file=sys.stderr, flush=True
            ),
        )
    if a.command in ("sweep", "band-design"):
        from .band import band_design
        from .surface import PowerSurface

        if a.command == "sweep":
            return PowerSurface.read(_load(a.surface)).observation(
                ghz=a.ghz,
                strength=a.strength,
                frequencies=a.frequencies,
                edits=a.edits,
                stream=a.stream,
            )
        return band_design(
            [PowerSurface.read(_load(p)) for p in a.surfaces], a.allowance, samples=a.samples
        )
    if a.command == "robust":
        from .robust import robust_design

        return robust_design(_load(a.study), _load(a.refined), a.allowance, points=a.points)
    if a.command == "material":
        from .dielectric import screen

        timer = Meter()
        result = screen(json.loads(a.study.read_text()), a.count, a.strength)
        result["counters"] = timer.read()
        if not a.check:
            return result
        full = Laboratory().run(result["full_experiment"])
        diff = abs(
            complex(*result["impedance_ohm"]) - complex(*full["measurements"]["impedance_ohm"])
        )
        return dict(
            status=full["status"], proposal=result, full=full, impedance_difference_ohm=diff
        )
    if a.command == "family":
        from .family import CompiledFamily

        meter = Meter()
        family = CompiledFamily(a.path)
        if a.code is not None:
            if a.ceiling_db is not None or a.weight != 200.0 or a.target != 15.0:
                raise ValueError("score and ceiling options belong to optimization")
            if a.estimate_ghz is not None:
                from .frequency import antenna_model, predicted_reflection

                model = antenna_model(family)
                value = predicted_reflection(family, model, a.code, a.estimate_ghz, a.sheet)
                return dict(
                    **value,
                    code=a.code,
                    sheet_ohm=a.sheet,
                    training=family.frequencies[::2].tolist(),
                    support=model.nodes.tolist(),
                    counters=meter.read(),
                )
            rows = family.solve(a.code, sheet=a.sheet)
            worst = max(rows, key=lambda m: m["reflection_db"])
            return dict(
                status="checked",
                code=a.code,
                sheet_ohm=a.sheet,
                observations=rows,
                worst_db=worst["reflection_db"],
                frequency_ghz=worst["ghz"],
                counters=meter.read(),
            )
        if a.sheet or a.estimate_ghz is not None:
            raise ValueError("use --code with --sheet or --estimate-ghz")
        return dict(
            **family.optimize(a.weight, a.target, a.ceiling_db, not a.fixed_order),
            counters=meter.read(),
        )
    if a.command == "agent":
        agent(a.archive, a.family, a.material_pair, a.surfaces)
    if a.command == "lab":
        from .lab import serve

        serve(a.archive, a.port)
    return None


def main():
    a = parser().parse_args()
    try:
        if a.command == "readings":
            from .inverse import readings

            unresolved = False
            with a.measurements.open() as rows:
                for i, record in enumerate(readings(_load(a.file), rows)):
                    if i and record["claim"]["status"] == "unresolved":
                        unresolved = True
                    print(json.dumps(record, allow_nan=False, separators=(",", ":")), flush=True)
            if not i:
                raise ValueError("empty sensor log")
            return 2 if unresolved else 0
        result = execute(a)
        if result is None:
            return 0
        text = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if getattr(a, "output", None):
            a.output.write_text(text)
        else:
            sys.stdout.write(text)
        return (
            2 if result.get("status", result.get("claim", {}).get("status")) == "unresolved" else 0
        )
    except (
        ValueError,
        KeyError,
        RuntimeError,
        ArithmeticError,
        OSError,
        TypeError,
        IndexError,
        AttributeError,
        BadZipFile,
    ) as exc:
        print(json.dumps(dict(status="unresolved", reason=str(exc))), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
