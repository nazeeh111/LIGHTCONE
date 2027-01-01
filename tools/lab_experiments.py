"""Build offline material and spin panels from the checked numerical records."""

import json
from pathlib import Path

from tools.verify_path import verify
from tools.verify_spin import verify_crossing, verify_family


def load(path):
    return json.loads(Path(path).read_text())


def lines():
    from tools.verify_spectroscopy import same

    trial = load("results/quantum-line.json")
    check = load("results/instrument-check.json")
    same(check["response"], trial["evidence"]["claim"])
    same(check["resolution"], trial["resolution"]["claim"])
    examples = ("spectroscopy", "narrow-line", "quantum-line")
    receipts = [load(f"results/{x}.json") for x in examples[:2]] + [trial["evidence"]]
    for name, receipt in zip(examples, receipts, strict=True):
        same(receipt["world"], load(f"examples/{name}.json"))
        if receipt["schema"] != "lightcone.spin-spectrum/1":
            raise ValueError("wrong observation")
    return receipts


def tables():
    model = load("results/material.json")
    optimum = verify(model, load("results/path-proof.json"))
    band = load("results/material-band.json")
    physical = load("examples/patterned.json")
    rows = sorted(band["rows"], key=lambda r: r["ghz"])
    if (
        not band["complete"]
        or len(rows) != 41
        or band["strength"] != physical["strength"]
        or physical["pattern"] != model["boxes"]
        or physical["layout"] != model["tiles"]
    ):
        raise ArithmeticError("incompatible material records")
    from tools.verify_robust import digest

    spectra = {}
    for grid, suffix in [("nominal", ""), ("all", "-all")]:
        name = Path(f"results/cosine{suffix}.json")
        if grid == "all" and not name.exists():
            continue
        chart = load(name)
        pencil = load(f"results/pencil{suffix}.json")
        keys = ("question", "grid", "grid_parameters", "nodes", "model")
        if (
            pencil["question"] != physical
            or pencil["grid"] != chart["grid"]
            or grid != chart["grid"]
            or not pencil["complete"]
            or chart["schema"] != "lightcone.cosine-surface/1"
            or chart["binding"] != pencil["binding"]
            or chart["binding"] != digest({key: pencil[key] for key in keys})
        ):
            raise ValueError("incompatible joint model")
        spectra[grid] = chart
    band_proof = load("results/band-proof.json")
    if band_proof["bindings"]["nominal"] != spectra["nominal"]["binding"]:
        raise ValueError("wrong broadband proof")
    switches = load("results/switches-proof.json")
    verify_family(load("examples/switches.json"), switches)
    first = load("results/first-crossing.json")
    verify_crossing(load("examples/memory.json"), first)
    # Keep the full witness for any selected switch pattern. All large
    # integers in the Pauli proof are decimal strings before serialization.
    return dict(
        material=dict(
            physical=physical,
            spectra=spectra,
            band_proof=band_proof,
            projection=optimum,
            baseline=model["baseline"],
            edited=model["checks"][0]["metrics"],
            band=[[r["ghz"], r["original_db"], r["new_db"]] for r in rows],
        ),
        switches=switches,
        lines=lines(),
    )


if __name__ == "__main__":
    data = tables()
    path = Path("lightcone/web/experiments-data.js")
    path.write_text(
        "window.LC_EXPERIMENTS = "
        + json.dumps(data, separators=(",", ":"), allow_nan=False)
        + ";\n"
    )
    print(path, path.stat().st_size)
