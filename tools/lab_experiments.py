"""Build offline material and spin panels from the checked numerical records."""

import json
from pathlib import Path

from tools.verify_path import verify
from tools.verify_spin import verify_crossing, verify_family


def load(path):
    return json.loads(Path(path).read_text())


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
    switches = load("results/switches-proof.json")
    verify_family(load("examples/switches.json"), switches)
    first = load("results/first-crossing.json")
    verify_crossing(load("examples/memory.json"), first)
    # Keep the full witness for any selected switch pattern. All large
    # integers in the Pauli proof are decimal strings before serialization.
    return dict(
        material=dict(
            physical=physical,
            projection=optimum,
            baseline=model["baseline"],
            edited=model["checks"][0]["metrics"],
            band=[[r["ghz"], r["original_db"], r["new_db"]] for r in rows],
        ),
        switches=switches,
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
