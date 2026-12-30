"""Bundle self-contained data for the laboratory. No solver dependency in the page."""

import json
from pathlib import Path

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family


def read(key):
    return json.loads(Path("results", key + ".json").read_text())


def build(archive="work/greens", use_saved=False):
    ab = read("antenna")
    discovery = read("discovery")
    transfer = read("transfer")
    checks = read("field-checks")
    sample = read("family-benchmark")
    b = Board()
    d = discovery["family"]
    f = Family(b, b.parse(d["base"]), list(map(tuple, d["locations"])))
    if use_saved:
        data = np.load("work/family.npz")["values"]
    else:
        data = np.stack([f.evaluate(Archive(archive).load(g)) for g in FREQUENCIES], axis=1)
    assert data.shape == (4096, 5, 4) and np.isfinite(data).all()
    obj = data[:, :, 3].sum(1)
    assert int(obj.argmin()) == d["best_code"] and abs(obj.min() - discovery["final"]) < 1e-7
    assert b.rows(f.map(d["best_code"])) == discovery["tiles"]
    if Path("results/spectrum.json").exists():
        spectra = read("spectrum")["rows"]
    else:
        spectra = [
            dict(ghz=g, original=x["measurements"], challenger=y["measurements"])
            for g, x, y in zip(FREQUENCIES, ab["validation"], discovery["full_checks"])
        ]
    order = np.argsort([v["ghz"] for v in spectra])
    docs = {}
    for name, tiles, metrics, cert in [
        ("original", ab["search"]["tiles"], ab["search"]["final"], "certificates"),
        (
            "challenger",
            discovery["tiles"],
            [x["measurements"] for x in discovery["full_checks"]],
            "discovery-certificates",
        ),
    ]:
        docs[name] = dict(
            tiles=tiles,
            band=metrics,
            cert=read(cert),
            spectrum=[
                [
                    spectra[i]["ghz"],
                    spectra[i][name]["reflection_db"],
                    spectra[i][name]["directivity"],
                ]
                for i in order
            ],
            checks=[c for c in checks["fields"] if c["layout"] == name],
        )
    feedback = transfer["feedback"]
    feedback["final"]["temperature_slice_K"] = np.round(
        feedback["final"]["temperature_slice_K"], 7
    ).tolist()
    feedback["final"]["displacement_nm"] = np.round(
        feedback["final"]["displacement_nm"], 7
    ).tolist()
    payload = dict(
        designs=docs,
        frequency=FREQUENCIES,
        family=dict(
            base=d["base"],
            locations=d["locations"],
            winner=d["best_code"],
            initial=d["initial_code"],
            values=data[:, :, :3].round(12).tolist(),
        ),
        run=dict(
            peak=ab["peak_bytes"],
            unknowns=ab["unknowns"],
            design=ab["design"],
            trace=ab["trace"],
            trials=ab["search"]["trials"],
            accepted=ab["search"]["accepted"],
            time=ab["total"]["wall_including_import_s"],
            ratio=sample["query_ratio"],
            combined=sample["with_conditioning_ratio"],
            margin=sample["margin"],
            comparison=sample["totals_s"],
            prep=sample["conditioning_s"],
            hardware="Apple M4 · 32 GB",
            release="a3864e2",
        ),
        refined_peak=read("broadband")["fresh_solves"][0],
        feedback=feedback,
    )
    out = Path("lightcone/web/data.js")
    tmp = out.with_suffix(".pending")
    tmp.write_text(
        "window.LC_DATA=" + json.dumps(payload, separators=(",", ":"), allow_nan=False) + ";\n"
    )
    tmp.replace(out)
    print(out, out.stat().st_size, len(spectra))


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--saved", action="store_true")
    p.add_argument("--archive", default="work/greens")
    args = p.parse_args()
    build(args.archive, args.saved)
