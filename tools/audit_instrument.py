"""Check the three laboratory spectra and the resolution choices without NumPy."""

import json
from pathlib import Path

if __package__:
    from .check_instrument import replay
    from .verify_spectroscopy import same, verify, verify_resolution
else:
    from check_instrument import replay
    from verify_spectroscopy import same, verify, verify_resolution


def read(name):
    return json.loads(Path(name).read_text())


def check():
    data = Path("lightcone/web/experiments-data.js").read_text()
    lines = json.loads(data.partition("=")[2].strip().removesuffix(";"))["lines"]
    if len(lines) != 3:
        raise ValueError("bad spectrum count")
    decisions = []
    for index, case in enumerate(("spectroscopy", "narrow-line")):
        doc = read(f"examples/{case}.json")
        evidence = read(f"results/{case}.json")
        same(lines[index], evidence)
        decisions.append(verify(doc, evidence)["status"])
    verify_resolution(
        read("examples/spectral-resolution.json"), read("results/spectral-resolution.json")
    )
    doc = read("examples/quantum-line.json")
    study = read("results/quantum-line.json")
    same(study["evidence"], lines[2])
    result = replay(doc, study, requests=["0", "0.75", "1.02", "5", "8"])
    same(result, read("results/instrument-check.json"))
    decisions.append(result["response"]["status"])
    same(decisions, ["certified", "unresolved", "certified"])
    if result["minimum_order"]["order"] != 22:
        raise ValueError("minimum order not established")
    for test in read("results/remote-spin.json")["checks"]:
        verify(test["evidence"]["world"], test["evidence"])
    return dict(orders=[18, 18, 22], status=decisions, threshold=result["resolution"]["interval"])


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
