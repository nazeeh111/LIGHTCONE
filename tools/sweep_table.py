"""Package measured cross-frequency responses for slider and screening experiments."""

import base64
import json
from pathlib import Path

import numpy as np


def read(name):
    return json.loads(Path("results", name + ".json").read_text())


def main():
    data = np.load("work/atlas.npy", allow_pickle=False)
    fail = read("missed-peak")
    cert = read("family-certificate")
    scores = data[:, ::10, 3].sum(1)
    bounds = np.array(cert["intervals"])
    if not np.all((scores >= bounds[:, 0]) & (scores <= bounds[:, 1])):
        raise ArithmeticError("score outside the family certificate")
    values = data[:, :, :3].astype("<f4")
    raw = base64.b64encode(values.tobytes()).decode()
    pass5 = np.max(np.sum(values[:, ::10, :2].astype(float) ** 2, axis=2), axis=1) <= 0.1
    pass41 = np.max(np.sum(values[:, :, :2].astype(float) ** 2, axis=2), axis=1) <= 0.1
    if np.flatnonzero(pass5 & ~pass41).tolist() != fail["missed"]:
        raise ArithmeticError("display quantization changes the classification")
    fine = read("spectrum")
    content = dict(
        table=raw,
        shape=values.shape,
        quantization_max=float(abs(values - data[:, :, :3]).max()),
        samples={n: [x[n] for x in fine["rows"]] for n in ("original", "challenger")},
        hidden=fail,
        field=json.loads(Path("work/miss-field.json").read_text()),
        certificate={
            k: cert[k]
            for k in [
                "candidate",
                "candidate_interval",
                "nearest_lower_index",
                "other_lower_bound",
                "certified_gap_at_least",
                "wall_s",
            ]
        },
    )
    path = Path("lightcone/web/spectra.js")
    path.write_text(
        "window.LC_SPECTRA=" + json.dumps(content, separators=(",", ":"), allow_nan=False) + ";\n"
    )
    print(path, path.stat().st_size, content["quantization_max"])


if __name__ == "__main__":
    main()
