"""Export the conditional Maxwell trace as interleaved binary64 for local browsers."""

import base64
import json
from pathlib import Path

import numpy as np

from lightcone.antenna import FREQUENCIES, Board
from lightcone.compile import Archive
from lightcone.family import Family


def export(archive):
    d = json.loads(Path("results/discovery.json").read_text())["family"]
    b = Board()
    family = Family(b, b.parse(d["base"]), list(map(tuple, d["locations"])))
    result = dict(controllers=family.bits[family.bits != 0].tolist(), matrices={})
    for f in FREQUENCIES:
        M, ctrl = family.compile(Archive(archive).load(f))
        assert np.array_equal(ctrl, result["controllers"])
        result["matrices"][f"{f:g}"] = base64.b64encode(M.astype("<c16").tobytes()).decode()
    path = Path("lightcone/web/operator.js")
    path.write_text("window.LC_OPERATOR=" + json.dumps(result, separators=(",", ":")) + ";\n")
    print(len(result["controllers"]), path.stat().st_size)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    export(p.parse_args().archive)
