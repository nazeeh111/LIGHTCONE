"""Check pointwise complex-field challenges independently of a measurement policy."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_atlas_fields import field_interval
    from .verify_periodic import LABELS, identical, need, verify
    from .verify_sensor import expand
else:
    from verify_atlas_fields import field_interval
    from verify_periodic import LABELS, identical, need, verify
    from verify_sensor import expand


def read(path):
    return json.loads(Path(path).read_text())


def check(doc, record):
    need(record["schema"] == "lightcone.sensor-fields/1", "independent field schema")
    identical(record["input"], doc, "changed measurement problem")
    worlds = expand(doc)
    measured = {}
    for entry in record["fields"]:
        side = entry["side"]
        need(side in LABELS, "invalid side")
        matches = [(name, w) for name, w in worlds.items() if w[side] == entry["medium"]]
        need(matches, "unexpected medium")
        for name, w in matches:
            need((name, side) not in measured, "repeated field")
            interval = field_interval(w, side, entry["field"], w.get("cutoff"))
            measured[name, side] = interval
    need(len(measured) == 2 * len(worlds), "missing challenge")
    out = {}
    for name in worlds:
        (a, b), (c, d) = (measured[name, side] for side in LABELS)
        out[name] = dict(
            gap=list(map(str, (c - b, d - a))),
            winner="left" if d < a else "right" if b < c else "unresolved",
        )
    return out


def counter(original, shifted, proof):
    """Check an actual bias assignment embedded in the original error class."""
    base = expand(original)["YZ"]
    item = expand(shifted)["YZ"]
    a = Q(base["shared"])
    t = Q(base["independent"])
    expected = dict(base, shared=0, independent=0, margin=0, max_modes=1024)
    for name, delta in zip(LABELS, (a - t, a + t), strict=True):
        expected[name] = dict(base[name], constant=str(Q(base[name]["constant"]) + delta))
    identical(item, expected, "counterexample outside error class")
    call = verify(item, proof)
    need(call["winner"] == "right" and Q(call["lower"]) > Q(319, 100000), "opposite winner")
    return call


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("problem", type=Path)
    p.add_argument("record", type=Path)
    args = p.parse_args()
    for k, v in check(read(args.problem), read(args.record)).items():
        print(k, v["winner"], [float(Q(n)) for n in v["gap"]])
