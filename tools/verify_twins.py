"""Verify two continuous decisions and the exact equality of their coarse input data.

Inputs are the nominal laws. If perturbations are used, couple each
design's real offset identically across worlds when comparing coarse
operators. The power inequalities hold for the whole error class.
"""

import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_atlas import BASE, checked_regions, labels
    from .verify_periodic import LABELS, identical, need, spectrum
else:
    from verify_atlas import BASE, checked_regions, labels
    from verify_periodic import LABELS, identical, need, spectrum


def check(worlds, receipts):
    need(len(worlds) == len(receipts) == 2, "two experiments required")
    maps = [checked_regions(q, r) for q, r in zip(worlds, receipts, strict=True)]
    a, b = [doc["world"] for doc in worlds]
    for key in set(a) - set(LABELS):
        identical(a[key], b[key], "unmatched driving data or comparison assumptions")
    differences = {}
    for name in LABELS:
        identical(a[name]["constant"], b[name]["constant"], "different mean")
        spectra = [spectrum(w[name]["cosines"], True) for w in (a, b)]
        s, t = spectra
        shifts = {
            k: s.get(k, 0) - t.get(k, 0) for k in s.keys() | t.keys() if s.get(k, 0) != t.get(k, 0)
        }
        need(
            shifts and all(BASE in map(abs, k) for k in shifts),
            "different visible operator entries",
        )
        differences[name] = len(shifts)
    schedules = [labels(v) for v in maps]
    for schedule in schedules:
        need(
            len(schedule) == 1 and schedule[0]["first"] == BASE and schedule[0]["through"] is None,
            "changing pattern regions",
        )
    ranges = [s[0]["ranges_at_113"] for s in schedules]
    expected = [
        [dict(start=2, through=111, winner="left"), dict(start=112, through=None, winner="right")],
        [dict(start=2, through=None, winner="left")],
    ]
    identical(ranges, expected, "unexpected decision map")
    floors = [min(x[-1] for x in m if x[3] is None) for m in maps]

    def lower(v):
        return str(Q((v * 10**8) // 1, 10**8))

    return dict(
        minimum_pattern=BASE,
        coarse_domain="2 <= N and 2*N < K",
        suppressed_signed_shifts=differences,
        continuous_leaders=[r[-1]["winner"] for r in ranges],
        continuous_leads=list(map(lower, floors)),
        worst_case_absolute_error_at_least=lower(sum(floors) / 2),
        forced_choice_worst_case_error_probability_at_least="1/2",
    )


def load():
    root = Path(__file__).resolve().parents[1]
    files = ["twin-a.json", "twin-b.json"]
    return (
        [json.loads((root / "examples" / f).read_text()) for f in files],
        [json.loads((root / "results" / f).read_text())["evidence"] for f in files],
    )


if __name__ == "__main__":
    print(json.dumps(check(*load()), indent=2))
