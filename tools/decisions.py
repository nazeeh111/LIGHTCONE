"""Turn the saved interval tables into a concrete Lean kernel check.

The numerical domain is a list of outward-rounded integer intervals.
Fractions parse stored binary64 exactly. No arithmetic oracle, native_decide
or proof placeholder is used. See proofs/Decision.lean for the soundness theorem.
"""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCALE = 10**12


def cases():
    antenna = json.loads((ROOT / "results/family-certificate.json").read_text())
    intervals = antenna["intervals"]
    if len(intervals) != 4096 or antenna["candidate"] != 1046:
        raise ValueError("missing antenna assignments or unexpected claim")
    yield ("antenna", [(F(a), F(b)) for a, b in intervals], 1046, F("0.05142491"))
    budget = json.loads((ROOT / "results/cooling.json").read_text())
    if budget["winner"] != 45 or budget["budget"] != 65:
        raise ValueError("different thermal problem")
    bounds = []
    for i, row in zip(range(1, 65), budget["candidates"], strict=True):
        if row["left"] != i:
            raise ValueError("out of order cooling decision")
        claim = row["claim"]
        c, r = F(claim["center"]), F(claim["radius"])
        bounds.append((c - r, c + r))
    yield ("cooling", bounds, 44, F("0.000000982"))


def generate(name, intervals, winner, margin):
    rows = [(floor(a * SCALE), ceil(b * SCALE)) for a, b in intervals]
    for (lo, hi), (a, b) in zip(rows, intervals, strict=True):
        if not 0 <= lo <= a * SCALE <= b * SCALE <= hi:
            raise ValueError("interval failed outward conversion")
    cap = rows[winner][1]
    gap = ceil(margin * SCALE)
    lines = []
    chunks = []
    for i in range(0, len(rows), 64):
        k = name + str(i // 64)
        chunks.append(k)
        lines.append("def " + k + " : List Bound := [")
        lines.append(",\n".join(f"  ({a}, {b})" for a, b in rows[i : i + 64]) + "]")
    lines.append("def " + name + "Rows : List Bound := List.flatten [" + ", ".join(chunks) + "]")
    lines.append(
        f"theorem {name}Accepted : accepts {name}Rows {len(rows)} {winner} {cap} {gap} = true := by"
    )
    lines.append("  decide +kernel")
    lines.append(f"theorem {name}Result (s : Nat → Rat) (h : covers s 0 {name}Rows) :")
    lines.append(
        f"    ∀ i, i < {len(rows)} → i ≠ {winner} → s {winner} + (↑({gap} : Nat) : Rat) ≤ s i := by"
    )
    lines.append(
        f"  exact (sound {name}Rows {len(rows)} {winner} {cap} {gap} s {name}Accepted h).2.2.2"
    )
    lines.append(f"#print axioms {name}Result")
    return "\n".join(lines) + "\n"


def main():
    build = ROOT / "build" / "proofs"
    build.mkdir(exist_ok=True, parents=True)
    for case in cases():
        file = build / (case[0].capitalize() + "Bounds.lean")
        text = """import Decision
open Lightcone.Decision
set_option maxRecDepth 30000
set_option maxHeartbeats 12000000
""" + generate(*case)
        file.write_text(text)
        print(
            case[0],
            "integer enclosure scale",
            SCALE,
            "Lean input SHA-256",
            sha256(text.encode()).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    main()
