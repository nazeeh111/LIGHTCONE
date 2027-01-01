"""Generate rational positivity tables and verify them in the Lean kernel.

The conversion recomputes each dyadic subinterval directly from the
univariate polynomials. This is independent of repeated half subdivision.
"""

import hashlib
import json
import os
import subprocess
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_robust import combine, ratios, require, segment, verify
else:
    from verify_robust import combine, ratios, require, segment, verify


def partition(rows, bits=32):
    """Rows are polynomials and rational domains, parameterized in a common chart."""
    scale = 1 << bits

    def cover(lo, hi):
        for i, (p, x, y) in enumerate(rows):
            cs = segment(p, x + (y - x) * Q(lo, scale), x + (y - x) * Q(hi, scale))
            if min(cs) > 0:
                yield (lo, hi, i, cs)
                return
        if hi == lo + 1:
            raise ArithmeticError("requested sign cover not resolved")
        mid = (lo + hi) // 2
        yield from cover(lo, mid)
        yield from cover(mid, hi)

    return scale, list(cover(0, scale))


def sign_data(doc):
    models = doc["models"]
    record = verify(models, doc["proof"])
    c, e, L, U = map(Q, (record["center"], record["allowance"], *record["worst_power"]))
    lower = []
    for i, model in enumerate(models):
        P, D = ratios(model)
        pos = [-x for x in combine(P, D, U)]
        yield f"upper{i}", 1, *partition([(pos, c - e, c + e)])
        for offset in (-e, e):
            lower.append((combine(P, D, L), e + offset, 1 - e + offset))
    scale, rows = partition(lower)
    require(len(rows) == record["center_coverage_leaves"], "different lower coverage")
    yield "lower", len(lower), scale, rows


def generate(tables):
    out = ["import Robust", "open Lightcone.Robust", "set_option maxRecDepth 8192"]
    for name, n, scale, rows in tables:
        out.append(f"def {name} : List Tile := [")
        lines = [
            f"⟨{lo}, {hi}, {index}, [{', '.join(map(str, cs))}]⟩" for lo, hi, index, cs in rows
        ]
        out.append(",\n".join(lines) + "]")
        out.append(f"theorem {name}Covered : Covers {n} 0 {scale} {name} := by")
        out.append(f"  apply coverage {n} 0 {scale} {name} (by decide)")
        out.extend(["  decide +kernel", f"#print axioms {name}Covered"])
    return "\n".join(out) + "\n"


def check(path, text):
    path.write_text(text)
    result = subprocess.run(
        [os.environ.get("LEAN", "lean"), "-s", "65536", str(path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=dict(os.environ, LEAN_PATH="build/proofs"),
    )
    return result.returncode, result.stdout


def run():
    folder = Path("build/proofs")
    data = json.loads(Path("results/robust.json").read_text())
    tables = list(sign_data(data))
    code = generate(tables)
    print("Robust Lean input SHA-256", hashlib.sha256(code.encode()).hexdigest(), flush=True)
    for name, n, scale, rows in tables:
        print(name, len(rows), "closed intervals on [0,", scale, "] with", n, "admissible rows")
    status, msg = check(folder / "RobustData.lean", code)
    require(status == 0 and "sorryAx" not in msg, msg[:950])
    print(msg.strip())
    # A failure must come from the generated test, not from the import or parser.
    corrupted = tables[-1]
    broken = folder / "BrokenSign.lean"
    row = corrupted[-1][len(corrupted[-1]) // 2]
    row[-1][-1] = -1
    status, msg = check(broken, generate([corrupted]))
    require(
        status != 0 and "decide" in msg and "false" in msg.lower(),
        msg[:640] or "accepted a negative leading coefficient",
    )
    print("Kernel rejected the changed leading coefficient.")
    broken.unlink()


if __name__ == "__main__":
    run()
