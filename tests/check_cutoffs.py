"""Replay every periodic laboratory export against independently loaded assumptions."""

import json
import sys
from pathlib import Path

from tools.verify import replay

if __name__ == "__main__":
    doc = json.loads(Path("examples/periodic.json").read_text())
    rows = [json.loads(line) for line in sys.stdin]
    if len(rows) != 15:
        raise ValueError("incomplete comparison exports")
    for i, row in enumerate(rows):
        plane = (111, 112, 113, 114, None)[i // 3]
        q = dict(doc, cutoff=plane) if plane is not None else doc
        if i % 3 == 0:
            q = dict(q, shared=0, independent=0, margin=0)
        result = replay(row, q)
        if (result["status"] == "unresolved") != (i in (5, 8)):
            raise ArithmeticError("incorrect laboratory decision")
    print("Replayed 15 periodic comparisons including two unresolved cases")
