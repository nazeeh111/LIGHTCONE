"""Commit finite Yee operators, then draw once, then test stability by a separate forcing."""

import argparse
import base64
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from lightcone.excitation import draw, needed
from lightcone.refinement import GRIDS
from lightcone.yee_stencil import assemble
from tools.mesh_study import physical
from tools.pair_challenge import cases, read
from tools.score_transfer import check_input
from tools.verify_robust import digest, require, same

ROOT = Path(__file__).resolve().parents[1] / "results"


def studies():
    initial = read(ROOT / "pairs.json")
    fresh = check_input(
        initial, read(ROOT / "transfer-anchor.json"), read(ROOT / "transfer-forecast.json")
    )
    return {"pairs": initial, "fresh": fresh}


def jobs():
    tests = studies()
    for grid in ("nominal", "all", "seven"):
        for group, indices in (("pairs", (24, 98)), ("fresh", (22, 189))):
            if group == "fresh" and grid == "all":
                continue
            data = dict(cases(tests[group], grid))
            for i in indices:
                yield dict(set=group, grid=grid, index=i), data[i]


def matrix(doc):
    grid = GRIDS[doc["grid"]]
    box, metal, cells = physical(doc, grid)
    return assemble(box, doc["ghz"], metal, cells, grid[:2])


def identify(key, question, st):
    return dict(
        **key,
        question=digest(question),
        matrix=st.binding,
        unknowns=st.size,
        zscale=str(Q(st.zscale)),
    )


def registry():
    entries = []
    for key, doc in jobs():
        entries.append(identify(key, doc, matrix(doc)))
        print(key, entries[-1]["unknowns"], entries[-1]["matrix"][:14], flush=True)
    plan = dict(schema="lightcone.yee-plan/1", operators=entries)
    return dict(**plan, binding=digest(plan))


def validated(plan):
    require(
        plan["schema"] == "lightcone.yee-plan/1"
        and plan["binding"] == digest({k: v for k, v in plan.items() if k != "binding"}),
        "altered operator list",
    )
    for item, (key, doc) in zip(plan["operators"], jobs(), strict=True):
        same({k: item[k] for k in key}, key, "grid or design")
        same(item["question"], digest(doc), "unbound geometry")
    return max(row["unknowns"] for row in plan["operators"])


def generate(plan):
    capacity = validated(plan)
    raw = draw(capacity)
    return dict(
        schema="lightcone.yee-draw/1",
        plan=plan["binding"],
        bytes=len(raw),
        digest=hashlib.sha256(raw).hexdigest(),
        bits=base64.b64encode(raw).decode("ascii"),
    )


def entropy(plan, record):
    n = validated(plan)
    raw = base64.b64decode(record["bits"], validate=True)
    require(
        record["schema"] == "lightcone.yee-draw/1"
        and record["plan"] == plan["binding"]
        and len(raw) == record["bytes"] == needed(n)
        and hashlib.sha256(raw).hexdigest() == record["digest"],
        "unbound random projection",
    )
    return raw


def store(path, body):
    with path.open("x") as f:
        f.write(json.dumps(body, separators=(",", ":"), allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("fix", "draw"))
    p.add_argument("--plan", type=Path, default=ROOT / "yee-plan.json")
    p.add_argument("--save", required=True, type=Path)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose a new path and preserve existing records")
    if args.action == "fix":
        plan = registry()
        print("capacity", validated(plan), "plan", plan["binding"])
        store(args.save, plan)
    else:
        plan = read(args.plan)
        record = generate(plan)
        store(args.save, record)
        print(len(entropy(plan, read(args.save))), "bytes", record["digest"])


if __name__ == "__main__":
    main()
