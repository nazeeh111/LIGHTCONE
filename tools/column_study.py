"""Recover conditional small matrices for separately editable column groups."""

import hashlib
import json
from pathlib import Path

import numpy as np

from lightcone.columns import ColumnModel
from tools.mesh_study import GRIDS, physical
from tools.pencil_study import check_model


def recover(doc, cache):
    pencil = check_model(doc)
    question = doc["question"]
    spec = GRIDS[doc["grid"]]
    box, mask, end = physical(dict(question, strength=1.0), spec)
    if question["start_eps"] != box.eps or question["end_eps"] != 1.0 or not (end < box.eps).any():
        raise ValueError("unsupported material direction")
    columns = np.asarray([[x == "x" for x in row] for row in question["pattern"][::-1]])
    vectors = []
    for i, row in enumerate(doc["nodes"]):
        path = Path(cache) / f"edge-{i}.npy"
        a = np.load(path, allow_pickle=False)
        if (
            a.ndim != 1
            or a.dtype != np.complex128
            or hashlib.sha256(a.tobytes()).hexdigest() != row["trace_sha256"]
        ):
            raise ValueError("stored local field differs")
        vectors.append(a)
    return ColumnModel.recover(pencil, box, spec[:2], mask, columns, vectors)


def load(path):
    return json.loads(Path(path).read_text())


def pack(doc, model):
    from lightcone.pencil import _encode
    from tools.verify_robust import digest

    i, j = np.triu_indices(model.source.rank)
    result = dict(
        schema="lightcone.columns/1",
        binding=doc["binding"],
        grid=doc["grid"],
        upper=_encode(model.operators[:, i, j]),
    )
    result["digest"] = digest(result)
    return result


def unpack(doc, record):
    from lightcone.columns import ownership
    from lightcone.pencil import _decode
    from tools.verify_robust import digest

    p = check_model(doc)
    if (
        not doc["complete"]
        or set(record) != {"schema", "binding", "grid", "upper", "digest"}
        or record["schema"] != "lightcone.columns/1"
        or record["binding"] != doc["binding"]
        or record["grid"] != doc["grid"]
        or digest({k: v for k, v in record.items() if k != "digest"}) != record["digest"]
    ):
        raise ValueError("incompatible column table")
    spec = GRIDS[doc["grid"]]
    q = doc["question"]
    box, metal, _ = physical(dict(q, strength=1.0), spec)
    marked = np.array([[x == "x" for x in row] for row in q["pattern"][::-1]])
    groups, _, _ = ownership(box, spec[:2], metal, marked)
    i, j = np.triu_indices(p.rank)
    u = _decode(record["upper"], (len(groups), len(i)))
    D = np.empty((len(groups), p.rank, p.rank), complex)
    D[:, i, j] = D[:, j, i] = u
    if np.max(abs(D.sum(axis=0) - p.change)) > 5e-11 * max(1, np.max(abs(p.change))):
        raise ArithmeticError("column table fails to recover sum")
    D.flags.writeable = False
    return ColumnModel(p, groups, D)


def save(path, doc):
    with Path(path).open("x") as f:
        f.write(json.dumps(doc, allow_nan=False, separators=(",", ":")) + "\n")


def selected_history(model):
    from lightcone.columns import prefix, search_columns

    history = list(search_columns(prefix(model, 16), depth=14, beam=10, delta=0.04))
    row = min(history, key=lambda step: step["max_power"])
    mask = model.mask((21, 21), row["removed"])
    pattern = ["".join("x" if b else "." for b in line) for line in mask[::-1]]
    design = dict(
        load("examples/patterned.json"),
        pattern=pattern,
        grid="all",
        strength=round(row["strength"], 3),
    )
    if design != load("examples/subset.json"):
        raise ArithmeticError("the rank-16 recommendation changed")
    return dict(
        schema="lightcone.subset-search/1",
        rank=16,
        beam=10,
        allowance=0.04,
        history=history,
        design=design,
    )


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--save", required=True, type=Path)
    p.add_argument("--history", type=Path)
    args = p.parse_args()
    doc = load(args.model)
    if args.save.exists() or (
        args.history
        and (
            args.history.exists()
            or args.history.resolve() == args.save.resolve()
            or doc["grid"] != "all"
        )
    ):
        p.error("choose new files and use the refined model for history")
    model = recover(doc, args.cache)
    record = pack(doc, model)
    clone = unpack(doc, record)
    if clone.groups != model.groups or not np.array_equal(clone.operators, model.operators):
        raise ArithmeticError("round trip failed")
    if args.history:
        history = selected_history(clone)
        history["binding"] = record["digest"]
        save(args.history, history)
    save(args.save, record)
    print(args.save, args.save.stat().st_size, record["digest"])


if __name__ == "__main__":
    main()
