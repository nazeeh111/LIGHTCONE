"""Check one common continuum witness and a complete, ordered set of sensor answers."""

import argparse
import json
import sys
from pathlib import Path

if __package__:
    from .verify_inverse import checked_response, require
else:
    from verify_inverse import checked_response, require


def verify(doc, inputs, answers):
    lines = iter(answers)
    header = json.loads(next(lines, ""))
    check = checked_response(doc, header)
    rows = roots = excluded = open_count = 0
    for line, evidence in zip(inputs, lines, strict=True):
        query = json.loads(line)
        record = json.loads(evidence)
        require(type(query) is dict and set(query) == {"observation", "tolerance"})
        require(type(record) is dict and set(record) == set(query) | {"claim"})
        claim = record.pop("claim")
        require(
            json.dumps(record, sort_keys=True, allow_nan=False)
            == json.dumps(query, sort_keys=True, allow_nan=False)
        )
        c = check(query["observation"], query["tolerance"], claim)
        rows += 1
        if c["status"] == "unresolved":
            open_count += 1
        elif c["interval"] is None:
            excluded += 1
        else:
            roots += 1
    require(rows > 0)
    return dict(
        status="unresolved" if open_count else "certified",
        readings=rows,
        bracketed=roots,
        incompatible=excluded,
        unresolved=open_count,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("world", type=Path)
    p.add_argument("readings", type=Path)
    p.add_argument("answers", type=Path, nargs="?", help="default to standard input")
    args = p.parse_args()
    try:
        doc = json.loads(args.world.read_text())
        with args.readings.open() as rows:
            if args.answers is None:
                result = verify(doc, rows, sys.stdin)
            else:
                with args.answers.open() as stream:
                    result = verify(doc, rows, stream)
        print(json.dumps(result, indent=2))
        return 0 if result["status"] == "certified" else 2
    except (
        ArithmeticError,
        OSError,
        ValueError,
        KeyError,
        TypeError,
        AttributeError,
        IndexError,
    ) as exc:
        print(json.dumps(dict(status="invalid", error=str(exc))), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
