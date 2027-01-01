"""Verify every declared cutoff range and report every gap between certified decisions."""

import argparse
import json
from pathlib import Path

if __package__:
    from .verify_periodic import identical, need, verify
else:
    from verify_periodic import identical, need, verify


def read(path):
    return json.loads(Path(path).read_text())


def cases(doc):
    return {"nominal": dict(doc, shared=0, independent=0, margin=0), "tolerance": doc}


def summarize(sequence):
    chunks = []
    for step in reversed(sequence):
        claim = step["claim"]
        start, end = claim["cutoffs"]
        if claim["status"] == "unresolved":
            # No positive conclusion at this cutoff. Never expand such a row.
            need(start == end, "unresolved interval spanning untested cutoffs")
        if chunks and claim["winner"] == chunks[-1]["winner"]:
            chunks[-1]["last"] = end
        else:
            chunks.append(dict(first=start, last=end, winner=claim["winner"]))
    return chunks


def check(doc, study):
    need(study["schema"] == "lightcone.cutoffs/1" and "cutoff" not in doc, "cutoff study")
    identical(study["world"], doc, "study world")
    scenarios = cases(doc)
    need(set(study["records"]) == set(scenarios), "scenario count")
    results = {}
    first = max(abs(x) for row in doc["drive"] for x in row[:3])
    for label, world in scenarios.items():
        sequence = study["records"][label]
        need(type(sequence) is list and sequence, "empty sequence")
        ceiling = "continuum"
        for evidence in sequence:
            q = world if ceiling == "continuum" else dict(world, cutoff=ceiling)
            claim = verify(q, evidence)
            start, end = claim["cutoffs"]
            need(first <= start and end == ceiling, "incomplete cutoff range")
            ceiling = start - 1
        need(ceiling == first - 1, "missing low resolution")
        results[label] = summarize(sequence)
    identical(results, study["decisions"], "cutoff decisions")
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("question", type=Path)
    p.add_argument("study", type=Path)
    args = p.parse_args()
    print(json.dumps(check(read(args.question), read(args.study)), indent=2))
