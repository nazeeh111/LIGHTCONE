"""Replay a broadened quantum spectrum and test whether one fewer moment would suffice."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from .verify_path import require
    from .verify_spectroscopy import factor, same, scalar, verify, verify_resolution
else:
    from verify_path import require
    from verify_spectroscopy import factor, same, scalar, verify, verify_resolution


def indicator(data, t):
    """Exact disk width at one rational frequency for every available nonsingular prefix."""
    q = data["world"]
    mu = list(map(int, data["witness"]["moments"]))
    moments = [
        Q(0) if i % 2 else Q(mu[i // 2], q["chain"]["scale"] ** i) for i in range(2 * len(mu) - 1)
    ]
    R, h = factor(moments)
    if h is None:
        return []
    a, b = [Q(1)], [Q(0)]
    eta = scalar(q["linewidth"])
    for _ in R[:-1]:
        x, y = a[-1], b[-1]
        a.append(t * x - eta * y)
        b.append(eta * x + t * y)
    A = Q(0)
    widths = []
    for row, norm in zip(R, h):
        u = sum(x * y for x, y in zip(a, row))
        v = sum(x * y for x, y in zip(b, row))
        A += (u * u + v * v) / norm
        widths.append(1 / A)
    return widths


def point(receipt, w):
    a, b = map(scalar, receipt["world"]["band"])
    require(a <= w <= b, "frequency outside requested band")
    curve = receipt["witness"]["curve"]

    def value(p):
        u = Q(0)
        for x in reversed(p):
            u = u * w * w + int(x)
        return u

    d = value(curve["denominator"])
    p = value(curve["low"])
    return max(Q(0), p / d), min(Q(1), (p + int(curve["gap"])) / d)


def outward(x, upper):
    scale = 10**14
    return Q(-((-x * scale) // 1) if upper else (x * scale) // 1, scale)


def replay(doc, study, adverse=Q(3, 4), requests=()):
    require(
        study["schema"] == "lightcone.spectroscopy-study/1", "expected paired spectral decisions"
    )
    response = study["evidence"]
    claim = verify(doc, response)
    instrument = study["resolution"]
    question = dict(doc, law="spin_resolution", precision="1/1000000")
    del question["peak_width"], question["linewidth"]
    result = verify_resolution(question, instrument)
    for k in ("moments", "words"):
        same(response["witness"][k], instrument["witness"][k])
    for i, row in enumerate(study["display"]):
        near = point(response, Q(i, 8))
        require(
            len(row) == 3
            and row[0] == i / 8
            and all(abs(x - float(v)) <= 1e-14 for x, v in zip(row[1:], near)),
            "stale plot",
        )
    require(len(study["display"]) == 65, "expected 65 plot points")
    evidence = None
    if adverse is not None:
        a, b = map(scalar, doc["band"])
        require(a <= adverse <= b, "adverse frequency outside the band")
        widths = indicator(response, adverse)
        if (
            claim["status"] == "certified"
            and len(widths) > 1
            and widths[-2] > scalar(doc["tolerance"])
        ):
            evidence = dict(
                scope="minimum prefix for this moment-disk width test",
                order=len(widths) - 1,
                adverse_frequency=str(adverse),
                previous_width_above=str(outward(widths[-2], False)),
                requested_width=doc["tolerance"],
            )
    intervals = []
    for w in requests:
        low, high = point(response, scalar(w))
        intervals.append(
            dict(frequency=w, interval=[str(outward(low, False)), str(outward(high, True))])
        )
    return dict(
        schema="lightcone.instrument-check/1",
        response=claim,
        resolution=result,
        minimum_order=evidence,
        points=intervals,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("study", type=Path)
    p.add_argument("--at", nargs="*", default=[])
    p.add_argument("--adverse", default="3/4")
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    if args.save and args.save.exists():
        p.error("choose an unused destination")
    doc = replay(
        json.loads(args.input.read_text()),
        json.loads(args.study.read_text()),
        scalar(args.adverse),
        args.at,
    )
    out = json.dumps(doc, allow_nan=False, indent=2)
    if args.save:
        with args.save.open("x") as f:
            f.write(out + "\n")
    print(out)


if __name__ == "__main__":
    main()
