"""Replay the predicted tests, adverse offsets, bit histories and independent fields."""

import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

if __package__:
    from .verify_periodic import identical, need, spectrum
    from .verify_sensor import effects, expand, lower_bounds, pi, query, verify
    from .verify_sensor_fields import check, counter, read
else:
    from verify_periodic import identical, need, spectrum
    from verify_sensor import effects, expand, lower_bounds, pi, query, verify
    from verify_sensor_fields import check, counter, read

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    doc, receipt = [read(ROOT / folder / (name + ".json")) for folder in ("examples", "results")]
    return doc, receipt["evidence"]


def protocols(doc, policy):
    claim = verify(doc, policy)
    needed = claim["minimum_cutoff"]
    worlds = expand(doc)

    def optimum(d, targets):
        choices = {key: (cost, regions) for key, cost, regions in effects(d, worlds)}
        return lower_bounds(targets, choices)

    if needed:
        need(
            optimum(dict(doc, limit=needed - 1), claim["winners"]) == (None, None),
            "smaller observation possible",
        )
    identifier = {key: key for key in worlds}
    independent = optimum(doc, identifier)
    n = claim["maximum_bits"]
    radius = Q(doc["noise"])
    w = doc["world"]
    extreme = 2 * (Q(w["shared"]) + Q(w["independent"])) / pi()[0]
    outcomes = {}
    for name, world in worlds.items():
        hist = set()
        for signs in product((-1, 1), repeat=2 * n):
            path = ""
            for j in range(n + 1):
                state = query(policy, path)
                if state["status"] != "measurement_required":
                    who = state.get("winner", "reversible")
                    need(
                        name in state["possible"] and who == claim["winners"][name],
                        "unsafe bit decision",
                    )
                    break
                test = state["test"]
                medium = world[test["medium"]]
                coefficient = spectrum(medium["cosines"], True).get(tuple(test["harmonic"]), 0)
                value = coefficient + signs[2 * j] * radius + signs[2 * j + 1] * extreme
                path += str(int(value >= Q(test["threshold"])))
            else:
                raise ValueError("unbounded observation")
            hist.add(path)
        outcomes[name] = sorted(hist)
    need(
        optimum(dict(doc, noise="0.462"), claim["winners"]) == (None, None),
        "expected indistinguishable responses",
    )
    return dict(
        required=needed,
        bits=n,
        identification_bits=independent[1],
        paths=outcomes,
        endpoint_tests=len(worlds) * 4**n,
    )


def audit():
    cases = {}
    for name in ("sensor", "triage", "revised"):
        doc, receipt = load(name)
        cases[name] = protocols(doc, receipt)
        need(
            (cases[name]["required"], cases[name]["bits"])
            == {"sensor": (1627, 1), "triage": (441, 3), "revised": (1014, 2)}[name],
            "changed survey optimum",
        )
    previous, saved = load("unknown")
    need(
        verify(previous, saved)["status"] == "unresolved"
        and saved["claim"]["winners"]["YZ"] == "unresolved",
        "first failed prediction",
    )
    fixed, updated = load("triage")
    identical(fixed, dict(previous, explain_reversals=True), "changed original case")
    need(updated["claim"]["winners"]["YZ"] == "reversible", "missing YZ counterexample")
    adjusted = read(ROOT / "examples/yz-counter.json")
    altered = check(adjusted, read(ROOT / "results/yz-counter-fields.json"))["YZ"]
    proof = counter(previous, adjusted, read(ROOT / "results/yz-counter.json"))
    need(
        altered["winner"] == "right" and Q(proof["lower"]) <= Q(altered["gap"][1]),
        "independent sign change",
    )
    for name in ("unknown", "revised"):
        doc, policy = load(name)
        records = check(doc, read(ROOT / f"results/{name}-fields.json"))
        need(len(records) == 9, "scenario count")
        for key, row in records.items():
            expected = "right" if key in ("XY", "XZ") else "left"
            need(row["winner"] == expected, "incorrect nominal prediction")
            call = policy["comparisons"][key]["claim"]
            signed = [Q(t) for t in row["gap"]]
            upper = signed[1] if expected == "right" else -signed[0]
            need(
                call["direction"] == expected and Q(call["nominal_lower"]) <= upper,
                "nominal bounds inconsistent",
            )
    lo, hi = pi()
    tolerance = [Q(93, 200) - Q(12, 1000) / p for p in (lo, hi)]
    return dict(
        surveys=cases,
        offset_challenge=altered,
        nominal_correct=[9, 9],
        per_bit_noise_limit=[str(t) for t in tolerance],
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
