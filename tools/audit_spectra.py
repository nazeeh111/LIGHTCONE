"""Reconstruct the nominal and refined grid proofs, retaining two polynomial pairs.

Exact verification concerns the stored matrices. Field summaries are consistency
checks only. Use the separate runners to regenerate the actual field arrays.
"""

import json
import math
from fractions import Fraction as Q
from pathlib import Path

if __package__:
    from . import replay_cosine, verify_band, verify_envelope, verify_surface, verify_window
    from .verify_path import require
    from .verify_robust import check_field, digest, near, same
else:
    import replay_cosine
    import verify_band
    import verify_envelope
    import verify_surface
    import verify_window
    from verify_path import require
    from verify_robust import check_field, digest, near, same

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((ROOT / "results" / (name + ".json")).read_text())


def bound_point(chart, ghz, t, power):
    interval = verify_surface.exact_query(chart, str(ghz), str(t))["power"]
    lo, hi = map(Q, interval)
    require(
        float(lo) - 1e-11 <= power <= float(hi) + 1e-11,
        "point inconsistent with the exact surface interval",
    )
    return interval


def metrics(doc, phases):
    """Counters are observations. Require intact labels and plausible consistent records."""
    costs = []
    for key in phases:
        counters = doc[key]
        for name in (
            "wall_s",
            "cpu_s",
            "rss_peak_bytes",
            "footprint_peak_bytes",
            "process_energy_j",
            "host_ram_bytes",
            "cpus",
        ):
            v = counters[name]
            require(
                type(v) in (float, int) and math.isfinite(v) and v >= 0, "invalid recorded " + name
            )
        require(
            counters["wall_s"] > 0
            and counters["footprint_peak_bytes"] > 0
            and counters["rss_peak_bytes"] > 0
            and counters["cpus"] > 0,
            "missing run metrics",
        )
        if costs:
            require(
                all(counters[k] == costs[-1][k] for k in ("cpus", "host_ram_bytes"))
                and all(
                    counters[k] >= costs[-1][k] for k in ("rss_peak_bytes", "footprint_peak_bytes")
                ),
                "inconsistent sequential counters",
            )
        costs.append(counters)
    return {k: sum(v[k] for v in costs) for k in ("cpu_s", "wall_s", "process_energy_j")}


def check_stream(doc, study, surface):
    metrics(doc, ("prepare", "scan", "control_cost"))
    n = doc["count"]
    require(
        doc["schema"] == "lightcone.sampled-envelope/1"
        and doc["surface_sha256"] == digest(surface)
        and doc["binding"] == study["binding"]
        and doc["grid"] == study["grid"] == surface["grid"]
        and type(n) is int
        and 101 <= n <= 1048576
        and doc["pairs"] == n * n
        and doc["hypothetical_binary64_bytes"] == 8 * n * n
        and doc["returned_bytes"] == 12 * n
        and doc["direct_values"] == n
        and 0 <= doc["maximum_point_discrepancy"] < 1e-11,
        "invalid stream header",
    )
    k = doc["sampled_best"]
    require(type(k) is int and 0 <= k < n, "invalid winner")
    rows = doc["controls"]
    expected = sorted(
        {i * (n - 1) // 10 for i in range(11)} | {max(0, k - 1), k, min(k + 1, n - 1)}
    )
    require(
        [c["index"] for c in rows] == expected and doc["full_rows"] == len(expected),
        "missing row controls",
    )
    for c in rows:
        i, j = c["column"], c["index"]
        require(type(i) is int and 0 <= i < n, "invalid column")
        g, t = 25 + Q(10 * i, n - 1), Q(j, n - 1)
        require(c["ghz"] == str(g) and c["strength"] == str(t), "wrong sample coordinates")
        check = bound_point(surface, g, t, c["pencil"])
        same(c["projected_interval"], check, "power interval")
        bound_point(surface, g, t, c["peak"])
    require(min(rows, key=lambda r: r["peak"])["index"] == k, "better recorded sample")
    certificate = verify_envelope.sampled_minimax(
        surface, rows, n - 1, k, Q(surface["bound"]["power_error"])
    )
    return dict(
        pairs=n * n, returned_rows=n, controls=len(rows), selected_index=k, certificate=certificate
    )


def consistent_fields(doc, study, surface, proof, single, question):
    require(
        doc["schema"] == "lightcone.band-controls/1"
        and doc["complete"] is True
        and doc["binding"] == study["binding"]
        and doc["grid"] == study["grid"]
        and doc["surface_sha256"] == digest(surface)
        and doc["proof_sha256"] == digest(proof)
        and doc["single_frequency_sha256"] == digest(single),
        "different field controls",
    )
    e = Q(proof["request"]["allowance"])
    require(e == Q(single["allowance"]), "different tolerances")
    expected = {
        "band": Q(proof["request"]["center"]),
        "single": Q(single["center"]),
        "reference": Q(str(question["strength"])),
    }
    rows = doc["rows"]
    require(
        len(rows) == 6
        and sorted((r["case"], r["strength"]) for r in rows)
        == sorted((name, str(t + d)) for name, t in expected.items() for d in (-e, e)),
        "different endpoint cases",
    )
    for row in rows:
        require(
            all(abs(row["ghz"] - r["ghz"]) > 1e-7 for r in study["nodes"]), "training point reused"
        )
        power = check_field(row, row["ghz"])
        near(row["power"], power, "field power", 1e-14)
        near(row["absolute_error"], abs(power - row["pencil_power"]), "discrepancy", 1e-14)
        bound_point(surface, row["ghz"], row["strength"], row["pencil_power"])
        bound_point(surface, row["ghz"], row["strength"], row["prediction"])
    return {name: max(row["power"] for row in rows if row["case"] == name) for name in expected}


def grid_comparison(nominal, chart, question):
    fine = read("pencil-all")
    compressed = read("cosine-all")
    models = [nominal, fine]
    charts = [chart, compressed]
    window = read("band-window")
    exact = verify_window.certify(models, question, charts, window["request"])
    same(exact, window, "material window")
    response = {}
    for prefix in ("joint", "joint-zero"):
        cert = verify_band.verify(models, question, read(prefix + "-proof"))
        candidate = read(prefix + "-design")
        same(candidate["request"], cert["request"], "broadband request")
        same(candidate["bindings"], cert["bindings"], "broadband input")
        req = cert["request"]
        require(
            Q(req["lower"]) < Q(candidate["worst_estimate"]) < Q(req["upper"])
            and candidate["nominal_strength"] == float(Q(req["center"])),
            "inconsistent two-grid proposal",
        )
        metrics(candidate, ("proposal_cost", "verification_cost"))
        response[prefix] = replay_cosine.decision(charts, req, with_budget=True)
    edge = read("band-edge")
    source = json.loads((ROOT / "examples" / "band-edge.json").read_text())
    same(source, dict(question, ghz=25.0, grid="all"), "edge query")
    require(
        edge["status"] == "checked"
        and edge["plan"]["grid"]["preset"] == "all"
        and edge["largest_check"] == max(edge["checks"].values()),
        "invalid refined control",
    )
    power = check_field(dict(edge, relative=edge["volume_residual"]), 25.0)
    x = Q(str(question["strength"]))
    values = [verify_surface.exact_query(m, "25", str(x))["power"] for m in charts]
    require(
        Q(values[0][1]) < Q(1, 10) < Q(values[1][0])
        and power > 0.1
        and abs(float(Q(values[1][0])) - power) < 1e-6,
        "unconfirmed change of specification",
    )
    return dict(
        decisions=response, window=window["projection"], edge_intervals=values, edge_check=power
    )


def audit():
    question = json.loads((ROOT / "examples/patterned.json").read_text())
    study = read("pencil")
    one, two = read("surface"), read("cosine")
    checks = [verify_surface.verify(study, question, doc) for doc in (one, two)]
    proofs = []
    elapsed = {}
    for key in ("continuous", "band"):
        doc = read("continuous" if key == "continuous" else "band-design")
        cert = verify_band.verify([study], question, read(key + "-proof"))
        same(doc["request"], cert["request"], "candidate")
        same(doc["bindings"], cert["bindings"], "projection binding")
        request = cert["request"]
        require(
            doc["status"] == "estimate"
            and doc["nominal_strength"] == float(Q(request["center"]))
            and Q(request["lower"]) < Q(doc["worst_estimate"]) < Q(request["upper"]),
            "invalid proposal",
        )
        elapsed[key] = metrics(doc, ("proposal_cost", "verification_cost"))
        proofs.append(cert)
    report = read("peak-stream")
    stream = check_stream(report, study, two)
    elapsed["scan"] = metrics(report, ("scan",))
    require(elapsed["continuous"]["cpu_s"] < elapsed["scan"]["cpu_s"], "CPU comparison reversed")
    cases = consistent_fields(
        read("band-fields"), study, one, proofs[1], read("robust")["proof"], question
    )
    return dict(
        binding=study["binding"],
        surfaces=checks,
        recorded_costs=elapsed,
        compressed_replay=[
            replay_cosine.decision([two], proof["request"], with_budget=True) for proof in proofs
        ],
        optimality_gaps=[r["optimality_gap_below"] for r in proofs],
        stream=stream,
        measured_endpoint_maxima=cases,
        grid_comparison=grid_comparison(study, two, question),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
