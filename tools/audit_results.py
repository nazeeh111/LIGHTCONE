"""Small, dependency-free audit of the linked numerical records.

Verifies internal consistency and trace decisions. It does not substitute
for recomputing the operators, field residuals or interval enclosures.
"""

import json
import re
from fractions import Fraction as Q
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def read(name):
    return json.loads((ROOT / "results" / (name + ".json")).read_text())


def bundle(name):
    text = (ROOT / "lightcone/web" / (name + ".js")).read_text().strip()
    require(text.startswith("window.LC_") and text.endswith(";"), name)
    return json.loads(text.split("=", 1)[1][:-1])


def inverse_check():
    """Bind the interval to the meter rounding experiment and to its fixed medium."""
    if __package__:
        from . import verify_inverse, verify_spectral
    else:
        import verify_inverse
        import verify_spectral

    doc = json.loads((ROOT / "examples/identify.json").read_text())
    receipt = read("inverse-proof")
    result = verify_inverse.verify(doc, receipt)
    require(result["status"] == "certified" and result["interval"] is not None, "inverse decision")
    lo, hi = map(Q, result["interval"])
    bench = read("inverse")
    truth = Q(bench["meter"]["parameter"])
    require(truth == Q(173, 1000) and lo <= truth <= hi, "recovery")
    fixed = doc["world"]
    fixed["reaction"]["cosines"].append(dict(mode=doc["harmonic"], amplitude=str(truth)))
    fixed["tolerance"] = "1e-12"
    reading = verify_spectral.verify(fixed, read("meter-proof"))
    obs = doc["observation"]
    require(
        reading["status"] == "certified"
        and abs(Q(reading["center"]) - Q(obs["reading"])) + Q(reading["radius"])
        <= Q(obs["measurement"]),
        "instrument rounding",
    )
    require(
        bench["batch"]["count"] == 4096
        and Q(bench["batch"]["max_width"]) <= Q(doc["tolerance"])
        and len(bench["controls"]) == 6
        and all(
            c["difference"] + c["radius"] <= bench["uniform_radius"] for c in bench["controls"]
        ),
        "inverse controls",
    )
    return [float(lo), float(hi)]


def robust_check():
    if __package__:
        from . import verify_robust, verify_tolerance
    else:
        import verify_robust
        import verify_tolerance

    doc = json.loads((ROOT / "examples/patterned.json").read_text())
    base, fine = read("material"), read("refined")
    result = verify_robust.verify_study(read("robust"), doc, base, fine, read("mesh"))
    frontier = verify_tolerance.verify(doc, base, fine, read("tolerance"))
    rows = result["saved_field_consistency"]
    old = max(v["previous_max"] for v in rows.values())
    new = max(v["proposed_max"] for v in rows.values())
    require(
        len(rows) == 2
        and new < 0.06 < old
        and rows["nominal"]["proposed_max"] > rows["nominal"]["previous_max"],
        "two-grid decision",
    )
    levels = {Q(r["ceiling"]): r for r in frontier["levels"]}
    require(
        levels[Q(1, 20)]["status"] == "excluded"
        and Q(levels[Q(3, 50)]["maximum_tolerance_eps"][0]) > Q("0.11484"),
        "tolerance study",
    )
    return dict(previous=old, proposed=new, checks=sum(v["count"] for v in rows.values()))


def material_check():
    if __package__:
        from . import verify_path
    else:
        import verify_path

    study = read("material")
    proof = verify_path.verify(study, read("path-proof"))
    band = read("material-band")
    old = read("missed-peak")
    comparison = read("volume")["rows"]
    antenna = read("antenna")
    require(
        study["tiles"] == old["tiles"] and study["layout_code"] == band["layout"] == old["worst"],
        "material target",
    )
    require(
        len(comparison) == 6
        and all(
            v["tiles"] == antenna["search"]["tiles"] and v["surface"] == w["measurements"]
            for v, w in zip(comparison[:5], antenna["validation"], strict=True)
        )
        and comparison[-1]["tiles"] == old["tiles"]
        and comparison[-1]["volume"] == study["baseline"],
        "volume comparison",
    )
    for v in comparison:
        for field in ("s11", "impedance_ohm"):
            gap = abs(complex(*v["volume"][field]) - complex(*v["surface"][field]))
            require(isclose(v["difference"][field], gap, abs_tol=1e-15) and gap < 2e-9, field)
    require(
        band["complete"]
        and band["strength"] == study["chosen"]
        and band["boxes"] == study["boxes"]
        and study["changed_cells"] == band["changed_cells"] == 21600,
        "column binding",
    )
    target = json.loads((ROOT / "examples/patterned.json").read_text())
    require(
        target["pattern"] == band["boxes"]
        and target["layout"] == old["tiles"]
        and target["strength"] == study["chosen"]
        and target["ghz"] == study["ghz"]
        and target["start_eps"] == study["base_eps"]
        and target["end_eps"] == study["end_eps"],
        "portable input",
    )
    rows = sorted(band["rows"], key=lambda x: x["ghz"])
    require(len(rows) == 41 and len(study["checks"]) == 6, "frequency coverage")
    from math import log10

    for i, (v, baseline) in enumerate(zip(rows, old["spectrum"], strict=True)):
        m = v["new"]
        require(
            v["ghz"] == m["ghz"] == baseline[0] == 25 + i / 4
            and v["original_db"] == baseline[1]
            and v["original_directivity"] == baseline[2]
            and v["new_db"] == m["reflection_db"],
            "band correspondence",
        )
        z = complex(*m["impedance_ohm"])
        require(
            abs((z - 50) / (z + 50) - complex(*m["s11"])) < 1e-12
            and isclose(20 * log10(abs((z - 50) / (z + 50))), v["new_db"], abs_tol=1e-10)
            and all(0 <= x < 2e-10 for x in v["residuals"].values()),
            "full-field measurement",
        )
    require(
        sum(v["new_db"] < v["original_db"] for v in rows) == 32
        and sum(v["original_db"] > -10 for v in rows) == 7
        and max(v["new_db"] for v in rows) < -12.40,
        "reflection accounting",
    )
    return dict(
        changed_cells=study["changed_cells"],
        full_wave_points=len(rows),
        worst_db=max(v["new_db"] for v in rows),
        power_floor=float(Q(proof["power"][0])),
    )


def audit():
    a = read("antenna")
    ref = (ROOT / "examples/stanford.txt").read_text().strip().splitlines()
    log = a["search"]
    require(
        ref == log["tiles"] and len(ref) == 21 and all(len(r) == 21 for r in ref), "published map"
    )
    require(
        a["tile_mismatches"] == 0 and a["unknowns"] == 3664100 and a["matched_geometry"],
        "world mismatch",
    )
    require(
        a["peak_bytes"]
        == max(a["total"]["footprint_peak_bytes"], a["total"]["rss_peak_bytes"])
        < 24 * 10**9,
        "memory",
    )
    require(not any(row["reused"] for row in a["compiles"]), "not cold")
    replay = read("replay")
    state = {(9, 10), (11, 10)}
    current = log["initial_score"]
    independent = replay["initial"]
    accepted = 0
    need = {(x, y) for x in range(11) for y in range(11)} - {(9, 10), (10, 10)}
    remaining = need.copy()
    for trial, value in zip(log["history"], replay["scores"], strict=True):
        x, y, score, keep = trial
        require(
            (x, y) in remaining
            and keep == (score < current) == (value < independent)
            and abs(score - value) < 1e-7,
            "proposal changed",
        )
        if keep:
            state.symmetric_difference_update({(i, j) for i in (x, 20 - x) for j in (y, 20 - y)})
            accepted += 1
            current = score
            independent = value
            remaining = need.copy()
        else:
            remaining.remove((x, y))
    rows = ["".join("x" if (x, y) in state else "." for x in range(21)) for y in range(20, -1, -1)]
    require(
        not remaining and rows == ref and accepted == 95 and len(log["history"]) == 1051,
        "search termination",
    )
    b = read("discovery")
    port = read("port-witness")["port"]
    checks = read("field-checks")
    keys = [r["object"]["key"] for r in a["compiles"]]
    digests = [{k: r["object"]["files"][k] for k in ["G", "L"]} for r in a["compiles"]]
    for f, layout, score in [
        ("certificates", ref, current),
        ("discovery-certificates", b["tiles"], b["final"]),
    ]:
        d = read(f)
        require(
            d["port"] == port and d["tiles"] == layout and d["operator_keys"] == keys,
            "point inputs",
        )
        lo, hi = d["total_objective"]
        require(
            lo <= hi and max(abs(score - lo), abs(score - hi)) <= d["tolerance"],
            "objective validation",
        )
    require(len(checks["fields"]) == 10 and len(checks["direct_sparse"]) == 3, "field count")
    residual = max(x["relative_rhs"] for x in checks["fields"])
    require(residual < 2.36e-11, "field residual")
    cert = read("family-certificate")
    short = read("winner-certificate")
    require(
        cert["operator_files"] == digests == short["operator_files"] and port == short["port"],
        "record binding",
    )
    winner = cert["candidate"]
    intervals = cert["intervals"]
    require(
        winner == 1046 == short["candidate"] == b["family"]["best_code"] and len(intervals) == 4096,
        "rank dimensions",
    )
    require(all(0 <= lo <= hi for lo, hi in intervals), "enclosure ordering")
    gap = min(Q(z[0]) for i, z in enumerate(intervals) if i != winner) - Q(intervals[winner][1])
    require(gap > Q("0.05142491") and Q(cert["certified_gap_at_least"]) <= gap, "full separation")
    require(
        {v[0] for v in short["checks"]} == set(range(4096)) - {winner}, "incomplete shorter proof"
    )
    require(
        all(
            x[1] > short["candidate_interval"][1]
            and 1 <= len(x[2]) <= 5
            and len(set(x[2])) == len(x[2])
            and set(x[2]) <= set(range(5))
            for x in short["checks"]
        ),
        "bad prefix",
    )
    require(5 + sum(len(x[2]) for x in short["checks"]) == short["terms"], "prefix count")
    bench = read("family-benchmark")
    t = bench["totals_s"]
    x = min(t["parallel_lu"], t["lapack"])
    s = bench["conditioning_s"]
    require(
        isclose(bench["query_ratio"], x / t["tree"])
        and isclose(bench["with_conditioning_ratio"], (x + s) / (t["tree"] + s)),
        "cost ratios",
    )
    miss = read("missed-peak")
    far = read("broadband")
    require(
        miss["coarse"] - miss["fine"] == len(miss["missed"]) == 29 and miss["worst"] == 1802,
        "screen",
    )
    require(
        far["fresh_solves"][0]["violates"] and far["offgrid_test"]["cases"] == 40960,
        "independent peak",
    )
    lab = bundle("data")
    require(
        lab["refined_peak"] == far["fresh_solves"][0] and lab["family"]["winner"] == winner,
        "lab trace",
    )
    require(
        lab["designs"]["original"]["cert"] == read("certificates")
        and lab["designs"]["challenger"]["cert"] == read("discovery-certificates"),
        "stale lab evidence",
    )
    layouts = json.loads((ROOT / "lightcone/web/layouts.json").read_text())
    for name in ["original", "challenger"]:
        require(lab["designs"][name]["tiles"] == layouts[name], "layout labels")
    cooling = read("cooling")
    require(
        cooling["winner"] == 45 and Q(cooling["ranking"]["minimum_gap"]) > Q("0.000000982"),
        "budget",
    )
    return dict(
        trials=len(log["history"]),
        accepted=accepted,
        tiles_checked=441,
        peak_bytes=a["peak_bytes"],
        max_relative_rhs=residual,
        winner=winner,
        ranking_gap=float(gap),
        short_terms=short["terms"],
        mistakes=len(miss["missed"]),
        test_pairs=far["offgrid_test"]["cases"],
        cooling_first=cooling["winner"],
        inverse=inverse_check(),
        material=material_check(),
        robust=robust_check(),
    )


def links():
    count = 0
    for path in [ROOT / "README.md", *ROOT.glob("docs/*.md"), *ROOT.glob("papers/*.md")]:
        for raw in re.findall(r"\]\(([^)\s]+)\)", path.read_text()):
            if not raw.startswith(("https://", "http://", "#")):
                target = path.parent / raw.partition("#")[0]
                require(target.is_file(), str(path) + " has missing link " + raw)
                count += 1
    return count


if __name__ == "__main__":
    print(json.dumps(dict(**audit(), local_document_links=links()), indent=2))
