"""The second illustrated technical report, drawn directly from the numerical records."""

import argparse
import os
from fractions import Fraction as Q
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "1798675200")
if __package__:
    from . import report as r
else:
    import report as r

DARK, INK, SOFT, TEAL, RUST, GREY, WHITE, ICE, AMBER, FADE = (
    r.DARK,
    r.INK,
    r.SOFT,
    r.TEAL,
    r.RUST,
    r.GREY,
    r.WHITE,
    r.ICE,
    r.AMBER,
    r.FADE,
)
REG, MID, BOLD, L, R = r.REG, r.MID, r.BOLD, r.L, r.R
text, para, line, box, point, header, section, finish, table = (
    r.text,
    r.para,
    r.line,
    r.box,
    r.point,
    r.header,
    r.section,
    r.finish,
    r.table,
)
VERSION = "8ee7d2f3e1ea45936f35a1b14a72689294b9060d"
MESH = "b5bfcbcf02eca0604fef89d2c4d3c0f885a95991"
PALE = "#ebf4f4"
MIDNIGHT = "#192f40"


def stroke(points, col, thickness=1.3):
    p = r.c.beginPath()
    for i, (x, y) in enumerate(points):
        (p.lineTo if i else p.moveTo)(x, r.H - y)
    r.c.setLineWidth(thickness)
    r.c.setStrokeColor(r.HexColor(col))
    r.c.drawPath(p, stroke=1, fill=0)


def minus(x, n=2):
    return f"{x:.{n}f}".replace("-", "−")


def chart(y, h, xlim, ylim, xticks, yticks, x=77, w=480):
    def X(t):
        return x + w * (t - xlim[0]) / (xlim[1] - xlim[0])

    def Y(v):
        return y + h * (ylim[1] - v) / (ylim[1] - ylim[0])

    for v in yticks:
        line(x, Y(v), x + w, Y(v), GREY, 0.5)
        text(x - 9, Y(v) + 3, str(v).replace("-", "−"), 8.2, REG, SOFT, "right")
    for t in xticks:
        text(X(t), y + h + 14, str(t), 8.5, REG, SOFT, "center")
    return X, Y


def dashed(x, y, a, b, color):
    r.c.setDash(3, 3)
    line(x, y, a, b, color, 0.8)
    r.c.setDash()


def source(y, a, b):
    text(L, y, a, 9.6, BOLD, TEAL)
    text(R, y, b, 9.1, MID, SOFT, "right")


def plate(rows, cx, cy, fg, top):
    def project(x, y):
        return (cx + 12.9 * x + 7.4 * y, cy + 3.8 * x - 6.6 * y)

    for j, row in enumerate(rows):
        for i, s in enumerate(row):
            path = r.c.beginPath()
            for k, (u, v) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)]):
                x, y = project(i - 10.5 + u, 9.5 - j + v)
                (path.moveTo if not k else path.lineTo)(x, r.H - y)
            path.close()
            color = fg if s == "x" else ("#0d1e2b" if top else "#162c3c")
            if top and i == j == 10:
                color = WHITE
            r.c.setFillColor(r.HexColor(color))
            r.c.setStrokeColor(r.HexColor("#0b141c" if s == "x" else "#294152"))
            r.c.setLineWidth(0.29)
            r.c.drawPath(path, fill=1, stroke=1)
    return project


def cover():
    r.page = 1
    r.c.bookmarkPage("p1")
    r.c.addOutlineEntry("What survives a change?", "p1", 0)
    box(0, 0, 612, 792, DARK)
    r.mark(58, 38, 13)
    text(85, 43, "LIGHTCONE", 14, BOLD, WHITE)
    text(R, 41, "TECHNICAL REPORTS     /     VOLUME II", 9, MID, FADE, "right")
    line(L, 66, R, 66, "#344a5a")
    text(L, 128, "What survives a change?", 37.5, BOLD, WHITE, limit=R - L)
    para(
        161,
        "A material redesign, a sensor reading and a quantum spin reveal which parts of a calculation can be reused.",
        w=473,
        sz=15.3,
        lead=20.5,
        col=FADE,
        stop=201,
    )
    d = r.read("material")
    base = plate(d["boxes"], 301, 503, ICE, False)
    top = plate(d["tiles"], 301, 342, AMBER, True)
    for i, j in [(-10.5, -10.5), (-10.5, 10.5), (10.5, 10.5)]:
        dashed(*top(i, j), *base(i, j), "#4d6d80")
    text(L, 252, "01   Metal", 10.4, BOLD, AMBER)
    text(L, 268, "441 tiles, held fixed", 9, REG, FADE)
    text(R, 584, "02   Substrate", 10.4, BOLD, ICE, "right")
    text(R, 600, "96 columns changed", 9, REG, FADE, "right")
    line(L, 645, R, 645, "#344a5a")
    para(
        673,
        "At one simulated resonance, the same metal reflected 25.47% of incident power before the substrate edit and 2.38% afterward. A finer grid reduced that margin.",
        sz=12,
        lead=17.1,
        col=WHITE,
        stop=720,
    )
    text(L, 760, "Computational experiments on Apple M4", 9.3, MID, FADE)
    text(R, 760, "Source and evidence", 9.3, MID, ICE, "right", url=r.GH)
    r.c.showPage()


def antenna():
    header(
        2,
        "Electromagnetics",
        "The peak between samples",
        "Layout 1802 passed a five-frequency test. Seven of the next 36 samples exposed a mismatch. A separate solve put the peak near 25.857 GHz.",
    )
    row = r.read("material")
    band = sorted(r.read("material-band")["rows"], key=lambda q: q["ghz"])
    assert len(band) == 41 and sum(z["new_db"] > -10 for z in band) == 0
    source(172, "REFLECTION   /   dB", "Frequency in GHz   ·   lower is better")
    X, Y = chart(
        195, 190, (25, 35), (-30, 0), [25, 27, 29, 31, 33, 35], [0, -5, -10, -15, -20, -25, -30]
    )
    dashed(X(25), Y(-10), X(35), Y(-10), INK)
    for field, color in (("original_db", RUST), ("new_db", TEAL)):
        points = [(X(q["ghz"]), Y(q[field])) for q in band]
        stroke(points, color, 1.42)
        for x, y in points:
            point(x, y, 2.15, color)
    text(162, 220, "7 samples above the limit", 9.1, BOLD, RUST)
    line(155, 219, X(26.23), Y(-6.77) - 5, RUST)
    text(549, 251, "−10 dB", 8.7, MID, SOFT, "right")
    for x, col, label in [(L, RUST, "Original substrate"), (210, TEAL, "Selected edit")]:
        line(x, 426, x + 20, 426, col, 1.7)
        point(x + 10, 426, 2.2, col)
        text(x + 27, 429, label, 9.4, MID, col)
    text(R, 429, "Lines join discrete simulations.", 8.9, REG, SOFT, "right")
    section(472, "Keep the conductor pattern")
    para(
        496,
        "One field calculation gave the sensitivity of reflected power to each of 99,225 dielectric cells. We grouped these into columns under the metal and selected 96 that looked promising together. The chosen mixture changed 21,600 cells from a relative permittivity of 3.5 to about 2.7053.",
        stop=552,
    )
    table(
        568,
        [L, 274, 411, R],
        [
            ["Screen", "Original", "Edited", "Frequency samples"],
            ["Worst reflection", "−6.01 dB", "−12.41 dB", "41"],
            ["Below −10 dB", "34", "41", "41"],
        ],
        mark=(2,),
        h=24,
        fs=10,
    )
    para(
        668,
        "The edit improved 32 samples and worsened nine. The largest deterioration was 7.77 dB at 32.25 GHz. A check at every point would require an argument about the intervening frequencies. These samples alone cannot supply one.",
        sz=10.5,
        col=SOFT,
        stop=721,
    )
    assert row["changed_cells"] == 21600
    finish(
        [
            ("Material paper", "papers/06-material.md"),
            ("41-point data", "results/material-band.json"),
            ("Missed peak", "results/broadband.json"),
        ]
    )


def path():
    header(
        3,
        "Reduced models",
        "A sweep small enough to share",
        "At a fixed frequency, one parameter moves the marked columns from the original dielectric toward air. A rank-12 response model screens 4,097 possible settings.",
    )
    study = r.read("material")
    proof = r.read("path-proof")

    def power(x):
        def q(name):
            a = proof["display"][name]
            return sum(v * x**i * (1 - x) ** (len(a) - 1 - i) for i, v in enumerate(a))

        return q("numerator") / q("denominator")

    source(174, "REFLECTED POWER   /   %", "25.85693 GHz   ·   fractional change toward air")
    X, Y = chart(194, 155, (0, 1), (0, 30), [0, 0.2, 0.4, 0.6, 0.8, 1], [0, 5, 10, 15, 20, 25, 30])
    stroke([(X(i / 300), Y(100 * power(i / 300))) for i in range(301)], TEAL, 1.7)
    for sample in study["checks"]:
        m = sample["metrics"]
        x, y = X(sample["strength"]), Y(100 * abs(complex(*m["s11"])) ** 2)
        point(x, y, 3.4, RUST)
        point(x, y, 1.45, WHITE)
    x0 = study["chosen"]
    xx = X(x0)
    line(xx, Y(100 * power(x0)) - 6, xx, 261, SOFT, 0.6)
    text(xx + 8, 254, "Selected fraction    0.317871", 10.4, BOLD, INK)
    text(xx + 8, 270, "2.38% reflected power", 9.4, MID, TEAL)
    point(64, 392, 3, RUST)
    point(64, 392, 1.3, WHITE)
    text(74, 395, "Six fresh volume solves", 9.3, MID, RUST)
    line(257, 391, 278, 391, TEAL, 1.6)
    text(285, 395, "Bilinear projection", 9.3, MID, TEAL)
    section(440, "Two different checks")
    para(
        466,
        "For screening, the engine minimized the residual in a small space. A correction from electromagnetic reciprocity canceled the leading error in the voltage. Across six fresh checks, the largest impedance difference was below 4.44 nanoohms. The uncorrected estimate missed by as much as 12.94 microohms.",
        stop=525,
    )
    para(
        550,
        "For a separate continuous decision, the checker turned a related projection into a ratio of two real polynomials. Integer arithmetic ruled out singularities on the path and isolated a single minimum between the sampled settings.",
        stop=607,
    )
    box(L, 627, R - L, 77, PALE)
    text(L + 14, 650, "Projected minimum", 10, BOLD, TEAL)
    text(L + 14, 673, "0.31792377473055   to   0.31792377473062", 14.5, MID, INK)
    text(
        L + 14,
        693,
        "This is a statement about the stored matrices. A new medium needs a new model.",
        9.3,
        REG,
        SOFT,
    )
    finish(
        [
            ("Projection decision", "results/path-proof.json"),
            ("Integer checker", "tools/verify_path.py"),
            ("Volume data", "results/material.json"),
        ]
    )


def inverse():
    header(
        5,
        "Inverse problems",
        "What can one sensor tell us?",
        "A synthetic instrument reads 0.2918337. The unknown is the strength of a single spatial variation in a continuous three-dimensional diffusion equation.",
    )
    data = r.read("inverse")
    a, b = data["interval"]

    def x(v):
        return L + 12 + (v - 0.17297) / 0.000066 * (R - L - 24)

    box(L, 173, R - L, 152, PALE)
    text(L + 12, 195, "AMPLITUDE OF THE MATERIAL CHANGE", 9.3, BOLD, TEAL)
    for val in [0.17298, 0.17299, 0.173, 0.17301, 0.17302, 0.17303]:
        line(x(val), 249, x(val), 276, "#92a8b4", 0.6)
        text(x(val), 293, f"{val:.5f}", 8.3, REG, SOFT, "center")
    line(x(a), 261, x(b), 261, TEAL, 6)
    for val in [a, b]:
        line(x(val), 253, x(val), 269, TEAL, 1.5)
    line(x(0.173), 221, x(0.173), 277, RUST, 1.1)
    point(x(0.173), 261, 4.9, RUST)
    text(x(0.173) + 6, 229, "Hidden value  0.173", 9.2, BOLD, RUST)
    text(
        L + 12,
        314,
        "The green interval covers all admissible readings under the stated error bounds.",
        9.3,
        REG,
        TEAL,
    )
    section(363, "Uncertainty belongs in the question")
    para(
        388,
        "We generated a reading with the hidden value, checked its rounding and removed that value from the inverse input. We allowed 0.00000005 for the instrument and 0.00000015 for possible model discrepancy. These are assumptions for a controlled experiment.",
        stop=444,
    )
    table(
        459,
        [L, 295, 418, R],
        [
            ["Test", "Allowance", "Width", "Decision"],
            ["Original model bound", "0.00000015", "0.0000428", "Certified"],
            ["Larger model bound", "0.00002", "0.00429", "Unresolved"],
            ["Reading of 0.302", "0.00000015", "No interval", "Incompatible"],
        ],
        h=25,
        mark=(1,),
    )
    section(602, "One field polynomial for many readings")
    para(
        629,
        "The solver retained 104 spatial modes through degree four in the unknown strength. A rational residual bound includes the next power and all missing spatial equations. A strictly signed derivative makes the inverse unambiguous for each ideal reading. Reusing the curve gave 4,096 verified brackets, each narrower than 0.00005.",
        stop=703,
    )
    finish(
        [
            ("Continuum model", "papers/04-spectral.md"),
            ("Inverse analysis", "papers/05-inverse.md"),
            ("Sensor evidence", "results/inverse-proof.json"),
        ]
    )


def meshes():
    header(
        4,
        "Numerical resolution",
        "Ask the grid to disagree",
        "The pattern was selected on one grid. We froze the physical dimensions and material change, then varied numerical resolution and the outer boundary at the same frequency.",
    )
    rows = {q["grid"]: q for q in r.read("mesh")["rows"]}
    names = {
        "nominal": "Reference",
        "outward": "Boundary farther out",
        "depth": "More layers",
        "along": "Finer along feed",
        "across": "Finer across feed",
        "plane": "Finer in the plane",
        "all": "Finer on all axes",
    }
    source(174, "REFLECTION AT 25.85693 GHz   /   dB", "Original in rust   ·   edited in teal")

    def x(z):
        return 226 + (z + 18) * 21.4

    for k in (-18, -16, -14, -12, -10, -8, -6, -4):
        if k == -10:
            dashed(x(k), 208, x(k), 440, SOFT)
        else:
            line(x(k), 208, x(k), 440, GREY, 0.38)
        text(x(k), 200, minus(k, 0), 8.5, REG, SOFT, "center")
    for i, (key, label) in enumerate(names.items()):
        y = 225 + i * 33
        row = rows[key]
        text(L, y, label, 10, BOLD if i in (0, 6) else REG)
        a, b = [row[k]["metrics"]["reflection_db"] for k in ("original", "edited")]
        line(x(a), y - 3, x(b), y - 3, "#adc5c8", 2.2)
        for value, c, align, dx in [(a, RUST, "left", 8), (b, TEAL, "right", -8)]:
            point(x(value), y - 3, 3.8, c)
            text(x(value) + dx, y, minus(value), 9, MID, c, align)
    text(
        L,
        465,
        "Each row compares the two materials on a single grid. The dashed line marks −10 dB.",
        9.55,
        MID,
        SOFT,
    )
    section(506, "One number changed by four decibels")
    para(
        531,
        "The edited design improved on the original in all seven tests. But the edited result moved from −16.23 dB on the reference grid to −12.19 dB with finer spacing on all axes. That changes the apparent margin above the required return loss from 6.23 to 2.19 dB.",
        stop=585,
    )
    section(621, "What still needs evidence")
    para(
        646,
        "The largest run used 9,200,340 electric components and about 2.15 GB of peak process memory. A small discrete residual supports a solve on that grid. Two in-plane spacings cannot establish an asymptotic convergence rate. The finer test concerns one frequency and does not revalidate the 41-point sweep.",
        stop=722,
    )
    finish(
        [
            ("Grid study", r.GH + "/blob/" + MESH + "/papers/08-grid.md"),
            ("All seven pairs", r.GH + "/blob/" + MESH + "/results/mesh.json"),
            ("Maxwell checks", r.GH + "/blob/" + MESH + "/lightcone/check_maxwell.py"),
        ]
    )


def spin():
    header(
        6,
        "Quantum dynamics",
        "Nine sites protect a crossing",
        "In a chain of 1,000,000,000,001 spin-½ sites, when does the central spin’s memory of its initial direction first fall to one half?",
    )
    first = r.read("first-crossing")
    p = r.read("spin-proof")
    c = [int(x) / 2 ** p["witness"]["precision"] for x in p["witness"]["coefficients"]]

    def signal(t):
        return sum(w * (t / 2) ** (2 * j) for j, w in enumerate(c))

    center = first["world"]["world"]["probe"]["site"]
    protected = [k - center for k in first["claim"]["protected_sites"]]
    assert protected == list(range(-4, 5))
    box(L, 166, R - L, 117, DARK)
    text(L + 14, 187, "THE CENTRAL REGION    /    sites relative to the probe", 8.8, MID, FADE)
    line(L + 14, 220, R - 14, 220, "#496175", 1.4)
    for j in range(-9, 10):
        x = 306 + j * 26
        on = j in protected
        if on:
            point(x, 220, 9.2, "#19455b")
        point(x, 220, 5.2 if j == 0 else 3.8, WHITE if j == 0 else ICE if on else FADE)
        if j in (-8, -4, 0, 4, 8):
            text(
                x,
                241,
                "Probe" if j == 0 else f"{j:+d}".replace("-", "−"),
                8.8,
                REG,
                WHITE if on else FADE,
                "center",
            )
    text(
        306,
        265,
        "Keep every interaction that touches a highlighted site fixed.",
        10.3,
        MID,
        ICE,
        "center",
    )
    source(312, "NORMALIZED AUTOCORRELATION", "Dimensionless time")
    X, Y = chart(335, 129, (0, 2), (0, 1), [0, 0.5, 1, 1.5, 2], [0, 0.25, 0.5, 0.75, 1])
    dashed(X(0), Y(0.5), X(2), Y(0.5), SOFT)
    stroke([(X(j / 100), Y(signal(j / 100))) for j in range(201)], TEAL, 1.8)
    t = float(Q(first["claim"]["interval"][0]))
    point(X(t), Y(0.5), 3.8, RUST)
    text(X(t) + 14, Y(0.5) - 20, "First crossing near 0.79337148", 10.5, BOLD, RUST)
    text(
        L,
        502,
        "The full time curve uses nineteen protected sites. The earlier event requires only nine.",
        9.5,
        REG,
        SOFT,
    )
    section(541, "Why an unknown exterior can be tolerated")
    para(
        567,
        "Each commutator is one application of the equation of motion to the probe. The first nine applications generate enough spectral moments for this event. A time-independent Hermitian change acting entirely outside the highlighted region preserves those moments, even if it couples distant sites.",
        stop=626,
    )
    para(
        655,
        "The checker brackets the first crossing between 0.793371474 and 0.793371482. Changing the central field moves it to about 0.680245. This result assumes an infinite-temperature trace and concerns a local correlation. It gives no complete many-body state.",
        sz=10.45,
        col=SOFT,
        stop=715,
    )
    finish(
        [
            ("Quantum derivation", "papers/07-spin.md"),
            ("Event evidence", "results/first-crossing.json"),
            ("Verifier", "tools/verify_spin.py"),
        ]
    )


def families():
    header(
        7,
        "Multiple futures",
        "49 calculations cover 4,096 settings",
        "Twelve binary switches remove bonds or local transverse fields around the probe. Which combinations can share a first-crossing calculation?",
    )
    d = r.read("switches-proof")
    values = [None] * 4096
    groups = [None] * 4096
    for group, row in enumerate(d["records"]):
        mask, code = int(row["fixed"], 16), int(row["code"], 16)
        midpoint = sum(float(Q(z)) for z in row["crossing"]["interval"]) / 2
        for i in range(4096):
            if not (i ^ code) & mask:
                assert values[i] is None
                values[i] = midpoint
                groups[i] = group
    assert None not in values
    x0, y0 = 58, 179
    low, high = min(values), max(values)

    def rgb(t):
        a, b = (18, 58, 76), (90, 199, 200)
        if t >= 0.5:
            a, b = b, (246, 174, 98)
            t -= 0.5
        return "#%02x%02x%02x" % tuple(round(u + 2 * t * (v - u)) for u, v in zip(a, b))

    order = sorted(range(64), key=lambda x: (x & 16, x & 1, x & 32, x & 2, x & 4, x & 8))
    for j, hi in enumerate(order):
        for i, lo in enumerate(order):
            t = values[hi * 64 + lo]
            box(x0 + 3.5 * i, y0 + 3.5 * j, 3.47, 3.47, rgb((t - low) / (high - low)))
    for j, hi in enumerate(order):
        for i, lo in enumerate(order):
            x, y = x0 + 3.5 * i, y0 + 3.5 * j
            here = groups[hi * 64 + lo]
            if i and groups[hi * 64 + order[i - 1]] != here:
                line(x, y, x, y + 3.5, WHITE, 0.72)
            if j and groups[order[j - 1] * 64 + lo] != here:
                line(x, y, x + 3.5, y, WHITE, 0.72)
    text(x0, 166, "LEFT SIDE    /    64 patterns", 8.65, MID, SOFT)
    text(x0, 419, "Rows vary the 64 patterns on the right side.", 8.7, REG, SOFT)
    for j in range(128):
        box(x0 + 1.75 * j, 432, 1.8, 6.5, rgb(j / 127))
    text(x0, 455, f"{low:.5f}   earlier", 8.65, MID, INK)
    text(x0 + 224, 455, f"later   {high:.5f}", 8.65, MID, INK, "right")
    text(317, 184, "The first cut matters", 14, BOLD)
    para(
        208,
        "White lines separate classes. Each small square represents one setting. Color shows the bracket midpoint. A cut can make further switches irrelevant.",
        x=317,
        w=247,
        sz=10.7,
        lead=15,
        stop=282,
    )
    para(
        313,
        "The planner tries weaker interactions first. It fixes a switch only if its change can act on a retained operator term. The checker tests those omitted choices independently.",
        x=317,
        w=247,
        sz=10.7,
        lead=15,
        stop=393,
    )
    para(
        415,
        "All 4,096 separate solves reproduced the bracket assigned to their class.",
        x=317,
        w=247,
        sz=10.6,
        font=MID,
        col=TEAL,
        stop=458,
    )
    table(
        493,
        [L, 331, 449, R],
        [
            ["Single run after imports", "Solves", "Wall time", "CPU time"],
            ["Commutator classes", "49", "40.13 s", "0.761 s"],
            ["Connectivity and reflection", "171", "125.39 s", "2.271 s"],
            ["Fresh solves with comparison", "4,096", "3,122.84 s", "54.164 s"],
        ],
        mark=(1,),
        h=26,
    )
    para(
        632,
        "The compact calculation was 3.12 times faster than the graph baseline by wall time. Replaying the independent class evidence took a further 25.56 seconds in a separate run. The largest timing difference is against a separate solve per setting. These ratios apply to this experiment and stopping criterion.",
        sz=10.8,
        stop=719,
    )
    finish(
        [
            ("Switch experiment", "examples/switches.json"),
            ("All classes", "results/switches-proof.json"),
            ("Comparison", "results/spin-controls.json"),
        ]
    )


def closing():
    header(
        8,
        "Reproduction",
        "Start with a claim you can check",
        "Use the source checkout and Python 3.11 or later. These three checks require only the standard library. Their inputs travel with the code.",
    )
    commands = [
        (
            "01   Quantum threshold",
            "python3 tools/verify.py results/first-crossing.json --world examples/memory.json",
            "Rebuild the integer moments, bound the time curve and prove the first crossing.",
            "results/first-crossing.json",
        ),
        (
            "02   Dielectric setting",
            "python3 tools/verify_path.py results/material.json results/path-proof.json",
            "Check the continuous optimum on the stored projection using exact polynomial signs.",
            "results/path-proof.json",
        ),
        (
            "03   Material inference",
            "python3 tools/verify.py results/inverse-proof.json --world examples/identify.json",
            "Check the fixed equation, the observation error and the inferred interval.",
            "results/inverse-proof.json",
        ),
    ]
    for j, (label, cmd, explain, url) in enumerate(commands):
        y = 177 + 109 * j
        text(L, y, label, 12.5, BOLD, INK)
        text(R, y, "Evidence file", 9, MID, TEAL, "right", url=url)
        box(L, y + 11, R - L, 28, PALE)
        text(L + 10, y + 29, cmd, 10, "Courier", TEAL, limit=R - L - 20)
        text(L, y + 58, explain, 10.1, REG, SOFT, limit=R - L)
    section(524, "What counts as a result?")
    for j, (state, meaning, color) in enumerate(
        [
            (
                "Certified",
                "The stated interval follows under the named mathematical assumptions.",
                TEAL,
            ),
            ("Checked", "Specified numerical tests passed for the selected inputs.", INK),
            ("Estimate", "The value guides the next experiment. A check remains necessary.", SOFT),
            (
                "Unresolved",
                "The method abstained. The evidence does not support a positive claim.",
                RUST,
            ),
        ]
    ):
        y = 552 + j * 25
        text(L, y, state, 10.2, BOLD, color)
        text(142, y, meaning, 10.1, REG, INK, limit=R - 142)
    line(L, 648, R, 648)
    para(
        671,
        "The seven-grid follow-up uses the source revision linked on page 4. All other records are pinned to LIGHTCONE 0.2.0. The timings are observations from one M4 MacBook Air with 32 GB of unified memory. No commercial solver, functioning Metal device or manufactured prototype was measured in these studies.",
        sz=10.1,
        lead=13.6,
        col=SOFT,
        stop=728,
    )
    finish(
        [
            ("Source and releases", r.GH + "/releases/tag/v0.2.0"),
            ("Reproduction", "docs/reproduction.md"),
            ("Scope and limitations", "docs/verification.md"),
        ]
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=r.ROOT / "papers/LIGHTCONE-II.pdf")
    args = p.parse_args()
    r.open_book(
        args.output,
        "What survives a change?",
        "LIGHTCONE | tools/fieldguide.py",
        "TECHNICAL REPORTS     /     VOLUME II",
        8,
        r.GH + "/blob/" + VERSION + "/",
    )
    for page in (cover, antenna, path, meshes, inverse, spin, families, closing):
        page()
    r.finish_book(["What survives a change?", "0.793371474", "21,600", "9,200,340", "4,096"])


if __name__ == "__main__":
    main()
