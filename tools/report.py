"""Compose the technical review with verifiable annotations and vector charts.

Run tools/figures.py first to instantiate the Public Sans static faces.
This is the short, typeset companion to the full proofs and technical papers.
"""

import json
import os
from fractions import Fraction
from math import log1p
from pathlib import Path

from pypdf import PdfReader
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

# Pin document metadata to the date of the archived research edition.
os.environ.setdefault("SOURCE_DATE_EPOCH", "1798588800")
ROOT = Path(__file__).resolve().parents[1]
FILES = ROOT / "work/illustrations"
W, H = 612, 792
L, R = 44, 568
PAGES = 12
DARK = "#0a111a"
INK = "#142839"
SOFT = "#4c6475"
TEAL = "#006476"
RUST = "#9b4224"
GREY = "#ccd8de"
WHITE = "#f8fafb"
ICE = "#71dbf0"
AMBER = "#f7b673"
FADE = "#a3b7c8"
SHA = "e86df3f1d8bff63ca60b7dd0fe747f35852f7dd6"
GH = "https://github.com/nazeeh111/LIGHTCONE"
BASE = GH + "/blob/" + SHA + "/"
REG = "Public400"
MID = "Public550"
BOLD = "Public720"
FORMULA = MID
for w in [400, 550, 720]:
    face = TTFont("Public" + str(w), str(FILES / f"text{w}.ttf"))
    face.face.name = f"PublicSansLC{w}".encode()
    pdfmetrics.registerFont(face)
out = ROOT / "papers/LIGHTCONE.pdf"
c = None
edition = "TECHNICAL REPORTS     /     0.1.0"
page = 0
bad = []
positions = []


def open_book(target, title, creator, series, pages, base):
    """Start a standalone report using the project typefaces and overflow checks."""
    global out, c, edition, PAGES, BASE, page
    out = Path(target)
    c = canvas.Canvas(str(out), pagesize=(W, H), invariant=1, pageCompression=1)
    c.setAuthor("LIGHTCONE project")
    c.setTitle(title)
    c.setSubject("Verified observations and scientific experiments on a personal computer")
    c.setCreator(creator)
    edition, PAGES, BASE, page = series, pages, base, 0
    bad.clear()
    positions.clear()


def read(key):
    return json.loads((ROOT / "results" / (key + ".json")).read_text())


def box(x, y, w, h, col):
    c.setFillColor(HexColor(col))
    c.rect(x, H - y - h, w, h, fill=1, stroke=0)


def line(x, y, x1, y1, col=GREY, thick=0.6):
    c.setLineWidth(thick)
    c.setStrokeColor(HexColor(col))
    c.line(x, H - y, x1, H - y1)


def point(x, y, r, col):
    c.setFillColor(HexColor(col))
    c.circle(x, H - y, r, fill=1, stroke=0)


def text(x, y, s, size=10, font=REG, col=INK, align="left", limit=None, url=None):
    s = str(s)
    if font in (REG, MID, BOLD):
        missing = {char for char in s if ord(char) not in pdfmetrics.getFont(font).face.charWidths}
        if missing:
            bad.append((page, "missing glyph", s, missing))
    width = pdfmetrics.stringWidth(s, font, size)
    tx = x - width * (1 if align == "right" else 0.5 if align == "center" else 0)
    if (limit and width > limit + 0.1) or tx < 0 or tx + width > W or y > H - 9:
        bad.append((page, "overflow", s, width, limit))
    c.setFont(font, size)
    c.setFillColor(HexColor(col))
    c.drawString(tx, H - y, s)
    if url:
        link = url if url.startswith("https://") else BASE + url
        c.linkURL(link, (tx, H - y - 2, tx + width, H - y + size + 1), relative=0, thickness=0)
    positions.append(
        (
            page,
            round(tx, 1),
            round(y - size * 0.75, 1),
            round(tx + width, 1),
            round(y + size * 0.2, 1),
            s,
        )
    )
    return width


def para(y, s, x=L, w=R - L, sz=11, lead=15.6, col=INK, font=REG, stop=731):
    rows = simpleSplit(s, font, sz, w)
    for row in rows:
        text(x, y, row, sz, font, col, limit=w)
        y += lead
    if y - lead > stop:
        bad.append((page, "paragraph bottom", round(y - lead, 1), stop, s[:60]))
    return y


def section(y, title):
    text(L, y, title, 15.3, BOLD, INK, limit=R - L)


def formula(y, title, explain):
    box(L, y, R - L, 55, "#eaf4f5")
    text(L + 12, y + 22, title, 12, FORMULA, TEAL, limit=R - L - 24)
    text(L + 12, y + 42, explain, 9.5, REG, SOFT, limit=R - L - 24)


def header(no, subject, title, caption):
    global page
    page = no
    c.bookmarkPage("p" + str(no))
    c.addOutlineEntry(title, "p" + str(no), 0)
    text(L, 38, "LIGHTCONE", 10.5, BOLD, INK)
    text(L + 88, 38, subject.upper(), 8.7, MID, TEAL, limit=280)
    text(R, 38, edition, 8.6, MID, SOFT, "right")
    line(L, 52, R, 52, INK, 0.8)
    text(L, 92, title, 24.5, BOLD, INK, limit=R - L)
    para(117, caption, sz=11.6, lead=15.4, col=SOFT, stop=147)


def finish(links):
    line(L, 746, R, 746)
    x = L
    for i, (label, url) in enumerate(links):
        if i:
            text(x, 764, "/", 9.4, REG, SOFT)
            x += 15
        x += text(x, 764, label, 9.1, MID, TEAL, url=url) + 10
    if x > 500:
        bad.append((page, "footer too long", x))
    text(R, 764, f"{page:02d}     /     {PAGES:02d}", 9.2, MID, SOFT, "right")
    c.showPage()


def table(y, columns, rows, h=26, mark=(), fs=10):
    for i, row in enumerate(rows):
        if i == 0:
            box(L, y, R - L, h, "#eaf1f4")
        if i in mark:
            box(L, y, R - L, h, "#e8f5f4")
        for j, x in enumerate(columns):
            inner = x if j else x + 8
            limit = (columns[1] - columns[0] - 32) if j == 0 else x - columns[j - 1] - 10
            if j == 1:
                limit = x - columns[0] - pdfmetrics.stringWidth(row[0], MID, fs) - 26
            font = MID if i == 0 or i in mark else REG
            color = TEAL if i in mark else SOFT if i == 0 else INK
            text(
                inner,
                y + 0.64 * h,
                row[j],
                fs - 0.5 if i == 0 else fs,
                font,
                color,
                "left" if j == 0 else "right",
                limit=limit,
            )
        y += h
        line(L, y, R, y)
    return y


def picture(name, x, y, w):
    from reportlab.lib.utils import ImageReader

    im = ImageReader(str(ROOT / "docs" / (name + ".png")))
    width, height = im.getSize()
    h = w * height / width
    c.drawImage(im, x, H - y - h, width=w, height=h, mask="auto")
    return h


def mark(x, y, r):
    c.setStrokeColor(HexColor(WHITE))
    c.setLineWidth(1.0)
    for s in [-1, 1]:
        ty = H - y + s * r
        c.ellipse(x - r, ty - r * 0.28, x + r, ty + r * 0.28)
    line(x - r, y - r, x + r, y + r, WHITE, 1)
    line(x + r, y - r, x - r, y + r, WHITE, 1)
    line(x - r * 1.2, y, x + r * 1.2, y, ICE, 0.8)
    point(x, y, 1.6, WHITE)


def cover():
    global page
    page = 1
    c.bookmarkPage("p1")
    c.addOutlineEntry("How much of the world must we compute?", "p1", 0)
    box(0, 0, W, H, DARK)
    mark(57, 46, 11)
    text(83, 51, "L I G H T C O N E", 13, BOLD, WHITE)
    text(R, 50, "RESEARCH EDITION     /     DECEMBER 2026", 8.8, MID, FADE, "right")
    line(L, 79, R, 79, "#40505b")
    text(L, 133, "How much of the world", 37, BOLD, WHITE, limit=R - L)
    text(L, 176, "must we compute?", 37, BOLD, WHITE, limit=R - L)
    para(
        207,
        "Four experiments in simulation, reuse and independent verification on a personal computer.",
        w=460,
        sz=13.2,
        lead=17,
        col=FADE,
        stop=233,
    )
    picture("field", 19, 248, 574)
    line(L, 591, R, 591, "#40505b")
    for x, val, unit in [
        (L, "1.12 GB", "Peak process footprint"),
        (231, "4,096", "Competing antenna layouts"),
        (424, "45 / 20", "Robust cooling allocation"),
    ]:
        text(x, 630, val, 23, BOLD, ICE)
        text(x, 650, unit, 9.3, MID, WHITE, limit=158)
    para(
        693,
        "The antenna comparison uses the released discrete grid. The thermal allocation is conditional on passive loss. No manufactured device was tested.",
        w=497,
        sz=10.5,
        lead=14.6,
        col=FADE,
        stop=720,
    )
    text(L, 763, "Source, experiments and mathematical appendices", 9.4, MID, ICE, url=GH)
    text(R, 763, "VERSION 0.1.0", 9, MID, FADE, "right")
    c.showPage()


def surface():
    header(
        2,
        "01    /    Maxwell",
        "Eliminate the fixed volume first",
        "The experiment is a wideband substrate antenna. A trial changes copper on the top face. The question asks for reflection at the feed and radiation in one direction.",
    )
    stages = [
        ("3,664,100", "Electric variables", "111 × 111 × 101 cells"),
        ("7,119", "Surface variables", "Three-dimensional box"),
        ("2,016", "Top edges", "After closing ground"),
        ("186", "Editable edges", "Twelve switch groups"),
    ]
    for i, (n, tag, caption) in enumerate(stages):
        x = L + i * 135
        line(x, 166, x + 116, 166, TEAL, 1.35)
        text(x, 197, n, 19.5, BOLD, TEAL, limit=118)
        text(x, 218, tag, 9.65, MID, INK, limit=117)
        text(x, 234, caption, 8.4, REG, SOFT, limit=120)
    section(276, "Separate the air, then replace the interior")
    para(
        300,
        "The open domain uses a rectangular nonuniform staggered grid and absorbing layers. A one-dimensional modal basis along each axis diagonalizes the homogeneous background. A three-component symbol replaces the volume solve. Keep ordinary transposes in the reciprocal, complex-stretched basis.",
        stop=358,
    )
    formula(
        369,
        "H(p) = (I − p p^T / k²) / (p^T p − k²)",
        "Here p contains the three modal numbers and k is the dimensionless vacuum wave number.",
    )
    para(
        447,
        "Restrict the tensor factors to six tangential faces. Subtract the interior air response and add the finite dielectric response. Account for edge sharing with a quarter weight at a ridge. Without the ground, the box splits into even and odd thickness sectors of 3,528 and 3,591 rows.",
        stop=510,
    )
    section(536, "Restore the ground last")
    para(
        560,
        "Average and difference the sectors to obtain same-face and opposite-face responses. Close the lower surface using its finite impedance. The remaining upper map supports the feed and every mirrored tile edit. No spectral mode is deliberately discarded.",
        stop=623,
    )
    para(
        649,
        "This construction exploits the separable box. Storage still grows quadratically in the number of surface variables. A generic curved inclusion or a pole of an auxiliary cavity can remove the advantage.",
        sz=10.6,
        col=SOFT,
        stop=709,
    )
    finish(
        [
            ("Full derivation", "papers/01-surface.md"),
            ("Surface compiler", "lightcone/box.py"),
            ("Ground closure", "lightcone/compile.py"),
            (
                "Upstream",
                "https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1",
            ),
        ]
    )


def replica():
    header(
        3,
        "01    /    Reproduction",
        "A laptop-scale reconstruction",
        "From two feed tiles and the released random seed, all 441 final tiles matched the published pattern. A separate implementation replayed every proposal.",
    )
    rows = [
        ["Cold run stage", "Elapsed, s", "CPU, s", "Process J"],
        ["Precomputation, writes and hashing", "1,418.42", "140.86", "52.52"],
        ["Reload", "3.57", "0.36", "0.15"],
        ["Search and periodic fresh solves", "1,080.80", "43.86", "17.29"],
        ["Lift and full-field checks", "230.97", "10.59", "4.39"],
    ]
    table(159, [L, 394, 477, 558], rows, h=24.5)
    para(
        306,
        "Total wall time was 2,764.07 s including imports. The native build, fresh replay and subsequent interval proofs cost extra. The process reported 1,118,602,536 bytes of physical footprint and 860,651,520 bytes peak resident memory. These are process counters on a 32 GB Apple M4, with other work running.",
        stop=365,
    )
    section(396, "What was independently checked?")
    para(
        421,
        "Fresh principal factorizations agreed on 95 accepted and 956 rejected proposals. The maximum score discrepancy was 5.32e-9. The closest decision was 0.00872 from a tie. The replay took another 2,209.70 s.",
        stop=464,
    )
    para(
        495,
        "For ten lifted fields on two layouts, independent staggered curls gave at most 2.36e-11 relative residual after row scaling, normalized by feed plus induced currents. With field normalization the maximum was below 2.34e-10. The far-field check evaluated both polarizations. Three smaller problems also used sparse real-space solves.",
        stop=557,
    )
    box(L, 593, R - L, 121, "#f5f0e9")
    text(L + 14, 617, "What the memory comparison means", 13.3, BOLD, RUST)
    para(
        640,
        "The PNGF release reports approximately 50 GB for its precomputation. We ran the matching discrete design and checked its equations. We did not run that factorization, establish an entrywise error against it or measure power at the wall. A forward error bound for the full antenna is still open.",
        x=L + 14,
        w=R - L - 28,
        sz=10.5,
        lead=14.3,
        stop=699,
    )
    finish(
        [
            ("Cold record", "results/antenna.json"),
            ("All proposals", "results/replay.json"),
            ("Field checks", "results/field-checks.json"),
            ("Benchmark protocol", "docs/reproduction.md"),
        ]
    )


def search():
    header(
        4,
        "02    /    Inverse design",
        "Escape a one-edit optimum",
        "All 119 single-group changes made the objective worse. Of 7,021 pairs, 17 improved it. Patterns that share a conductive edge cannot be scored by adding two single-edit effects.",
    )
    d = read("discovery")
    a = read("antenna")
    stages = [
        ("Reproduced", a["search"]["tiles"], a["search"]["score"]),
        ("After paired moves", d["family"]["base"], d["family"]["base_objective"]),
        ("Layout 1046", d["tiles"], d["final"]),
    ]
    for i, (name, pattern, value) in enumerate(stages):
        x = L + i * 181
        pitch = 6.92
        box(x, 161, 152, 152, DARK)
        for j, row in enumerate(pattern):
            for k, z in enumerate(row):
                col = AMBER if z == "x" else "#20333d"
                if j == k == 10:
                    col = ICE
                box(x + 3.45 + k * pitch, 164.45 + j * pitch, pitch - 0.5, pitch - 0.5, col)
        text(x, 334, name, 10, MID, INK)
        text(x, 355, f"{value:.5f}", 14.5, BOLD, TEAL)
    para(
        384,
        "Scores sum 200 times reflected power plus the squared distance of linear broadside directivity from 15 over five frequencies. Lower is better. Layout 1046 improved this numerical score by 25.43%.",
        stop=428,
    )
    old = a["search"]["final"]
    new = [m["measurements"] for m in d["full_checks"]]
    rows = [["GHz", "Published, dB", "1046, dB", "Published D", "1046 D"]]
    for u, v in zip(old, new, strict=True):
        rows.append(
            [
                f"{u['ghz']:g}",
                f"{u['reflection_db']:.2f}",
                f"{v['reflection_db']:.2f}",
                f"{u['directivity']:.3f}",
                f"{v['directivity']:.3f}",
            ]
        )
    table(446, [L, 219, 324, 452, 557], rows, h=25, mark=[3])
    para(
        627,
        "Reflection worsened at 27.5 and 32.5 GHz. The improved layout traded match against directivity. At 36 additional frequencies its average cost was 10.230 versus 15.525 for the reference. Neither layout exceeded the -10 dB threshold at those samples.",
        col=SOFT,
        stop=706,
    )
    finish(
        [
            ("Search record", "results/discovery.json"),
            ("Tile conventions", "lightcone/antenna.py"),
            ("Additional frequencies", "results/spectrum.json"),
        ]
    )


def program():
    header(
        5,
        "02    /    Shared work",
        "Compile the decisions themselves",
        "After fixed metal is eliminated, each optional edge knows which of the twelve groups could still activate it. This structure determines the next small solve.",
    )
    section(171, "Share prefixes, then erase dead coordinates")
    para(
        196,
        "A conducting branch eliminates every incident live edge by a Schur complement. An empty branch removes the current group from each edge label. When no label is left, that coordinate can be dropped. Both children inherit all work done for their common prefix.",
        stop=253,
    )
    formula(
        267,
        "cost = (k + p)³ − p³ + lambda (p² + q²)",
        "k is the eliminated count. p and q are child widths. The final term models copying.",
    )
    para(
        347,
        "A ternary dynamic program minimizes this additive estimate over conditional orders. It considers each group as undecided, empty or conducting. Timing candidate programs on one frequency selected an order that used 3.17 process CPU seconds across 41 samples. Input order took 5.17 s. Synthesis and tuning cost 1.41 s of CPU time.",
        stop=412,
    )
    section(444, "Matched comparison on 20,480 responses")
    bench = read("family-benchmark")
    times = bench["totals_s"]
    for i, (label, name) in enumerate(
        [("Shared tree", "tree"), ("Parallel LU", "parallel_lu"), ("LAPACK", "lapack")]
    ):
        y = 478 + 30 * i
        text(L, y, label, 10.2, MID)
        box(136, y - 10, 344 * times[name] / 240, 11, TEAL if i == 0 else "#98acb7")
        text(R, y, f"{times[name]:.2f} s", 10.4, MID, INK, "right")
    para(
        575,
        "Sum of three-run median times at five frequencies. Evaluation was 14.43 times faster than the faster independent solver. Adding the same 8.32 s of shared conditioning to each time reduces this to 9.85. Component differences were below 1.45e-11.",
        stop=633,
    )
    para(
        664,
        "The tree timing used input order. The comparison excludes the five Green compilations, proof work and baseline index generation. These ratios cannot be multiplied by the scheduling improvement or applied to the cold run.",
        sz=10.3,
        lead=14,
        col=SOFT,
        stop=720,
    )
    finish(
        [
            ("Study", "papers/02-futures.md"),
            ("Branch generator", "lightcone/planner.py"),
            ("Measured baselines", "results/family-benchmark.json"),
            ("Schedule costs", "results/atlas.json"),
        ]
    )


def screen():
    header(
        6,
        "02    /    Frequency",
        "A screen that failed between samples",
        "A design can meet every optimization point and still reflect a quarter of the incident power elsewhere in the band.",
    )
    h = picture("screening", L, 151, R - L)
    section(151 + h + 31, "Check a prediction in the original equations")
    para(
        151 + h + 55,
        "We fitted a shared rational response to the switched-edge operator before imposing the layout. The fit used 21 training samples and 17 support nodes, with an artificial diagonal feedback that was removed before evaluation. The largest reflection error across 40,960 layout-frequency tests at ten new frequencies was below 1.06e-6 dB. A smaller eight-support model made 25 threshold errors.",
        stop=570,
    )
    para(
        600,
        "A 401-point model sweep found no further failures. Its derivative suggested a worse point for layout 1802. A fresh 3D solve confirmed -5.93898 dB at 25.85693 GHz. The full-grid residual was below 6.04e-12.",
        stop=655,
    )
    para(
        682,
        "These checks do not certify a continuous band. The lowest mean score shifted to layout 605 on the 41-point grid. The 401-point estimate favors layout 669.",
        sz=10.4,
        col=SOFT,
        stop=722,
    )
    finish(
        [
            ("Missed peak", "results/missed-peak.json"),
            ("Frequency model", "lightcone/frequency.py"),
            ("Independent tests", "results/broadband.json"),
            ("AAA", "https://arxiv.org/abs/1612.00337"),
        ]
    )


def ranking():
    header(
        7,
        "02    /    Verification",
        "How much of the proof is necessary?",
        "A full table gives a margin against every rival. A second proof stops each losing calculation as soon as the result cannot change.",
    )
    section(170, "Bound each observable")
    para(
        195,
        "Write A for the stored conductor block, R for a proposed inverse and r for the exact residual of a proposed current. If the row-sum norm of I - RA is bounded by d below one, a geometric series bounds the inverse error. Use the maximum coordinate norm after separating real and imaginary parts.",
        stop=252,
    )
    formula(
        267,
        "e = −R r + (I − R A) e",
        "e is the error in current. Its norm is at most the norm of R r divided by 1 - d.",
    )
    para(
        346,
        "Guarded 128-bit integer products bound inverse defects. Exact dyadic products and rational rectangles enclose the port measurements. For all leaves, a second implementation propagates shared Schur-complement uncertainty before comparing the nonlinear objectives.",
        stop=403,
    )
    table(
        422,
        [L, 310, 435, 557],
        [
            ["Interval check", "Terms", "Elapsed", "Gap exceeds"],
            ["All assignments", "20,480", "5,638 s", "0.05142491"],
            ["Stop when separated", "8,486", "1,681 s", "0.00254"],
        ],
        h=27,
        mark=[2],
    )
    para(
        530,
        "Each frequency adds a nonnegative term. Once a competitor’s partial lower bound exceeds the candidate’s full upper bound, omitted terms cannot save it. The proposed order affects cost. An independent checker still has to reject every other assignment.",
        stop=586,
    )
    section(615, "The exact scope of the conclusion")
    para(
        639,
        "Layout 1046 leads code 1044 for the stored five-frequency equations. A Lean kernel check proves the ordering for all scores inside the rounded table. The analytical enclosure, its implementation and the binding of the archive to the physical experiment are additional assumptions.",
        stop=707,
    )
    finish(
        [
            ("Integer bounds", "docs/certificates.md"),
            ("Conditional ranking", "docs/ranking.md"),
            ("Kernel check", "proofs/Decision.lean"),
            ("Short proof", "results/winner-certificate.json"),
        ]
    )


def cooling():
    header(
        8,
        "03    /    Heat",
        "A probe in a box with a quintillion sites",
        "Two heaters and two sinks sit near a grounded surface. An entire distant slab may have arbitrary nonnegative diagonal loss. Can a reading be trusted without specifying it?",
    )
    payload = json.loads((ROOT / "lightcone/web/bulk.js").read_text().split("=", 1)[1].strip()[:-1])
    w = payload["width"]
    h = payload["height"]
    b = read("bulk-proof")
    q = [6, 1] + [-s * n / 2**56 for s, n in zip([5, 17], b["witness"]["dyadic_sink_values"])]
    kernel = payload["kernel"]
    cell = 12.6
    box(L, 160, R - L, 210, DARK)
    palette = [
        "#0f1c32",
        "#193451",
        "#28597a",
        "#267998",
        "#32a2b4",
        "#5dc3bd",
        "#b0d797",
        "#f5ca7e",
        "#f68b4b",
        "#fff2cf",
    ]

    def paint(v):
        t = max(0, min(1, log1p(max(0, v) * 1000) / log1p(1600))) * (len(palette) - 1)
        i = min(len(palette) - 2, int(t))
        a = HexColor(palette[i])
        b = HexColor(palette[i + 1])
        rgb = [round(255 * (x + (y - x) * (t - i))) for x, y in zip(a.rgb(), b.rgb())]
        return "#" + "".join(f"{x:02x}" for x in rgb)

    for y in range(h):
        for x in range(w):
            f = sum(v * row[y * w + x] for v, row in zip(q, kernel))
            box(L + 13 + x * cell, 174 + y * cell, cell - 0.45, cell - 0.45, paint(f))
    xx = L + 13 + (w // 2 + 0.5) * cell
    yy = 174 + (h - 1.5) * cell
    for thick, col in [(2.7, INK), (1.25, WHITE)]:
        line(xx - 4, yy, xx + 4, yy, col, thick)
        line(xx, yy - 4, xx, yy + 4, col, thick)
    line(L + 13, 338, L + 13 + w * cell, 338, ICE)
    text(
        L + 13, 355, "Grounded face     /     white cross marks the probe", 9, MID, FADE, limit=288
    )
    text(371, 190, "PROBE ESTIMATE", 8.8, BOLD, ICE)
    text(371, 221, "0.40081708077", 20.5, BOLD, WHITE)
    text(371, 247, "Absolute error below", 10, REG, FADE)
    text(371, 269, "1.735e-8", 15, MID, WHITE)
    para(
        298,
        "Trial temperature on a 23 × 13 detail, logarithmic color scale. Only the marked point has a certified reading.",
        371,
        175,
        9.4,
        12.4,
        FADE,
        stop=351,
    )
    section(406, "Propose two numbers, then check the exterior")
    para(
        431,
        "Solve a two-by-two system for the known sink temperatures. The trial field is a signed sum of infinite cubic lattice Green functions. Reflect the sources and sinks across the ground plane with opposite signs. The reflected loads cancel the slowest far-field term.",
        stop=486,
    )
    para(
        515,
        "If the trial magnitude on unknown zones and remaining walls is bounded by B, and the sink mismatch by C, the maximum principle bounds the error everywhere by the larger of B and C. Add the kernel integration error at the probe. The certificate assumes unit conductances and passive diagonal losses.",
        stop=575,
    )
    section(608, "How the kernel is enclosed")
    para(
        632,
        "An eight-state recurrence counts early random walks. The verifier interleaves planar and axial paths independently. A Gaussian expansion with rational tail bounds covers all later times. The original box has 10¹⁸ grid sites. No full field was allocated.",
        stop=706,
    )
    finish(
        [
            ("Mathematical derivation", "papers/03-lattice.md"),
            ("Point witness", "results/bulk-proof.json"),
            ("Independent replay", "tools/verify_lattice.py"),
        ]
    )


def budget():
    header(
        9,
        "03    /    Robust choice",
        "The best split under uncertain losses",
        "Distribute 65 units of conductance between two sinks. Each must receive at least one integer unit. Minimize the probe temperature over the 64 possible splits.",
    )
    doc = read("cooling")
    centers = [float(Fraction(a["claim"]["center"])) for a in doc["candidates"]]
    low = min(centers)
    high = max(centers)

    def px(i):
        return L + 61 + 449 * (i - 1) / 63

    def py(z):
        return 348 - 157 * (z - low) / (high - low)

    text(L, 163, "Probe temperature in lattice units", 9.6, MID, SOFT)
    for j in range(5):
        v = low + (high - low) * j / 4
        line(px(1), py(v), px(64), py(v))
        text(px(1) - 9, py(v) + 3, f"{v:.4f}", 9.1, REG, SOFT, "right")
    for j in (1, 8, 16, 24, 32, 40, 48, 56, 64):
        text(px(j), 365, j, 9.1, REG, SOFT, "center")
    for i, v in enumerate(centers, 1):
        if i > 1:
            line(px(i - 1), py(centers[i - 2]), px(i), py(v), TEAL, 1.65)
        point(px(i), py(v), 1.8, TEAL)
    point(px(45), py(centers[44]), 5.4, WHITE)
    point(px(45), py(centers[44]), 4, RUST)
    line(px(45), 338, px(45), 266, RUST, 0.9)
    text(px(45), 248, "45 at A, 20 at B", 11.5, BOLD, RUST, "center")
    text(px(45), 262, "Certified minimum", 9.5, REG, RUST, "center")
    text(px(64), 386, "Units assigned to the first sink", 9.5, REG, SOFT, "right")
    section(422, "The margin matters more than the plotted curve")
    para(
        447,
        "The closest competitor is 44 and 21. Its lower endpoint exceeds the winning upper endpoint by more than 9.82e-7. Each endpoint already allows every nonnegative loss profile in the slab. Even changing the remote profile between comparisons cannot reverse this choice.",
        stop=506,
    )
    table(
        527,
        [L, 307, 439, 556],
        [
            ["Slab begins at x", "Probe radius", "Tolerance", "Result"],
            ["850,000", "1.735e-8", "3e-8", "Certified"],
            ["700,000", "5.060e-8", "3e-8", "Unresolved"],
        ],
        h=24.5,
        mark=[1],
    )
    para(
        630,
        "These radii refer to the original five-unit and seventeen-unit sinks, with the same geometry as the budget experiment. The bounds are rounded upward. A wider interval on the closer slab means the method cannot certify the requested tolerance. It does not establish a change in the true temperature.",
        sz=10.4,
        col=SOFT,
        stop=710,
    )
    finish(
        [
            ("All 64 witnesses", "results/cooling.json"),
            ("Exact comparison", "tools/verify_budget.py"),
            ("Materialized controls", "results/bulk.json"),
            ("Lean lemmas", "proofs/Lattice.lean"),
        ]
    )


def mesh():
    header(
        10,
        "04    /    Continuum",
        "A converging mesh can hide a mistake",
        "On a continuous rectangular box we prescribe an oscillating reaction coefficient analytically. Four nested nodal grids all replace the fastest term with the same constant.",
    )
    formula(
        160,
        "-div(K grad u) + m(x) u = f(x)",
        "Zero boundary values, constant diagonal conductivity K, cosine reaction m and sine forcing f.",
    )
    para(
        240,
        "The fast term is one third of cos(4096πx) over a unit interval. At j/N it equals one third whenever N divides 2,048. The discrete equations can be solved accurately even though the material sampled at the nodes is different.",
        stop=290,
    )
    x = read("crystal")
    data = [["x intervals", "Unknowns", "Probe", "Extrapolated", "True error*"]]
    for m in x["mesh"]:
        v = m.get("second_order_extrapolation")
        data.append(
            [
                str(m["intervals"][0]),
                f"{m['unknowns']:,}",
                f"{m['value']:.8f}",
                f"{v:.8f}" if v else "-",
                f"{m['error_vs_continuum']:.6f}",
            ]
        )
    table(312, [L, 231, 340, 454, 558], data, h=25.5)
    para(
        460,
        "* Absolute difference between the grid probe and the continuum interval center. The center itself has an error bound below 6.95e-11.",
        sz=9.4,
        lead=13,
        col=SOFT,
        stop=486,
    )
    section(515, "A numerical residual cannot detect the missing material")
    para(
        540,
        "The finest solve had a maximum absolute residual below 7.2e-11, yet its point value was off by 1.19%. Its extrapolate was within 1.3e-10 of the center computed for the aliased equation. A second-order trend alone would have been misleading.",
        stop=601,
    )
    para(
        633,
        "An adaptive spectral calculation kept only 43 modes, including very high spatial indices, and obtained 0.29345290304972. It bounded discretization, algebraic error and evaluation of the trigonometric basis separately. This is a constructed aliasing stress test. Other choices of grid or coefficient representation change the outcome.",
        col=SOFT,
        stop=719,
    )
    finish(
        [
            ("Continuum paper", "papers/04-spectral.md"),
            ("Input", "examples/crystal.json"),
            ("Four meshes", "results/crystal.json"),
            ("Adaptive spectral methods", "https://arxiv.org/abs/1201.5648"),
        ]
    )


def derivative():
    header(
        11,
        "04    /    Differentiation",
        "A new question can restore a hidden source",
        "The source has an even harmonic in x. Its contribution to a midpoint observation is exactly zero while the material preserves that symmetry.",
    )
    section(175, "The nominal and derivative programs")
    para(
        200,
        "Increasing the hidden source amplitude from 50 to 5,000 did not change the reading. The original witness passed a fresh check. Differentiating with respect to an odd material harmonic instead reactivated that source. The compiler retained 81 modes for the tangent equation.",
        stop=256,
    )
    table(
        274,
        [L, 336, 441, 558],
        [
            ["Observation", "Center", "Upper radius", "Modes"],
            ["Continuum probe", "0.29345290304972", "6.95e-11", "43"],
            ["Material derivative", "-0.00936513722869", "2.11e-11", "81"],
            ["Physical assumptions", "0.29345594503", "3.540e-4", "6"],
        ],
        h=26,
    )
    section(412, "Bound the entire unexplored spectrum")
    para(
        437,
        "A cosine multiplied by a sine shifts the index up or down, with a sign for negative frequencies. For a finite trial, the infinite residual has finite support. Its retained part measures algebraic error. Its omitted part bounds the effect of the unrepresented harmonics.",
        stop=492,
    )
    formula(
        507,
        "point error ≤ (sum over k of |r(k)| / d(k)) / (1 − beta/alpha)",
        "d is the diagonal, alpha a lower bound on it and beta the absolute sum of reaction harmonics.",
    )
    para(
        584,
        "The contraction requires beta below alpha. Add a small observation term for sine evaluation. For a derivative, bound the error propagated through the tangent source as well.",
        stop=624,
    )
    para(
        664,
        "The physical row assumes explicit drive, reaction, instrument and model bounds. It passes at tolerance 0.0004 and declines at 1e-10. No numerical refinement can eliminate a stipulated instrument or model uncertainty.",
        sz=10.5,
        col=SOFT,
        stop=722,
    )
    finish(
        [
            ("Tangent input", "examples/crystal-tangent.json"),
            ("Tangent proof", "results/tangent-proof.json"),
            ("Verifier", "tools/verify_spectral.py"),
            ("Hypotheses", "docs/verification.md"),
        ]
    )


def end():
    header(
        12,
        "Transfer    /    Reproduction",
        "Where reuse transfers, and where it fails",
        "Each experiment identifies an editable interface. Different physics call for different evidence that the interface is sufficient.",
    )
    section(170, "Time-limited waves")
    para(
        194,
        "On a 149 × 123 × 101 volume with a baffle, cone intersection reduced four 96-step impulse calculations from 710.79 million to 19.78 million stencil updates. The resulting port histories matched the full-grid impulses exactly in this run. The 4,096 nonlinear futures took 0.86 s after compilation. Six direct trajectory checks differed by at most 2.23e-16.",
        stop=260,
    )
    section(288, "Structures, fluid drag and contact")
    para(
        312,
        "The same small-system algebra handled 4,096 truss and 4,096 linear Stokes variations. Twelve independent factorizations in each case checked the readouts. A synthetic inverse experiment recovered drag 13.75. A compliant pad visited 50 contact sets over 241 frames. The current model is quasistatic and frictionless.",
        stop=377,
    )
    section(405, "Heating and electrical feedback")
    para(
        429,
        "At 0.32 A peak, a resistive feed model heated the slab by up to 0.840 K. The elastic foundation opened by up to 5.31 nm. Feeding the displacement back into resistance produced only a small change in reflection. These constitutive choices are illustrative.",
        stop=484,
    )
    para(
        507,
        "The separate unscreened dense heat case lost to the full sine transform, taking 4.63 s versus 2.65 s. Localization needed the whole box. Long time horizons, many editable ports and global geometry changes can likewise erase reuse gains.",
        sz=10.4,
        lead=14.4,
        col=SOFT,
        stop=552,
    )
    box(L, 579, R - L, 143, DARK)
    text(L + 14, 604, "Repeat the decision locally", 14.2, BOLD, WHITE)
    text(L + 14, 626, "From the engine checkout, with Python 3.11 or later", 10, REG, FADE)
    text(L + 14, 650, "python3 tools/audit_results.py", 10, FORMULA, ICE)
    text(
        L + 14,
        667,
        "python3 tools/verify_budget.py examples/bulk.json results/cooling.json",
        10,
        FORMULA,
        ICE,
        limit=R - L - 28,
    )
    text(
        L + 14,
        695,
        "Source revision  e86df3f     /     AGPL-3.0-or-later     /     Numerical research release",
        9.4,
        MID,
        WHITE,
        url=GH + "/tree/" + SHA,
    )
    finish(
        [
            ("Wave histories", "results/wave.json"),
            ("Coupled tests", "results/transfer.json"),
            ("Heat timings", "results/heat.json"),
            ("Run the experiments", "docs/reproduction.md"),
        ]
    )


def main(output=None):
    open_book(
        output or ROOT / "papers/LIGHTCONE.pdf",
        "How much of the world must we compute?",
        "LIGHTCONE 0.1.0 | tools/report.py",
        "TECHNICAL REPORTS     /     0.1.0",
        12,
        GH + "/blob/" + SHA + "/",
    )
    for draw in (
        cover,
        surface,
        replica,
        search,
        program,
        screen,
        ranking,
        cooling,
        budget,
        mesh,
        derivative,
        end,
    ):
        draw()
    finish_book(
        [
            "How much of the world",
            "16.09 s",
            "25.85693 GHz",
            "45 at A",
            "0.29345290304972",
            "AGPL-3.0-or-later",
        ]
    )


def finish_book(needles):
    c.save()
    doc = PdfReader(str(out))
    assert len(doc.pages) == PAGES
    recovered = "\n".join(p.extract_text() for p in doc.pages)
    for needle in needles:
        if needle not in recovered:
            bad.append(("missing text", needle))
    if "\ufffd" in recovered:
        bad.append(("replacement glyph",))
    for i, a in enumerate(positions):
        for b in positions[i + 1 :]:
            if b[0] != a[0]:
                break
            if min(a[3], b[3]) - max(a[1], b[1]) > 1 and min(a[4], b[4]) - max(a[2], b[2]) > 1:
                bad.append(("label overlap", a, b))
    print(
        "pages",
        PAGES,
        "characters",
        len(recovered),
        "bytes",
        out.stat().st_size,
        "links",
        sum(len(p.get("/Annots", [])) for p in doc.pages),
    )
    if bad:
        for issue in bad:
            print(issue)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
