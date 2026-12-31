"""Render quantitative figures from solution arrays, without a browser."""

import base64
import json
import os
from pathlib import Path

root = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPL_IGNORE_SYSTEM_FONTS", "1")
os.environ.setdefault("MPLCONFIGDIR", str(root / "work/matplotlib"))
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse, Polygon

OUT = root / "docs"
WORK = root / "work/illustrations"
WORK.mkdir(parents=True, exist_ok=True)
navy = "#0a1018"
white = "#eaf2f6"
gray = "#9eafbd"
cyan = "#72d9ee"
amber = "#f6b16b"
ink = "#132737"
teal = "#006e84"
rust = "#ae4926"
label = "#536777"
rule = "#d5dfe4"
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42, "axes.unicode_minus": False})
for w in (400, 550, 720):
    f = TTFont(root / "lightcone/web/PublicSans.ttf")
    instantiateVariableFont(f, {"wght": w}, inplace=True)
    # Preserve the original edition's OpenType head timestamps (seconds
    # from 1904). Otherwise rebuilding the static faces changes the PDF
    # content hashes even with identical glyphs and layout.
    f.recalcTimestamp = False
    f["head"].modified = {400: 3881465204, 550: 3881465216, 720: 3881465229}[w]
    f.save(WORK / f"text{w}.ttf")
    font_manager.fontManager.addfont(WORK / f"text{w}.ttf")


def fp(size, weight=400):
    return font_manager.FontProperties(fname=WORK / f"text{weight}.ttf", size=size)


def text(ax, x, y, t, size=12, color=white, weight=400, **options):
    return ax.text(x, y, t, fontproperties=fp(size, weight), color=color, **options)


def data(name):
    return json.loads((root / "results" / (name + ".json")).read_text())


def panel(w, h, base):
    fig = plt.figure(figsize=(w / 100, h / 100), dpi=100, facecolor=base)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set(xlim=(0, w), ylim=(0, h), aspect="equal")
    ax.axis("off")
    return fig, ax


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=160, facecolor=fig.get_facecolor())
    fig.savefig(WORK / (name + ".png"), dpi=80, facecolor=fig.get_facecolor())
    plt.close(fig)


def mark(ax, x, y, c):
    for sign in (1, -1):
        ax.add_patch(Ellipse((x, y + sign * 13), 27, 7.5, ec=c, fc="none", lw=1.2))
        ax.plot([x - 13.5, x + 13.5], [y + sign * 13, y - sign * 13], color=c, lw=1.1)
    ax.plot([x - 16, x + 16], [y, y], lw=1, color=cyan)
    ax.scatter([x], [y], s=8, color=c)


def diagram(ax, cx, cy, scale, field, rows, angle=31, tilt=33):
    a = np.radians(angle)
    b = np.radians(tilt)
    ca, sa, ct, st = np.cos(a), np.sin(a), np.cos(b), np.sin(b)

    def pr(x, y, z):
        return (cx + scale * (ca * x + sa * y), cy + scale * ((-sa * x + ca * y) * st + ct * z))

    def polygon(pts, color, edge=None, width=0.5, zorder=1):
        ax.add_patch(
            Polygon(
                [pr(*p) for p in pts],
                closed=True,
                facecolor=color,
                edgecolor=edge,
                linewidth=width,
                zorder=zorder,
            )
        )

    def quad(x, y, z, D):
        return [(x, y, z), (x + D, y, z), (x + D, y + D, z), (x, y + D, z)]

    top = 25 / 6
    # A finite physical background grid in the same camera.
    for v in np.arange(-54, 55, 6):
        for swap in (0, 1):
            points = [pr(*(p if swap else p[::-1]), -top - 2) for p in [(v, -51), (v, 51)]]
            ax.plot(*zip(*points), lw=0.48, color="#1b2b37", zorder=0.1)
    for i in (0, 1):
        j = i + 1
        for low, high, col in (
            (-top - 0.35, -top, "#bb8144"),
            (-top, top, ["#334651", "#223543"][i]),
        ):
            u = quad(-31.5, -31.5, low, 63)
            v = quad(-31.5, -31.5, high, 63)
            polygon([u[i], u[j], v[j], v[i]], col, "#536476")
        for z in np.arange(-top + 0.2, top, 0.58):
            p = quad(-31.5, -31.5, z, 63)
            ax.plot(*zip(pr(*p[i]), pr(*p[j])), lw=0.38, color="#73848d", alpha=0.35, zorder=1)
    polygon(quad(-31.5, -31.5, top, 63), "#1e3040", "#5d7384", 0.85)
    for i in np.arange(-31.5, 32, 3):
        for swap in (0, 1):
            pts = [pr(*(p if swap else p[::-1]), top) for p in [(i, -31.5), (i, 31.5)]]
            ax.plot(*zip(*pts), lw=0.48, color="#354957", zorder=1.2)
    for iy, row in enumerate(rows):
        for ix, ch in enumerate(row):
            if ch != "x":
                continue
            x, y = 3 * ix - 31.5, 28.5 - 3 * iy
            polygon(quad(x, y, top, 3), "#784225", "#70422b", 0.32, 1.4)
            shade = 0.5 + 0.5 * np.sin(0.13 * x + 0.16 * y)
            copper = (0.82 + 0.16 * shade, 0.5 + 0.21 * shade, 0.235 + 0.14 * shade)
            polygon(quad(x, y, top + 0.26, 3), copper, "#dc9d64", 0.38, 1.5)
            pts = quad(x, y, top + 0.26, 3)
            ax.plot(
                *zip(*(pr(*pts[j]) for j in [0, 3, 2])),
                lw=0.64,
                color="#ffe6b8",
                alpha=0.7,
                zorder=1.55,
            )
    polygon(
        [
            (-1.5, -0.5, top + 0.25),
            (1.5, -0.5, top + 0.25),
            (1.5, 0.5, top + 0.25),
            (-1.5, 0.5, top + 0.25),
        ],
        "#fff2c9",
        white,
        0.8,
        1.6,
    )
    # Field lines are three-dimensional integral curves from the Yee solution.
    paths = []
    colors = []
    arrows = []
    for pts in field["lines"]:
        q = np.array([pr(*p) for p in pts])
        alpha = np.clip(len(pts) / 24, 0.32, 0.93)
        paths.append(q)
        colors.append((0.39, 0.83, 0.96, alpha))
        if len(q) > 11:
            k = len(q) // 2
            d = q[k + 1] - q[k]
            if np.linalg.norm(d) > 2:
                d /= np.linalg.norm(d)
                tip = q[k] + 2.4 * d
                n = np.array([-d[1], d[0]]) * 1.9
                arrows.append([q[k] - 2.4 * d + n, tip, q[k] - 2.4 * d - n])
    ax.add_collection(LineCollection(paths, colors="#3bcdf421", linewidths=2.4, zorder=1.7))
    ax.add_collection(LineCollection(paths, colors=colors, linewidths=0.75, zorder=1.8))
    ax.add_collection(LineCollection(arrows, colors="#afefff", linewidths=0.78, zorder=1.9))


def field_plate(fields):
    fig, ax = panel(1440, 810, navy)
    # Keep the grid inside the figure window without clipping the top of a field line.
    picture = fig.add_axes((0.015, 0.095, 0.635, 0.775), facecolor="none")
    picture.set(xlim=(0, 915), ylim=(0, 628), aspect="equal")
    picture.axis("off")
    layout = data("discovery")["tiles"]
    diagram(picture, 460, 251, 8.49, fields["challenger-30"], layout)
    mark(ax, 64, 753, white)
    text(ax, 94, 746, "L I G H T C O N E", 15, white, 720)
    text(ax, 1384, 746, "FIELD STUDY    /    SUBSTRATE ANTENNA", 11, gray, 550, ha="right")
    ax.plot([48, 1392], [710, 710], lw=0.7, color="#31414c")
    text(ax, 48, 668, "Electric field at 30 GHz", 21, white, 550)
    text(ax, 48, 642, "Excitation phase aligned to the feed", 12, gray)
    ax.plot([946, 946], [110, 672], lw=0.8, color="#31414c")
    text(ax, 980, 655, "The design question", 14, gray, 550)
    text(ax, 980, 598, "Can one layout match", 26, white, 550)
    text(ax, 980, 556, "five frequencies?", 26, white, 550)
    for y, key, val in [
        (489, "3D electrical unknowns", "3,664,100"),
        (444, "Independent top edges", "2,016"),
        (399, "Editable edges in this family", "186"),
    ]:
        text(ax, 980, y, key, 13, gray)
        text(ax, 1388, y, val, 15, white, 550, ha="right")
    ax.plot([980, 1390], [371, 371], lw=0.8, color="#31414c")
    text(ax, 980, 338, "Reflection at the feed", 14, white, 550)
    text(ax, 1386, 338, "dB", 12, gray, ha="right")
    rows = data("spectrum")["rows"]
    for db in [-10, -20, -30, -40]:
        y = 352 + db * 5
        text(ax, 1015, y, str(db), 10, gray, ha="right", va="center")
        ax.plot([1030, 1384], [y, y], color="#2a3944", lw=0.7)
    for g in [25, 27.5, 30, 32.5, 35]:
        x = 1030 + (g - 25) * 35.4
        text(ax, x, 127, f"{g:g}", 10, gray, ha="center")
    for key, col in [("original", "#9da9b8"), ("challenger", cyan)]:
        pts = [[1030 + (v["ghz"] - 25) * 35.4, 352 + 5 * v[key]["reflection_db"]] for v in rows]
        ax.plot(*zip(*pts), color=col, lw=1.7, marker=".", ms=3.2)
    text(ax, 1385, 99, "GHz", 10, gray, ha="right")
    for x, c, t in [(985, "#9da9b8", "Published"), (1140, cyan, "Layout 1046")]:
        ax.plot([x, x + 20], [105, 105], lw=2, color=c)
        text(ax, x + 28, 100, t, 11, gray)
    ax.plot([48, 1392], [77, 77], lw=0.7, color="#31414c")
    text(ax, 48, 39, "Computed on an Apple M4", 12, white, 550)
    text(ax, 346, 39, "1.12 GB peak process footprint", 12, gray)
    text(ax, 734, 39, "10.5 mm board", 12, gray)
    text(ax, 1388, 39, "41 simulated frequencies   /   0.25 GHz spacing", 12, gray, ha="right")
    save(fig, "field")


def screening():
    fig, ax = panel(1280, 686, "#f8faf9")
    miss = data("missed-peak")
    text(ax, 55, 621, "The peak five samples missed", 27, ink, 720)
    text(
        ax,
        55,
        585,
        "Layout 1802 passed all five design frequencies. The 41-point sweep found a mismatch at 25.75 GHz.",
        14,
        label,
    )

    def x(f):
        return 123 + 106 * (f - 25)

    values = miss["spectrum"]
    a = min(-20, int(min(v[1] for v in values) // 5) * 5)

    # Accommodate very deep nulls without clipping.
    def y(d):
        return 530 + (381 / -a) * d

    ax.fill_between([x(25), x(35)], y(-10), y(0), color="#faece3")
    for db in range(0, a - 1, -5):
        ax.plot(
            [x(25), x(35)],
            [y(db)] * 2,
            color=rust if db == -10 else rule,
            lw=0.8,
            ls="--" if db == -10 else "-",
        )
        text(ax, 100, y(db), str(db), 12, label, ha="right", va="center")
    for f in [25, 27.5, 30, 32.5, 35]:
        text(ax, x(f), 119, f"{f:g}", 12, label, ha="center")
    text(ax, 59, 550, "dB", 11, label)
    text(ax, x(35), 91, "Frequency (GHz)", 12, label, ha="right")
    pts = [(x(f), y(v)) for f, v, _ in values]
    ax.plot(*zip(*pts), lw=2.2, color=teal, marker="o", ms=4.6, zorder=4)
    ax.scatter(*zip(*pts[::10]), s=104, color="white", edgecolor=ink, lw=1.8, zorder=6)
    hx, hy = x(miss["ghz"]), y(miss["worst_db"])
    ax.scatter([hx], [hy], s=114, color=rust, edgecolor="white", lw=1.5, zorder=7)
    ax.plot([hx + 6, hx + 72, hx + 107], [hy + 4, hy + 27, hy + 27], color=rust, lw=1.1)
    text(ax, hx + 118, hy + 21, "-6.01 dB at 25.75 GHz", 14, rust, 720)
    text(ax, 1167, y(-10) + 12, "-10 dB screen", 11, rust, ha="right")
    text(ax, 55, 43, "29 of 2,395 five-point passes failed on the denser grid.", 14, ink, 550)
    text(ax, 1195, 43, "Circles mark the five design frequencies.", 12, label, ha="right")
    save(fig, "screening")


def slices(fields):
    fig, ax = panel(1300, 738, "#f8faf9")
    text(ax, 54, 679, "A field is more than its port voltage", 25, ink, 720)
    text(
        ax,
        54,
        647,
        "Electric-field magnitude on the center plane at 30 GHz, scaled to a 1 A peak feed.",
        14,
        label,
    )
    colors = [
        "#060c17",
        "#132845",
        "#284e88",
        "#2f97c4",
        "#50cfc7",
        "#f2d78e",
        "#f58d48",
        "#fff3e2",
    ]
    lut = LinearSegmentedColormap.from_list("lc", colors)
    for i, key in enumerate(["original-30", "challenger-30"]):
        f = fields[key]
        mag = np.frombuffer(base64.b64decode(f["log_V_per_m"]), np.uint8).reshape(f["shape"])
        x = 80 + i * 614
        text(ax, x, 600, ("Published" if i == 0 else "Layout 1046"), 16, ink, 550)
        a = fig.add_axes([x / 1300, 123 / 738, 548 / 1300, 457 / 738])
        a.imshow(
            mag[:, 36, :].T * 7.0 / 255,
            origin="lower",
            extent=[-36.5 / 6, 36.5 / 6, -24.5 / 6, 36.5 / 6],
            vmin=1,
            vmax=6,
            cmap=lut,
            aspect="auto",
            interpolation="bilinear",
        )
        a.set_facecolor(navy)
        a.set_yticks([-4, -2, 0, 2, 4, 6])
        a.set_xticks([-6, -3, 0, 3, 6])
        a.tick_params(colors=label, length=0, pad=5, labelsize=10)
        a.set_xlabel("x (mm)", fontsize=10, color=label)
        a.set_ylabel("z (mm)", fontsize=10, color=label, labelpad=3)
        for sp in a.spines.values():
            sp.set_visible(False)
    a = fig.add_axes([0.22, 0.045, 0.55, 0.018])
    a.imshow(np.arange(256).reshape((1, -1)), extent=(1, 6, 0, 1), aspect="auto", cmap=lut)
    a.set_yticks([])
    a.set_xticks(range(1, 7), ["10", "100", "1k", "10k", "100k", "1M"])
    a.tick_params(colors=label, length=0, pad=4, labelsize=10)
    for sp in a.spines.values():
        sp.set_visible(False)
    text(ax, 1024, 31, "V/m", 11, label)
    save(fig, "slices")


if __name__ == "__main__":
    fields = json.loads(
        (root / "lightcone/web/fields.js").read_text().split("=", 1)[1].strip()[:-1]
    )
    field_plate(fields)
    screening()
    slices(fields)
