"""Render the two physical masks and all 41 independent frequency comparisons."""

import numpy as np

from tools.figures import Polygon, amber, cyan, data, gray, navy, panel, save, text, white


def layers(ax, study):
    # Explode the two layers vertically so a reader can inspect both masks.
    def surface(x, y, h):
        return 229 + 12.4 * x + 7.6 * y, h - 5.35 * x + 8.72 * y

    def cell(i, j, z, c, edge):
        x, y = i - 10.5, j - 10.5
        ax.add_patch(
            Polygon(
                [surface(x + u, y + v, z) for u, v in [(0, 0), (1, 0), (1, 1), (0, 1)]],
                fc=c,
                ec=edge,
                lw=0.34,
            )
        )

    for i in (-10.5, 10.5):
        for j in (-10.5, 10.5):
            ax.plot(
                *zip(surface(i, j, 208), surface(i, j, 391)),
                color="#435c6e",
                lw=0.65,
                ls=(0, (4, 5)),
                zorder=0,
            )
    for key, h, c in (("boxes", 208, cyan), ("tiles", 391, amber)):
        for i, row in enumerate(study[key][::-1]):
            for j, s in enumerate(row):
                if s == "x":
                    cell(j, i, h, c, navy)
                elif key == "tiles" and i == 10 and j == 10:
                    cell(j, i, h, "#fffdf2", navy)
                else:
                    cell(
                        j,
                        i,
                        h,
                        "#132334" if key == "boxes" else (0.08, 0.12, 0.18, 0.64),
                        "#344753",
                    )
    text(ax, 43, 522, "Fixed metal", 13, amber, 720)
    text(ax, 43, 502, "Layout 1802", 11, gray)
    text(ax, 43, 82, "Edited substrate", 13, cyan, 720)
    text(ax, 43, 62, "96 columns", 11, gray)


def render():
    study = data("material")
    band = data("material-band")
    if not band["complete"] or len(band["rows"]) != 41 or study["chosen"] != band["strength"]:
        raise ValueError("require all 41 comparisons for the selected material")
    rows = sorted(band["rows"], key=lambda r: r["ghz"])
    x = np.array([r["ghz"] for r in rows])
    a, b = [np.array([r[k] for r in rows]) for k in ("original_db", "new_db")]
    assert (a > -10).sum() == 7 and (b > -10).sum() == 0
    fig, ax = panel(1180, 690, navy)
    text(ax, 43, 637, "A different dielectric under the same antenna", 29, white, 720)
    text(
        ax,
        44,
        599,
        "One material change brought seven failing samples below the reflection limit.",
        15,
        gray,
    )
    layers(ax, study)
    ax.plot([465, 465], [80, 540], color="#314452", lw=0.8)
    text(ax, 508, 520, "Reflection  /  dB", 14, white, 720)
    for x0, c, lbl in ((829, amber, "Original"), (967, cyan, "Edited")):
        ax.plot([x0, x0 + 26], [526, 526], lw=2, color=c)
        ax.scatter(x0 + 13, 526, color=c, s=19, zorder=2)
        text(ax, x0 + 36, 520, lbl, 13, c, 550)

    def X(u):
        return 554 + 56.5 * (u - 25)

    def Y(v):
        return 480 + 11.25 * v

    for v in range(0, -31, -5):
        if v == -10:
            ax.plot([X(25), X(35)], [Y(v)] * 2, c="#b4c3cd", lw=1.1, ls=(0, (5, 4)))
        else:
            ax.plot([X(25), X(35)], [Y(v)] * 2, c="#273746", lw=0.7)
        text(ax, 538, Y(v) - 5, str(v).replace("-", "−"), 11, gray, ha="right")
    for u in range(25, 36, 2):
        text(ax, X(u), 117, str(u), 11, gray, ha="center")
    text(ax, 834, 81, "Frequency  /  GHz", 12, gray, 550, ha="center")
    for series, c in ((a, amber), (b, cyan)):
        ax.plot(X(x), Y(series), color=c, lw=1.85, solid_capstyle="round")
        ax.scatter(X(x), Y(series), s=16, edgecolors=navy, color=c, lw=0.5, zorder=5)
    ax.scatter(
        X(x[a > -10]), Y(a[a > -10]), s=59, lw=1.2, edgecolors=amber, facecolors=navy, zorder=8
    )
    text(ax, 1109, Y(-10) + 10, "−10 dB limit", 11, "#c7d5df", 550, ha="right")
    text(ax, 705, 431, "7 above the limit", 13, amber, 720)
    ax.plot([691, 652, 629], [436, 436, 416], c=amber, lw=0.9)
    j = np.argmax(b)
    ax.scatter(X(x[j]), Y(b[j]), s=78, facecolors=navy, edgecolors=cyan, lw=1.4, zorder=7)
    ax.plot([X(x[j]), X(x[j]) + 35, 951], [Y(b[j]) + 9, 410, 410], color=cyan, lw=0.8)
    text(ax, 959, 405, "−12.41 dB", 12, cyan, 720)
    text(ax, 44, 28, "LIGHTCONE    /    Frequency-domain Maxwell simulation", 10, gray, 550)
    text(
        ax, 1120, 28, "41 samples at 0.25 GHz spacing. Lines connect samples.", 10, gray, ha="right"
    )
    save(fig, "dielectric")


if __name__ == "__main__":
    render()
