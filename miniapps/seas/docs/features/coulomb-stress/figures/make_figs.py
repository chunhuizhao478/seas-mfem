"""Figures of docs/features/coulomb-stress (part c1-inputs).

Run from this folder:  python3 make_figs.py
Writes fig1_c1_workflow.png, fig2_fault_frame.png, fig3_receiver_match.png.
Sketches only: no data.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon

BLUE = "#1f4e9c"
ORANGE = "#b04a00"
GREEN = "#2d7d32"
GREY = "#555555"


def box(ax, x, y, w, h, text, color=BLUE, fs=8.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02",
                                fc="white", ec=color, lw=1.4))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


def arrow(ax, x0, y0, x1, y1, color=GREY, text=None):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=12, color=color, lw=1.2))
    if text:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2 + 0.03, text, ha="center", fontsize=7.5, color=color)


def fig1():
    fig, ax = plt.subplots(figsize=(9.5, 4.4))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    # inputs
    box(ax, 0.01, 0.78, 0.2, 0.14, "ComCat event\n(origin, tensors,\nfinite fault)")
    box(ax, 0.01, 0.50, 0.2, 0.14, "FFM .param / .fsp\n(subfault rows)")
    box(ax, 0.01, 0.22, 0.2, 0.14, "CFM 7.0 .ts\n(NAD27 UTM 11N)")
    box(ax, 0.01, 0.02, 0.2, 0.12, "UCERF3 sections\n(.xml / .geojson)")
    # source side
    box(ax, 0.30, 0.74, 0.24, 0.2, "FFM?\nyes: rectangles per subfault (T2)\nno: one rectangle per\nnodal plane, WC94 size (T3)", ORANGE)
    box(ax, 0.62, 0.74, 0.17, 0.2, "SourceModel\ncorners, slip D,\nrake, rigidity", ORANGE)
    box(ax, 0.83, 0.74, 0.16, 0.2, "gates: moment,\nimplied rigidity,\njump test (T6)", GREEN)
    # receiver side
    box(ax, 0.30, 0.20, 0.24, 0.16, "datum NAD27 -> WGS84 (T5)\none patch per triangle", BLUE)
    box(ax, 0.62, 0.12, 0.17, 0.3, "ReceiverSet\ncentroid, normal n,\nslip dir. s (rake from\nnearest section, T4)", BLUE)
    box(ax, 0.83, 0.20, 0.16, 0.16, "select: distance\n<= R, slip rate\n>= 1 mm/yr", GREEN)
    arrow(ax, 0.21, 0.85, 0.30, 0.85); arrow(ax, 0.21, 0.57, 0.30, 0.80)
    arrow(ax, 0.54, 0.84, 0.62, 0.84); arrow(ax, 0.79, 0.84, 0.83, 0.84)
    arrow(ax, 0.21, 0.29, 0.30, 0.28); arrow(ax, 0.54, 0.28, 0.62, 0.28)
    arrow(ax, 0.21, 0.08, 0.62, 0.18)
    arrow(ax, 0.79, 0.28, 0.83, 0.28)
    arrow(ax, 0.70, 0.74, 0.88, 0.36, GREY, "source points")
    ax.text(0.5, 0.52, "outputs to C2: SourceModel triangles + selected ReceiverSet", ha="center", fontsize=9, color=GREY)
    fig.savefig("fig1_c1_workflow.png", dpi=160, bbox_inches="tight"); plt.close(fig)


def fig2():
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    ax.set_aspect("equal"); ax.axis("off")
    # oblique view of a dipping rectangle: strike to the right, down-dip into the page and down
    P1 = (0.0, 2.0); P2 = (4.0, 2.0); P4 = (0.9, 0.0); P3 = (4.9, 0.0)
    ax.add_patch(Polygon([P1, P2, P3, P4], closed=True, fc="#dfe7f5", ec=BLUE, lw=1.4))
    ax.plot([P1[0], P3[0]], [P1[1], P3[1]], "--", color=BLUE, lw=1)
    for nm, p, off in (("P1", P1, (-0.35, 0.05)), ("P2", P2, (0.08, 0.05)), ("P3", P3, (0.08, -0.2)), ("P4", P4, (-0.35, -0.2))):
        ax.text(p[0] + off[0], p[1] + off[1], nm, fontsize=10)
    ax.text(2.9, 1.35, "T1", color=BLUE, fontsize=10); ax.text(1.6, 0.55, "T2", color=BLUE, fontsize=10)
    c0 = (2.0, 2.0)
    ax.plot(*c0, "ko", ms=4); ax.text(1.6, 2.2, "$c_0$ (top centre)", fontsize=9)
    def vec(o, d, lab, col):
        ax.add_patch(FancyArrowPatch(o, (o[0] + d[0], o[1] + d[1]), arrowstyle="-|>", mutation_scale=13, color=col, lw=1.6))
        ax.text(o[0] + d[0] * 1.08, o[1] + d[1] * 1.08, lab, color=col, fontsize=11)
    o = (2.45, 1.0)
    vec(o, (1.1, 0.0), "$a$ strike", ORANGE)
    vec(o, (0.45, -0.9), "$d$ down dip", ORANGE)
    vec(o, (-0.5, 0.65), "", GREEN)
    ax.text(0.55, 1.55, "$n$ (into\nhanging wall)", color=GREEN, fontsize=10)
    vec((4.5, 1.6), (0.7, 0.35), "$s$ slip", "k")
    ax.text(-0.2, -0.75, "z up; strike $\\phi$ from north, dip $\\delta$ to the right of strike;\n"
            "$s=\\cos\\lambda\\,a-\\sin\\lambda\\,d$: hanging wall relative to footwall", fontsize=8.5, color=GREY)
    ax.set_xlim(-0.6, 6.0); ax.set_ylim(-1.0, 3.2)
    fig.savefig("fig2_fault_frame.png", dpi=160, bbox_inches="tight"); plt.close(fig)


def fig3():
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    ax.set_aspect("equal"); ax.axis("off")
    # cross-section normal to strike: section trace at top, swept down dip without a lower limit
    ax.plot([-1, 6], [0, 0], color=GREY, lw=1); ax.text(5.2, 0.1, "surface", fontsize=8, color=GREY)
    ax.plot([0.5, 3.0], [0, -2.5], color=BLUE, lw=2.2); ax.text(1.9, -1.0, "section: UpDepth to LowDepth", color=BLUE, fontsize=8.5)
    ax.plot([3.0, 4.0], [-2.5, -3.5], ":", color=BLUE, lw=2); ax.text(3.6, -3.1, "swept on, no lower limit", color=BLUE, fontsize=8)
    pts = [(1.5, -1.6, True), (3.4, -3.3, True), (4.6, -1.0, False)]
    for x, y, ok in pts:
        ax.plot(x, y, "o", color=GREEN if ok else ORANGE, ms=6)
    ax.annotate("", xy=(1.95, -1.45), xytext=(1.5, -1.6), arrowprops=dict(arrowstyle="-", color=GREEN))
    ax.text(0.3, -2.3, "CFM triangle centroid:\nnearest surface within 5 km\n-> takes rake, dip dir., slip rate", fontsize=8, color=GREEN)
    ax.text(4.75, -0.9, "beyond 5 km:\nrake = nan,\nflagged", fontsize=8, color=ORANGE)
    ax.set_xlim(-1, 6.2); ax.set_ylim(-3.8, 0.4)
    fig.savefig("fig3_receiver_match.png", dpi=160, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    fig1(); fig2(); fig3()
