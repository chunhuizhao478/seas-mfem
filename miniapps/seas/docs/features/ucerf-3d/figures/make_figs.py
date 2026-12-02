"""Figures of docs/features/ucerf-3d/qd-stage-solve.md.

Run from this folder:  python3 make_figs.py
Writes fig1_stage_workflow.png, fig2_two_level.png, fig3_projection.png.
Sketches only: no data.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon

BLUE = "#1f4e9c"
ORANGE = "#b04a00"
GREY = "#555555"


def box(ax, x, y, w, h, text, color=BLUE, fs=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02",
                                fc="white", ec=color, lw=1.4))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


def arrow(ax, x0, y0, x1, y1, color=GREY):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=12, color=color, lw=1.2))


def fig1():
    fig, ax = plt.subplots(figsize=(9.0, 4.2))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    ax.axis("off")
    # one stage, left to right
    w, h, y = 1.75, 0.95, 3.2
    xs = [0.1, 2.1, 4.1, 6.1, 8.1]
    labels = ["stage state\nslip $s$, state $\\psi$",
              "right-hand side\n$b = B\\,s + D\\,g(t)$",
              "volume solve\n$K u = b$  (PCG)",
              "fault traction\n$T = C_u u + C_\\delta s$",
              "friction solve\n$V$, then $\\dot\\psi$"]
    for i, (x, t) in enumerate(zip(xs, labels)):
        box(ax, x, y, w, h, t, color=ORANGE if i == 2 else BLUE)
        if i:
            arrow(ax, xs[i - 1] + w, y + h / 2, x, y + h / 2)
    ax.text(5.0, 4.55, "one Runge-Kutta stage (DP5: 6 new stages per step, FSAL)",
            ha="center", fontsize=10, color=GREY)
    # back arrow: stage derivative to the integrator
    arrow(ax, 8.1 + w / 2, y, 8.1 + w / 2, 2.25)
    box(ax, 6.6, 1.3, 3.2, 0.95, "PETSc TS (DP5): next stage,\nor accept / reject the step")
    arrow(ax, 6.6, 1.78, 1.0, 1.78)
    arrow(ax, 1.0, 1.78, 1.0, y)
    ax.text(3.8, 1.9, "$\\dot s = V,\\ \\dot\\psi$  go back to the integrator", fontsize=9,
            color=GREY, ha="center")
    # after an accepted step
    box(ax, 6.6, 0.05, 3.2, 0.9, "after an accepted step:\nPcgAfterStep_  (log + next tol)",
        color=ORANGE)
    arrow(ax, 8.2, 1.3, 8.2, 0.95)
    arrow(ax, 6.6, 0.5, 5.0, 0.5, color=ORANGE)
    arrow(ax, 5.0, 0.5, 5.0, y, color=ORANGE)
    ax.text(4.2, 0.2, "sets rel_tol of the next\nstep's solves", fontsize=8,
            color=ORANGE, ha="center")
    fig.tight_layout()
    fig.savefig("fig1_stage_workflow.png", dpi=200)
    plt.close(fig)


def fig2():
    fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.8),
                            gridspec_kw={"width_ratios": [1.0, 1.15]})
    # left: DG nodes vs continuous vertices on 4 triangles (2D picture of the tets)
    ax = axs[0]
    ax.set_aspect("equal")
    ax.axis("off")
    V = {0: (0, 0), 1: (2, 0), 2: (4, 0), 3: (1, 1.7), 4: (3, 1.7)}
    tris = [(0, 1, 3), (1, 4, 3), (1, 2, 4)]
    for t in tris:
        pts = [V[i] for i in t]
        ax.add_patch(Polygon(pts, closed=True, fc="#eef3fb", ec=GREY, lw=1))
        cx = sum(p[0] for p in pts) / 3
        cy = sum(p[1] for p in pts) / 3
        for p in pts:  # DG nodes: own copy per element, drawn pulled in
            q = (p[0] + 0.22 * (cx - p[0]), p[1] + 0.22 * (cy - p[1]))
            ax.plot(*q, "o", ms=5, color=ORANGE)
    for p in V.values():
        ax.plot(*p, "s", ms=8, mfc="none", mec=BLUE, mew=1.6)
    ax.plot([], [], "o", color=ORANGE, label="DG p = 1 nodes (own copy per element)")
    ax.plot([], [], "s", mfc="none", mec=BLUE, label="continuous p = 1 vertices")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), fontsize=8, frameon=False)
    ax.set_title("2D picture of the two spaces\n(on tets: 4 DG nodes per element)", fontsize=9)
    ax.set_xlim(-0.3, 4.3)
    ax.set_ylim(-0.6, 2.0)
    # right: the three-step cycle
    ax = axs[1]
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    box(ax, 0.3, 3.4, 2.6, 1.0, "1. smoother on $K$\n$x = S\\,b$")
    box(ax, 3.2, 0.6, 3.6, 1.3, "2. coarse correction\n$x \\leftarrow x + P\\,C\\,P^T (b - Kx)$\n$C$ = 1 AMG V-cycle on $K_c$",
        color=ORANGE, fs=8)
    box(ax, 7.1, 3.4, 2.6, 1.0, "3. smoother again\n$x \\leftarrow x + S\\,(b - Kx)$")
    arrow(ax, 1.6, 3.4, 4.0, 1.8)
    arrow(ax, 6.0, 1.8, 8.4, 3.4)
    ax.text(5.0, 4.6, "DG space, size $n$", ha="center", fontsize=9, color=BLUE)
    ax.text(5.0, 0.1, "continuous p = 1 space, size $n_c \\approx n/21$", ha="center",
            fontsize=9, color=ORANGE)
    ax.set_title("aux_h1: one application of $M^{-1}$", fontsize=9)
    fig.tight_layout()
    fig.savefig("fig2_two_level.png", dpi=200)
    plt.close(fig)


def fig3():
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    ax.set_aspect("equal")
    ax.axis("off")
    # the plane span(W) drawn as a parallelogram
    ax.add_patch(Polygon([(0, 0), (5, 0), (6.2, 1.2), (1.2, 1.2)], closed=True,
                         fc="#eef3fb", ec=GREY, lw=1))
    ax.text(5.3, 0.25, "span$\\{w_1,\\dots,w_m\\}$", fontsize=9, color=GREY)
    o = (1.0, 0.4)
    xs = (3.6, 3.1)
    x0 = (3.6, 0.75)
    arrow(ax, *o, *xs, color=BLUE)
    arrow(ax, *o, *x0, color=ORANGE)
    ax.plot([x0[0], xs[0]], [x0[1], xs[1]], "--", color=GREY)
    ax.text(xs[0] + 0.1, xs[1], "$u^*$ (the answer)", fontsize=9, color=BLUE)
    ax.text(x0[0] + 0.1, x0[1] - 0.35, "$x_0 = \\sum_i (w_i\\cdot b)\\,w_i$", fontsize=9,
            color=ORANGE)
    ax.text(xs[0] + 0.1, 1.9, "$e = u^* - x_0$\n$K$-orthogonal to the span:\nPCG solves only for $e$",
            fontsize=8, color=GREY)
    ax.set_xlim(0, 7.5)
    ax.set_ylim(-0.3, 3.6)
    fig.tight_layout()
    fig.savefig("fig3_projection.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
