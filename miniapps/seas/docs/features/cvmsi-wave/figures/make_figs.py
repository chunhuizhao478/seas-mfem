"""Figures of docs/features/cvmsi-wave (order benchmark, wave driver, point source).

Run from this folder:  python3 make_figs.py            (all figures)
                       python3 make_figs.py 5 6 7      (only those)
Writes fig1_benchmark_workflow.png, fig2_cost_model.png, fig3_wave_driver_workflow.png,
fig4_wave_box.png, fig5_source_mechanism.png, fig6_nodal_load.png, fig7_brune.png.
Sketches and curves of formulas only: no run data.
"""
import sys


import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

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
    fig, ax = plt.subplots(figsize=(9.0, 3.6))
    ax.set_xlim(0, 9); ax.set_ylim(0, 3.6); ax.axis("off")
    box(ax, 0.2, 2.3, 2.6, 0.9, "--bench-mf step\nbox, absorbing walls\nGPU node and CPU node")
    box(ax, 0.2, 0.5, 2.6, 0.9, "--bench-mf periodic\nperiodic cube, plane S wave\nhost only")
    box(ax, 3.4, 2.3, 2.3, 0.9, "time per dof-step\n$\\tau(p)$", ORANGE)
    box(ax, 3.4, 0.5, 2.3, 0.9, "error per period\n$\\varepsilon(p, n_\\lambda)$", ORANGE)
    box(ax, 6.3, 1.4, 2.5, 0.9, "cost per cubic wavelength\nand period, per order\n(theory T4)")
    arrow(ax, 2.85, 2.75, 3.35, 2.75); arrow(ax, 2.85, 0.95, 3.35, 0.95)
    arrow(ax, 5.75, 2.75, 6.6, 2.35); arrow(ax, 5.75, 0.95, 6.6, 1.35)
    fig.savefig("fig1_benchmark_workflow.png", dpi=160, bbox_inches="tight")


def fig2():
    fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.4))
    ax = axs[0]
    x = np.linspace(0, 1, 200)
    ax.plot(x, 0.5 + 0.3 * np.sin(2 * np.pi * x), color=BLUE)
    n = 9
    xs = (np.arange(n) + 0.5) / n
    ax.plot(xs, 0.5 + 0.3 * np.sin(2 * np.pi * xs), "o", color=ORANGE, ms=5)
    ax.annotate("", xy=(1, 0.08), xytext=(0, 0.08), arrowprops=dict(arrowstyle="<->", color=GREY))
    ax.text(0.5, 0.0, "one wavelength $\\lambda$", ha="center", fontsize=9)
    ax.annotate("", xy=(xs[1], 0.95), xytext=(xs[0], 0.95), arrowprops=dict(arrowstyle="<->", color=GREY))
    ax.text(xs[0] + 0.5 / n, 1.0, "$\\Delta$", ha="center", fontsize=9)
    ax.set_title("nodes per wavelength $n_\\lambda = \\lambda / \\Delta$", fontsize=10)
    ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.08, 1.1); ax.axis("off")
    ax = axs[1]
    ax.set_xlim(0, 4.6); ax.set_ylim(0, 3.4); ax.axis("off")
    box(ax, 0.1, 2.2, 1.3, 0.8, "dofs\n$3\\,n_\\lambda^3$", BLUE)
    box(ax, 1.65, 2.2, 1.3, 0.8, "steps per period\n$S$", BLUE)
    box(ax, 3.2, 2.2, 1.3, 0.8, "time per\ndof-step $\\tau$", BLUE)
    ax.text(1.525, 2.6, "$\\times$", ha="center", va="center"); ax.text(3.075, 2.6, "$\\times$", ha="center", va="center")
    box(ax, 0.9, 0.5, 2.8, 0.8, "cost of one cubic wavelength\nfor one period", ORANGE)
    arrow(ax, 2.3, 2.15, 2.3, 1.35)
    ax.set_title("cost model (T4.3)", fontsize=10)
    fig.savefig("fig2_cost_model.png", dpi=160, bbox_inches="tight")


def fig3():
    fig, ax = plt.subplots(figsize=(9.0, 3.0))
    ax.set_xlim(0, 9); ax.set_ylim(0, 3.0); ax.axis("off")
    box(ax, 0.1, 1.9, 1.9, 0.8, "wave deck\n(no fault tables)")
    box(ax, 0.1, 0.3, 1.9, 0.8, "mesh: attributes for\nfree surface, absorbing")
    box(ax, 2.5, 1.9, 1.9, 0.8, "LoadWaveDeck\nrefuse, complete, check", ORANGE)
    box(ax, 2.5, 0.3, 1.9, 0.8, "material per element\nboundary lists", BLUE)
    box(ax, 4.9, 1.1, 1.8, 0.8, "NitscheWaveOperator\nfault = none", BLUE)
    box(ax, 7.1, 1.9, 1.8, 0.8, "step rule\n$\\Delta t$", BLUE)
    box(ax, 7.1, 0.3, 1.8, 0.8, "central-difference\nloop, log, dump", ORANGE)
    arrow(ax, 2.05, 2.3, 2.45, 2.3); arrow(ax, 2.05, 0.7, 2.45, 0.7)
    arrow(ax, 3.45, 1.85, 3.45, 1.15)
    arrow(ax, 4.45, 0.7, 5.0, 1.05); arrow(ax, 4.45, 2.3, 5.0, 1.95)
    arrow(ax, 6.75, 1.7, 7.05, 2.1); arrow(ax, 8.0, 1.85, 8.0, 1.15)
    fig.savefig("fig3_wave_driver_workflow.png", dpi=160, bbox_inches="tight")


def fig4():
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.set_xlim(0, 6.4); ax.set_ylim(0, 3.2); ax.axis("off")
    ax.plot([1.0, 5.4], [2.5, 2.5], color=BLUE, lw=2.2)
    ax.plot([1.0, 1.0, 5.4, 5.4], [2.5, 0.6, 0.6, 2.5], color=ORANGE, lw=2.2, ls="--")
    ax.text(3.2, 2.72, "free surface $\\Gamma_{\\mathrm{free}}$: traction $= 0$", ha="center",
            fontsize=9, color=BLUE)
    ax.text(3.2, 0.28, "absorbing walls $\\Gamma_{\\mathrm{abs}}$: traction "
            "$= -\\rho\\,(c_p v_n \\mathbf{n} + c_s \\mathbf{v}_t)$", ha="center", fontsize=9,
            color=ORANGE)
    ax.text(3.2, 1.6, "$\\Omega$: $\\rho\\,\\ddot{\\mathbf{u}} = \\nabla\\cdot\\sigma(\\mathbf{u})$",
            ha="center", fontsize=11)
    ax.annotate("", xy=(5.95, 1.4), xytext=(5.45, 1.4), arrowprops=dict(arrowstyle="-|>", color=GREY))
    ax.text(5.98, 1.36, "$\\mathbf{n}$", fontsize=10)
    ax.annotate("", xy=(4.9, 1.0), xytext=(4.2, 1.25), arrowprops=dict(arrowstyle="-|>", color=GREY))
    ax.text(3.2, 1.02, "wave leaves", fontsize=8, color=GREY)
    fig.savefig("fig4_wave_box.png", dpi=160, bbox_inches="tight")


def fig5():
    """Fault plane with strike, dip, rake; normal (T1.3) and slip (T1.4) of point-source.md.
    Drawn for strike 40, dip 60, rake 30 degrees.  Plot axes: east, north, up."""
    ph, de, la = np.radians([40.0, 60.0, 30.0])
    e_phi = np.array([np.cos(ph), np.sin(ph), 0.0])                                  # NED
    e_del = np.array([-np.cos(de) * np.sin(ph), np.cos(de) * np.cos(ph), np.sin(de)])
    n = np.array([-np.sin(de) * np.sin(ph), np.sin(de) * np.cos(ph), -np.cos(de)])
    s = np.cos(la) * e_phi - np.sin(la) * e_del
    enu = lambda v: np.array([v[1], v[0], -v[2]])
    fig = plt.figure(figsize=(6.0, 4.6))
    ax = fig.add_subplot(111, projection="3d")
    c = 0.5 * e_del
    P = np.array([enu(c + a * e_phi + b * e_del) for a, b in
                  [(-1, -0.5), (1, -0.5), (1, 0.5), (-1, 0.5), (-1, -0.5)]])
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    ax.add_collection3d(Poly3DCollection([P[:4]], fc=BLUE, alpha=0.18, ec=BLUE, lw=1.2))
    o = enu(c)

    def vec(v, col, lab, o0=o, k=0.8):
        w = k * enu(v)
        ax.quiver(*o0, *w, color=col, lw=1.8, arrow_length_ratio=0.15)
        ax.text(*(o0 + 1.12 * w), lab, color=col, fontsize=10)

    vec(e_phi, GREY, "strike $\\hat{\\mathbf{e}}_\\phi$")
    vec(e_del, GREY, "down dip $\\hat{\\mathbf{e}}_\\delta$", k=0.45)
    vec(n, ORANGE, "$\\hat{\\mathbf{n}}$")
    vec(s, BLUE, "slip $\\hat{\\mathbf{s}}$")
    o2 = np.array([-1.3, -1.0, -0.9])
    for v, lab in [((1, 0, 0), "E"), ((0, 1, 0), "N"), ((0, 0, 1), "up")]:
        ax.quiver(*o2, *(0.45 * np.array(v)), color="k", lw=1.0, arrow_length_ratio=0.2)
        ax.text(*(o2 + 0.55 * np.array(v)), lab, fontsize=9)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.set_zlim(-1.1, 0.9)
    ax.set_box_aspect((2.6, 2.6, 2.0)); ax.set_axis_off(); ax.view_init(elev=22, azim=-62)
    fig.text(0.5, 0.66, "strike $\\phi = 40°$, dip $\\delta = 60°$, rake $\\lambda = 30°$", ha="center", fontsize=10)
    from matplotlib.transforms import Bbox
    fig.savefig("fig5_source_mechanism.png", dpi=160, bbox_inches=Bbox([[0.9, 0.9], [5.4, 3.3]]))


def fig6():
    """Nodal forces b_a = M grad(phi_a) (T5.1) on one triangle, linear shape functions,
    M_12 = M_21 = 1.  Two-dimensional sketch of the three-dimensional load."""
    X = np.array([[0.0, 0.0], [2.4, 0.3], [0.9, 2.0]])
    M = np.array([[0.0, 1.0], [1.0, 0.0]])
    A = np.hstack([np.ones((3, 1)), X])            # phi_a = c0 + g . x ; rows of inv(A).T
    G = np.linalg.inv(A)[1:, :].T                  # G[a] = grad phi_a
    b = G @ M.T
    assert np.allclose(b.sum(0), 0.0) and np.allclose(b.T @ X, M)   # (T6.2), (T6.3)
    xs = X.mean(0) + np.array([0.1, -0.1])
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.fill(X[:, 0], X[:, 1], fc="#eef2f8", ec=GREY, lw=1.4)
    ax.plot(*xs, marker="*", ms=14, color=BLUE)
    ax.text(xs[0] + 0.12, xs[1] - 0.22, "$\\mathbf{x}_s$", color=BLUE, fontsize=11)
    d = 0.5
    for o, v in [((0, d / 2), (d, 0)), ((0, -d / 2), (-d, 0)), ((d / 2, 0), (0, d)), ((-d / 2, 0), (0, -d))]:
        ax.annotate("", xy=(xs[0] + o[0] + v[0] / 2, xs[1] + o[1] + v[1] / 2),
                    xytext=(xs[0] + o[0] - v[0] / 2, xs[1] + o[1] - v[1] / 2),
                    arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.3))
    for a in range(3):
        ax.plot(*X[a], "o", color="k", ms=5)
        ax.annotate("", xy=X[a] + 1.1 * b[a], xytext=X[a],
                    arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=2.0))
        ax.text(*(X[a] + 1.1 * b[a] + np.array([0.05, 0.05])), "$\\mathbf{b}_%d$" % (a + 1),
                color=ORANGE, fontsize=11)
    ax.text(-0.8, 3.25, "blue: the double couple $M_{12} = M_{21}$ at the source\n"
            "orange: nodal forces $\\mathbf{b}_a = \\mathbf{M}\\,\\nabla\\psi_a(\\mathbf{x}_s)$; "
            "their sum is zero,\ntheir first moment is $\\mathbf{M}$", fontsize=8.5, va="top")
    ax.set_aspect("equal"); ax.set_xlim(-0.9, 3.6); ax.set_ylim(-0.8, 3.3); ax.axis("off")
    fig.savefig("fig6_nodal_load.png", dpi=160, bbox_inches="tight")


def fig7():
    """Brune time function (T3.2), (T3.3) and its spectrum (T3.4), in units of the corner
    frequency."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 2.9))
    x = np.linspace(0.0, 10.0, 400)                # omega_c tau
    a1.plot(x, x * np.exp(-x), color=ORANGE, lw=1.8, label="rate $\\dot s/\\omega_c$ (T3.2)")
    a1.plot(x, 1.0 - (1.0 + x) * np.exp(-x), color=BLUE, lw=1.8, label="$s$ (T3.3)")
    a1.axvline(1.0, color=GREY, lw=0.8, ls=":")
    a1.set_xlabel("$\\omega_c\\,\\tau$"); a1.legend(fontsize=8, loc="center right")
    a1.set_title("time function", fontsize=9)
    f = np.logspace(-2, 2, 300)                    # f / f_c
    a2.loglog(f, 1.0 / (1.0 + f * f), color=BLUE, lw=1.8)
    a2.axvline(1.0, color=GREY, lw=0.8, ls=":")
    a2.set_xlabel("$f/f_c$"); a2.set_ylabel("moment-rate spectrum / $M_0$")
    a2.set_title("spectrum (T3.4)", fontsize=9)
    for a in (a1, a2):
        a.grid(alpha=0.3); a.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig("fig7_brune.png", dpi=160, bbox_inches="tight")


if __name__ == "__main__":
    figs = {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6, "7": fig7}
    for k in (sys.argv[1:] or sorted(figs)):
        figs[k]()
