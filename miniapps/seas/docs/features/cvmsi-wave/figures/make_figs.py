"""Figures of docs/features/cvmsi-wave (order benchmark, wave driver).

Run from this folder:  python3 make_figs.py
Writes fig1_benchmark_workflow.png, fig2_cost_model.png, fig3_wave_driver_workflow.png,
fig4_wave_box.png.  Sketches only: no data.
"""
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


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
