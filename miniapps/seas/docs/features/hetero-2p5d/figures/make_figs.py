"""Figures of the hetero-2p5d docs.  python3 make_figs.py (matplotlib)."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))


def fig1():
    """Two nodes; ranks write their rows into the node's one array; leaders exchange."""
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.set_xlim(0, 10); ax.set_ylim(-0.2, 5); ax.axis("off")
    cols = ["#4C78A8", "#F58518", "#54A24B", "#B279A2"]
    for k, x0 in enumerate([0.3, 5.4]):
        ax.add_patch(FancyBboxPatch((x0, -0.1), 4.3, 4.7, boxstyle="round,pad=0.05",
                                    fc="#F4F4F4", ec="#888"))
        ax.text(x0 + 2.15, 4.35, f"node {k}: one N x N array (shared window)",
                ha="center", fontsize=9)
        # the array: 4 row bands, 2 written by this node's ranks
        for b in range(4):
            mine = (b // 2) == k
            ax.add_patch(Rectangle((x0 + 2.2, 3.5 - 0.75 * (b + 1)), 1.8, 0.75,
                                   fc=cols[b] if mine else "white",
                                   ec=cols[b], hatch=None if mine else "///", lw=1.2))
        # ranks of this node
        for r in range(2):
            b = 2 * k + r
            yb = 3.5 - 0.75 * (b + 1) + 0.37
            ax.text(x0 + 0.25, 3.0 - 1.1 * r, f"rank {2 * k + r}" + (" (leader)" if r == 0 else ""),
                    fontsize=8, color=cols[b])
            ax.annotate("", xy=(x0 + 2.2, yb), xytext=(x0 + 1.5, 3.05 - 1.1 * r),
                        arrowprops=dict(arrowstyle="->", color=cols[b]))
        ax.text(x0 + 2.15, 0.05, "solid: written here; hatched: received", ha="center",
                fontsize=7.5, color="#555")
    ax.annotate("", xy=(5.45, 2.0), xytext=(4.55, 2.0),
                arrowprops=dict(arrowstyle="<->", lw=1.8))
    ax.text(5.0, 2.25, "leaders\nBcast", ha="center", fontsize=8)
    ax.set_title("SyncRows: each rank writes its own rows; only the leaders exchange between nodes",
                 fontsize=9.5)
    fig.savefig(os.path.join(HERE, "fig1_node_shared.png"), dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    fig1()
