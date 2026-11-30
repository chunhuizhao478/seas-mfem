#!/usr/bin/env python3
# Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
#
# tests/cycle/bp5_okada_profiles.py — plots of the static Okada check
# (test_bp5_okada_static.cpp; plan rev 2,
# /mnt/project-files/scec-database/bp5-dip-okada/bp5-dip-okada-plan-rev2.pdf).
#
#   python3 bp5_okada_profiles.py OUT.pdf LABEL=RUN_points.csv [LABEL=...]
#
# Page 1: the plan's error measures for every run (recomputed here from the
# CSV with the test's definitions) and the reference's convergence.
# Then, per run: dip and strike traction along the depth profiles x = 0, 16,
# 30 km and along the rows at depth 0, 0.25, 0.75, 1.25, 2.75 km, Okada's
# (black) against ours: total (red, drawn last), stress part (blue dashed)
# and the run with Okada's Dirichlet data (K) and the deck's (P).
# Values in MPa for S0 = 1 m of strike slip; the sign is the operator's
# (t1, t2) frame, the same for ours and Okada's.
#
# Scope (Chunhui Zhao, 2026-11-30).

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import numpy as np  # noqa: E402


def load(path):
    rows = list(csv.DictReader(l for l in open(path) if not l.startswith("#")))
    head = next(l for l in open(path) if l.startswith("#"))
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "set"}
    d["set"] = np.array([r["set"] for r in rows])
    d["_head"] = head.strip("# \n")
    return d


def measures(d, tag, part):
    mx_d = np.max(np.abs(d["okada_dip"]))
    mx_s = np.max(np.abs(d["okada_strike"]))
    dep = d["depth_km"]

    def rms(mask, comp, mx):
        r = d[f"{tag}_{part}_{comp}"][mask] - d[f"okada_{comp}"][mask]
        return np.sqrt(np.mean(r * r)) / mx

    near = dep <= 2.75 + 1e-9
    deep = (dep >= 5.25 - 1e-9) & (dep <= 15 + 1e-9)
    return rms(near, "dip", mx_d), rms(deep, "dip", mx_d), rms(deep, "strike", mx_s)


def main():
    out = sys.argv[1]
    runs = []
    for a in sys.argv[2:]:
        label, path = a.split("=", 1)
        runs.append((label, load(path)))
    with PdfPages(out) as pdf:
        fig = plt.figure(figsize=(8.5, 11))
        fig.text(0.06, 0.95, "BP5 static Okada check: error measures", fontsize=14, weight="bold")
        y = 0.90
        fig.text(0.06, y, "e_near: RMS dip error, depth <= 2.75 km;  e_deep: 5.25-15 km;  "
                 "both / max|Okada dip|.  e_strike: RMS strike error 5.25-15 km / max|Okada strike|.",
                 fontsize=7.5)
        y -= 0.04
        cols = ["run", "operator", "part", "e_near", "e_deep", "e_strike"]
        fig.text(0.06, y, "".join(f"{c:<16}" for c in cols), family="monospace", fontsize=8)
        for label, d in runs:
            for tag in ("K", "P"):
                for part in ("tot", "str"):
                    y -= 0.022
                    en, ed, es = measures(d, tag, part)
                    vals = [label, "K (Okada Dir.)" if tag == "K" else "P (deck)",
                            "total" if part == "tot" else "stress", f"{en:.3f}", f"{ed:.3f}", f"{es:.3f}"]
                    fig.text(0.06, y, "".join(f"{v:<16}" for v in vals), family="monospace", fontsize=8)
            gd = np.max(np.abs(d["okada_dip"] - d["okada_c_dip"])) / np.max(np.abs(d["okada_dip"]))
            gs = np.max(np.abs(d["okada_strike"] - d["okada_c_strike"])) / np.max(np.abs(d["okada_strike"]))
            y -= 0.022
            fig.text(0.06, y, f"{label}: reference change h 167 -> 56 m: dip {gd:.2e}, strike {gs:.2e}; "
                     f"max |Okada dip| {np.max(np.abs(d['okada_dip'])) / 1e6:.3f} MPa", fontsize=7.5)
            y -= 0.012
            fig.text(0.06, y, d["_head"][:150], fontsize=6)
            y -= 0.02
        pdf.savefig(fig)
        plt.close(fig)

        for label, d in runs:
            for comp in ("dip", "strike"):
                fig, axs = plt.subplots(1, 3, figsize=(11, 8.5), sharey=True)
                for ax, x in zip(axs, (0.0, 16.0, 30.0)):
                    m = (d["set"] == "profile") & (d["x_km"] == x)
                    dep = d["depth_km"][m]
                    ax.plot(d[f"okada_{comp}"][m] / 1e6, dep, "k-", lw=2, label="Okada")
                    ax.plot(d[f"P_tot_{comp}"][m] / 1e6, dep, "-", color="orange", lw=1, label="ours P total")
                    ax.plot(d[f"K_str_{comp}"][m] / 1e6, dep, "b--", lw=1, label="ours K stress part")
                    ax.plot(d[f"K_tot_{comp}"][m] / 1e6, dep, "r-", lw=1.5, label="ours K total")
                    ax.set_title(f"x = {x:g} km")
                    ax.set_xlabel(f"{comp} traction (MPa)")
                    ax.grid(alpha=0.3)
                axs[0].invert_yaxis()
                axs[0].set_ylabel("depth (km)")
                axs[0].legend(fontsize=8)
                fig.suptitle(f"{label}: {comp} traction along depth profiles (S0 = 1 m)")
                pdf.savefig(fig)
                plt.close(fig)
            fig, axs = plt.subplots(5, 1, figsize=(8.5, 11), sharex=True)
            for ax, dd in zip(axs, (0.0, 0.25, 0.75, 1.25, 2.75)):
                # the row and the profile points at that depth, sorted along x
                m = np.where(np.abs(d["depth_km"] - dd) < 1e-9)[0]
                m = m[np.argsort(d["x_km"][m])]
                x = d["x_km"][m]
                ax.plot(x, d["okada_dip"][m] / 1e6, "k-", lw=2, label="Okada")
                ax.plot(x, d["P_tot_dip"][m] / 1e6, "-", color="orange", lw=1, label="ours P total")
                ax.plot(x, d["K_str_dip"][m] / 1e6, "b--", lw=1, label="ours K stress part")
                ax.plot(x, d["K_tot_dip"][m] / 1e6, "r-", lw=1.5, label="ours K total")
                ax.set_ylabel(f"dip, d = {dd:g} km\n(MPa)")
                ax.grid(alpha=0.3)
            axs[0].legend(fontsize=7, ncol=4)
            axs[-1].set_xlabel("x along strike (km)")
            fig.suptitle(f"{label}: dip traction along rows near the surface (S0 = 1 m)")
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
