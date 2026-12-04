"""fig39_drivers_expanded.png for extra G1 (fallback arm: carcinomas with WES and Visium).

A  Visium route score per person (carcinoma spots), MSS vs MSI, coloured by genotype
B  conventional-only vs serrated-only score per person, same colours
C  Hallmark Wnt-beta-catenin score per person (carcinoma spots), same layout as A

Usage: python make_extra_g1_figure.py G1_DIR FIG_DIR   (reads g1_person_table.tsv, g1_tests.tsv)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, NONE = "#2a78d6", "#eb6834", "#b9b5c4"


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")


def colours(r):
    """fill = APC (blue) / BRAF or RNF43 (orange) / neither (grey); both -> blue fill, orange ring."""
    if r.wnt_on and r.serrated_geno:
        return CONV, SERR, 2.2
    if r.wnt_on:
        return CONV, "white", 0.8
    if r.serrated_geno:
        return SERR, "white", 0.8
    return NONE, "white", 0.8


def strip(ax, pt, col, ylabel, title, cut=None, label_apc_msi=True):
    for k, st in enumerate(["MSS", "MSI"]):
        sub = pt[pt.msi == st].sort_values(col).reset_index(drop=True)
        # spread points with near-equal values sideways
        x = k + (np.arange(len(sub)) % 3 - 1) * 0.11
        for xi, (_, r) in zip(x, sub.iterrows()):
            fc, ec, lw = colours(r)
            ax.scatter(xi, r[col], s=70, color=fc, ec=ec, lw=lw, zorder=3)
            if label_apc_msi and st == "MSI" and r.wnt_on:
                ax.annotate("APC", (xi, r[col]), xytext=(9, -3), textcoords="offset points", fontsize=8.5, color=CONV)
    if cut is not None:
        ax.axhline(cut, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=0)
        ax.text(-0.45, cut, "polyp-route cut", fontsize=8.5, color=MUTED, va="bottom", ha="left")
    ax.set_xticks([0, 1], [f"MSS\n({(pt.msi == 'MSS').sum()} people)", f"MSI\n({(pt.msi == 'MSI').sum()} people)"],
                  color=INK)
    ax.set_xlim(-0.5, 1.7)
    ax.set_ylabel(ylabel)
    ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_title(title, loc="left", color=INK, fontsize=11)


def main(g1, figdir):
    style()
    g1, figdir = Path(g1), Path(figdir)
    pt = pd.read_csv(g1 / "g1_person_table.tsv", sep="\t")
    pt = pt[pt.in_wes & pt.in_visium].copy()
    for c in ("wnt_on", "serrated_geno"):
        pt[c] = pt[c].astype(str).eq("True")
    vc = pd.read_csv(g1.parent / "extra_f2/visium_calls.tsv", sep="\t")
    cut = float(vc.loc[vc.metric.eq("axis_lesion"), "threshold"].iloc[0])

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1.25, 1], wspace=0.38))
    strip(axes[0], pt, "axis_lesion", "route score (conventional − serrated)",
          "Route score of the cancer", cut=cut)
    tag(axes[0], "A")

    ax = axes[1]
    for _, r in pt.iterrows():
        fc, ec, lw = colours(r)
        ax.scatter(r.conv_up_lesion, r.serr_up_lesion, s=70, color=fc, ec=ec, lw=lw,
                   marker="o" if r.msi == "MSS" else "^", zorder=3)
    for _, r in pt[(pt.msi == "MSI") & pt.wnt_on].iterrows():
        ax.annotate("APC", (r.conv_up_lesion, r.serr_up_lesion), xytext=(9, 4), textcoords="offset points",
                    fontsize=8.5, color=CONV)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.set_xlabel("conventional-only genes")
    ax.set_ylabel("serrated-only genes")
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_title("The two gene sets", loc="left", color=INK, fontsize=11)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MUTED, label="MSS"),
                       Line2D([], [], marker="^", ls="", color=MUTED, label="MSI")],
              frameon=False, fontsize=9, loc="upper right")
    tag(ax, "B")

    if "hallmark_wnt" in pt:
        strip(axes[2], pt, "hallmark_wnt", "Hallmark Wnt score", "Wnt programme of the cancer")
    tag(axes[2], "C")

    handles = [Line2D([], [], marker="o", ls="", ms=9, mfc=CONV, mec="white", label="APC truncated"),
               Line2D([], [], marker="o", ls="", ms=9, mfc=SERR, mec="white", label="BRAF V600E or RNF43 truncated"),
               Line2D([], [], marker="o", ls="", ms=9, mfc=CONV, mec=SERR, mew=2.2, label="both"),
               Line2D([], [], marker="o", ls="", ms=9, mfc=NONE, mec="white", label="neither")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9.5, bbox_to_anchor=(0.5, -0.02))
    fig.subplots_adjust(bottom=0.2, top=0.9, left=0.06, right=0.98)
    out = figdir / "fig39_drivers_expanded.png"
    fig.savefig(out, dpi=200)
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
