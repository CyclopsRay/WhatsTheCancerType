"""Extra H2 figure (fig43_histology.png) from derived/extra_h2 (scripts/extra_histology.py).

A  What exists: polyps with a value per variable and route (paired cohort; grade is empty).
B  Conventional: polyp size vs the shared-up score (polyp minus own normal, leave-that-person-out set).
C  Serrated: polyp size vs the serrated-only-up score (8.8 cm HP drawn at the axis end).
D  Spearman rho of size with each summary, per route, with person-bootstrap 95 % intervals.
E  TVA vs TA (paired PyDESeq2 interaction): difference against the polyp-vs-normal change.

Usage: python make_extra_h2_figure.py H2_DIR FIG_DIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID, BG = "#1d1a29", "#6e6980", "#d9d6e0", "#e4e2ea"
ROUTE_C = {"conventional": "#c2410c", "serrated": "#0f766e"}
SUB_M = {"TA": ("o", "#f3b48f"), "TVA": ("o", "#c2410c"), "HP": ("o", "#8fd1c7"), "SSL": ("o", "#0f766e")}
SHORT = {"shared-up score": "shared up", "conventional-only-up score": "conventional-only up",
         "serrated-only-up score": "serrated-only up", "Wnt programme": "Wnt targets",
         "gastric programme": "gastric genes", "new-cell share (pp)": "new-cell share",
         "DE genes beyond 2-fold": "genes beyond 2-fold"}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def panel_a(ax, H):
    c = pd.read_csv(H / "h2_completeness.tsv", sep="\t")
    rows = [("size", "size_cm"), ("grade", "portal_dysplasia"), ("subtype", "subtype"),
            ("site", "tissue"), ("age", "age_h5ad"), ("sex", "sex")]
    ax.set_xlim(-0.2, 2.2)
    ax.set_ylim(len(rows) - 0.4, -1.1)
    ax.axis("off")
    for j, r in enumerate(["conventional", "serrated"]):
        ax.text(1.05 + j * 0.85, -0.85, r, ha="center", va="center", color=ROUTE_C[r], fontsize=9.5)
    for i, (lab, col) in enumerate(rows):
        ax.text(0.0, i, lab, ha="left", va="center", fontsize=9.5)
        for j, r in enumerate(["conventional", "serrated"]):
            q = c[(c.column == col) & (c.route == r)].iloc[0]
            empty = q.n_with_value == 0
            ax.text(1.05 + j * 0.85, i, f"{q.n_with_value} / {q.n_polyps}", ha="center", va="center", fontsize=9.5,
                    color="#b91c1c" if empty else INK, fontweight="bold" if empty else "normal")
    ax.set_title("A  polyps with a value", loc="left", fontsize=10.5)


def scatter(ax, S, route, col, ylab, title, cap=None):
    d = S[S.route == route].dropna(subset=["size_cm"]).copy()
    x = d.size_cm.copy()
    if cap is not None:
        x = x.clip(upper=cap)
    jit = (np.random.default_rng(1).random(len(d)) - 0.5) * 0.04
    for sub in d.subtype.unique():
        m = (d.subtype == sub).to_numpy()
        mk, cc = SUB_M[sub]
        ax.scatter(x[m] + jit[m], d[col][m], s=34, marker=mk, c=cc, edgecolor="white", lw=0.6, zorder=3,
                   label=f"{sub} ({m.sum()})")
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlabel("polyp size (cm)")
    ax.set_ylabel(ylab)
    ax.set_title(title, loc="left", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", handletextpad=0.2)
    if cap is not None:
        big = d[d.size_cm > cap]
        for _, q in big.iterrows():
            ax.annotate(f"{q.size_cm:g} cm", (cap, q[col]), xytext=(-6, -14), textcoords="offset points",
                        fontsize=8, color=MUTED, ha="center")


def panel_d(ax, T):
    t = T[(T.variable == "size_cm")].copy()
    labs = list(SHORT)
    for k, r in enumerate(["conventional", "serrated"]):
        q = t[t.route == r].set_index("summary").reindex(labs)
        y = np.arange(len(labs)) + (k - 0.5) * 0.32
        ax.errorbar(q.effect, y, xerr=[q.effect - q.ci_lo, q.ci_hi - q.effect], fmt="o", ms=5,
                    color=ROUTE_C[r], ecolor=ROUTE_C[r], elinewidth=1.1, capsize=0, label=r)
        for yy, (_, qq) in zip(y, q.iterrows()):
            if qq.p_BH_family < 0.05:
                ax.text(1.04, yy, "*", va="center", ha="left", color=ROUTE_C[r], fontsize=11, clip_on=False)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_yticks(np.arange(len(labs)))
    ax.set_yticklabels([SHORT[s] for s in labs])
    ax.set_ylim(len(labs) - 0.4, -0.6)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Spearman ρ with polyp size")
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    ax.set_title("D  does the change grow with size?  (* BH < 0.05)", loc="left", fontsize=10.5)


def panel_e(ax, H):
    x = pd.read_csv(H / "h2_deseq_conventional_TVA_vs_TA.tsv", sep="\t", index_col=0)
    rc = pd.read_csv(H.parent / "core/pooled/route_compare_POOL_all.tsv", sep="\t", index_col=0)
    j = x[["log2FoldChange", "padj", "gene"]].join(rc[["log2FoldChange_conv"]], how="inner").dropna(
        subset=["log2FoldChange", "log2FoldChange_conv"])
    hit = (j.padj < 0.05) & (j.log2FoldChange.abs() > 1)
    ax.scatter(j.log2FoldChange_conv[~hit], j.log2FoldChange[~hit], s=3, c=BG, lw=0, rasterized=True, zorder=1)
    ax.scatter(j.log2FoldChange_conv[hit], j.log2FoldChange[hit], s=10, c=ROUTE_C["conventional"], lw=0,
               alpha=0.8, zorder=2, label="differ TVA vs TA")
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    lab = {"CA7": (-30, 2), "GUCA2B": (-30, 6), "AQP8": (-26, -10), "ZG16": (6, -8), "MS4A12": (-34, 4)}
    gi = j.set_index("gene")
    for g, (dx, dy) in lab.items():
        if g in gi.index:
            q = gi.loc[g]
            ax.annotate(g, (q.log2FoldChange_conv, q.log2FoldChange), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7.5, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5))
    ax.set_xlim(-8, 8)
    ax.set_ylim(-9.5, 6)
    ax.set_xlabel("normal → conventional polyp (log2)")
    ax.set_ylabel("TVA − TA change (log2)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", handletextpad=0.2)
    ax.set_title("E  TVA vs TA: healthy-lining genes lower still", loc="left", fontsize=10.5)


def main(H, F):
    H, F = Path(H), Path(F)
    style()
    S = pd.read_csv(H / "h2_summaries.tsv", sep="\t")
    T = pd.read_csv(H / "h2_tests.tsv", sep="\t")
    fig = plt.figure(figsize=(14, 8.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[0.8, 1, 1], height_ratios=[1, 1], wspace=0.38, hspace=0.42,
                          left=0.12, right=0.98, top=0.95, bottom=0.08)
    panel_a(fig.add_subplot(gs[0, 0]), H)
    scatter(fig.add_subplot(gs[0, 1]), S, "conventional", "lopo_shared_up", "shared-up genes, polyp − own normal",
            "B  conventional (19 people)")
    scatter(fig.add_subplot(gs[0, 2]), S, "serrated", "lopo_serrated-specific_up",
            "serrated-only genes, polyp − own normal", "C  serrated (14 people with a size)", cap=2.0)
    panel_d(fig.add_subplot(gs[1, 0:2]), T)
    panel_e(fig.add_subplot(gs[1, 2]), H)
    F.mkdir(parents=True, exist_ok=True)
    fig.savefig(F / "fig43_histology.png", dpi=200)
    print("wrote", F / "fig43_histology.png")


if __name__ == "__main__":
    main(*sys.argv[1:3])
