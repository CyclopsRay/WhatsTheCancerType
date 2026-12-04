"""Extra F4 figure: figures/fig38_within_state.png.

Usage: make_extra_f4_figure.py DERIVED FIGDIR   (seconds; reads derived/extra_f4/summary and
derived/core/pooled; run `sbatch scripts/extra_within_state.sh summary` first)
A  hits inside each ordinary state vs the whole specimen, per route (people per fit on the bar)
B  per gene, Shapley share of the whole-specimen CPM change from composition (cell mix)
C  textbook genes: log2FC in the whole specimen and inside each ordinary state
D  published k = 30 NMF programmes: median polyp - healthy change, conventional vs serrated
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, FAINT = "#2a78d6", "#eb6834", "#e4e1ea"
ROUTE_COLOR = {"conventional": CONV, "serrated": SERR}
LFC_CMAP = LinearSegmentedColormap.from_list("lfc", ["#2b8c7e", "#f7f6f9", "#a8365c"])
STATES = ["ABS", "GOB", "TAC", "STM"]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter, y=1.04):
    ax.text(-0.08, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="bottom", ha="right")


def panel_hits(ax, s, core):
    cols = ["whole"] + STATES
    w = 0.38
    for k, r in enumerate(["conventional", "serrated"]):
        vals, ns = [], []
        c = core[core.fit == r].iloc[0]
        vals.append(c.sig_up + c.sig_down)
        ns.append(c.n_people)
        for st in STATES:
            x = s[(s.state == st) & (s.route == r)].iloc[0]
            vals.append(x.sig_up + x.sig_down)
            ns.append(x.n_people)
        xs = np.arange(len(cols)) + (k - 0.5) * w
        ax.bar(xs, vals, w * 0.92, color=ROUTE_COLOR[r], label=r)
        for xx, v, n in zip(xs, vals, ns):
            ax.text(xx, v + 15, str(n), ha="center", va="bottom", fontsize=7, color=MUTED)
    ax.set_xticks(range(len(cols)), ["whole\nspecimen"] + STATES)
    ax.set_ylabel("genes changed (polyp vs own healthy)")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.text(0.99, 0.80, "numbers on bars = people", transform=ax.transAxes, ha="right",
            fontsize=7, color=MUTED)
    ax.set_ylim(0, max(ax.get_ylim()[1], 1250))


def panel_decomp(ax, g):
    g = g[g.sign_ok]
    groups = [("shared", "up", "shared\nup"), ("route", "up", "own route\nonly, up"),
              ("all hits", "down", "all\ndown")]
    pos, data, colors = [], [], []
    for i, (cat, d, _) in enumerate(groups):
        for k, r in enumerate(["conventional", "serrated"]):
            x = g[g.route == r]
            if cat == "route":
                x = x[x.category == f"{r}-specific"]
            elif cat == "shared":
                x = x[x.category == "shared"]
            x = x[x.direction == d]
            pos.append(i + (k - 0.5) * 0.36)
            data.append(np.clip(x.composition_share.to_numpy(), -0.5, 1.5))
            colors.append(ROUTE_COLOR[r])
    bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color=MUTED),
                    capprops=dict(color=MUTED))
    for b, c in zip(bp["boxes"], colors):
        b.set(facecolor=c, alpha=0.8, edgecolor="none")
    ax.axhline(0.5, color=GRID, lw=1, ls="--", zorder=0)
    ax.set_xticks(range(len(groups)), [lab for *_, lab in groups])
    ax.set_ylim(-0.5, 1.5)
    ax.set_ylabel("share of the change from cell mix\n(new cells arriving, ordinary shares shifting)")
    ax.text(2.45, 1.38, "rest = change inside\nordinary cells", ha="right", va="top", fontsize=7,
            color=MUTED)


def panel_textbook(ax, tb):
    rows = []
    for r, genes in [("conventional", ["APCDD1", "NKD1", "AXIN2", "LGR5", "ASCL2"]),
                     ("serrated", ["TFF1", "TFF2", "MUC5AC", "CTSE", "ANXA10"])]:
        for gname in genes:
            rows.append(tb[(tb.gene == gname) & (tb.route == r)].iloc[0])
    cols = [("whole_lfc", "whole_padj", "whole")] + [(f"{s}_lfc", f"{s}_padj", s) for s in STATES]
    M = np.array([[x[c] for c, _, _ in cols] for x in rows], dtype=float)
    P = np.array([[x[p] for _, p, _ in cols] for x in rows], dtype=float)
    lim = 6
    ax.imshow(np.clip(M, -lim, lim), cmap=LFC_CMAP, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isnan(M[i, j]):
                ax.text(j, i, "–", ha="center", va="center", fontsize=8, color=MUTED)
                continue
            hit = P[i, j] < 0.05 and abs(M[i, j]) > 1
            ax.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center", fontsize=7.5,
                    color="white" if abs(M[i, j]) > 3.5 else INK,
                    fontweight="bold" if hit else "normal")
    ax.set_xticks(range(len(cols)), [c[2] for c in cols])
    ax.set_yticks(range(len(rows)), [x.gene for x in rows])
    for i, x in enumerate(rows):
        ax.get_yticklabels()[i].set_color(ROUTE_COLOR[x.route])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.axhline(4.5, color="white", lw=3)
    ax.set_xlabel("log2 fold change; bold = significant", fontsize=8, color=MUTED)


def panel_nmf(ax, rd):
    epi = rd[rd.epithelial]
    non = rd[~rd.epithelial]
    ax.axline((0, 0), slope=1, color=GRID, lw=1, ls="--", zorder=0)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.scatter(non.median_conv, non.median_serr, s=18, c=FAINT, edgecolors=MUTED, lw=0.4,
               label="non-epithelial programme")
    ax.scatter(epi.median_conv, epi.median_serr, s=26, c=INK, lw=0, label="epithelial programme")
    sep = rd[rd.fdr_route < 0.05]
    ax.scatter(sep.median_conv, sep.median_serr, s=80, facecolors="none", edgecolors="#a8365c",
               lw=1.6)
    short = {"P11": "gastric\n(TFF1, REG4, CTSE)", "P21": "Wnt / stem\n(NOTUM, NKD1)",
             "P10": "BEST4 / CA7", "P22": "mature\ncolonocyte"}
    off = {"P11": (0.08, -0.05), "P21": (-0.27, -0.33), "P10": (0.05, -0.02), "P22": (0.05, 0.08)}
    for p, lab in short.items():
        x = rd[rd.programme == p].iloc[0]
        dx, dy = off[p]
        color = "#a8365c" if p in set(sep.programme) else INK
        if p == "P21":
            ax.annotate(lab, (x.median_conv, x.median_serr), (x.median_conv + dx, x.median_serr + dy),
                        fontsize=7, va="center", color=color,
                        arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
        else:
            ax.text(x.median_conv + dx, x.median_serr + dy, lab, fontsize=7, va="center", color=color)
    ax.set_xlabel("conventional: polyp − healthy", color=CONV)
    ax.set_ylabel("serrated: polyp − healthy", color=SERR)
    ax.legend(frameon=False, fontsize=7, loc="lower right")


def main(derived, figdir):
    derived, figdir = Path(derived), Path(figdir)
    so = derived / "extra_f4" / "summary"
    style()
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 8.2), gridspec_kw=dict(hspace=0.45, wspace=0.32))
    panel_hits(axs[0, 0], pd.read_csv(so / "s1_hits.tsv", sep="\t"),
               pd.read_csv(derived / "core" / "pooled" / "de_summary_POOL.tsv", sep="\t"))
    panel_decomp(axs[0, 1], pd.read_csv(so / "s2_decomposition_genes.tsv", sep="\t"))
    panel_textbook(axs[1, 0], pd.read_csv(so / "s1_textbook.tsv", sep="\t"))
    panel_nmf(axs[1, 1], pd.read_csv(so / "s4_nmf_route_difference.tsv", sep="\t"))
    for ax, l in zip(axs.flat, "ABCD"):
        tag(ax, l, 1.13 if l == "C" else 1.04)
    axs[0, 0].set_title("Ordinary cells change too", loc="left", fontsize=10)
    axs[0, 1].set_title("About half cell mix, half change inside cells", loc="left", fontsize=10)
    axs[1, 0].set_title("Textbook genes inside ordinary cells", loc="left", fontsize=10, pad=22)
    axs[1, 1].set_title("Published programmes: only gastric splits the routes", loc="left",
                        fontsize=10)
    out = figdir / "fig38_within_state.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
