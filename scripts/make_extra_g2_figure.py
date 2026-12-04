"""Extra G2 figure (fig40_progression.png) from derived/extra_g2 tables (extra_progression.py).

A  Conventional route: step 1 (normal -> polyp, pooled paired fit) vs step 2 (conventional polyp ->
   MSS carcinoma, lesion cells, 5 vs 20 people) log2FC for the shared + conventional-only genes,
   coloured by class (significance rule). Gray: all other genes.
B  Serrated route: same for shared + serrated-only genes vs MSI carcinoma (2 tumours, so classes
   by effect size only; descriptive).
C  Share of set genes that continue / reverse, against expression-matched random genes (gray
   bar = null mean, whisker = 95 % of 1,000 draws). MSS check = polyp people not in step 1.
D  Carcinoma-only genes (MSS): Hallmark sets over-represented among the up genes.

Usage: python make_extra_g2_figure.py G2_DIR FIG_DIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID, BG = "#1d1a29", "#6e6980", "#d9d6e0", "#e4e2ea"
CLS = {"continues": "#c2410c", "holds": "#a8a3b5", "reverses": "#0f766e"}
LABELS_A = ["GAL", "PDX1", "FOSL1", "LY6E", "PITX1", "NKD1", "APCDD1", "ASCL2", "MSX2", "ATOH8", "MMP7", "CCL26",
            "CLCA4"]
LABELS_B = ["AQP8", "CLCA4", "CA1", "KRT7", "TACSTD2", "DUOX2", "ANXA10", "MUC17", "ANXA1", "PITX1", "TFF1"]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def scatter(ax, g2, fit, rule, labels, title, offsets, legend_loc="lower left"):
    allg = pd.read_csv(g2 / f"de_{fit}.tsv", sep="\t", index_col=0)
    s1 = pd.read_csv(g2.parent / "core/pooled/route_compare_POOL_all.tsv", sep="\t", index_col=0)
    route = "conv" if fit.startswith("MSS") else "serr"
    bgj = s1[[f"log2FoldChange_{route}"]].join(allg.log2FoldChange, how="inner").dropna()
    g = pd.read_csv(g2 / "class_genes.tsv.gz", sep="\t")
    g = g[g.fit.eq(fit) & g.tested2]
    bgj = bgj[~bgj.index.isin(g.gene_id)]
    ax.scatter(bgj.iloc[:, 0], bgj.iloc[:, 1], s=3, c=BG, lw=0, zorder=1, rasterized=True)
    for k in ("holds", "reverses", "continues"):
        d = g[g[f"class_{rule}"].eq(k)]
        ax.scatter(d.lfc1, d.lfc2, s=13, c=CLS[k], lw=0, alpha=0.85, zorder=2, label=f"{k} ({len(d)})")
    ax.axhline(0, color=GRID, lw=0.8, zorder=0), ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    for y in (-1, 1):
        ax.axhline(y, color=GRID, lw=0.8, ls=(0, (3, 3)), zorder=0)
    gi = g.set_index("gene")
    for name in labels:
        if name not in gi.index:
            continue
        r = gi.loc[name]
        dx, dy = offsets.get(name, (5, 4))
        ax.annotate(name, (r.lfc1, r.lfc2), xytext=(dx, dy), textcoords="offset points", fontsize=7.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5) if abs(dx) > 8 or abs(dy) > 8 else None)
    ax.set_xlabel("step 1: normal → polyp (log2 change)")
    ax.set_ylabel("step 2: polyp → carcinoma (log2 change)")
    ax.set_title(title, loc="left", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8, loc=legend_loc, handletextpad=0.1, borderaxespad=0.2, markerscale=1.4)


def bars(ax, g2):
    c = pd.read_csv(g2 / "class_counts.tsv", sep="\t")
    c = c[c.direction.eq("all")]
    rows = [("MSS_all", "sig", "shared", "MSS · shared"),
            ("MSS_all", "sig", "conventional-specific", "MSS · conventional-only"),
            ("MSS_indep", "sig", "shared", "MSS check · shared"),
            ("MSS_indep", "sig", "conventional-specific", "MSS check · conventional-only"),
            ("MSI_all", "effect", "shared", "MSI* · shared"),
            ("MSI_all", "effect", "serrated-specific", "MSI* · serrated-only")]
    y = np.arange(len(rows))[::-1] * 1.0
    h = 0.36
    for yi, (fit, rule, st, lab) in zip(y, rows):
        r = c[c.fit.eq(fit) & c.rule.eq(rule) & c.set.eq(st)].iloc[0]
        for k, off in (("continues", h / 2), ("reverses", -h / 2)):
            ax.barh(yi + off, r[f"share_{k}"] * 100, height=h, color=CLS[k], zorder=2)
            ax.plot([r[f"null_lo_{k}"] * 100, r[f"null_hi_{k}"] * 100], [yi + off] * 2, color=INK, lw=1, zorder=3)
            ax.plot([r[f"null_mean_{k}"] * 100] * 2, [yi + off - h / 2.4, yi + off + h / 2.4], color=INK, lw=1.6,
                    zorder=3)
    ns = [int(c[c.fit.eq(f) & c.rule.eq(ru) & c.set.eq(st)].iloc[0].n_tested) for f, ru, st, _ in rows]
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r[3]}\n(n = {n})" for r, n in zip(rows, ns)], fontsize=8.5)
    ax.set_xlabel("% of tested set genes")
    ax.set_xlim(0, 52)
    ax.set_title("C  Share that continue / reverse vs random genes", loc="left", fontsize=10.5)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=CLS["continues"], label="continues"), Patch(color=CLS["reverses"], label="reverses"),
                       Line2D([], [], color=INK, lw=1.2, label="random genes (mean, 95 %)")],
              frameon=False, fontsize=8, loc="upper right")


def hallmark(ax, g2):
    h = pd.read_csv(g2 / "carcinoma_only_hallmark.tsv", sep="\t")
    h = h[h.fit.eq("MSS_all") & h.direction.eq("up")].sort_values("Adjusted P-value").head(10)[::-1]
    v = -np.log10(h["Adjusted P-value"].clip(lower=1e-30))
    ax.barh(range(len(h)), v, color="#7c3aed", height=0.65, zorder=2)
    for i, (t, o) in enumerate(zip(h.Term, h.Overlap)):
        ax.text(v.iloc[i] + 0.3, i, o, va="center", fontsize=7.5, color=MUTED)
    ax.set_yticks(range(len(h)))
    ax.set_yticklabels(h.Term.str.replace("Signaling", "sig.").str.replace("Response", "resp."), fontsize=8.5)
    ax.axvline(-np.log10(0.05), color=MUTED, lw=0.8, ls=(0, (3, 3)))
    ax.set_xlabel("−log10 FDR (Hallmark, over-representation)")
    n = int(h.n_genes.iloc[0])
    ax.set_title(f"D  Up only in MSS carcinoma ({n} genes)", loc="left", fontsize=10.5)
    ax.set_xlim(0, v.max() * 1.25)


def main(g2, figdir):
    g2, figdir = Path(g2), Path(figdir)
    style()
    fig, axes = plt.subplots(2, 2, figsize=(13, 11), gridspec_kw=dict(hspace=0.34, wspace=0.42))
    scatter(axes[0, 0], g2, "MSS_all", "sig", LABELS_A,
            "A  Conventional route: polyp → MSS carcinoma (5 vs 20 people)",
            {"GAL": (8, 6), "PDX1": (6, 2), "FOSL1": (6, -2), "LY6E": (-36, 6), "PITX1": (4, 14), "NKD1": (-30, -12),
             "APCDD1": (6, -14), "ASCL2": (-6, -14), "MSX2": (-30, 12), "ATOH8": (5, -3), "MMP7": (5, -6),
             "CCL26": (5, -4), "CLCA4": (5, 5)})
    scatter(axes[0, 1], g2, "MSI_all", "effect", LABELS_B,
            "B  Serrated route: polyp → MSI carcinoma (2 vs 14; descriptive)",
            {"AQP8": (8, -2), "CLCA4": (10, 4), "CA1": (6, 2), "KRT7": (5, 3), "TACSTD2": (5, -3), "DUOX2": (5, 3),
             "ANXA10": (5, -3), "MUC17": (5, 3), "ANXA1": (5, 3), "PITX1": (-12, 8), "TFF1": (5, 3)},
            legend_loc="upper right")
    bars(axes[1, 0], g2)
    hallmark(axes[1, 1], g2)
    fig.text(0.5, 0.035,
             "Step 1: pooled paired fit, whole epithelium. Step 2: lesion cells only, different people (unpaired). "
             "Continues / reverses: step 2 padj < 0.05 and > 2-fold, same / opposite sign.\n"
             "* MSI: 2 tumours, so classes use the > 2-fold cut alone. "
             "MSS check: only polyp people not used in step 1 (6), which removes shared polyp noise.",
             ha="center", fontsize=8.3, color=MUTED)
    figdir.mkdir(parents=True, exist_ok=True)
    out = figdir / "fig40_progression.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
