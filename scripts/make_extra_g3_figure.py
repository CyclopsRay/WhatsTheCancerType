"""fig41_regulators.png for extra G3: pathways and regulators behind the pooled gene sets.

A  over-representation dot plot: selected pathways and transcription-factor target sets (rows) in the six
   directional gene sets (columns); colour = -log10 BH FDR, size = genes in the overlap, hollow = FDR >= 0.05
B  conventional route: each TF's own pooled log2FC (x) vs signed activity of its CollecTRI targets (y, t)
C  the same for the serrated route

Usage: python make_extra_g3_figure.py G3_DIR FIG_DIR   (reads the tables written by extra_regulators.py)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, FAINT = "#2a78d6", "#eb6834", "#c9c5d2"
QUERIES = [("shared_up", "shared\nup"), ("shared_down", "shared\ndown"), ("conv_up", "conv.\nup"),
           ("conv_down", "conv.\ndown"), ("serr_up", "serr.\nup"), ("serr_down", "serr.\ndown")]
# (kind, library or "TF", term or TF symbol, label)
ROWS = [
    ("pw", "KEGG_2021_Human", "Cytokine-cytokine receptor interaction", "Cytokine signalling"),
    ("pw", "MSigDB_Hallmark_2020", "Inflammatory Response", "Inflammatory response"),
    ("pw", "KEGG_2021_Human", "Bile secretion", "Bile secretion"),
    ("pw", "KEGG_2021_Human", "Wnt signaling pathway", "Wnt signalling"),
    ("pw", "MSigDB_Hallmark_2020", "Fatty Acid Metabolism", "Fatty-acid metabolism"),
    ("pw", "MSigDB_Hallmark_2020", "TNF-alpha Signaling via NF-kB", "TNF-α via NF-κB"),
    ("pw", "MSigDB_Hallmark_2020", "Complement", "Complement"),
    ("pw", "MSigDB_Hallmark_2020", "Cholesterol Homeostasis", "Cholesterol homeostasis"),
    ("tf", "TF", "EZH2", "Polycomb (EZH2) targets"),
    ("tf", "TF", "CTNNB1", "β-catenin targets"),
    ("tf", "TF", "TCF7L2", "TCF7L2 targets"),
    ("tf", "TF", "CDX2", "CDX2 targets"),
    ("tf", "TF", "HNF1A", "HNF1A targets"),
    ("tf", "TF", "FOSL1", "FOSL1 (AP-1) targets"),
    ("tf", "TF", "SOX2", "SOX2 targets*"),
]
# label side: "L" = column at the left edge with a leader line, "R" = just right of the point
LABELS = {
    "conventional": {"TCF7L2": "R", "CTNNB1": "R", "LEF1": "R", "TCF7": "R", "ASCL2": "R", "MYC": "R",
                     "PPARG": "R", "E2F4": "R", "NR1H4": "L", "NFYA": "L", "FEV": "L", "CDX2": "L", "KLF4": "L"},
    "serrated": {"JUN": "L", "ETS1": "L", "JUNB": "L", "SREBF2": "L", "NFKB2": "L", "CTNNB1": "L",
                 "RELA": "L", "SPDEF": "L", "STAT3": "L", "FOXA1": "L", "PAX9": "R", "FOSL1": "R", "PDX1": "R",
                 "GATA4": "R", "CDX2": "L", "MBD2": "L", "E2F4": "R"},
}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter, x=-0.02):
    ax.text(x, 1.02, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")


def panel_dots(ax, ora, tfev):
    cmap = plt.get_cmap("Purples")
    o = ora.set_index(["query", "library", "term"])
    t = tfev.set_index(["query", "tf"])
    n = len(ROWS)
    for i, (kind, lib, term, _) in enumerate(ROWS):
        y = n - 1 - i
        for j, (q, _) in enumerate(QUERIES):
            if kind == "pw":
                key = (q, lib, term)
                fdr, ov = (o.fdr.get(key, np.nan), o.overlap.get(key, 0))
            else:
                key = (q, term)
                fdr, ov = (t.best_fdr.get(key, np.nan), t.best_overlap.get(key, 0))
            if not ov or np.isnan(fdr):
                continue
            s = 14 + 9 * min(ov, 60)
            if fdr < 0.05:
                c = cmap(0.35 + 0.65 * min(-np.log10(fdr), 8) / 8)
                ax.scatter(j, y, s=s, color=c, edgecolor="none", zorder=3)
            else:
                ax.scatter(j, y, s=s, facecolor="none", edgecolor=FAINT, lw=0.8, zorder=2)
    ax.axhline(n - 8 - 0.5, color=GRID, lw=0.8)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[3] for r in ROWS][::-1])
    ax.set_xticks(range(len(QUERIES)))
    ax.set_xticklabels([q[1] for q in QUERIES], fontsize=9)
    for lab, col in zip(ax.get_xticklabels(), [MUTED, MUTED, CONV, CONV, SERR, SERR]):
        lab.set_color(col)
    ax.set_xlim(-0.6, len(QUERIES) - 0.4)
    ax.set_ylim(-0.7, n - 0.3)
    ax.tick_params(length=0)
    for sp in ["left", "bottom"]:
        ax.spines[sp].set_visible(False)
    handles = [Line2D([], [], marker="o", ls="", color=cmap(0.35 + 0.65 * v / 8), ms=8,
                      label=lab) for v, lab in [(1.3, "FDR 0.05"), (4, "1e-4"), (8, "≤1e-8")]]
    handles += [Line2D([], [], marker="o", ls="", mfc="none", mec=FAINT, ms=8, label="n.s.")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=4, frameon=False,
              fontsize=8, handletextpad=0.2, columnspacing=0.9)


def panel_tf(ax, route, act, own, color, tcrit):
    a = act[act.ranking == route].set_index("tf")
    lfc = own[f"log2FC_{route[:4]}"]
    padj = own[f"padj_{route[:4]}"]
    d = a.join(pd.DataFrame({"lfc": lfc, "padj": padj}), how="inner").dropna(subset=["lfc"])
    sig_act = d.fdr < 0.05
    both = sig_act & (d.padj < 0.05) & (np.sign(d.lfc) == np.sign(d.t))
    ax.scatter(d.lfc[~sig_act], d.t[~sig_act], s=8, color=FAINT, edgecolor="none", zorder=1)
    ax.scatter(d.lfc[sig_act & ~both], d.t[sig_act & ~both], s=16, color=color, alpha=0.45, edgecolor="none",
               zorder=2)
    ax.scatter(d.lfc[both], d.t[both], s=30, color=color, edgecolor=INK, lw=0.6, zorder=3)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    for s in [tcrit, -tcrit]:
        ax.axhline(s, color=MUTED, lw=0.6, ls=(0, (3, 3)), zorder=0)
    xmin = d.lfc.min() - 1.0
    ax.set_xlim(xmin - 0.1, d.lfc.max() + 0.3)
    labs = []
    for name, side in LABELS[route].items():
        if name in d.index:
            x, y = d.loc[name, "lfc"], d.loc[name, "t"]
            labs.append(dict(name=name, side=side, x=x, y=y, ty=y, tx=xmin if side == "L" else x + 0.15))
    gap = 0.4
    for _ in range(200):          # 1-D repel within each side
        moved = False
        for side in "LR":
            grp = sorted([l for l in labs if l["side"] == side], key=lambda l: l["ty"])
            for a_, b_ in zip(grp, grp[1:]):
                if b_["ty"] - a_["ty"] < gap and (side == "L" or abs(a_["tx"] - b_["tx"]) < 1.2):
                    push = (gap - (b_["ty"] - a_["ty"])) / 2 + 1e-3
                    a_["ty"] -= push
                    b_["ty"] += push
                    moved = True
        if not moved:
            break
    for l in labs:
        far = l["side"] == "L" or abs(l["ty"] - l["y"]) > 0.15
        ax.annotate(l["name"], (l["x"], l["y"]), (l["tx"], l["ty"]), fontsize=8.5, color=INK, va="center",
                    ha="left", arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=2)
                    if far else None)
    ax.set_xlabel(f"TF's own change in {route} polyps (log2FC)")
    ax.set_ylabel("Activity of its targets (t)")
    ax.set_title(route.capitalize(), color=color, fontsize=11, loc="left")
    return int(sig_act.sum()), int(both.sum()), len(d)


def main():
    g3, figdir = Path(sys.argv[1]), Path(sys.argv[2])
    style()
    ora = pd.read_csv(g3 / "ora_all.tsv.gz", sep="\t")
    tfev = pd.read_csv(g3 / "tf_evidence.tsv", sep="\t")
    act = pd.read_csv(g3 / "tf_activity_collectri.tsv", sep="\t")
    own = pd.read_csv(g3 / "tf_own_change.tsv", sep="\t", index_col=0)
    # own change for every CollecTRI TF, not only those named by ORA
    from extra_regulators import load_inputs  # noqa: E402
    _, _, de = load_inputs(g3.parent)
    own = pd.DataFrame({f"log2FC_{r[:4]}": de[r].log2FoldChange for r in de} |
                       {f"padj_{r[:4]}": de[r].padj for r in de})
    fig = plt.figure(figsize=(15, 6.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 1, 1], wspace=0.25, left=0.15, right=0.98, top=0.9,
                          bottom=0.17)
    ax = fig.add_subplot(gs[0])
    panel_dots(ax, ora, tfev)
    tag(ax, "a", x=-0.62)
    ax.text(-0.6, 1.02, "Over-represented in each gene set", transform=ax.transAxes, fontsize=11,
            va="bottom")
    ax.text(-0.6, -0.2, "* one SW620 ChIP set of 1,794 genes; also enriched in conv. down",
            transform=ax.transAxes, fontsize=8, color=MUTED)
    for k, (route, col) in enumerate([("conventional", CONV), ("serrated", SERR)]):
        ax = fig.add_subplot(gs[k + 1])
        a = act[act.ranking == route]
        tcrit = a.loc[a.fdr < 0.05, "t"].abs().min()
        n_sig, n_both, n = panel_tf(ax, route, act, own, col, tcrit)
        print(route, "TFs:", n, "activity FDR<0.05:", n_sig, "and own change same sign:", n_both,
              "t threshold:", round(tcrit, 2))
        tag(ax, "bc"[k])
    lo = min(fig.axes[1].get_ylim()[0], fig.axes[2].get_ylim()[0])
    hi = max(fig.axes[1].get_ylim()[1], fig.axes[2].get_ylim()[1])
    for a_ in fig.axes[1:]:
        a_.set_ylim(lo, hi)
    handles = [Line2D([], [], marker="o", ls="", color=FAINT, ms=5, label="targets n.s."),
               Line2D([], [], marker="o", ls="", color=MUTED, alpha=0.5, ms=6, label="targets FDR < 0.05"),
               Line2D([], [], marker="o", ls="", color=MUTED, mec=INK, ms=7,
                      label="+ TF itself changed, same direction")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.69, 0.0), ncol=3, frameon=False,
               fontsize=8.5)
    out = figdir / "fig41_regulators.png"
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).parent))
    main()
