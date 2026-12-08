"""G1a figure: driver genotypes from the exome VCFs against histology, scRNA route and route score.

Usage: make_g1a_figure.py G1A_DIR FIGDIR
Reads g1a_specimens.tsv, g1a_route.tsv, g1a_genemap.tsv, g1a_calls.tsv (vcf_drivers.py); writes
FIGDIR/fig46_vcf_drivers.png and FIGDIR/fig46_talk.png (final-talk slide).
(A) genotype share per VCF by histology (tubular, tubulovillous, serrated).
(B) genotype per person by single-cell route (one row per person, any of their polyp VCFs).
(C) oncoprint of the single-cell people: driver genes x people, grouped by route.
(D) route score R (H1, conventional-only minus serrated-only genes, refit without the person) of
    the scRNA specimen against its new-cell share; marker = genotype of the VCF.
Genotype groups: Wnt break = APC truncating or CTNNB1 exon-3 hotspot; serrated genotype = BRAF
V600E or RNF43 truncating (F1 / G1 rule; calls PASS, >= 4 alt reads, VAF >= 0.05).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, BOTH, NONE_ = "#2a78d6", "#eb6834", "#7a4fa0", "#d9d6e0"
CATS = [("Wnt break only", CONV), ("BRAF / RNF43 only", SERR), ("both", BOTH), ("neither", NONE_)]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.03, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="right")


def cat(df):
    return np.select([df.wnt_on & ~df.serrated_geno, df.serrated_geno & ~df.wnt_on, df.wnt_on & df.serrated_geno],
                     [c[0] for c in CATS[:3]], CATS[3][0])


def bars(ax, groups, title, fs=9.5, label_counts=True):
    y = np.arange(len(groups))[::-1]
    for yi, (lab, d) in zip(y, groups):
        c = pd.Series(cat(d)).value_counts()
        left = 0
        for name, col in CATS:
            v = c.get(name, 0) / len(d)
            if v:
                ax.barh(yi, v, left=left, color=col, height=0.62, edgecolor="white", lw=0.8)
                if label_counts and v >= 0.06:
                    ax.text(left + v / 2, yi, str(c.get(name, 0)), ha="center", va="center", fontsize=fs,
                            color="white" if name != "neither" else INK)
            left += v
    ax.set_yticks(y, [f"{lab} ({len(d)})" for lab, d in groups])
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1], ["0", "50%", "100%"])
    ax.set_title(title, fontsize=10, loc="left")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main(g1a, figdir):
    g1a, figdir = Path(g1a), Path(figdir)
    style()
    G = pd.read_csv(g1a / "g1a_specimens.tsv", sep="\t")
    P = pd.read_csv(g1a / "g1a_route.tsv", sep="\t")
    M = pd.read_csv(g1a / "g1a_genemap.tsv", sep="\t")
    C = pd.read_csv(g1a / "g1a_calls.tsv", sep="\t")
    m = G.morphology.astype(str)

    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.35], wspace=0.32, hspace=0.42)
    ax = fig.add_subplot(gs[0, 0])
    bars(ax, [("tubular adenoma", G[m == "M82110"]), ("tubulovillous adenoma", G[m == "M82630"]),
              ("serrated lesion", G[m == "M82130"])], "Polyp VCFs by histology")
    ax.legend(handles=[Patch(color=col, label=name) for name, col in CATS], frameon=False, fontsize=8.5, ncol=4,
              loc="upper left", bbox_to_anchor=(-0.02, -0.14))
    tag(ax, "A")

    ax = fig.add_subplot(gs[1, 0])
    bars(ax, [("conventional", P[P.scrna_route == "conventional"]), ("serrated", P[P.scrna_route == "serrated"])],
         "People with a single-cell route (any of their polyp VCFs)")
    ax.set_xlabel("share of VCFs / people")
    tag(ax, "B")

    # C oncoprint
    ax = fig.add_subplot(gs[0, 1])
    genes = [("APC", "truncating"), ("CTNNB1", "hotspot"), ("KRAS", "hotspot"), ("BRAF", "hotspot"),
             ("RNF43", "truncating"), ("AMER1", "truncating"), ("TP53", None), ("FBXW7", None)]
    D = C[C.passes & C.kind.notna() & C.consequence.notna() & C.consequence.ne("synonymous")]
    people = P.sort_values(["scrna_route", "wnt_on", "serrated_geno"], ascending=[True, False, False])
    order = list(people.participant)
    for j, pid in enumerate(order):
        route = people.iloc[j].scrna_route
        for i, (g, k) in enumerate(genes):
            d = D[(D.participant == pid) & (D.gene == g)]
            if k:
                d = d[d.kind == k]
            else:
                d = d[d.kind.isin(["truncating", "missense", "hotspot"]) | (d.gene == "FBXW7")]
            col = (CONV if route == "conventional" else SERR) if len(d) else "#f1eff4"
            ax.add_patch(plt.Rectangle((j, len(genes) - 1 - i), 0.88, 0.82, color=col, lw=0))
    nconv = int((people.scrna_route == "conventional").sum())
    ax.axvline(nconv - 0.06, color=INK, lw=1)
    ax.set_xlim(0, len(order))
    ax.set_ylim(0, len(genes))
    ax.set_yticks(np.arange(len(genes)) + 0.41,
                  [f"{g} {'trunc.' if k == 'truncating' else 'hotspot' if k == 'hotspot' else ''}".strip()
                   for g, k in genes][::-1])
    ax.set_xticks([nconv / 2, nconv + (len(order) - nconv) / 2],
                  [f"conventional ({nconv} people)", f"serrated ({len(order) - nconv})"])
    ax.tick_params(length=0)
    for s in ["left", "bottom"]:
        ax.spines[s].set_visible(False)
    ax.set_title("Driver mutations of the single-cell people (filled = present)", fontsize=10, loc="left")
    tag(ax, "C")

    # D route score
    ax = fig.add_subplot(gs[1, 1])
    mk = {"Wnt-on": "o", "serrated genotype": "^", "both": "s", "neither": "o"}
    lab = {"Wnt-on": "Wnt break", "serrated genotype": "BRAF / RNF43", "both": "both", "neither": "neither"}
    for route, col in [("conventional", CONV), ("serrated", SERR)]:
        for gname in ["Wnt-on", "serrated genotype", "both", "neither"]:
            q = M[(M.route == route) & (M.geno == gname)]
            if not len(q):
                continue
            face = col if gname != "neither" else "white"
            ax.scatter(q.new_share * 100, q.R_whole_lopo, marker=mk[gname], s=46, facecolor=face, edgecolor=col,
                       lw=1.3, label=f"{route[:4]}. polyp, {lab[gname]} ({len(q)})"
                       + (" *" if (M.loc[q.index, "link"] != "same specimen").any() else ""))
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 100)
    ax.set_xticks([0, 1, 5, 10, 100], ["0", "1", "5", "10", "100"])
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvline(5, color=GRID, lw=0.8)
    ax.set_xlabel("new cells in the polyp (ASC or SSC, %)")
    ax.set_ylabel("route score (conventional − serrated genes)")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.text(0.99, 0.02, "* VCF from another polyp of the same person", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=7.5, color=MUTED)
    w = M[(M.geno == "Wnt-on") & (M.route == "conventional")]
    s = M[(M.geno == "serrated genotype") & (M.route == "serrated")]
    ax.set_title(f"Genotype on the gene map: Wnt break R > 0 in {int((w.R_whole_lopo > 0).sum())}/{len(w)}, "
                 f"BRAF / RNF43 R < 0 in {int((s.R_whole_lopo < 0).sum())}/{len(s)}", fontsize=10, loc="left")
    tag(ax, "D")
    figdir.mkdir(parents=True, exist_ok=True)
    out = figdir / "fig46_vcf_drivers.png"
    fig.savefig(out, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)

    # talk version: person-level bars only, large type
    plt.rcParams.update({"font.size": 17})
    fig, ax = plt.subplots(figsize=(11.6, 4.2))
    bars(ax, [("Conventional people", P[P.scrna_route == "conventional"]),
              ("Serrated people", P[P.scrna_route == "serrated"])], "", fs=17)
    ax.tick_params(axis="y", labelsize=18, colors="#221d2b")
    ax.tick_params(axis="x", labelsize=14, colors="#8a8496")
    ax.spines["bottom"].set_color("#8a8496")
    names = {"Wnt break only": "Wnt break (APC, CTNNB1)", "BRAF / RNF43 only": "BRAF V600E", "neither": "neither found"}
    ax.legend(handles=[Patch(color=col, label=names[n]) for n, col in CATS if n in names], frameon=False, fontsize=15,
              ncol=3, loc="upper left", bbox_to_anchor=(-0.02, -0.16))
    out = figdir / "fig46_talk.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
