"""Extra F3 figure: the neighbourhood around the epithelium, by route (figures/fig37_neighbourhood.png).

a  non-epithelial cells, polyp - own healthy, share of non-epithelial cells (6 + 6 people)
b  the same people, cells per 100 epithelial cells of the same specimens
c  epithelial pseudobulk, polyp - own healthy (19 + 15 people), log2 CPM programme score
d  Visium, polyp / normal spots per section (2 + 2 sections), region pseudobulk log2 ratio
e  Visium positive control: lymphoid follicle / polyp spots (2 sections)
f  Visium, lymphoid spot score against signed distance to the polyp boundary (6 sections)

Usage: make_extra_f3_figure.py F3_DIR FIGDIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR = "#2a78d6", "#eb6834"
RC = {"conventional": CONV, "serrated": SERR}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.08, 1.04, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom",
            ha="right")


def strip(ax, dl, measures, labels, scale=1.0, seed=0, ylo=None):
    """Paired deltas as dots, conventional left / serrated right of each measure, median bar.
    Points below ylo are drawn at the limit as a down-triangle with their value."""
    rng = np.random.default_rng(seed)
    for i, m in enumerate(measures):
        for j, route in enumerate(("conventional", "serrated")):
            x = dl[(dl.measure == m) & (dl.route == route)].delta.to_numpy() * scale
            pos = i + (j - 0.5) * 0.36
            jit = pos + rng.uniform(-0.07, 0.07, len(x))
            low = (x < ylo) if ylo is not None else np.zeros(len(x), bool)
            ax.scatter(jit[~low], x[~low], s=16, color=RC[route], alpha=0.8, lw=0, zorder=3)
            for xx, yy in zip(jit[low], x[low]):
                ax.scatter(xx, ylo, s=26, marker="v", color=RC[route], lw=0, zorder=3, clip_on=False)
                ax.text(xx + 0.08, ylo, f"{yy:.0f}", fontsize=7, color=RC[route], va="center")
            if len(x):
                ax.plot([pos - 0.13, pos + 0.13], [np.median(x)] * 2, color=INK, lw=1.6, zorder=4)
                up = int((x > 0).sum())
                ax.text(pos, 1.0, f"{up}/{len(x)}", transform=ax.get_xaxis_transform(), ha="center",
                        va="bottom", fontsize=6.5, color=RC[route])
    ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
    ax.set_xticks(range(len(measures)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_xlim(-0.6, len(measures) - 0.4)
    if ylo is not None:
        ax.set_ylim(bottom=ylo * 1.08)


def main(f3, figdir):
    f3, figdir = Path(f3), Path(figdir)
    style()
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 7.8), gridspec_kw=dict(hspace=0.55, wspace=0.32))
    (a, b, c), (d, e, f) = axes

    comp = pd.read_csv(f3 / "f3_composition_paired_deltas.tsv", sep="\t")
    strip(a, comp, ["T", "cytoT", "CD8T_of_T", "B"],
          ["T/NK", "cyto-\ntoxic", "CD8\nof T/NK", "B"], scale=100)
    a.set_ylabel("polyp − own healthy\n(% points)")
    a.set_title("Immune share, 6 + 6 people", loc="left", fontsize=10, pad=14)
    tag(a, "a")

    strip(b, comp, ["nonepi_per_epi", "T_per_epi", "cytoT_per_epi"],
          ["all non-\nepithelial", "T/NK", "cytotoxic\nT/NK"], scale=100, ylo=-15)
    b.set_ylabel("polyp − own healthy\n(cells per 100 epithelial cells)")
    b.set_title("Immune density, same people", loc="left", fontsize=10, pad=14)
    tag(b, "b")

    epi = pd.read_csv(f3 / "f3_epithelial_paired_deltas.tsv", sep="\t").rename(columns={"programme": "measure"})
    strip(c, epi, ["cytotoxic", "interferon", "mhc1", "mhc2"],
          ["cytotoxic\ngenes", "inter-\nferon", "MHC-I", "MHC-II"])
    c.set_ylabel("polyp − own healthy\n(log2 CPM)")
    c.set_title("Epithelial pseudobulk, 19 + 15 people", loc="left", fontsize=10, pad=14)
    tag(c, "c")

    rc = pd.read_csv(f3 / "f3_visium_region_contrasts.tsv", sep="\t")
    progs = ["cytocall", "interferon", "mhc1", "mhc2", "lymphoid"]
    labels = ["cyto-\ntoxic", "inter-\nferon", "MHC-I", "MHC-II", "lym-\nphoid"]
    sec = rc.dropna(subset=["log2_adenoma_over_normal_lymphoid"])
    for i, p in enumerate(progs):
        for k, (_, r) in enumerate(sec.iterrows()):
            off = (-0.2, -0.07, 0.07, 0.2)[k]
            d.scatter(i + off, r[f"log2_adenoma_over_normal_{p}"], s=26, color=RC[r.route], lw=0, zorder=3)
    d.axhline(0, color=MUTED, lw=0.8)
    d.set_xticks(range(len(progs)))
    d.set_xticklabels(labels, fontsize=8)
    d.set_ylabel("log2 polyp / normal spots")
    d.set_title("Tissue sections, 2 + 2", loc="left", fontsize=10, pad=14)
    tag(d, "d")

    fol = rc.dropna(subset=["log2_follicle_over_adenoma_lymphoid"])
    pf = ["lymphoid", "mhc2", "cytocall"]
    for i, p in enumerate(pf):
        for k, (_, r) in enumerate(fol.iterrows()):
            e.scatter(i + (k - 0.5) * 0.25, r[f"log2_follicle_over_adenoma_{p}"], s=30, color=RC[r.route],
                      lw=0, zorder=3)
    e.axhline(0, color=MUTED, lw=0.8)
    e.set_xticks(range(len(pf)))
    e.set_xticklabels(["lymphoid", "MHC-II", "cytotoxic\ngenes"])
    e.set_xlim(-0.6, len(pf) - 0.4)
    e.set_ylabel("log2 follicle / polyp spots")
    e.set_title("Control: lymphoid follicles", loc="left", fontsize=10, pad=14)
    tag(e, "e")

    bins = pd.read_csv(f3 / "f3_visium_distance_bins.tsv", sep="\t")
    bins = bins[(bins.n >= 5) & bins.bin.between(-8, 8)]
    for cap, g in bins.groupby("capture"):
        g = g.sort_values("bin")
        f.plot(g.bin, g.lymphoid, color=RC[g.route.iloc[0]], lw=1.3, alpha=0.85)
    f.axvline(0, color=MUTED, lw=0.8, ls="--")
    f.set_xticks(range(-8, 9, 4))
    f.set_xlabel("spot spacings from polyp edge\n(− outside, + inside)")
    f.set_ylabel("lymphoid score (spot mean)")
    f.set_title("Distance to the polyp, 6 sections", loc="left", fontsize=10, pad=14)
    tag(f, "f")

    handles = [plt.Line2D([], [], marker="o", ls="", color=CONV, label="conventional"),
               plt.Line2D([], [], marker="o", ls="", color=SERR, label="serrated")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
    for ax in axes.ravel():
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    out = figdir / "fig37_neighbourhood.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
