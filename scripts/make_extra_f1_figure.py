"""fig35_drivers.png for extra F1: driver mutations against route and the single-cell picture.

A  driver calls in the 8 bulk WES polyp samples (7 people), by route
B  sanity check of the calls in the carcinomas: BRAF / KRAS / APC by MSI vs MSS (22 people)
C  polyp-minus-own-healthy gene-set scores for every paired scRNA person; WES people labelled
D  strongest driver VAF vs share of the route's new cell type in the scRNA polyp

Usage: python make_extra_f1_figure.py F1_DIR FIG_DIR   (reads the tables from extra_drivers.py)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, FAINT = "#2a78d6", "#eb6834", "#e4e1ea"
ROUTE_COLOR = {"conventional": CONV, "serrated": SERR}
TRUNC_C, HOT_C = "#1d1a29", "#8c8799"
ROWS = ["APC", "CTNNB1", "KRAS", "BRAF"]
COLS = [("MAP.01938_polyp", "1938\nTVA"), ("MAP.10711_polyp", "10711\nTA"), ("MAP.07862_polyp", "7862\nTA"),
        ("WD86055", "other\nperson*"),
        ("MAP.08622_polyp_1", "8622\nSSL a"), ("MAP.08622_polyp_2", "8622\nSSL b"),
        ("MAP.07663_polyp", "7663\nSSL"), ("MAP.06134_polyp", "6134\nHP")]
GENO = {"HTA11_1938": "APC, KRAS", "HTA11_10711": "APC", "HTA11_7862": "CTNNB1", "HTA11_8622": "BRAF",
        "HTA11_7663": "none called", "HTA11_6134": "none called"}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")


def first_vaf(cell):
    """'p.R1096X (0.30); p.M1413Ifs*7 (0.29)' -> 0.30 (largest)"""
    if not isinstance(cell, str) or not cell:
        return None
    return max(float(x.split("(")[1].rstrip(")")) for x in cell.split("; "))


def panel_oncoplot(ax, pdv):
    pdv = pdv.set_index("sample")
    for j, (s, lab) in enumerate(COLS):
        r = pdv.loc[s]
        ax.add_patch(Rectangle((j + 0.05, -0.75), 0.9, 0.3, fc=ROUTE_COLOR[r.route], ec="none"))
        for i, g in enumerate(ROWS):
            cell = r[g]
            v = first_vaf(cell)
            if v is None:
                ax.add_patch(Rectangle((j + 0.05, i + 0.05), 0.9, 0.9, fc=FAINT, ec="none"))
                continue
            trunc = g == "APC"
            ax.add_patch(Rectangle((j + 0.05, i + 0.05), 0.9, 0.9, fc=TRUNC_C if trunc else HOT_C, ec="none"))
            n = cell.count(";") + 1
            ax.text(j + 0.5, i + 0.5, f"{v:.2f}" + ("\n×2" if n > 1 else ""), ha="center", va="center",
                    color="white", fontsize=8.5)
    ax.set_xlim(0, len(COLS)); ax.set_ylim(len(ROWS), -0.8)
    ax.set_yticks(np.arange(len(ROWS)) + 0.5, ROWS, fontsize=10, color=INK)
    ax.set_xticks(np.arange(len(COLS)) + 0.5, [c[1] for c in COLS], fontsize=8.5, color=INK)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.text(2.0, -0.95, "conventional", ha="center", va="bottom", color=CONV, fontsize=10)
    ax.text(6.0, -0.95, "serrated", ha="center", va="bottom", color=SERR, fontsize=10)
    ax.set_ylim(len(ROWS), -1.4)
    ax.set_title("Driver calls in the polyps (number = VAF)", loc="left", color=INK, fontsize=11)
    ax.text(0, -0.2, "dark: truncating   grey: hotspot   *no scRNA", transform=ax.transAxes, fontsize=8.5,
            color=MUTED, va="top")


def panel_carcinoma(ax, cp):
    feats = [("braf_v600e", "BRAF V600E"), ("kras_hotspot", "KRAS hotspot"), ("apc_trunc", "APC truncating")]
    x = np.arange(len(feats))
    for k, (st, col) in enumerate([("MSS", MUTED), ("MSI", INK)]):
        sub = cp[cp.msi_status == st]
        vals = [100 * sub[f].mean() for f, _ in feats]
        b = ax.bar(x + (k - 0.5) * 0.36, vals, 0.34, color=col, label=f"{st} cancers ({len(sub)} people)")
        for xi, f, v in zip(x, feats, vals):
            ax.text(xi + (k - 0.5) * 0.36, v + 2, f"{int(sub[f[0]].sum())}", ha="center", fontsize=9, color=INK)
    ax.set_xticks(x, [f[1] for f in feats], fontsize=9.5, color=INK)
    ax.set_ylim(0, 100); ax.set_ylabel("% of people")
    ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax.set_title("Check: the same calls in the cancers", loc="left", color=INK, fontsize=11)


def panel_scores(ax, pp):
    pp = pp[pp.d_conv_only.notna()]
    for route, col in ROUTE_COLOR.items():
        a = pp[(pp.route == route) & ~pp.has_wes]
        ax.scatter(a.d_conv_only, a.d_serr_only, s=28, color=col, alpha=0.3, lw=0)
    w = pp[pp.has_wes]
    off = {"HTA11_1938": (8, 6), "HTA11_7862": (8, -12), "HTA11_8622": (8, 2), "HTA11_6134": (8, -10),
           "HTA11_7663": (8, 4)}
    for idx, r in w.iterrows():
        ax.scatter(r.d_conv_only, r.d_serr_only, s=80, color=ROUTE_COLOR[r.route], ec=INK, lw=1.2, zorder=3)
        ax.annotate(f"{r.person.replace('HTA11_', '')}  {GENO[r.person]}", (r.d_conv_only, r.d_serr_only), xytext=off.get(r.person, (6, 4)),
                    textcoords="offset points", fontsize=9, color=INK)
    lim = [min(pp.d_conv_only.min(), pp.d_serr_only.min()) - 0.2, max(pp.d_conv_only.max(), pp.d_serr_only.max()) + 0.3]
    ax.plot(lim, lim, color=GRID, lw=1, zorder=0)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("conventional-only genes, polyp − own healthy")
    ax.set_ylabel("serrated-only genes, polyp − own healthy")
    ax.set_title("Genotype on the single-cell route picture", loc="left", color=INK, fontsize=11)
    ax.text(0.98, 0.02, "faint: paired people without WES", transform=ax.transAxes, fontsize=8.5,
            color=MUTED, va="bottom", ha="right")


def panel_purity(ax, pur, pp):
    route = pp.drop_duplicates("person").set_index("person").route
    for person, r in pur.iterrows():
        col = ROUTE_COLOR[route[person]]
        x = r.driver_vaf_max if pd.notna(r.driver_vaf_max) else 0.0
        hollow = pd.isna(r.driver_vaf_max)
        ax.scatter(x, r.scRNA_route_cell_polyp_pct, s=80, color="white" if hollow else col, ec=col, lw=1.8, zorder=3)
        lab = f"{person.replace('HTA11_', '')}  {GENO[person]}"
        dx, ha = (8, "left")
        if person == "HTA11_1938":
            dx, ha = (-8, "right")
        dy = {"HTA11_7663": 9, "HTA11_7862": -13}.get(person, -3)
        if person == "HTA11_7663":
            dx = 2
        ax.annotate(lab, (x, r.scRNA_route_cell_polyp_pct), xytext=(dx, dy),
                    textcoords="offset points", fontsize=9, ha=ha, color=INK)
    ax.set_xlim(-0.02, 0.4); ax.set_ylim(-5, 90)
    ax.set_xlabel("strongest driver VAF in the bulk polyp DNA")
    ax.set_ylabel("% new route cells in the scRNA polyp")
    ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_title("More driver DNA, more new cells", loc="left", color=INK, fontsize=11)
    ax.text(0.02, 0.98, "4 people with a driver; hollow: none called (x = 0)", transform=ax.transAxes, fontsize=8.5, color=MUTED, va="top")


def main(f1_dir, fig_dir):
    f1 = Path(f1_dir)
    style()
    pdv = pd.read_csv(f1 / "f1_polyp_drivers.tsv", sep="\t")
    cp = pd.read_csv(f1 / "f1_carcinoma_people.tsv", sep="\t", index_col=0)
    pp = pd.read_csv(f1 / "f1_scrna_people.tsv", sep="\t", index_col=0)
    pur = pd.read_csv(f1 / "f1_purity_people.tsv", sep="\t", index_col=0)
    fig, axes = plt.subplots(2, 2, figsize=(13, 10.5), dpi=220,
                             gridspec_kw=dict(hspace=0.38, wspace=0.28, height_ratios=[0.85, 1]))
    panel_oncoplot(axes[0, 0], pdv); tag(axes[0, 0], "A")
    panel_carcinoma(axes[0, 1], cp); tag(axes[0, 1], "B")
    panel_scores(axes[1, 0], pp); tag(axes[1, 0], "C")
    panel_purity(axes[1, 1], pur, pp); tag(axes[1, 1], "D")
    out = Path(fig_dir) / "fig35_drivers.png"
    fig.savefig(out, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
