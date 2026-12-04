"""Extra E1 figure: can the healthy lining alone tell the polyp's route, beyond anatomical site?

Usage: make_extra_e1_figure.py E1_DIR FIGDIR [--test]
Reads e1_people / e1_summary (from extra_route_from_healthy.py); writes FIGDIR/fig33_route_from_healthy.png
(A) people per site and route; (B) pooled leave-one-person-out AUROC: site-only and sex-only baselines
vs healthy-expression models, raw and with site regressed out, bootstrap 95 % CI, grey = 95th
percentile of the within-site shuffled-route null; (C) the same models inside the proximal and the
distal people only, and trained on DIS / tested on VAL.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, NULLC = "#2a78d6", "#eb6834", "#c9c5d2"
SITES = ["hepatic cecum", "ascending colon", "hepatic flexure of colon", "transverse colon",
         "descending colon", "sigmoid colon", "rectum"]
SITE_LABEL = {"hepatic cecum": "cecum", "ascending colon": "ascending", "hepatic flexure of colon": "hep. flexure",
              "transverse colon": "transverse", "descending colon": "descending", "sigmoid colon": "sigmoid",
              "rectum": "rectum"}
BASELINES = [("site7", "site (7 labels)"), ("site2", "proximal / distal"), ("sex", "sex")]
EXPR = [("comp", "cell-state mix"), ("pb_pc", "expression, 5 PCs"), ("pb_genes", "expression, 2,000 genes"),
        ("pb_sel50", "expression, top 50 genes"), ("gs_fold", "polyp gene sets, in fold"),
        ("gs_pooled", "polyp gene sets, pooled*")]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="right")


def panel_counts(ax, people):
    ct = pd.crosstab(people.tissue, people.route).reindex(SITES).fillna(0)
    y = np.arange(len(SITES))[::-1]
    ax.barh(y, ct.conventional, color=CONV, height=0.65, label="conventional")
    ax.barh(y, ct.serrated, left=ct.conventional, color=SERR, height=0.65, label="serrated")
    for yi, (c, s) in zip(y, ct[["conventional", "serrated"]].to_numpy()):
        if c:
            ax.text(c / 2, yi, int(c), ha="center", va="center", color="white", fontsize=8.5)
        if s:
            ax.text(c + s / 2, yi, int(s), ha="center", va="center", color="white", fontsize=8.5)
    ax.set_yticks(y, [SITE_LABEL[s] for s in SITES])
    ax.axhline(2.5, color=MUTED, lw=0.8, ls=(0, (3, 3)))
    xmax = ct.sum(1).max() + 1.2
    ax.text(xmax - 0.1, 2.75, "proximal", ha="right", va="bottom", color=MUTED, fontsize=8.5)
    ax.text(xmax - 0.1, 2.25, "distal", ha="right", va="top", color=MUTED, fontsize=8.5)
    ax.set_xlim(0, xmax)
    ax.set_xlabel("people")
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=8.5)
    ax.set_title("Who has which polyp, by site", loc="left", fontsize=10)


def dot(ax, y, r, color, filled=True, site_tick=True):
    """Light band = 5-95 % of the global shuffled-route null (chance under this procedure);
    dark tick = 95th percentile when route is shuffled only within site (expression models)."""
    if "null_global_auroc_q05" in r.index:
        ax.add_patch(plt.Rectangle((r.null_global_auroc_q05, y - 0.3), r.null_global_auroc_q95 - r.null_global_auroc_q05,
                                   0.6, color=NULLC, alpha=0.55, lw=0, zorder=0))
    ax.plot([r.auroc_lo, r.auroc_hi], [y, y], color=color, lw=1.6, solid_capstyle="round", zorder=2)
    ax.scatter([r.auroc], [y], s=34, zorder=3, color=color if filled else "white", edgecolor=color, lw=1.4)
    if site_tick:
        q = r["null_site_auroc_q95"]
        ax.plot([q, q], [y - 0.32, y + 0.32], color=MUTED, lw=2.2, zorder=1, solid_capstyle="butt")


def panel_pool(ax, S):
    P = S[S.analysis == "POOL"].set_index("model")
    rows = []
    for m, lab in BASELINES:
        rows.append((lab, P.loc[m], INK, True))
    for m, lab in EXPR:
        rows.append((lab, P.loc[m], CONV, True))
        rows.append(("   site removed", P.loc["r_" + m], CONV, False))
    y = np.arange(len(rows))[::-1].astype(float)
    for yi, (lab, r, col, filled) in zip(y, rows):
        dot(ax, yi, r, col, filled, site_tick=col != INK)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=8.5)
    for t, (_, _, _, filled) in zip(ax.get_yticklabels(), rows):
        if not filled:
            t.set_color(MUTED)
    ax.axvline(0.5, color=GRID, lw=1, zorder=0)
    ax.set_xlim(0, 1)
    ax.set_xlabel("AUROC, leave one person out (32 people)")
    ax.set_title("All people: healthy lining vs site alone", loc="left", fontsize=10)
    return y


def panel_strata(ax, S):
    groups = [("PROX", "proximal only"), ("DIST", "distal only"), ("DIS->VAL", "DIS → VAL")]
    models = [("site7", "site"), ("comp", "cell mix"), ("pb_pc", "5 PCs"), ("pb_genes", "2,000 genes"),
              ("gs_fold", "gene sets")]
    ylab, ys, yi = [], [], 0.0
    for g, glab in groups:
        P = S[S.analysis == g].set_index("model")
        n = P.iloc[0]
        for m, lab in models:
            r = P.loc[m]
            dot(ax, -yi, r, INK if m == "site7" else CONV, True, site_tick=m != "site7")
            ylab.append(lab)
            ys.append(-yi)
            yi += 1
        ax.text(0.01, -yi + len(models) + 0.75, f"{glab}  ({int(n.n_conv)} conv / {int(n.n_serr)} serr)",
                fontsize=8.5, color=MUTED, va="bottom", ha="left", transform=ax.get_yaxis_transform())
        yi += 1.4
    ax.set_yticks(ys, ylab, fontsize=8.5)
    ax.axvline(0.5, color=GRID, lw=1, zorder=0)
    ax.set_xlim(0, 1)
    ax.set_ylim(-yi + 1.0, 1.5)
    ax.set_xlabel("AUROC")
    ax.set_title("Inside one site group, and DIS → VAL", loc="left", fontsize=10)


def main(e1_dir, figdir, test=False):
    style()
    t = "_test" if test else ""
    e1_dir, figdir = Path(e1_dir), Path(figdir)
    people = pd.read_csv(e1_dir / f"e1_people{t}.tsv", sep="\t")
    S = pd.read_csv(e1_dir / f"e1_summary{t}.tsv", sep="\t")
    fig = plt.figure(figsize=(13.2, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.15, 1.0], wspace=0.55, left=0.075, right=0.985, top=0.88,
                          bottom=0.17)
    ax = [fig.add_subplot(gs[i]) for i in range(3)]
    panel_counts(ax[0], people)
    panel_pool(ax[1], S)
    panel_strata(ax[2], S)
    for a, l in zip(ax, "ABC"):
        tag(a, l)
    fig.text(0.075, 0.015, "Dot = AUROC (leave one person out), line = 95% bootstrap interval over people. Light band = 5\u201395% of AUROC "
             "with route shuffled (for site and sex it sits below 0.5);\ndark tick = 95th percentile with route shuffled only "
             "within site.  * pooled sets were defined on these people's polyps (not held out).",
             fontsize=8.3, color=MUTED)
    out = figdir / f"fig33_route_from_healthy{t}.png"
    fig.savefig(out, dpi=220)
    print(out)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:2], test="--test" in sys.argv)
