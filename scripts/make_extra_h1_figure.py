"""Extra H1 figure: specimen-level polyp call and route call.

Usage: make_extra_h1_figure.py H1_DIR FIGDIR
Reads h1_units.tsv, h1_eval.tsv, h1_route_specimens.tsv, h1_route_accuracy.tsv (extra_specimen_call.py
analyse); writes FIGDIR/fig42_specimen_call.png.
(A) own reference = half of one healthy specimen (PCA): share of a specimen's cells beyond the
    reference 95th percentile, for held-out cells of that same specimen, a second healthy specimen,
    and polyps; dashed = median leave-one-person-out threshold (95th percentile of other people's
    second specimens).
(B) the same share with other people's healthy cells as reference (PCA kNN), every healthy specimen.
(C) specimen AUROC, polyp vs the same 17 second healthy specimens (filled) for every score;
    open = vs the circular comparator (own: held-out cells of the reference specimen; other: all 49
    healthy specimens); bars = person bootstrap 95 % CI.
(D) specimen score (other-people reference) against the polyp's new-cell share (ASC or SSC).
(E) route score (conventional-only minus serrated-only gene set, sets refit without the person)
    against new-cell share; marker = route call wrong.
(F) route call accuracy, polyps with >= 5 % vs < 5 % new cells.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, HEAL, HEAL2 = "#2a78d6", "#eb6834", "#a9a6b3", "#6e6980"


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.03, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="right")


def strip(ax, groups, thr, auc_txt, title):
    rng = np.random.default_rng(0)
    for i, (lab, vals, col) in enumerate(groups):
        x = i + rng.uniform(-0.18, 0.18, len(vals))
        ax.scatter(x, vals, s=18, color=col, alpha=0.85, lw=0)
        ax.plot([i - 0.28, i + 0.28], [np.median(vals)] * 2, color=INK, lw=1.4)
    ax.axhline(thr, color=MUTED, ls=(0, (4, 3)), lw=1)
    ax.set_xticks(range(len(groups)), [g[0] for g in groups])
    ax.set_ylim(-0.03, 1.0)
    ax.set_ylabel("share of cells unlike healthy")
    ax.set_title(title, fontsize=10, loc="left")
    ax.text(0.98, 0.97, auc_txt, transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color=INK)


def main(h1, figdir):
    h1, figdir = Path(h1), Path(figdir)
    style()
    U = pd.read_csv(h1 / "h1_units.tsv", sep="\t")
    E = pd.read_csv(h1 / "h1_eval.tsv", sep="\t")
    R = pd.read_csv(h1 / "h1_route_specimens.tsv", sep="\t")
    A = pd.read_csv(h1 / "h1_route_accuracy.tsv", sep="\t")

    def ev(cfg, hk, route="any", m="frac05"):
        return E[(E.config == cfg) & (E.healthy_kind == hk) & (E.route == route) & (E.metric == m)].iloc[0]

    fig, axs = plt.subplots(2, 3, figsize=(16, 9.6), gridspec_kw=dict(wspace=0.62, hspace=0.58))
    # A own reference, one healthy specimen
    d = U[U.config == "pca_own1"]
    g = [("same\nspecimen", d[d.kind == "A_ho"].frac05, HEAL), ("second\nhealthy", d[d.kind == "B"].frac05, HEAL2),
         ("conv.\npolyp", d[(d.kind == "polyp") & (d.route == "conventional")].frac05, CONV),
         ("serr.\npolyp", d[(d.kind == "polyp") & (d.route == "serrated")].frac05, SERR)]
    eB, eA = ev("pca_own1", "B"), ev("pca_own1", "A_ho")
    strip(axs[0, 0], g, d.loc[d.kind == "polyp", "frac05_thr95_B"].median(),
          f"AUROC vs same {eA.auroc:.2f}\nvs second {eB.auroc:.2f}", "Own reference: one healthy specimen")
    tag(axs[0, 0], "A")
    # B other people's reference
    d = U[U.config == "pca_knn"]
    g = [("healthy\nspecimens", d[d.kind == "healthy"].frac05, HEAL2),
         ("conv.\npolyp", d[(d.kind == "polyp") & (d.route == "conventional")].frac05, CONV),
         ("serr.\npolyp", d[(d.kind == "polyp") & (d.route == "serrated")].frac05, SERR)]
    e = ev("pca_knn", "healthy")
    strip(axs[0, 1], g, d.loc[d.kind == "polyp", "frac05_thr95_healthy"].median(),
          f"AUROC {e.auroc:.2f}\nsens. {e.sens95:.2f}, spec. {e.spec95:.2f}", "Other people's healthy cells")
    tag(axs[0, 1], "B")
    # C AUROC dot plot
    ax = axs[0, 2]
    rows = [("q_err_own", "own, scArches error*", "B", "A_ho"), ("q_dist_own", "own, scArches dist.*", "B", "A_ho"),
            ("pca_own_all", "own, PCA all healthy*", "B", "A_ho"), ("pca_own1", "own, PCA one specimen", "B", "A_ho"),
            ("pca_knn", "others, PCA kNN", "Bset", "healthy"), ("recon_err", "others, VAE error", "Bset", "healthy"),
            ("recon_lat", "others, VAE dist.", "Bset", "healthy"), ("sup_lr", "others, classifier", "Bset", "healthy")]
    for i, (cfg, lab, fair, circ) in enumerate(rows):
        y = len(rows) - 1 - i
        f, c = ev(cfg, fair), ev(cfg, circ)
        col = INK if cfg != "sup_lr" else MUTED
        ax.plot([f.auroc_lo, f.auroc_hi], [y, y], color=col, lw=1.2)
        ax.scatter(f.auroc, y, color=col, s=36, zorder=3)
        ax.scatter(c.auroc, y, facecolor="white", edgecolor=col, s=36, zorder=3)
    ax.set_yticks(range(len(rows)), [r[1] for r in rows][::-1])
    ax.axhline(3.5, color=GRID, lw=0.8)
    ax.axvline(0.5, color=GRID, lw=0.8)
    ax.set_xlim(0.5, 1.01)
    ax.set_xlabel("specimen AUROC, polyp vs healthy")
    ax.scatter([], [], color=INK, s=30, label="vs second healthy specimen (17)")
    ax.scatter([], [], facecolor="white", edgecolor=INK, s=30, label="vs same specimen / all healthy")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(-0.02, -0.12))
    ax.text(-0.02, -0.31, "* second specimen partly in the reference; grey = uses labels", transform=ax.transAxes,
            ha="left", va="top", fontsize=7.5, color=MUTED)
    ax.set_title("Which reference holds up", fontsize=10, loc="left")
    tag(ax, "C")
    # D score vs new-cell share
    ax = axs[1, 0]
    d = U[(U.config == "pca_knn") & (U.kind == "polyp")]
    for route, col in [("conventional", CONV), ("serrated", SERR)]:
        q = d[d.route == route]
        hit = q.frac05 > q.frac05_thr95_healthy
        ax.scatter(q.new_share[hit] * 100, q.frac05[hit], color=col, s=26, lw=0, label=f"{route[:4]}., called")
        ax.scatter(q.new_share[~hit] * 100, q.frac05[~hit], facecolor="white", edgecolor=col, s=26,
                   label=f"{route[:4]}., missed")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 100)
    ax.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.axvline(5, color=GRID, lw=0.8)
    ax.axhline(d.frac05_thr95_healthy.median(), color=MUTED, ls=(0, (4, 3)), lw=1)
    ax.set_xlabel("new cells in the polyp (ASC or SSC, %)")
    ax.set_ylabel("share of cells unlike healthy")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("Polyps with few new cells are missed", fontsize=10, loc="left")
    tag(ax, "D")
    # E route score vs new-cell share
    ax = axs[1, 1]
    for route, col in [("conventional", CONV), ("serrated", SERR)]:
        q = R[R.route == route]
        wrong = (q.R_whole_lopo > 0) != (route == "conventional")
        ax.scatter(q.new_share[~wrong] * 100, q.R_whole_lopo[~wrong], color=col, s=26, lw=0, label=route)
        ax.scatter(q.new_share[wrong] * 100, q.R_whole_lopo[wrong], color=col, marker="x", s=36, lw=1.4)
    ax.scatter([], [], color=MUTED, marker="x", s=30, label="wrong route")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 100)
    ax.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvline(5, color=GRID, lw=0.8)
    ax.set_xlabel("new cells in the polyp (ASC or SSC, %)")
    ax.set_ylabel("route score (conventional − serrated)")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("Route call per polyp (genes held out)", fontsize=10, loc="left")
    tag(ax, "E")
    # F route accuracy by new-cell share
    ax = axs[1, 2]
    items = [("R_whole_lopo", "genes, whole"), ("R_flagfb_pca_knn_lopo", "genes, flagged cells"),
             ("R_delta_lopo", "genes − own healthy"), ("R_whole_marker", "10 markers")]
    y = np.arange(len(items))[::-1]
    a = A.set_index("score")
    hi = [a.loc[k, "acc_sign_high_new"] for k, _ in items]
    lo = [a.loc[k, "acc_sign_low_new"] for k, _ in items]
    ax.barh(y + 0.19, hi, height=0.36, color=INK, label=f"≥ 5 % new cells ({int(a.loc['R_whole_lopo', 'n'] - a.loc['R_whole_lopo', 'n_low_new'])})")
    ax.barh(y - 0.19, lo, height=0.36, color=HEAL, label=f"< 5 % new cells ({int(a.loc['R_whole_lopo', 'n_low_new'])})")
    for yi, h, l in zip(y, hi, lo):
        ax.text(h + 0.01, yi + 0.19, f"{h:.2f}", va="center", fontsize=8)
        ax.text(l + 0.01, yi - 0.19, f"{l:.2f}", va="center", fontsize=8)
    ax.set_yticks(y, [lab for _, lab in items])
    ax.axvline(0.5, color=GRID, lw=0.8)
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("route call accuracy")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(-0.02, -0.12), ncol=1)
    ax.set_title("Route needs new cells", fontsize=10, loc="left")
    tag(ax, "F")
    figdir.mkdir(parents=True, exist_ok=True)
    out = figdir / "fig42_specimen_call.png"
    fig.savefig(out, dpi=170, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
