"""Detect-arm figures from the derived/detect tables (seconds).

fig23_detect_benchmark  D1 + D3: per held-out person AUROC, polyp vs own healthy and new cells vs
                        other polyp cells, for the main scores (leave-one-person-out)
fig24_detect_fdr        D2: conformal p-values, BH 10 % within person: share flagged among the
                        held-out healthy half, other polyp cells and new cells
fig25_detect_genes      D4: genes the healthy model cannot rebuild; share that are paired-DE hits

Usage: make_detect_figures.py DETECT_DIR FIGDIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, HEALTHY = "#2a78d6", "#eb6834", "#9a95a8"
ROUTE_COLOR = {"conventional": CONV, "serrated": SERR}
ROUTES = ["conventional", "serrated"]

SCORES = [("10-23 anomaly", "pca", "PCA\ndistance"),
          ("recon all", "recon_cal", "VAE\nerror"),
          ("recon hvg_all", "latent", "VAE\ndistance"),
          ("query healthy", "own_recon_cal", "VAE error,\nown ref."),
          ("D3 supervised", "pca_own_all", "PCA dist.,\nown ref."),
          ("query all", "all_dist_own", "VAE dist.,\nown ref."),
          ("D3 supervised", "sup_lr", "classifier\n(labels)")]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def strips(ax, tests, metric, rng, floor=None):
    for i, (run, score, _) in enumerate(SCORES):
        for j, route in enumerate(ROUTES):
            v = tests[(tests.run == run) & (tests.score == score) & (tests.setting == "lopo") &
                      (tests.route == route)][metric].dropna()
            if v.empty:
                continue
            x = i + (j - 0.5) * 0.36
            ax.scatter(x + rng.uniform(-0.08, 0.08, len(v)), v, s=20, c=ROUTE_COLOR[route], lw=0.5,
                       ec="white", alpha=0.9, zorder=3)
            ax.plot([x - 0.14, x + 0.14], [v.median()] * 2, color=INK, lw=2.4, zorder=4)
    ax.axhline(0.5, color=MUTED, lw=1, ls="--", zorder=1)
    if floor is not None:
        ax.axhspan(0.5, floor, color=GRID, alpha=0.55, lw=0, zorder=0)
    ax.axvline(len(SCORES) - 1.5, color=GRID, lw=1.2)
    ax.set_xticks(range(len(SCORES)), [s[2] for s in SCORES], fontsize=11.5)
    ax.set_xlim(-0.6, len(SCORES) - 0.4)
    ax.set_ylim(0.0, 1.03)


def fig23(D, F):
    tests = pd.read_csv(D / "d1_tests.tsv", sep="\t")
    spec = pd.read_csv(D / "d1_specimen.tsv", sep="\t")
    floor = spec[spec.setting == "lopo"].auroc_folded.median()
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.2), dpi=220)
    strips(axes[0], tests, "auroc", rng, floor)
    axes[0].set_ylabel("AUROC")
    axes[0].set_title("Polyp vs the same person's healthy cells", loc="left", fontsize=15)
    axes[0].text(1.4, 0.08, f"shaded band: two healthy samples of one person\n(median separation {floor:.2f})",
                 color=MUTED, fontsize=11, va="center")
    strips(axes[1], tests, "auroc_new", rng)
    axes[1].set_title("New cells (ASC / SSC) vs other polyp cells", loc="left", fontsize=15)
    for r, c in ROUTE_COLOR.items():
        axes[1].scatter([], [], s=40, c=c, label=r)
    axes[1].legend(frameon=False, loc="lower left", fontsize=12)
    fig.tight_layout(w_pad=3)
    fig.savefig(F / "fig23_detect_benchmark.png")
    plt.close(fig)


def fig24(D, F):
    t = pd.read_csv(D / "d2_tests.tsv", sep="\t")
    s = pd.read_csv(D / "d2_summary.tsv", sep="\t")
    q = 0.10
    prim = t[(t.config == "query healthy") & (t.setting == "lopo") & (t.axis == "err") & (t.q == q)]
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), dpi=220, gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axes[0]
    cols = [("fpr", "own healthy\n(held out)"), ("other_flag", "other\npolyp cells"), ("new_flag", "new cells\n(ASC / SSC)")]
    for i, (c, _) in enumerate(cols):
        for j, route in enumerate(ROUTES):
            v = prim[prim.route == route][c].dropna()
            x = i + (j - 0.5) * 0.34
            color = HEALTHY if c == "fpr" else ROUTE_COLOR[route]
            ax.scatter(x + rng.uniform(-0.07, 0.07, len(v)), v, s=22, c=color, lw=0.5, ec="white", zorder=3)
            ax.plot([x - 0.13, x + 0.13], [v.median()] * 2, color=INK, lw=2.4, zorder=4)
    ax.axhline(q, color=MUTED, lw=1, ls="--")
    ax.text(2.45, q + 0.015, "10 %", color=MUTED, fontsize=11, ha="right")
    ax.set_xticks(range(3), [c[1] for c in cols])
    ax.set_ylim(-0.03, 1.03)
    ax.set_ylabel("share of cells flagged")
    ax.set_title("VAE error, own reference, FDR 10 %", loc="left", fontsize=15)
    ax = axes[1]
    configs = [("query healthy", "err", "VAE error,\nown ref."), ("query healthy", "lat", "VAE dist.,\nown ref."),
               ("query healthy", "cauchy", "both,\ncombined"), ("query all", "lat", "VAE dist., own ref.\n(all-cell model)"),
               ("PCA own-ref", "lat", "PCA dist.,\nown ref.")]
    w = 0.36
    for j, route in enumerate(ROUTES):
        vals, fprs = [], []
        for cfg, axis, _ in configs:
            r = s[(s.config == cfg) & (s.axis == axis) & (s.q == q) & (s.setting == "lopo") & (s.route == route)]
            vals.append(r.new_flag_med.iloc[0] if len(r) else np.nan)
            fprs.append(r.fpr_pooled.iloc[0] if len(r) else np.nan)
        x = np.arange(len(configs)) + (j - 0.5) * w
        ax.bar(x, vals, w * 0.92, color=ROUTE_COLOR[route], label=f"{route}: {'ASC' if j == 0 else 'SSC'}")
        for xi, f, v in zip(x, fprs, vals):
            ax.text(xi, -0.075, "–" if np.isnan(f) else f"{f:.2f}", ha="center", fontsize=9.5, color=MUTED)
            if not np.isnan(v):
                ax.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=9.5, color=INK)
    ax.text(0.0, 1.0, "gray numbers below: share of held-out healthy cells flagged", transform=ax.transAxes,
            fontsize=10.5, color=MUTED, va="top")
    ax.set_xticks(range(len(configs)), [c[2] for c in configs], fontsize=11.5)
    ax.set_ylim(-0.12, 1.22)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("new cells flagged (median person)")
    ax.set_title("Which score finds the new cells", loc="left", fontsize=15)
    ax.legend(frameon=False, loc="upper right", fontsize=11.5, ncol=2, bbox_to_anchor=(1.0, 0.95))
    fig.tight_layout(w_pad=3)
    fig.savefig(F / "fig24_detect_fdr.png")
    plt.close(fig)


def fig25(D, F):
    top = pd.read_csv(D / "d4_top_genes.tsv", sep="\t").fillna("")
    tests = pd.read_csv(D / "d4_tests.tsv", sep="\t")
    fig = plt.figure(figsize=(17, 7.2), dpi=220)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.55)
    for k, route in enumerate(ROUTES):
        ax = fig.add_subplot(gs[0, k])
        g = top[(top.run == "all") & (top.route == route)].head(18).iloc[::-1]
        hit = ((g.de_DIS != "") | (g.de_VAL != "")).to_numpy()
        noise = (g.noise != "").to_numpy()
        colors = [HEALTHY if n else ROUTE_COLOR[route] for n in noise]
        ax.barh(range(len(g)), g.people, color=colors, alpha=1.0, height=0.72,
                hatch=None)
        for y, (h, c) in enumerate(zip(hit, g.people)):
            if not h:
                ax.barh(y, c, color="white", ec=colors[y], lw=1.4, height=0.72)
        ax.set_yticks(range(len(g)), [x if not x.startswith("ENSG") else "ENSG…" + x[-5:] for x in g.gene], fontsize=11)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.set_xlabel(f"people with gene in top 30 (of {int(g.n_tests.iloc[0])})", fontsize=11.5)
        ax.set_title(f"{route}", loc="left", fontsize=15, color=ROUTE_COLOR[route])
    ax = fig.add_subplot(gs[0, 2])
    runs = [("all", "VAE, all genes"), ("detected", "VAE, detected"), ("hvg_all", "VAE, 2,000 HVG"),
            ("pb_lfc", "fold change"), ("pb_diff", "count difference")]
    w = 0.36
    for j, route in enumerate(ROUTES):
        obs = [tests[(tests.run == r) & (tests.route == route)].cross_obs_tested.median() for r, _ in runs]
        exp = [tests[(tests.run == r) & (tests.route == route)].cross_matched_exp.median() for r, _ in runs]
        y = np.arange(len(runs)) + (j - 0.5) * w
        ax.barh(y, obs, w * 0.92, color=ROUTE_COLOR[route], label=route)
        ax.scatter(exp, y, marker="|", s=110, c=INK, lw=2, zorder=4, label="random (same expression)" if j else None)
    ax.set_yticks(range(len(runs)), [r[1] for r in runs], fontsize=11.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.2, 0.4, 0.6])
    ax.set_xlabel("top genes that are DE hits\nin the other cohort (median person)", fontsize=11.5)
    ax.set_title("Rediscovery", loc="left", fontsize=15)
    ax.legend(frameon=False, loc="lower right", fontsize=10.5)
    fig.text(0.01, 0.015, "filled: paired-DE hit   outline: not a hit   gray: ambient / housekeeping / unnamed",
             fontsize=10.5, color=MUTED)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.17)
    fig.savefig(F / "fig25_detect_genes.png")
    plt.close(fig)


def main(D, F):
    D, F = Path(D), Path(F)
    style()
    fig23(D, F)
    fig24(D, F)
    fig25(D, F)


if __name__ == "__main__":
    main(*sys.argv[1:3])
