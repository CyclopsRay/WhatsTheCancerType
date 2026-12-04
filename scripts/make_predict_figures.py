"""Predict-arm figures (seconds): figures/fig26_predict_ladder.png (P1-P3) and fig27_predict_direct.png (P4).

Usage: make_predict_figures.py PREDICT_DIR FIGDIR [--test]
Reads predict_cells_{pca,scvi}.tsv, direct_loo.tsv, direct_skill.tsv, direct_ladder.tsv.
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
ROUTE_COLOR = {"conventional": CONV, "serrated": SERR}
SPACE_LABEL = {"pca": "Gene space (PCA)", "scvi": "Person-corrected space (scVI)"}
METHODS = ["identity", "mean shift", "pop + offset", "pop + shrunk offset", "flow + growth", "cond flow + growth"]
LABEL = {"identity": "healthy\nunchanged", "mean shift": "healthy +\navg. change",
         "pop + offset": "others' polyps\n+ own offset", "pop + shrunk offset": "others' polyps\n+ part offset", "flow + growth": "flow",
         "cond flow + growth": "flow given\nown lining"}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.03, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")


def strips(ax, vals, routes, ylabel, ref_label, rng):
    """vals: dict method -> array of log2 ratios; routes: array of route names."""
    for k, m in enumerate(METHODS):
        v = vals[m]
        x = k + rng.uniform(-0.18, 0.18, len(v))
        ax.scatter(x, v, s=16, c=[ROUTE_COLOR[r] for r in routes], alpha=0.8, lw=0)
        ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=INK, lw=2)
        ax.text(k, 1.005, f"{int((v < 0).sum())}/{len(v)}", transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=9, color=INK)
    ax.axhline(0, color=MUTED, lw=1, ls="--")
    ax.set_xticks(range(len(METHODS)), [LABEL[m] for m in METHODS], fontsize=8)
    ax.set_ylabel(ylabel)
    ax.set_xlim(-0.5, len(METHODS) - 0.5)
    ax.text(0.0, 1.075, ref_label, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.5, color=MUTED)


def fig26(P, F, tag_):
    rng = np.random.default_rng(0)
    spaces = [s for s in ["pca", "scvi"] if (P / f"predict_cells_{s}{tag_}.tsv").exists()]
    fig, axes = plt.subplots(len(spaces), 3, figsize=(19, 5.6 * len(spaces)), squeeze=False,
                             gridspec_kw=dict(width_ratios=[1.3, 1.3, 0.75]))
    letters = iter("abcdef")
    key = ["object", "target", "route"]
    for row, space in enumerate(spaces):
        t = pd.read_csv(P / f"predict_cells_{space}{tag_}.tsv", sep="\t")
        own = t[(t.own == 1) | (t.method == "population")]
        W = own.pivot_table(index=key, columns="method", values="ed").reset_index()
        routes = W.route.to_numpy()
        ax = axes[row, 0]
        strips(ax, {m: np.log2(W[m] / W["population"]).to_numpy() for m in METHODS}, routes,
               "distance to the real polyp\nvs other people's polyps (log2)",
               "below 0 = closer than others' polyps; numbers = people below 0", rng)
        ax.set_title(f"{SPACE_LABEL[space]}: start from own healthy lining", loc="left", color=INK, pad=44)
        tag(ax, next(letters))
        sw = t[(t.start != "-") & t.method.isin(METHODS)]
        ratio = {}
        for m in METHODS:
            g = sw[sw.method == m]
            o = g[g.own == 1].set_index(key).ed
            s = g[g.own == 0].groupby(key).ed.mean()
            ratio[m] = np.log2(o / s.reindex(o.index)).to_numpy()
            rr = o.index.get_level_values("route").to_numpy()
        ax = axes[row, 1]
        strips(ax, ratio, rr, "own start vs another person's start\n(log2 distance ratio)",
               "below 0 = own lining better than a swapped one; numbers = people below 0", rng)
        ax.set_title("Swap the starting person (3 held-out people each)", loc="left", color=INK, pad=44)
        tag(ax, next(letters))
        ax = axes[row, 2]
        S = own.pivot_table(index=key + ["real_new_share"], columns="method", values="new_share").reset_index()
        for r in ["conventional", "serrated"]:
            g = S[S.route == r]
            ax.scatter(g.real_new_share, g["flow + growth"], s=22, facecolor="none", edgecolor=ROUTE_COLOR[r], lw=1.2)
            ax.scatter(g.real_new_share, g["cond flow + growth"], s=22, color=ROUTE_COLOR[r])
        lim = max(S.real_new_share.max(), S["flow + growth"].max(), S["cond flow + growth"].max()) + 0.05
        ax.plot([0, lim], [0, lim], color=MUTED, lw=1, ls="--")
        ax.set_xlim(0, lim); ax.set_ylim(0, lim)
        ax.set_xlabel("real share of new cells (ASC / SSC)")
        ax.set_ylabel("predicted share")
        r1 = np.corrcoef(S.real_new_share, S["flow + growth"])[0, 1]
        r2 = np.corrcoef(S.real_new_share, S["cond flow + growth"])[0, 1]
        ax.text(0.03, 0.97, f"flow r = {r1:.2f} (open)\ngiven own lining r = {r2:.2f} (filled)", transform=ax.transAxes,
                va="top", fontsize=9)
        ax.set_title("New-cell share", loc="left", color=INK, pad=44)
        tag(ax, next(letters))
    for r, c in ROUTE_COLOR.items():
        axes[-1, 0].scatter([], [], c=c, s=30, label=r)
    axes[-1, 0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    fig.tight_layout()
    fig.savefig(Path(F) / f"fig26_predict_ladder{tag_}.png", dpi=200)
    plt.close(fig)


def fig27(P, F, tag_):
    loo = pd.read_csv(P / f"direct_loo{tag_}.tsv", sep="\t")
    sk = pd.read_csv(P / f"direct_skill{tag_}.tsv", sep="\t")
    lad = pd.read_csv(P / f"direct_ladder{tag_}.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(19, 6), gridspec_kw=dict(width_ratios=[0.8, 1.25, 1.05]))
    ax = axes[0]
    g = loo[(loo.target == "new_share") & (loo.feats == "both")]
    for r in ["conventional", "serrated"]:
        h = g[g.route == r]
        ax.scatter(h.real, h.pred, color=ROUTE_COLOR[r], s=24, label=f"{r}: healthy lining model")
        ax.scatter(h.real, h.base, facecolor="none", edgecolor=ROUTE_COLOR[r], s=24, lw=1.1, label=f"{r}: others' average")
    lim = max(g.real.max(), g.pred.max(), g.base.max()) + 0.05
    ax.plot([0, lim], [0, lim], color=MUTED, lw=1, ls="--")
    ax.set_xlim(-0.02, lim); ax.set_ylim(-0.02, lim)
    ax.set_xlabel("real share of new cells (ASC / SSC)")
    ax.set_ylabel("predicted share")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    ax.set_title("New-cell share from the healthy lining", loc="left", color=INK, pad=18)
    tag(ax, "a")
    ax = axes[1]
    targets = [("new_share", "new-cell\nshare"), ("polyp_dev", "polyp\nprofile"), ("shift", "polyp minus\nhealthy"),
               ("shift_ABS", "shift in\nABS"), ("shift_GOB", "shift in\nGOB"), ("shift_TAC", "shift in\nTAC")]
    for k, (t, lab) in enumerate(targets):
        for j, r in enumerate(["conventional", "serrated"]):
            s = sk[(sk.target == t) & (sk.route == r) & (sk.feats == "both")]
            if not len(s):
                continue
            s = s.iloc[0]
            x = k + (j - 0.5) * 0.36
            ax.bar(x, s.skill, width=0.32, color=ROUTE_COLOR[r])
            ax.plot([x - 0.16, x + 0.16], [s.null_q95] * 2, color=INK, lw=1.5)
            ax.text(x, max(s.skill, s.null_q95) + 0.015, (f"{s.p_perm:.3f}" if s.p_perm < 0.01 else f"{s.p_perm:.2f}"), ha="center",
                    va="bottom", fontsize=7)
    ax.axhline(0, color=MUTED, lw=1)
    lo = min(-0.35, sk[sk.feats == "both"].skill.min() - 0.05)
    ax.set_ylim(lo, 0.3)
    ax.set_xticks(range(len(targets)), [t[1] for t in targets], fontsize=8.5)
    ax.set_ylabel("skill vs others' average\n(1 - error / average's error)")
    ax.set_title("Healthy lining model (left out one person at a time)", loc="left", color=INK, pad=18)
    ax.text(0.0, 1.0, "above 0 = beats others' average; line = 95% of 500 shuffled pairings; numbers = p",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.5, color=MUTED)
    tag(ax, "b")
    ax = axes[2]
    key = ["obj", "donor", "route"]
    rng = np.random.default_rng(0)
    own = lad[(lad.own == 1) | (lad.method == "population")].pivot_table(index=key, columns="method", values="dist").reset_index()
    for m, nm in [("own + mean shift", "swap_shift"), ("pop + shrunk offset", "swap_shrunk")]:
        sw = lad[(lad.own == 0) & (lad.method == m)].groupby(key).dist.median().rename(nm).reset_index()
        own = own.merge(sw, on=key)
    cols = [("own + mean shift", "own healthy\n+ avg. change"), ("swap_shift", "another's healthy\n+ avg. change"),
            ("pop + shrunk offset", "others' polyps +\npart of own offset"),
            ("swap_shrunk", "others' polyps +\npart of another's")]
    for k, (m, lab) in enumerate(cols):
        v = np.log2(own[m] / own["population"]).to_numpy()
        ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=16, c=[ROUTE_COLOR[r] for r in own.route], lw=0)
        ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=INK, lw=2)
        ax.text(k, 1.005, f"{int((v < 0).sum())}/{len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=9)
    ax.axhline(0, color=MUTED, lw=1, ls="--")
    ax.set_xticks(range(len(cols)), [c[1] for c in cols], fontsize=8)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    ax.set_ylabel("distance to the real polyp profile\nvs others' average polyp (log2)")
    ax.set_title("Whole-sample profile (pseudobulk)", loc="left", color=INK, pad=42)
    ax.text(0.0, 1.075, "below 0 = closer than others' average polyp; numbers = people below 0", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=8, color=MUTED)
    tag(ax, "c")
    fig.tight_layout()
    fig.savefig(Path(F) / f"fig27_predict_direct{tag_}.png", dpi=200)
    plt.close(fig)


def main():
    a = [x for x in sys.argv[1:] if x != "--test"]
    tag_ = "_test" if "--test" in sys.argv else ""
    P, F = Path(a[0]), Path(a[1])
    style()
    if (P / f"predict_cells_pca{tag_}.tsv").exists():
        fig26(P, F, tag_)
    if (P / f"direct_loo{tag_}.tsv").exists():
        fig27(P, F, tag_)


if __name__ == "__main__":
    main()
