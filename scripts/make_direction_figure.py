"""fig47: the direction field. Reads derived/direction/direction_pairs.tsv and direction_arrows.npz.

Usage: python make_direction_figure.py DIRECTION_DIR FIG_DIR [DONOR|TYPE for the arrow panel]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from next_common import INK, MUTED, ROUTE_COLOR, style_axes

METHODS = [("cos_const_route", "same arrow\nfor every cell"), ("cos_knn_route", "copy the 50\nnearest cells"),
           ("cos_centre_route", "point at the\naverage polyp"), ("cos_nn_route", "learned\nfield"),
           ("cos_ceiling", "best possible\n(repeat matching)")]


def main(d, fig_dir, example=None):
    d = Path(d)
    t = pd.read_csv(d / "direction_pairs.tsv", sep="\t")
    A = np.load(d / "direction_arrows.npz")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
    fig, axes = plt.subplots(1, 3, figsize=(21, 6.5), dpi=200)

    ax = axes[0]
    rng = np.random.default_rng(0)
    for k, (c, _) in enumerate(METHODS):
        for route, g in t.groupby("route"):
            ax.scatter(k + rng.uniform(-0.18, 0.18, len(g)), g[c], s=28, color=ROUTE_COLOR[route], alpha=0.7,
                       label=f"{route} polyp" if k == 0 else None)
        ax.plot([k - 0.3, k + 0.3], [t[c].median()] * 2, color=INK, lw=2.5)
        ax.text(k, 1.03, f"{t[c].median():.2f}", ha="center", color=INK)
    ax.axhline(0, color=MUTED, lw=1, ls="--")
    ax.set_xticks(range(len(METHODS)), [m for _, m in METHODS], fontsize=10.5)
    ax.set_ylim(-0.25, 1.1)
    ax.set_ylabel("agreement with the real direction\n(cosine; 1 = same way, 0 = unrelated)")
    ax.set_title(f"Which way do a new person's cells move? ({len(t)} polyps)", color=INK, loc="left")
    ax.legend(frameon=False, loc="lower right")
    style_axes(ax)

    ax = axes[1]
    for route, g in t.groupby("route"):
        ax.scatter(g.score_conventional, g.score_serrated, s=45, color=ROUTE_COLOR[route], label=f"really {route}")
    lo, hi = t[["score_conventional", "score_serrated"]].min().min() - 0.03, t[["score_conventional", "score_serrated"]].max().max() + 0.03
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1, ls="--")
    ax.text(lo + 0.3 * (hi - lo), lo, "called conventional", ha="left", va="bottom", color=MUTED)
    ax.text(lo, hi, "called serrated", ha="left", va="top", color=MUTED)
    right = int((t.route_call_nn == t.route).sum())
    ax.set_xlabel("fit to the conventional field")
    ax.set_ylabel("fit to the serrated field")
    ax.set_title(f"Naming the polyp from its direction: {right} / {len(t)} right", color=INK, loc="left")
    ax.legend(frameon=False, loc="lower right")
    style_axes(ax)

    ax = axes[2]
    if example is None:
        r = t.iloc[(t.cos_nn_route - t.cos_nn_route.median()).abs().argsort().iloc[0]]
        example = f"{r.donor}|{r.type}"
    row = t[(t.donor + "|" + t.type) == example].iloc[0]
    x, a, p = A[example + "|x"], A[example + "|actual"], A[example + "|pred"]
    keep = rng.choice(len(x), min(220, len(x)), replace=False)
    kw = dict(angles="xy", scale_units="xy", scale=1 / (0.09 * np.ptp(x[:, 0])), width=0.0028)
    ax.scatter(x[:, 0], x[:, 1], s=4, color="#dddbe3")
    ax.quiver(x[keep, 0], x[keep, 1], a[keep, 0], a[keep, 1], color=MUTED, label="real direction", **kw)
    ax.quiver(x[keep, 0], x[keep, 1], p[keep, 0], p[keep, 1], color=ROUTE_COLOR[row.route], label="predicted", **kw)
    ax.set_xlabel("PC 1")
    ax.set_ylabel("PC 2")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"One left-out person's healthy cells ({row.type}, cosine {row.cos_nn_route:.2f})\n"
                 "first 2 of 50 dimensions", color=INK, loc="left")
    ax.legend(frameon=False, loc="best")
    style_axes(ax)
    fig.tight_layout()
    out = Path(fig_dir) / "fig47_direction.png"
    fig.savefig(out, facecolor="white")
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:4])
