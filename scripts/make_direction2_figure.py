"""fig48: direction field round 2. Reads derived/direction/dir2_pairs.tsv (raw space).

Usage: python make_direction2_figure.py DIRECTION_DIR FIG_DIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from next_common import INK, MUTED, ROUTE_COLOR, style_axes

RUNGS = [("cos_centre", "route only:\naverage polyp"), ("cos_resid", "route only:\nlearned field"),
         ("cos_comp", "+ its real\ncell mix"), ("cos_own", "+ its real\ncentre"),
         ("cos_ceiling", "best possible\n(repeat matching)")]


def main(d, fig_dir):
    t = pd.read_csv(Path(d) / "dir2_pairs.tsv", sep="\t")
    t = t[t.space == "raw"]
    sets = [("the 32 training people, each left out in turn", t[t.cohort != "NEWCo"]),
            ("12 new people (held-out cohort, fields frozen)", t[t.cohort == "NEWCo"])]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
    fig, axes = plt.subplots(1, 3, figsize=(21, 6.5), dpi=200, gridspec_kw={"width_ratios": [1.15, 1.15, 1]})
    rng = np.random.default_rng(0)
    for ax, (name, g) in zip(axes, sets):
        for k, (c, _) in enumerate(RUNGS):
            for route, h in g.groupby("route"):
                ax.scatter(k + rng.uniform(-0.18, 0.18, len(h)), h[c], s=28, color=ROUTE_COLOR[route], alpha=0.7,
                           label=f"{route} polyp" if k == 0 else None)
            ax.plot([k - 0.3, k + 0.3], [g[c].median()] * 2, color=INK, lw=2.5)
            ax.text(k, 1.03, f"{g[c].median():.2f}", ha="center", color=INK)
        ax.set_xticks(range(len(RUNGS)), [m for _, m in RUNGS], fontsize=10.5)
        ax.set_ylim(0.2, 1.1)
        ax.set_ylabel("agreement with the real direction (cosine)")
        ax.set_title(f"What we know about the polyp → how well we point\n{name} ({len(g)} polyps)", color=INK, loc="left")
        ax.legend(frameon=False, loc="lower right")
        style_axes(ax)
    ax = axes[2]
    for name, g in sets:
        new = "new" in name
        ax.scatter(100 * g.new_share, g.cos_resid, s=45, c=[ROUTE_COLOR[r] for r in g.route],
                   marker="^" if new else "o", edgecolor=INK if new else "none")
    ax.scatter([], [], color=MUTED, marker="o", label="training people")
    ax.scatter([], [], color=MUTED, marker="^", edgecolor=INK, label="new people")
    ax.set_xlabel("polyp-only cells in the polyp (ASC / SSC, %)")
    ax.set_ylabel("learned field: agreement (cosine)")
    ax.set_title("More new cells → direction easier to predict", color=INK, loc="left")
    ax.legend(frameon=False, loc="lower right")
    style_axes(ax)
    fig.tight_layout()
    out = Path(fig_dir) / "fig48_direction_ladder.png"
    fig.savefig(out, facecolor="white")
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
