"""fig49: direction score on the two Visium sections where normal mucosa touches the polyp.

Usage: python make_direction_spatial_figure.py DIRSP_DIR FIG_DIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from next_common import INK, MUTED, ROUTE_COLOR, style_axes

CAPS = ["8270_2_HTA11_10711", "8270_5_HTA11_06134"]


def main(d, fig_dir):
    t = pd.read_csv(Path(d) / "dirsp_spots.tsv.gz", sep="\t", index_col=0)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
    fig, axes = plt.subplots(2, 3, figsize=(19, 11), dpi=200, gridspec_kw={"width_ratios": [1, 1, 1.15]})
    for row, cap in enumerate(CAPS):
        s = t[t.capture == cap]
        col = ROUTE_COLOR[s.route.iloc[0]]
        ann = s.annotation.map({"adenoma": col, "adenoma_border": col, "normal_mucosa": "#8a8496"}).fillna("#e4e1ea")
        ax = axes[row, 0]
        ax.scatter(s.x, s.y, s=30, c=list(ann), lw=0)
        ax.set_title(f"{cap[:6]} ({s.route.iloc[0]}): pathologist\n(colour = polyp, dark gray = normal lining)", color=INK, loc="left")
        ax = axes[row, 1]
        k = s.annotation.isin(["adenoma", "adenoma_border", "normal_mucosa"])
        lim = np.nanpercentile(np.abs(s.field_sm[k]), 98)
        ax.scatter(s.x[~k], s.y[~k], s=30, color="#efedf3", lw=0)
        sc = ax.scatter(s.x[k], s.y[k], s=30, c=s.field_sm[k], cmap="RdBu_r", vmin=-lim, vmax=lim, lw=0)
        ax.set_title("moved along its predicted direction\n(red = more; neighbours averaged)", color=INK, loc="left")
        fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.01)
        for a in axes[row, :2]:
            a.set_aspect("equal"); a.invert_yaxis(); a.set_axis_off()
        ax = axes[row, 2]
        n = s[s.annotation == "normal_mucosa"]
        b = np.clip(np.round(n.to_adenoma), 1, 12)
        for name, c, ls in [("field_sm", col, "-"), ("wrong_sm", MUTED, "--")]:
            g = n.groupby(b)[name].agg(["mean", "sem", "count"])
            ax.errorbar(g.index, g["mean"], g["sem"], color=c, ls=ls, marker="o", lw=2,
                        label=("right route" if name == "field_sm" else "wrong route") +
                              f": Spearman {spearmanr(n.to_adenoma, n[name])[0]:.2f}")
        ax.axhline(s.field_sm[s.annotation == "adenoma"].median(), color=col, lw=1, ls=":")
        ax.text(12, s.field_sm[s.annotation == "adenoma"].median(), "median polyp spot", ha="right", va="bottom", color=col, fontsize=11)
        ax.set_xlabel("distance from the polyp (spots; normal lining only)")
        ax.set_ylabel("moved along predicted direction")
        ax.set_title(f"Is the lining next to the polyp already moving?\n{len(n)} normal spots", color=INK, loc="left")
        ax.legend(frameon=False, fontsize=11)
        style_axes(ax)
    fig.tight_layout()
    out = Path(fig_dir) / "fig49_direction_spatial.png"
    fig.savefig(out, facecolor="white")
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
