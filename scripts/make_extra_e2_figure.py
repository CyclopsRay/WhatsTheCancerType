"""Extra E2 figure (fig34_spot_anomaly.png) from derived/extra_e2 tables (extra_spot_anomaly.py).

Rows: the 4 Visium sections with normal-mucosa spots. Columns: pathologist annotation | three
label-free scores, smoothed over hex neighbours, shown as within-section rank (dark = less like
the reference): R1 other sections' normal spots, R2 the person's own healthy scRNA cells
(pseudo-spots, platform offset), R3 within-section outlier (control, no reference). Black line =
pathologist polyp outline (adenoma + adenoma_border). Right: AUC polyp vs normal lining per
section, label-free scores, the same-section normal-spot reference (uses labels; a ceiling for the
distance idea) and the Map M2 signals (smoothed).

Usage: python make_extra_e2_figure.py E2_DIR FIG_DIR [--test]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection

from make_map_figures import (INK, MUTED, GRID, CONV, SERR, HEALTHY, FAINT, ROUTE_COLOR, BORDER_COLOR,
                              PURITY, SECTION_MARK, style, short, donor, lattice, outline, spots, frame)

MAPS = [("R1_plain_knn", "other sections'\nnormal spots"),
        ("R2own_offset_knn", "person's own\nhealthy cells"),
        ("R3_local", "within-section\noutlier (control)")]
COMPARE = [("R1_plain_knn", "other sections'\nnormal spots", "lf"),
           ("R2own_offset_knn", "own healthy\ncells", "lf"),
           ("R2other_offset_knn", "other people's\nhealthy cells", "lf"),
           ("R3_local", "within-section\n(control)", "lf"),
           ("R0_own_section_knn", "same section's\nnormal spots", "ceil"),
           ("marker", "marker genes", "map"), ("new_same", "cell purity,\nown cells", "map"),
           ("geneset_route", "route gene set", "map"), ("cnv", "authors'\nCNV score", "map")]


def main(e2_dir, fig_dir, test=False):
    e2_dir, fig_dir = Path(e2_dir), Path(fig_dir)
    tag = "_test" if test else ""
    style()
    d = pd.read_csv(e2_dir / f"e2_spots{tag}.tsv.gz", sep="\t", index_col=0)
    met = pd.read_csv(e2_dir / f"e2_metrics{tag}.tsv", sep="\t")
    mp = pd.read_csv(Path(e2_dir).parent / "map" / "map_signal_metrics.tsv", sep="\t")
    caps = [c for c in dict.fromkeys(d.capture) if short(c) in ("8270_1", "8270_2", "8270_3", "8270_5")]
    aspect = []
    for c in caps:
        g = d[d.capture == c]
        aspect.append(min(max((g.y.max() - g.y.min()) / (g.x.max() - g.x.min()), 0.5), 1.25))
    width_maps = 10.0
    heights = [width_maps / 4.2 * a for a in aspect]
    H = sum(heights) + 1.6
    fig = plt.figure(figsize=(width_maps + 5.0, H))
    gs = fig.add_gridspec(len(caps), 6, width_ratios=[1, 1, 1, 1, 0.5, 1.6], height_ratios=heights,
                          left=0.07, right=0.985, top=1 - 0.75 / H, bottom=1.15 / H, hspace=0.18, wspace=0.05)
    heads = ["pathologist"] + [m[1] for m in MAPS]
    for row, cap in enumerate(caps):
        s = d[d.capture == cap].reset_index(drop=True)
        route = s.route.iloc[0]
        geo = lattice(s)
        radius = np.median([np.linalg.norm(v) for v in geo[2].values()]) * 0.5
        tline = outline(s, s.annotation.isin(["adenoma", "adenoma_border"]).to_numpy(), geo)
        ann_col = s.annotation.map({"adenoma": ROUTE_COLOR[route], "adenoma_border": BORDER_COLOR[route],
                                    "normal_mucosa": HEALTHY}).fillna(FAINT)
        for col in range(4):
            ax = fig.add_subplot(gs[row, col])
            if col == 0:
                spots(ax, s, ann_col, radius)
                ax.text(-0.05, 0.5, f"{short(cap)}\n{donor(cap)}\n{route}", transform=ax.transAxes,
                        ha="right", va="center", fontsize=9, color=ROUTE_COLOR[route])
            else:
                sc = MAPS[col - 1][0]
                if f"{sc}_sm" not in s or s[f"{sc}_sm"].isna().all():
                    spots(ax, s, [FAINT] * len(s), radius)
                    ax.add_collection(LineCollection(tline, colors=INK, linewidths=1.0))
                    ax.text(0.5, -0.02, "no healthy scRNA cells\nfor this person", transform=ax.transAxes,
                            ha="center", va="top", fontsize=9, color=MUTED)
                    frame(ax, s, radius * 2)
                    continue
                rk = s[f"{sc}_sm"].rank(pct=True).to_numpy()
                pc = spots(ax, s, rk, radius, PURITY, 1.0)
                ax.add_collection(LineCollection(tline, colors=INK, linewidths=1.0))
                q = met[(met.capture == cap) & (met.score == sc)].iloc[0]
                ax.text(0.5, -0.02, f"AUC {q.auc_epi_sm:.2f}", transform=ax.transAxes, ha="center", va="top",
                        fontsize=9, color=MUTED)
            frame(ax, s, radius * 2)
            if row == 0:
                ax.set_title(heads[col], fontsize=10, pad=6)
    # AUC comparison
    ax = fig.add_subplot(gs[:, 5])
    for i, (sig, lab, kind) in enumerate(COMPARE):
        for j, cap in enumerate(caps):
            if kind in ("lf", "ceil"):
                q = met[(met.capture == cap) & (met.score == sig)]
                v = q.auc_epi_sm.iloc[0] if len(q) else np.nan
            else:
                q = mp[(mp.capture == cap) & (mp.signal == sig) & mp.smoothed]
                v = q.auc.iloc[0] if len(q) else np.nan
            if np.isnan(v):
                continue
            route = d[d.capture == cap].route.iloc[0]
            ax.scatter(v, i + (j - 1.5) * 0.13, marker=SECTION_MARK[short(cap)], s=34, color=ROUTE_COLOR[route],
                       edgecolor="white", lw=0.4, zorder=3)
    ax.axvline(0.5, color=MUTED, lw=0.8, ls=(0, (3, 2)))
    for y in (3.5, 4.5):
        ax.axhline(y, color=GRID, lw=0.8)
    ax.set_yticks(range(len(COMPARE)), [c[1] for c in COMPARE], fontsize=8.5)
    ax.set_ylim(len(COMPARE) - 0.5, -0.5)
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("AUC, polyp vs normal lining (smoothed)", fontsize=9)
    for y, txt in ((3.4, "label-free"), (4.4, "uses normal labels"), (8.4, "Map signals")):
        ax.text(0.02, y, txt, fontsize=7.5, color=MUTED, va="bottom")
    ax.tick_params(axis="y", length=0)
    handles = [plt.Line2D([], [], marker=SECTION_MARK[short(c)], ls="", ms=6,
                          color=ROUTE_COLOR[d[d.capture == c].route.iloc[0]], label=short(c)) for c in caps]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=4, frameon=False,
              fontsize=8, handletextpad=0.2, columnspacing=0.8)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=7, color=c, label=l) for c, l in
               [(CONV, "conventional polyp"), (SERR, "serrated polyp"), (HEALTHY, "normal lining"),
                (FAINT, "muscle / lymphoid")]]
    handles += [plt.Line2D([], [], color=INK, lw=1.2, label="pathologist outline")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.0), ncol=3, frameon=False, fontsize=8.5)
    cax = fig.add_axes([0.40, 0.42 / H, 0.17, 0.12 / H])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 1], labels=["most healthy-like", "least"])
    cb.set_label("score rank within section, smoothed", fontsize=8)
    cb.ax.tick_params(labelsize=8)
    cb.outline.set_visible(False)
    out = fig_dir / f"fig34_spot_anomaly{tag}.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:2], test="--test" in sys.argv)
