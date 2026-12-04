"""Map arm figures (final sprint, M1/M2) from derived/map tables written by map_analysis.py.

fig28_map_borders.png  one row per Visium section: pathologist annotation | polyp purity with the
                       person's own cells (DestVI ASC + SSC share, smoothed over hex neighbours) |
                       same with other people's cells | predicted polyp (own purity above the
                       section's Otsu threshold). Black line = pathologist's polyp outline
                       (adenoma + adenoma_border) on every panel.
fig29_map_signals.png  (a) AUC adenoma vs normal per signal, one dot per section; (b) purity by
                       signed distance to the annotated boundary in the 2 contiguous sections;
                       (c) normal / border / adenoma purity in the 3 sections with border spots;
                       (d) route-state share in adenoma spots, own vs other-people reference.

Usage: python make_map_figures.py MAP_DIR FIG_DIR [--test]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, HEALTHY, FAINT = "#2a78d6", "#eb6834", "#9a95a8", "#e4e1ea"
ROUTE_COLOR = {"conventional": CONV, "serrated": SERR}
BORDER_COLOR = {"conventional": "#9cc0ec", "serrated": "#f5b79c"}
PURITY = LinearSegmentedColormap.from_list("purity", ["#e6e2ec", "#a8365c", "#4a1428"])
HEX = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]
LABELS = {"marker": "marker genes", "new_same": "purity, own cells", "new_other": "purity, other people",
          "route_same": "route cell, own cells", "route_other": "route cell, other people",
          "geneset_route": "route gene set", "cnv": "authors' CNV score", "nmf_route": "authors' NMF program"}
SECTION_MARK = {"8270_1": "o", "8270_2": "s", "8270_3": "D", "8270_5": "^"}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def short(cap):
    return "_".join(cap.split("_")[:2])


def donor(cap):
    return cap.split("_")[3]


def lattice(s):
    """Median pixel displacement for each hex offset, from pairs of in-tissue neighbours."""
    pos = {(r, c): i for i, (r, c) in enumerate(zip(s.array_row, s.array_col))}
    xy = s[["x", "y"]].to_numpy()
    vec = {}
    for dr, dc in HEX:
        pairs = [(i, pos[(r + dr, c + dc)]) for (r, c), i in pos.items() if (r + dr, c + dc) in pos]
        vec[(dr, dc)] = np.median([xy[j] - xy[i] for i, j in pairs], axis=0)
    return pos, xy, vec


def outline(s, inside, geo):
    """Hex-edge segments between spots in `inside` and any neighbour position not in `inside`."""
    pos, xy, vec = geo
    segs = []
    for (r, c), i in pos.items():
        if not inside[i]:
            continue
        for (dr, dc), v in vec.items():
            j = pos.get((r + dr, c + dc))
            if j is not None and inside[j]:
                continue
            mid = xy[i] + v / 2
            perp = np.array([-v[1], v[0]]) / np.linalg.norm(v) * np.linalg.norm(v) / (2 * np.sqrt(3))
            segs.append([mid - perp, mid + perp])
    return segs


def spots(ax, s, colors, radius, cmap=None, vmax=None):
    patches = [Circle((x, y), radius) for x, y in zip(s.x, s.y)]
    if cmap is None:
        pc = PatchCollection(patches, facecolors=list(colors), edgecolors="none")
    else:
        pc = PatchCollection(patches, cmap=cmap, edgecolors="none")
        pc.set_array(np.asarray(colors, float))
        pc.set_clim(0, vmax)
    ax.add_collection(pc)
    return pc


def frame(ax, s, pad):
    ax.set_xlim(s.x.min() - pad, s.x.max() + pad)
    ax.set_ylim(s.y.max() + pad, s.y.min() - pad)
    ax.set_aspect("equal")
    ax.set_axis_off()


def fig28(D, F, tag):
    d = pd.read_csv(D / f"map_spots{tag}.tsv.gz", sep="\t", index_col=0)
    t = pd.read_csv(D / f"map_signal_metrics{tag}.tsv", sep="\t")
    caps = list(dict.fromkeys(d.capture))
    vmax = float(np.nanpercentile(np.r_[d.new_same_sm, d.new_other_sm], 99))
    # each row is scaled to the section's own aspect ratio
    aspect = [(g.y.max() - g.y.min()) / (g.x.max() - g.x.min()) for _, g in d.groupby("capture", sort=False)]
    aspect = [min(max(a, 0.45), 1.3) for a in aspect]
    width = 11.0
    heights = [width / 4.25 * a for a in aspect]
    fig, axes = plt.subplots(len(caps), 4, figsize=(width, sum(heights) + 1.3),
                             gridspec_kw=dict(height_ratios=heights), squeeze=False)
    heads = ["pathologist", "purity, own cells", "purity, other people's cells", "predicted polyp (own)"]
    for row, cap in enumerate(caps):
        s = d[d.capture == cap].reset_index(drop=True)
        route = s.route.iloc[0]
        radius = s.spacing_px.iloc[0] * 0.5
        geo = lattice(s)
        truth_in = s.annotation.isin(["adenoma", "adenoma_border"]).to_numpy()
        tline = outline(s, truth_in, geo)
        q = t[(t.capture == cap) & (t.signal == "new_same") & t.smoothed].iloc[0]
        pred_in = (s.new_same_sm > q.thr_otsu).to_numpy()
        ann_col = s.annotation.map({"adenoma": ROUTE_COLOR[route], "adenoma_border": BORDER_COLOR[route],
                                    "normal_mucosa": HEALTHY}).fillna(FAINT)
        pred_col = np.where(pred_in, ROUTE_COLOR[route], FAINT)
        for col, ax in enumerate(axes[row]):
            if col == 0:
                spots(ax, s, ann_col, radius)
            elif col in (1, 2):
                pc = spots(ax, s, s["new_same_sm" if col == 1 else "new_other_sm"], radius, PURITY, vmax)
            else:
                spots(ax, s, pred_col, radius)
            if col > 0:
                ax.add_collection(LineCollection(tline, colors=INK, linewidths=1.0))
            frame(ax, s, radius * 2)
            if row == 0:
                ax.set_title(heads[col], fontsize=10.5, pad=8)
        if pd.notna(q.auc):
            sub = f"AUC {q.auc:.2f} · Dice {q.dice_otsu:.2f}"
        else:
            sub = f"no normal spots · {q.sens_otsu:.0%} of polyp called"
        axes[row, 3].text(0.5, -0.02, sub, transform=axes[row, 3].transAxes, ha="center", va="top",
                          fontsize=8.5, color=MUTED)
        axes[row, 0].text(-0.04, 0.5, f"{short(cap)}\n{donor(cap)}\n{route}", transform=axes[row, 0].transAxes,
                          rotation=0, ha="right", va="center", fontsize=9, color=ROUTE_COLOR[route])
    handles = [plt.Line2D([], [], marker="o", ls="", ms=7, color=c, label=l) for c, l in
               [(CONV, "conventional polyp"), (SERR, "serrated polyp"), (HEALTHY, "normal lining"),
                (FAINT, "muscle / lymphoid")]]
    handles += [plt.Line2D([], [], marker="o", ls="", ms=7, color=BORDER_COLOR["conventional"],
                           label="polyp edge (pathologist)"),
                plt.Line2D([], [], color=INK, lw=1.2, label="pathologist outline")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.04, 0.0), ncol=3, frameon=False, fontsize=9)
    cax = fig.add_axes([0.62, 0.025, 0.3, 0.008])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
    cb.set_label("share of polyp-only cells (ASC + SSC), smoothed", fontsize=9)
    cb.outline.set_visible(False)
    fig.subplots_adjust(left=0.1, right=0.99, top=0.97, bottom=0.9 / (sum(heights) + 1.3), hspace=0.12,
                        wspace=0.04)
    fig.savefig(F / f"fig28_map_borders{tag}.png", dpi=220)
    plt.close(fig)


def fig29(D, F, tag):
    t = pd.read_csv(D / f"map_signal_metrics{tag}.tsv", sep="\t")
    bins = pd.read_csv(D / f"map_distance_bins{tag}.tsv", sep="\t")
    br = pd.read_csv(D / f"map_border_intermediate{tag}.tsv", sep="\t")
    ov = pd.read_csv(D / f"map_own_vs_other{tag}.tsv", sep="\t")
    fig = plt.figure(figsize=(11, 8.2))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1, 1], height_ratios=[1, 1], wspace=0.45, hspace=0.5)

    # (a) AUC per signal
    ax = fig.add_subplot(gs[:, 0])
    lab = t[t.auc.notna() & t.signal.isin(LABELS) & ~t.smoothed]
    lab_sm = t[t.auc.notna() & t.signal.isin(LABELS) & t.smoothed]
    order = list(LABELS)[::-1]
    for i, sig in enumerate(order):
        ax.axhline(i, color=GRID, lw=0.6, zorder=0)
        for _, r in lab[lab.signal == sig].iterrows():
            ax.scatter(r.auc, i + 0.12, marker=SECTION_MARK[short(r.capture)], s=34,
                       c=ROUTE_COLOR[r.route], lw=0, zorder=3)
        for _, r in lab_sm[lab_sm.signal == sig].iterrows():
            ax.scatter(r.auc, i - 0.18, marker=SECTION_MARK[short(r.capture)], s=30, facecolors="none",
                       edgecolors=ROUTE_COLOR[r.route], lw=1.0, zorder=3)
    ax.axvline(0.5, color=MUTED, lw=0.8, ls=":")
    ax.set_yticks(range(len(order)), [LABELS[s] for s in order])
    ax.set_xlim(0.3, 1.0)
    ax.set_xlabel("AUC, polyp vs normal spots")
    ax.set_title("a  Which signal finds the polyp", loc="left", fontsize=10.5, fontweight="bold")
    h = [plt.Line2D([], [], marker=m, ls="", ms=6, color=MUTED, label=k) for k, m in SECTION_MARK.items()]
    h += [plt.Line2D([], [], marker="o", ls="", ms=6, color=MUTED, label="raw"),
          plt.Line2D([], [], marker="o", ls="", ms=6, mfc="none", color=MUTED, label="smoothed")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.45, -0.09), ncol=3, frameon=False, fontsize=8.5)

    # (b) purity by signed distance
    ax = fig.add_subplot(gs[0, 1:])
    for cap, g in bins[(bins.signal == "new_same") & ~bins.smoothed].groupby("capture"):
        route = "conventional" if cap.startswith("8270_2") else "serrated"
        for ref, ls in (("new_same", "-"), ("new_other", "--")):
            gg = bins[(bins.capture == cap) & (bins.signal == ref) & ~bins.smoothed]
            gg = gg[gg.annotation.isin(["adenoma", "normal_mucosa"])].groupby("bin").apply(
                lambda x: np.average(x["mean"], weights=x["count"]), include_groups=False)
            ax.plot(gg.index, gg.values, ls=ls, color=ROUTE_COLOR[route], lw=1.6, marker="o", ms=3,
                    label=f"{short(cap)} {'own' if ref == 'new_same' else 'other people'}")
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.text(-0.3, ax.get_ylim()[1] * 0.97, "normal side", ha="right", va="top", fontsize=8.5, color=MUTED)
    ax.text(0.3, ax.get_ylim()[1] * 0.97, "polyp side", ha="left", va="top", fontsize=8.5, color=MUTED)
    ax.set_xlabel("distance to the pathologist's boundary (spot widths)")
    ax.set_ylabel("polyp-only cell share")
    ax.set_title("b  Purity across the boundary (only 2 sections: normal touches the polyp)",
                 loc="left", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))

    # (c) border intermediate
    ax = fig.add_subplot(gs[1, 1])
    for _, r in br[(br.signal == "new_same") & ~br.smoothed].iterrows():
        route = "conventional" if r.capture.startswith(("8270_1", "8270_2")) else "serrated"
        ax.plot([0, 1, 2], [r.mean_normal, r.mean_border, r.mean_adenoma], color=ROUTE_COLOR[route],
                marker=SECTION_MARK[short(r.capture)], lw=1.4, ms=5)
        ylab = {"8270_1": 0.232, "8270_3": 0.272}.get(short(r.capture), r.mean_adenoma)
        ax.text(2.15, ylab, f"{short(r.capture)}\n{int(r.n_border)} edge spots", fontsize=8,
                va="center", color=ROUTE_COLOR[route], linespacing=0.95)
    ax.set_xticks([0, 1, 2], ["normal", "edge", "polyp"])
    ax.set_xlim(-0.2, 3.3)
    ax.set_ylim(0, 0.3)
    ax.set_ylabel("mean purity, own cells")
    ax.set_title("c  Pathologist's edge spots", loc="left", fontsize=10.5, fontweight="bold")

    # (d) own vs other reference
    ax = fig.add_subplot(gs[1, 2])
    o = ov[ov.purity == "route"].reset_index(drop=True)
    for i, r in o.iterrows():
        c = ROUTE_COLOR[r.route]
        ax.plot([r.mean_adenoma_other, r.mean_adenoma_same], [i, i], color=GRID, lw=2, zorder=1)
        ax.scatter(r.mean_adenoma_same, i, s=36, color=c, zorder=3)
        ax.scatter(r.mean_adenoma_other, i, s=36, facecolors="white", edgecolors=c, lw=1.2, zorder=3)
    ax.set_yticks(range(len(o)), [short(c) for c in o.capture])
    ax.invert_yaxis()
    ax.set_xlabel("route cell share in polyp spots")
    ax.set_title("d  Own vs other people's cells", loc="left", fontsize=10.5, fontweight="bold")
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=6, color=MUTED, label="own"),
                       plt.Line2D([], [], marker="o", ls="", ms=6, mfc="white", color=MUTED, label="other people")],
              frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              handletextpad=0.2, columnspacing=1.0)
    fig.savefig(F / f"fig29_map_signals{tag}.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main():
    a = [x for x in sys.argv[1:] if x != "--test"]
    D, F = Path(a[0]), Path(a[1])
    tag = "_test" if "--test" in sys.argv else ""
    style()
    fig28(D, F, tag)
    fig29(D, F, tag)
    print(F / f"fig28_map_borders{tag}.png", F / f"fig29_map_signals{tag}.png")


if __name__ == "__main__":
    main()
