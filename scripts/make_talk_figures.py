"""Plain-label figures for the 7-minute final talk (presentation/final_talk).

Usage: make_talk_figures.py DERIVED FIGDIR
Redraws three result panels with large type, every colour named on the figure and no test statistics:
  talk_predict.png  predict ladder, two columns only: other people's polyps of the same route shifted by
                    part of this person's own lining offset vs by another person's (direct_ladder.tsv;
                    same numbers as fig27c).
  talk_biopsy.png   one-biopsy call against other people's healthy cells, and route call per polyp
                    (extra_h1/h1_units.tsv, h1_route_specimens.tsv; same numbers as fig43 B and E).
  talk_cancer.png   route score on Visium sections: polyps by route, MSS and MSI cancers by person
                    (extra_f2/visium_polyp_captures.tsv, visium_person_scores.tsv; same as fig36 C).
  talk_route.png    route score per polyp biopsy against its polyp-only-cell share on a linear axis
                    (extra_h1/h1_route_specimens.tsv, R_whole_lopo; same numbers as fig42 E).
  talk_recap.png    report_fig1 schematic with panel a redrawn as the PCA-kNN detect score
                    (the score the results use), panels b and c unchanged (make_report_figures.py).
  talk_detect.png   only if DERIVED/talk/detect_umap_*.tsv exists (talk_detect_umap.sh): UMAP of one
                    held-out person's healthy biopsy and polyp over other people's healthy cells,
                    flagged cells marked, next to the "Is it a polyp?" strip of talk_biopsy.
Seconds on the login node.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

INK, MUTED, GRID, HEAL = "#1d1a29", "#6e6980", "#d9d6e0", "#8a8496"
CONV, SERR = "#2a78d6", "#eb6834"
ROUTE = {"conventional": CONV, "serrated": SERR}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 17, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def route_legend(ax, extra=(), **kw):
    h = [Line2D([], [], marker="o", ls="", color=CONV, ms=11, label="conventional polyp"),
         Line2D([], [], marker="o", ls="", color=SERR, ms=11, label="serrated polyp"), *extra]
    ax.legend(handles=h, frameon=False, **kw)


def predict(D, F):
    lad = pd.read_csv(D / "predict" / "direct_ladder.tsv", sep="\t")
    key = ["obj", "donor", "route"]
    own = lad[(lad.own == 1) | (lad.method == "population")].pivot_table(index=key, columns="method",
                                                                         values="dist").reset_index()
    sw = lad[(lad.own == 0) & (lad.method == "pop + shrunk offset")].groupby(key).dist.median().rename("swap")
    own = own.merge(sw.reset_index(), on=key)
    cols = [("pop + shrunk offset", "guess with this\nperson's own lining"), ("swap", "guess with someone\nelse's lining")]
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(8.2, 7.4))
    for k, (m, lab) in enumerate(cols):
        v = np.log2(own[m] / own["population"]).to_numpy()
        ax.scatter(k + rng.uniform(-0.17, 0.17, len(v)), v, s=70, c=[ROUTE[r] for r in own.route], lw=0, zorder=3)
        ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=INK, lw=3, zorder=4)
        ax.text(k, 1.01, f"beats the average\nin {int((v < 0).sum())} of {len(v)}", transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=18, fontweight="bold")
    ax.axhline(0, color=MUTED, lw=1.2, ls="--")
    ax.text(1.42, 0.0, "error of the\nplain average", va="center", ha="left", fontsize=14, color=MUTED)
    ax.set_xticks([0, 1], [c[1] for c in cols])
    ax.set_xlim(-0.5, 1.4)
    ax.set_ylabel("error of our guess\n(below the line = closer to the real polyp)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    route_legend(ax, loc="upper left", fontsize=15, bbox_to_anchor=(0, 0.97))
    fig.savefig(F / "talk_predict.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def biopsy(D, F):
    h1 = D / "extra_h1"
    U = pd.read_csv(h1 / "h1_units.tsv", sep="\t")
    R = pd.read_csv(h1 / "h1_route_specimens.tsv", sep="\t")
    fig, axs = plt.subplots(1, 2, figsize=(16, 7), gridspec_kw=dict(wspace=0.32, width_ratios=[1, 1.15]))
    ax = axs[0]
    d = U[U.config == "pca_knn"]
    groups = [("healthy\nbiopsies", d[d.kind == "healthy"].frac05, HEAL),
              ("conventional\npolyps", d[(d.kind == "polyp") & (d.route == "conventional")].frac05, CONV),
              ("serrated\npolyps", d[(d.kind == "polyp") & (d.route == "serrated")].frac05, SERR)]
    rng = np.random.default_rng(0)
    for i, (lab, v, col) in enumerate(groups):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=55, color=col, alpha=0.9, lw=0, zorder=3)
    thr = d.loc[d.kind == "polyp", "frac05_thr95_healthy"].median()
    ax.axhline(thr, color=INK, ls=(0, (4, 3)), lw=1.4)
    ax.text(1.5, thr + 0.015, "cut: above = called polyp", ha="center", va="bottom", fontsize=14)
    ax.set_xticks(range(3), [g[0] for g in groups])
    ax.set_ylim(-0.03, 0.9)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylabel("share of cells unlike\nother people's healthy cells")
    ax.set_title("Is it a polyp?", loc="left", fontsize=19)

    ax = axs[1]
    for route, col in ROUTE.items():
        q = R[R.route == route]
        wrong = (q.R_whole_lopo > 0) != (route == "conventional")
        ax.scatter(q.new_share[~wrong] * 100, q.R_whole_lopo[~wrong], color=col, s=70, lw=0, zorder=3)
        ax.scatter(q.new_share[wrong] * 100, q.R_whole_lopo[wrong], color=col, marker="x", s=90, lw=2.4, zorder=3)
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 100)
    ax.set_xticks([0, 1, 5, 10, 100], ["0", "1", "5", "10", "100"])
    ax.axhline(0, color=MUTED, lw=1)
    ax.axvline(5, color=GRID, lw=1.2)
    ax.text(97, 0.12, "called conventional", ha="right", va="bottom", fontsize=13, color=CONV)
    ax.text(97, -0.12, "called serrated", ha="right", va="top", fontsize=13, color=SERR)
    ax.set_xlabel("polyp-only cells in the biopsy (%)")
    ax.set_ylabel("route score")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    route_legend(ax, extra=[Line2D([], [], marker="x", ls="", color=MUTED, ms=11, mew=2.4, label="wrong route")],
                 loc="upper left", fontsize=14)
    ax.set_title("Which route?", loc="left", fontsize=19)
    fig.savefig(F / "talk_biopsy.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def cancer(D, F):
    f2 = D / "extra_f2"
    pe = pd.read_csv(f2 / "visium_person_scores.tsv", sep="\t")
    po = pd.read_csv(f2 / "visium_polyp_captures.tsv", sep="\t")
    groups = [("conventional\npolyps", po[po.route_label == "TA/TVA"].axis_lesion, CONV, True),
              ("serrated\npolyps", po[po.route_label == "SSL/HP"].axis_lesion, SERR, True),
              ("stable\ncancers (MSS)", pe[pe.route_label == "MSS"].axis_lesion, INK, True),
              ("unstable\ncancers (MSI)", pe[pe.route_label == "MSI"].axis_lesion, INK, False)]
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(10, 7.4))
    for i, (lab, v, col, filled) in enumerate(groups):
        v = np.asarray(v, float)
        ax.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=80, c=col if filled else "white", edgecolors=col,
                   lw=1.8, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=col, lw=3, zorder=2)
    mid = po.groupby("route_label").axis_lesion.median().mean()
    ax.axhline(mid, ls=(0, (4, 3)), color=MUTED, lw=1.4, zorder=1)
    ax.text(-0.45, mid - 0.004, "halfway between\nthe two polyp routes", ha="left", va="top", fontsize=13,
            color=MUTED)
    ax.set_xticks(range(4), [g[0] for g in groups], fontsize=16)
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylabel("route score\n(higher = more like conventional)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.text(0.0, -0.2, "One dot per tissue slice (polyps) or per patient (cancers).", transform=ax.transAxes,
            fontsize=13, color=MUTED)
    fig.savefig(F / "talk_cancer.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def route(D, F):
    R = pd.read_csv(D / "extra_h1" / "h1_route_specimens.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(8.2, 7.4))
    ax.axvspan(0, 5, color="#f1eff4", lw=0, zorder=0)
    ax.text(2.5, 1.0, "few polyp\ncells", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=13,
            color=MUTED)
    for rt, col in ROUTE.items():
        q = R[R.route == rt]
        wrong = (q.R_whole_lopo > 0) != (rt == "conventional")
        ax.scatter(q.new_share[~wrong] * 100, q.R_whole_lopo[~wrong], color=col, s=80, lw=0, zorder=3)
        ax.scatter(q.new_share[wrong] * 100, q.R_whole_lopo[wrong], color=col, marker="x", s=110, lw=2.6, zorder=3)
    ax.axhline(0, color=INK, lw=1.2)
    ax.text(88, 0.15, "above: called conventional", ha="right", va="bottom", fontsize=14, color=CONV)
    ax.text(88, -0.15, "below: called serrated", ha="right", va="top", fontsize=14, color=SERR)
    ax.set_xlim(-2.5, 90)
    ax.set_xticks([0, 25, 50, 75], ["0", "25%", "50%", "75%"])
    ax.set_xlabel("polyp-only cells in the biopsy")
    ax.set_ylabel("route score\n(conventional genes minus serrated genes)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    route_legend(ax, extra=[Line2D([], [], marker="x", ls="", color=MUTED, ms=11, mew=2.6, label="wrong route")],
                 loc="upper center", fontsize=14, bbox_to_anchor=(0.5, -0.13), ncol=3, columnspacing=1.0,
                 handletextpad=0.2)
    fig.savefig(F / "talk_route.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def route_simple(D, F):
    """Route call per polyp biopsy: pathologist's route (column, colour) vs our gene-map call (above / below 0)."""
    R = pd.read_csv(D / "extra_h1" / "h1_route_specimens.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(7.6, 7.4))
    rng = np.random.default_rng(1)
    for i, (rt, col) in enumerate(ROUTE.items()):
        q = R[R.route == rt]
        wrong = ((q.R_whole_lopo > 0) != (rt == "conventional")).to_numpy()
        x = i + rng.uniform(-0.16, 0.16, len(q))
        ax.scatter(x[~wrong], q.R_whole_lopo[~wrong], color=col, s=90, lw=0, zorder=3)
        ax.scatter(x[wrong], q.R_whole_lopo[wrong], color=col, marker="x", s=120, lw=2.8, zorder=3)
        ax.text(i, 1.0, f"{int((~wrong).sum())} of {len(q)} right", transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=19, fontweight="bold")
    ax.axhline(0, color=INK, lw=1.4)
    ax.text(1.62, 0.12, "above:\nwe call it\nconventional", ha="left", va="bottom", fontsize=15, color=INK)
    ax.text(1.62, -0.12, "below:\nwe call it\nserrated", ha="left", va="top", fontsize=15, color=INK)
    ax.set_xticks([0, 1], ["pathologist says\nconventional", "pathologist says\nserrated"])
    ax.set_xlim(-0.5, 1.55)
    ax.set_ylabel("route score\n(conventional genes minus serrated genes)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MUTED, ms=11, label="one polyp biopsy"),
                       Line2D([], [], marker="x", ls="", color=MUTED, ms=11, mew=2.8, label="our call is wrong")],
              frameon=False, fontsize=14, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.savefig(F / "talk_route_simple.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def knn_panel(ax):
    """PCA kNN: a cell is scored by its distance to the nearest healthy cells of other people."""
    rng = np.random.default_rng(3)
    n = 150
    r, a = np.sqrt(rng.uniform(0, 1, n)), rng.uniform(0, 2 * np.pi, n)
    H = np.c_[6.2 + 4.6 * r * np.cos(a), 4.3 + 2.5 * r * np.sin(a)]
    ax.scatter(H[:, 0], H[:, 1], s=16, color=HEAL, alpha=0.75, lw=0, zorder=2)
    queries = [((5.4, 4.7), "white", INK, "-"), ((17.0, 6.2), CONV, CONV, "--"), ((16.4, 2.3), SERR, SERR, "--")]
    for (x, y), fc, ec, ls in queries:
        d = np.hypot(H[:, 0] - x, H[:, 1] - y)
        for j in np.argsort(d)[:5]:
            ax.plot([x, H[j, 0]], [y, H[j, 1]], color=ec, lw=0.9, ls=ls, alpha=0.8, zorder=3)
        ax.scatter([x], [y], s=70, color=fc, edgecolors=ec, lw=1.4, zorder=4)
    ax.text(2.5, 0.75, "other people's healthy cells, placed by their genes", ha="left", fontsize=8, color=MUTED)
    ax.annotate("close to healthy cells: not flagged", xy=(5.4, 4.95), xytext=(5.4, 7.55), ha="center", va="center",
                fontsize=8, color=INK, arrowprops=dict(arrowstyle="-", color=INK, lw=0.8, shrinkB=2))
    ax.text(18.6, 4.25, "far from every\nhealthy cell:\nflagged", ha="center", va="center", fontsize=8, color=INK)
    ax.text(0.85, 0.45, "PCA 1", ha="center", va="top", fontsize=7, color=MUTED)
    ax.text(-0.45, 1.95, "PCA 2", ha="right", va="center", rotation=90, fontsize=7, color=MUTED)
    ax.annotate("", xy=(1.9, 0.9), xytext=(-0.2, 0.9), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9))
    ax.annotate("", xy=(-0.2, 3.0), xytext=(-0.2, 0.9), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9))
    ax.set_xlim(-0.6, 21.6)
    ax.set_ylim(0.2, 8.1)


def offset_panel(ax, fs=15, ms=1.0, detail=True):
    """Predict model: average polyp of the route, shifted by part of this person's lining offset."""
    rng = np.random.default_rng(4)
    Hb, Pb, d, lam = np.array([2.2, 2.6]), np.array([9.0, 6.6]), np.array([1.9, -1.4]), 0.5
    H = Hb + rng.normal(0, 0.75, (14, 2))
    P = Pb + rng.normal(0, 0.75, (14, 2))
    h, g = Hb + d, Pb + lam * d
    r = g + np.array([0.3, -0.35])
    ax.scatter(H[:, 0], H[:, 1], s=70 * ms, color=HEAL, alpha=0.6, lw=0)
    ax.scatter(P[:, 0], P[:, 1], s=70 * ms, color=CONV, alpha=0.35, lw=0)
    ax.scatter(*Hb, s=200 * ms, facecolor="white", edgecolor=MUTED, lw=2, zorder=4)
    ax.scatter(*Pb, s=200 * ms, facecolor="white", edgecolor=CONV, lw=2, zorder=4)
    ax.scatter(*h, s=150 * ms, color=INK, zorder=5)
    ax.annotate("", xy=h, xytext=Hb, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6, ls="--",
                                                     mutation_scale=14 * ms, shrinkA=6, shrinkB=6), zorder=4)
    ax.annotate("", xy=g, xytext=Pb, arrowprops=dict(arrowstyle="-|>", color=INK, lw=2.2,
                                                     mutation_scale=16 * ms, shrinkA=6, shrinkB=4), zorder=4)
    ax.scatter(*r, s=260 * ms, facecolor="none", edgecolor=CONV, lw=2.4, zorder=6)
    ax.scatter(*g, s=230 * ms, marker="*", color=INK, zorder=7)
    ax.text(Hb[0], Hb[1] + 1.6, "average healthy\nlining (others)", ha="center", va="bottom", fontsize=fs, color=MUTED)
    ax.text(h[0] + 0.45, h[1], "this person's\nlining", ha="left", va="center", fontsize=fs)
    ax.text(Pb[0], Pb[1] + 1.6, "average polyp, same\nroute (others)", ha="center", va="bottom", fontsize=fs, color=CONV)
    ax.text(g[0] + 0.7, g[1] + 0.35, "our guess", ha="left", va="bottom", fontsize=fs, fontweight="bold")
    ax.text(r[0] + 0.7, r[1] - 0.15, "real polyp\n(truth)", ha="left", va="top", fontsize=fs, color=CONV)
    if detail:
        mid = (Hb + h) / 2
        ax.text(mid[0] - 0.4, mid[1] - 0.4, "how this\nperson differs", ha="right", va="top", fontsize=fs * 0.85)
        mg = (Pb + g) / 2
        ax.text(mg[0] - 0.5, mg[1] - 0.6, "shift by\nabout half", ha="right", va="top", fontsize=fs * 0.85)
    ax.set_xlim(-1.5, 14.2)
    ax.set_ylim(-0.4, 10.0)
    ax.set_aspect("equal")
    ax.set_axis_off()


def offset_small(ax):
    offset_panel(ax, fs=7.5, ms=0.45, detail=False)


def predict_model(D, F):
    fig, ax = plt.subplots(figsize=(8.6, 6.4))
    offset_panel(ax)
    fig.savefig(F / "talk_predict_model.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def map_talk(D, F):
    import make_report_figures as rf
    summ = pd.read_csv(D / "visium_mapping/mapping_summary.tsv", sep="\t").set_index(["capture", "reference"])
    props = {(s, ref): pd.read_csv(D / f"visium_mapping/props_{s}_{ref}.tsv.gz", sep="\t", index_col=0)
             for s in rf.SECTIONS for ref in ("same", "other")}
    vmax = np.nanpercentile(np.concatenate([q.new_share.values for q in props.values()]), 99)
    heads = ["pathologist's outline\n(truth)", "our map with this\nperson's own cells", "our map with\nother people's cells"]
    fig, axes = plt.subplots(len(rf.SECTIONS), 3, figsize=(12, 3.3 * len(rf.SECTIONS)))
    for row, s in enumerate(rf.SECTIONS):
        route = summ.loc[(s, "same"), "truth"]
        own = props[(s, "same")]
        ann = own.pathology_annotation.map({"adenoma": ROUTE[route], "adenoma_border": ROUTE[route],
                                            "normal_mucosa": HEAL}).fillna("#e4e1ea")
        size = 16 if len(own) < 400 else 7
        for col, vals in enumerate([ann, own.new_share, props[(s, "other")].reindex(own.index).new_share]):
            ax = axes[row, col]
            if col:
                sc = ax.scatter(own.x, own.y, s=size, c=vals, cmap=rf.PURITY, vmin=0, vmax=vmax, lw=0)
            else:
                ax.scatter(own.x, own.y, s=size, c=list(vals), lw=0)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_axis_off()
            if row == 0:
                ax.set_title(heads[col], fontsize=17)
        axes[row, 0].text(-0.06, 0.5, f"{route} polyp", transform=axes[row, 0].transAxes, rotation=90,
                          ha="right", va="center", fontsize=16, color=ROUTE[route])
    handles = [Line2D([], [], marker="o", ls="", ms=10, color=c, label=l)
               for c, l in [(CONV, "conventional polyp"), (SERR, "serrated polyp"), (HEAL, "healthy lining"),
                            ("#e4e1ea", "other tissue")]]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, -0.03), ncol=2, frameon=False, fontsize=13,
               columnspacing=0.8, handletextpad=0.2)
    cax = fig.add_axes([0.58, 0.04, 0.38, 0.014])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.2, 0.4, 0.6], labels=["0", "20%", "40%", "60%"])
    cb.ax.tick_params(labelsize=13)
    cb.set_label("polyp-only cells in the spot (darker = more)", fontsize=14)
    cb.outline.set_visible(False)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.93, bottom=0.1, hspace=0.08, wspace=0.03)
    fig.savefig(F / "talk_map.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def recap(D, F):
    """report_fig1 with panel a as PCA kNN (report_fig1 itself is left as it was submitted)."""
    import make_report_figures as rf
    with plt.rc_context({"font.size": 10}):
        rf.style()
        fig = plt.figure(figsize=(10, 5.6))
        gs = fig.add_gridspec(2, 2, height_ratios=[2.0, 3.0], width_ratios=[22.2 / 7.9, 16.2 / 6.6],
                              hspace=0.08, wspace=0.06)
        with plt.rc_context({"font.size": 8}):
            for spec, (draw, letter, title) in zip([gs[0, 0], gs[0, 1], gs[1, :]], [
                    (knn_panel, "a", "Detect"), (offset_small, "b", "Predict"), (rf.spatial_panel, "c", "Map")]):
                ax = fig.add_subplot(spec)
                draw(ax)
                ax.set_aspect("equal")
                ax.set_anchor("W")
                ax.set_axis_off()
                ax.set_title(title, fontsize=11, loc="left")
                rf.tag(ax, letter)
        fig.savefig(F / "talk_recap.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
    style()


FLAG = "#c2185b"


def detect(D, F):
    files = sorted((D / "talk").glob("detect_umap_*.tsv"))
    if not files:
        return
    T = pd.read_csv(files[0], sep="\t")
    h1 = pd.read_csv(D / "extra_h1" / "h1_units.tsv", sep="\t")
    fig = plt.figure(figsize=(18, 6.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.22, 1.05], wspace=0.06)
    ref = T[T.group == "reference"]
    pad = lambda v: (v.min() - 0.03 * (v.max() - v.min()), v.max() + 0.03 * (v.max() - v.min()))
    lim = (pad(T.umap1), pad(T.umap2))
    for k, (grp, title) in enumerate([("own healthy", "a new person's healthy biopsy"), ("polyp", "the same person's polyp")]):
        ax = fig.add_subplot(gs[0, k])
        ax.scatter(ref.umap1, ref.umap2, s=3, color="#dcd9e2", lw=0, rasterized=True)
        q = T[T.group == grp]
        ax.scatter(q.umap1[~q.flag], q.umap2[~q.flag], s=7, color="#6e6980", lw=0, rasterized=True)
        ax.scatter(q.umap1[q.flag], q.umap2[q.flag], s=9, color=FLAG, lw=0, rasterized=True)
        ax.set_title(title, loc="left", fontsize=18)
        ax.text(0.98, 0.97, f"{q.flag.mean():.0%} of cells\nflagged", transform=ax.transAxes, fontsize=17,
                color=FLAG, fontweight="bold", va="top", ha="right")
        ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1])
        ax.set_xticks([]); ax.set_yticks([])
        for s in ["left", "bottom"]:
            ax.spines[s].set_visible(False)
    fig.axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color="#dcd9e2", ms=9, label="other people's healthy cells"),
                                Line2D([], [], marker="o", ls="", color="#6e6980", ms=9, label="close to healthy"),
                                Line2D([], [], marker="o", ls="", color=FLAG, ms=9, label="flagged: far from healthy")],
                       frameon=False, fontsize=14, loc="upper left", bbox_to_anchor=(0, -0.02), ncol=3, columnspacing=1.2,
                       handletextpad=0.2)
    ax = fig.add_subplot(gs[0, 3])
    d = h1[h1.config == "pca_knn"]
    groups = [("healthy\nbiopsies", d[d.kind == "healthy"].frac05, HEAL),
              ("conventional\npolyps", d[(d.kind == "polyp") & (d.route == "conventional")].frac05, CONV),
              ("serrated\npolyps", d[(d.kind == "polyp") & (d.route == "serrated")].frac05, SERR)]
    rng = np.random.default_rng(0)
    for i, (lab, v, col) in enumerate(groups):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=55, color=col, alpha=0.9, lw=0, zorder=3)
    thr = d.loc[d.kind == "polyp", "frac05_thr95_healthy"].median()
    ax.axhline(thr, color=INK, ls=(0, (4, 3)), lw=1.4)
    ax.text(1.5, thr + 0.015, "cut: above = called polyp", ha="center", va="bottom", fontsize=14)
    ax.set_xticks(range(3), [g[0] for g in groups], fontsize=15)
    ax.set_ylim(-0.03, 0.9)
    ax.set_xlim(-0.5, 2.5)
    ax.set_yticks([0, 0.25, 0.5, 0.75], ["0", "25%", "50%", "75%"])
    ax.set_ylabel("cells flagged in the biopsy")
    ax.set_xlabel("where the biopsy was taken (truth)", fontsize=15)
    ax.set_title("Is it a polyp? (35 polyps, 49 healthy)", loc="left", fontsize=18)
    fig.savefig(F / "talk_detect.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main(D, F):
    D, F = Path(D), Path(F)
    F.mkdir(parents=True, exist_ok=True)
    style()
    predict(D, F)
    biopsy(D, F)
    cancer(D, F)
    detect(D, F)
    route(D, F)
    route_simple(D, F)
    predict_model(D, F)
    map_talk(D, F)
    recap(D, F)
    print("wrote", *sorted(F.glob("talk_*.png")))


if __name__ == "__main__":
    main(*sys.argv[1:3])
