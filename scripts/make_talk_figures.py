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
  talk_map_algo.png the Map model in four steps (schematic, make_report_figures.spatial_panel relabelled).
  talk_map_own.png  one conventional Visium section (8270_2, HTA11_10711): pathologist's outline next to the share of polyp-only
                    cells per spot with the person's own cells as reference (visium_mapping props_*_same).
  talk_recap.png    report_fig1 schematic with panel a redrawn as the PCA-kNN detect score
                    (the score the results use), panels b and c unchanged (make_report_figures.py),
                    plus panel d: the route called from genes checked against the polyp's DNA (exome).
  talk_dna.png      step 4, DNA check per polyp: the polyp's own exome genotype (truth: Wnt break or BRAF V600E)
                    against the route we call from its genes (extra_g1a/g1a_genemap.tsv, same-specimen links,
                    one row per scRNA specimen; R_whole_lopo > 0 = conventional).
  talk_detect.png   only if DERIVED/talk/detect_umap_*.tsv exists (talk_detect_umap.sh): UMAP of one
                    held-out person's healthy biopsy and polyp over other people's healthy cells,
                    flagged cells marked, next to the "Is it a polyp?" strip of talk_biopsy.
  talk_direction_arrows.png, talk_direction_route.png  Predict as a direction field (direction/direction_pairs.tsv,
                    direction_arrows.npz from cell_direction.py; direction/dir2_pairs.tsv, raw space, from
                    cell_direction2.py): one left-out person's healthy cells with real and predicted arrows; and
                    the route named from each polyp's real directions, training people and the held-out cohort.
  talk_direction_tissue.png  the same field on one Visium slice (direction_spatial/dirsp_spots.tsv.gz, 8270_5): how far each
                    spot has moved along its predicted direction, the 15 furthest healthy-lining spots ringed.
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


def map_algo(D, F):
    import make_report_figures as rf
    with plt.rc_context({"font.size": 15}):
        fig, ax = plt.subplots(figsize=(17, 5.6))
        rf.spatial_panel(ax)
        for tx in ax.texts:
            s = tx.get_text()
            if s.startswith("ASC"):
                tx.set_text("polyp-only " + s.split()[-1])
            elif s.startswith(("mature", "stem")):
                tx.set_text("")
            elif s.startswith("other"):
                tx.set_text("other cells")
            tx.set_fontsize(13 if "%" in tx.get_text() else 14)
        steps = [(6.5, "1  tissue slice: each spot\nholds about 10 cells"),
                 (17.0, "2  one spot"),
                 (23.6, "3  split into cell\ntypes (DestVI)"),
                 (31.0, "4  map: polyp cells\nper spot")]
        for x, s in steps:
            ax.text(x, 10.6, s, ha="center", va="bottom", fontsize=16, fontweight="bold")
        mid = (17.0 + 2.6 + 21.9) / 2
        ax.text(mid, 1.15, "reference: this person's\nown single cells", ha="center", va="top", fontsize=15, color=INK)
        ax.set_xlim(-0.2, 33.6)
        ax.set_ylim(-0.6, 12.2)
        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.savefig(F / "talk_map_algo.png", dpi=200, bbox_inches="tight")
        plt.close(fig)


def map_own(D, F):
    import make_report_figures as rf
    secs = ["8270_2_HTA11_10711"]
    props = {s: pd.read_csv(D / f"visium_mapping/props_{s}_same.tsv.gz", sep="\t", index_col=0) for s in secs}
    vmax = np.nanpercentile(np.concatenate([q.new_share.values for q in props.values()]), 99)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4), gridspec_kw=dict(wspace=0.05))
    heads = ["pathologist's outline (truth)", "our map (blue shade = the outline)"]
    for k, s in enumerate(secs):
        own = props[s]
        ann = own.pathology_annotation.map({"adenoma": CONV, "adenoma_border": CONV, "normal_mucosa": HEAL}).fillna("#e4e1ea")
        size = 26
        for j, vals in enumerate([ann, own.new_share]):
            ax = axes[2 * k + j]
            if j:
                inside = own.pathology_annotation.isin(["adenoma", "adenoma_border"]).to_numpy()
                ax.scatter(own.x[inside], own.y[inside], s=size * 3.2, color="#cfe0f5", lw=0, zorder=0)
                sc = ax.scatter(own.x, own.y, s=size, c=vals, cmap=rf.PURITY, vmin=0, vmax=vmax, lw=0, zorder=2)
                hi = (own.new_share > 0.2).to_numpy()
                print("map_own: spots > 20% polyp-only", int(hi.sum()), "inside outline", int((hi & inside).sum()))
            else:
                ax.scatter(own.x, own.y, s=size, c=list(vals), lw=0)
            ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_axis_off()
            ax.set_title(heads[2 * k + j], fontsize=16)
    handles = [Line2D([], [], marker="o", ls="", ms=10, color=c, label=l)
               for c, l in [(CONV, "conventional polyp"), (HEAL, "healthy lining"), ("#e4e1ea", "other tissue")]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.1, 0.06), ncol=1, frameon=False, fontsize=14)
    cax = fig.add_axes([0.58, 0.0, 0.32, 0.035])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.2, 0.4, 0.6], labels=["0", "20%", "40%", "60%"])
    cb.ax.tick_params(labelsize=13)
    cb.set_label("polyp-only cells in the spot", fontsize=14)
    cb.outline.set_visible(False)
    fig.savefig(F / "talk_map_own.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def helix(ax, x0, x1, y, amp=0.5, period=1.5):
    x = np.linspace(x0, x1, 300)
    ph = 2 * np.pi * (x - x0) / period
    for sgn in (1, -1):
        ax.plot(x, y + sgn * amp * np.sin(ph), color=MUTED, lw=1.3, zorder=2)
    for xr in np.arange(x0 + 0.12, x1, 0.25):
        a = amp * np.sin(2 * np.pi * (xr - x0) / period)
        ax.plot([xr, xr], [y - a, y + a], color=GRID, lw=0.9, zorder=1)


def dna_panel(ax):
    """Check: the polyp's own DNA (exome) against the route we call from its genes."""
    ax.text(1.2, 7.7, "route we call\nfrom genes", ha="center", va="center", fontsize=8, color=INK)
    ax.text(6.6, 7.7, "the same polyp's DNA", ha="center", va="center", fontsize=8, color=INK)
    rows = [(5.0, CONV, "conventional", "X", "Wnt gene broken (APC)"),
            (1.8, SERR, "serrated", "*", "BRAF switch stuck on")]
    for y, col, name, mk, lab in rows:
        ax.scatter([1.2], [y], s=230, color=col, lw=0, zorder=3)
        ax.text(1.2, y - 0.75, name, ha="center", va="top", fontsize=8, color=col)
        ax.annotate("", xy=(3.4, y), xytext=(2.1, y),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.2, mutation_scale=12))
        helix(ax, 3.8, 9.4, y)
        ax.scatter([6.6], [y], s=170 if mk == "X" else 300, marker=mk, color=INK, edgecolors="white", linewidths=1.4, zorder=4)
        ax.text(6.6, y - 0.85, lab, ha="center", va="top", fontsize=8, color=INK)
    ax.set_xlim(0, 9.8)
    ax.set_ylim(0, 8.6)


def recap(D, F):
    """report_fig1 with panel a as PCA kNN and a fourth panel d, the DNA check (report_fig1 itself is
    left as it was submitted)."""
    import make_report_figures as rf
    with plt.rc_context({"font.size": 10}):
        rf.style()
        fig = plt.figure(figsize=(12.6, 5.6))
        gs = fig.add_gridspec(2, 1, height_ratios=[2.0, 3.0], hspace=0.08)
        top = gs[0].subgridspec(1, 2, width_ratios=[22.2 / 7.9, 16.2 / 6.6], wspace=0.06)
        bot = gs[1].subgridspec(1, 2, width_ratios=[33.4 / 10.2, 9.8 / 8.6], wspace=0.06)
        with plt.rc_context({"font.size": 8}):
            for spec, (draw, letter, title) in zip([top[0], top[1], bot[0], bot[1]], [
                    (knn_panel, "a", "Detect"), (direction_small, "b", "Predict"), (rf.spatial_panel, "c", "Map"),
                    (dna_panel, "d", "Check with DNA")]):
                ax = fig.add_subplot(spec)
                draw(ax)
                for tx in ax.texts:
                    if tx.get_text().startswith("ASC"):
                        tx.set_text("polyp-only " + tx.get_text().split()[-1])
                ax.set_aspect("equal")
                ax.set_anchor("W")
                ax.set_axis_off()
                ax.set_title(title, fontsize=11, loc="left")
                rf.tag(ax, letter)
        fig.savefig(F / "talk_recap.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
    style()


def tissue_panel(ax):
    """Predict on tissue: every spot coloured by how far it has moved along its predicted direction
    (two-route scale as in report_panel_tissue); ringed = lining spots furthest along."""
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Circle, Ellipse, Rectangle
    two = LinearSegmentedColormap.from_list("two", ["#7a2c0c", SERR, "#f3f1f6", CONV, "#113a73"])
    rng = np.random.default_rng(11)
    ax.add_patch(Ellipse((5.0, 4.9), 9.6, 6.6, fc=STROMA_T, ec="none", zorder=0))
    pc, pr = np.array([6.0, 5.4]), 1.75
    pts, val = [], []
    for row, gy in enumerate(np.arange(1.9, 8.1, 0.42)):
        for gx in np.arange(0.5 + 0.24 * (row % 2), 9.6, 0.48):
            if ((gx - 5.0) / 4.6) ** 2 + ((gy - 4.9) / 3.1) ** 2 > 1:
                continue
            d = np.hypot(*(np.array([gx, gy]) - pc)) / pr
            v = 0.95 - 0.1 * d + rng.normal(0, 0.04) if d < 1 else max(0, 0.6 * np.exp(-(d - 1) * 4.0) + rng.normal(0, 0.035))
            pts.append((gx, gy)); val.append(v)
    pts, val = np.array(pts), np.clip(np.array(val), 0, 1)
    ax.scatter(pts[:, 0], pts[:, 1], s=26, c=two(0.5 + 0.5 * val), lw=0, zorder=2)
    out = np.hypot(*(pts - pc).T) / pr >= 1.12
    ring = np.where(out)[0][np.argsort(-val[out])[:5]]
    ax.scatter(pts[ring, 0], pts[ring, 1], s=70, fc="none", ec=INK, lw=1.0, zorder=3)
    ax.add_patch(Circle(pc, pr * 1.04, fc="none", ec=INK, lw=1.1, ls="--", zorder=3))
    ax.text(pc[0] + pr * 0.85, pc[1] - pr * 0.85, "polyp", ha="left", va="top", fontsize=8.5, color=CONV,
            fontweight="bold", zorder=4)
    ax.text(1.0, 2.2, "healthy lining", ha="left", va="center", fontsize=8, color=MUTED, zorder=4,
            bbox=dict(fc="white", ec="none", alpha=0.75, pad=1))
    tip = pts[ring[np.argmin(np.hypot(pts[ring, 0] - 1.0, pts[ring, 1] - 7.6))]]
    ax.annotate("lining already\non its way", xy=tip, xytext=(0.2, 7.9), fontsize=8, color=INK, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8), zorder=4)
    x0, x1, y0 = 1.2, 8.8, 0.55
    for k, t in enumerate(np.linspace(0, 1, 60)):
        ax.add_patch(Rectangle((x0 + (x1 - x0) * k / 60, y0), (x1 - x0) / 60 + 0.01, 0.32, fc=two(t), ec="none", zorder=2))
    ax.text(x0 - 0.1, y0 + 0.16, "serrated", ha="right", va="center", fontsize=7.5, color=SERR)
    ax.text(x1 + 0.1, y0 + 0.16, "conventional", ha="left", va="center", fontsize=7.5, color=CONV)
    ax.text((x0 + x1) / 2, y0 - 0.12, "how far each spot moved along its predicted direction", ha="center", va="top", fontsize=7.5,
            color=MUTED)
    ax.set_xlim(-0.6, 10.6)
    ax.set_ylim(-0.4, 8.6)


def dna_strip(ax):
    """Check with DNA as one horizontal strip: route we call from genes -> the mutation in the same polyp's DNA."""
    for x, col, name, mk, lab in [(0.8, CONV, "conventional", "X", "Wnt gene broken (APC)"),
                                  (20.0, SERR, "serrated", "*", "BRAF switch stuck on")]:
        ax.scatter([x], [1.0], s=150, color=col, lw=0, zorder=3)
        ax.text(x + 0.6, 1.0, name, ha="left", va="center", fontsize=8.5, color=col)
        ax.annotate("", xy=(x + 5.6, 1.0), xytext=(x + 4.4, 1.0),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.2, mutation_scale=12))
        helix(ax, x + 6.0, x + 10.6, 1.0, amp=0.42, period=1.2)
        ax.scatter([x + 8.3], [1.0], s=120 if mk == "X" else 220, marker=mk, color=INK, edgecolors="white", linewidths=1.2, zorder=4)
        ax.text(x + 11.0, 1.0, lab, ha="left", va="center", fontsize=8.5, color=INK)
    ax.text(0.2, 2.15, "route we call from genes  →  the mutation that starts it, in the same polyp's DNA",
            ha="left", va="center", fontsize=8, color=MUTED)
    ax.set_xlim(0, 37)
    ax.set_ylim(0.2, 2.5)


def recap_tissue(D, F):
    """talk_recap with panel d = Predict on tissue and Check with DNA as a separate strip below
    (deck data slide; talk_recap.png stays as the paper's Fig. 1)."""
    import make_report_figures as rf
    with plt.rc_context({"font.size": 10}):
        rf.style()
        fig = plt.figure(figsize=(12.6, 6.5))
        gs = fig.add_gridspec(3, 1, height_ratios=[2.0, 3.0, 0.62], hspace=0.26)
        top = gs[0].subgridspec(1, 2, width_ratios=[22.2 / 7.9, 16.2 / 6.6], wspace=0.06)
        bot = gs[1].subgridspec(1, 2, width_ratios=[33.4 / 10.2, 11.2 / 9.0], wspace=0.06)
        with plt.rc_context({"font.size": 8}):
            for spec, (draw, letter, title) in zip([top[0], top[1], bot[0], bot[1]], [
                    (knn_panel, "a", "Detect"), (direction_small, "b", "Predict"), (rf.spatial_panel, "c", "Map"),
                    (tissue_panel, "d", "Predict on tissue")]):
                ax = fig.add_subplot(spec)
                draw(ax)
                for tx in ax.texts:
                    if tx.get_text().startswith("ASC"):
                        tx.set_text("polyp-only " + tx.get_text().split()[-1])
                ax.set_aspect("equal")
                ax.set_anchor("W")
                ax.set_axis_off()
                ax.set_title(title, fontsize=11, loc="left")
                rf.tag(ax, letter)
            ax = fig.add_subplot(gs[2])
            dna_strip(ax)
            ax.set_aspect("equal")
            ax.set_anchor("W")
            ax.set_axis_off()
            ax.set_title("Check with DNA", fontsize=11, loc="left", color=INK)
            y = (gs[1].get_position(fig).y0 + gs[2].get_position(fig).y1) / 2 + 0.035
            fig.add_artist(Line2D([gs[2].get_position(fig).x0, gs[2].get_position(fig).x1], [y, y], transform=fig.transFigure,
                                  color=GRID, lw=1.2, ls=(0, (4, 3))))
        fig.savefig(F / "talk_recap_tissue.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
    style()


STROMA_T = "#f6f3f5"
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


def dna_check(D, F):
    g = pd.read_csv(D / "extra_g1a" / "g1a_genemap.tsv", sep="\t")
    g = g[g.link == "same specimen"].drop_duplicates("specimen")  # HTA11_7696 has two VCFs of one specimen
    rows = [("serrated genotype", "BRAF switch stuck on (V600E)\n= serrated route"),
            ("Wnt-on", "Wnt gene broken (APC, CTNNB1)\n= conventional route")]
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    for y, (geno, lab) in enumerate(rows):
        q = g[g.geno == geno]
        conv = int((q.R_whole_lopo > 0).sum())
        serr = len(q) - conv
        left = 0
        for n, col in [(conv, CONV), (serr, SERR)]:
            if n:
                ax.barh(y, n, left=left, color=col, height=0.62, edgecolor="white", lw=2)
                ax.text(left + n / 2, y, str(n), ha="center", va="center", color="white", fontsize=22,
                        fontweight="bold")
            left += n
        ax.text(left + 0.3, y, f"{len(q)} polyps", ha="left", va="center", fontsize=17, color=MUTED)
    ax.set_yticks(range(len(rows)), [r[1] for r in rows])
    ax.tick_params(axis="y", length=0, labelsize=18, colors=INK)
    ax.text(-0.02, 1.08, "truth: the polyp's DNA", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=17, color=INK, fontweight="bold")
    ax.set_xlim(0, 17)
    ax.set_xticks([])
    for sp in ["left", "bottom"]:
        ax.spines[sp].set_visible(False)
    h = [plt.Rectangle((0, 0), 1, 1, color=CONV, label="we call it conventional"),
         plt.Rectangle((0, 0), 1, 1, color=SERR, label="we call it serrated")]
    ax.legend(handles=h, frameon=False, fontsize=16, loc="upper left", bbox_to_anchor=(0, 1.2), ncol=2,
              title="our call from the same polyp's gene activity (RNA)", title_fontsize=16, alignment="left")
    fig.savefig(F / "talk_dna.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def direction_panel(ax, fs=15, ms=1.0, detail=True, agree=0.67):
    """Predict model: a healthy cell, its real direction (toward its matched polyp cells) and our predicted one."""
    rng = np.random.default_rng(3)
    n = 90 if detail else 40
    H = rng.normal([2.6, 4.2], [1.0, 1.15], (n, 2))
    P = rng.normal([10.2, 6.0], [1.1, 1.2], (n, 2))
    ax.scatter(H[:, 0], H[:, 1], s=42 * ms, color=GRID, zorder=1)
    ax.scatter(P[:, 0], P[:, 1], s=42 * ms, color=CONV, alpha=0.3, lw=0, zorder=1)
    c0 = np.array([3.7, 3.7])
    m = P[np.argsort(((P - [9.3, 7.0]) ** 2).sum(1))[:4]]
    tgt = m.mean(0)
    for q in m:
        ax.plot([c0[0], q[0]], [c0[1], q[1]], color=HEAL, lw=1 * ms ** 0.5, ls=":", zorder=2)
    ax.scatter(m[:, 0], m[:, 1], s=60 * ms, color=CONV, zorder=3)
    ax.scatter(*c0, s=150 * ms, color=INK, zorder=5)
    real = (tgt - c0) / np.linalg.norm(tgt - c0)
    ang = -np.arccos(agree)
    pred = np.array([real[0] * np.cos(ang) - real[1] * np.sin(ang), real[0] * np.sin(ang) + real[1] * np.cos(ang)])
    for v, col in [(real, HEAL), (pred, CONV)]:
        ax.annotate("", xy=c0 + 3.4 * v, xytext=c0, zorder=4,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.5,head_length=0.9", color=col, lw=4.5 * ms ** 0.7,
                                    mutation_scale=20 * ms ** 0.7))
    ax.text(c0[0] - 0.6, c0[1] + 3.4, "real direction:\ntoward the polyp cells\nthis cell is matched to" if detail
            else "real direction", color=MUTED, fontsize=fs, ha="left", va="bottom")
    ax.text(c0[0] + (3.3 if detail else 4.3), c0[1] - (1.9 if detail else 0.9), "our predicted direction\n(network trained on other people)" if detail
            else "our predicted\ndirection", color=CONV, fontsize=fs, ha="left", va="top", fontweight="bold")
    ax.text(c0[0] - 0.25, c0[1] - 0.45, "one healthy cell", fontsize=fs, ha="right", va="top",
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
    ax.text(2.6 if detail else 1.6, 0.3, "this person's healthy cells", fontsize=fs * 1.05, ha="center", color=MUTED)
    ax.text(10.2, 9.3, "the same person's polyp cells", fontsize=fs * 1.05, ha="center", color=CONV)
    ax.set_xlim(-1.5, 14.2)
    ax.set_ylim(-0.4, 10.0)
    ax.set_aspect("equal")
    ax.set_axis_off()


def direction_small(ax):
    direction_panel(ax, fs=7.5, ms=0.45, detail=False)


def direction_arrows(D, F):
    """Schematic of the direction model plus the measured agreement scale (direction_pairs.tsv medians)."""
    t = pd.read_csv(D / "direction" / "direction_pairs.tsv", sep="\t")
    ours, const, ceil = (t[c].median() for c in ["cos_nn_route", "cos_const_route", "cos_ceiling"])
    fig, (ax, sx) = plt.subplots(2, 1, figsize=(8.8, 7.0), gridspec_kw={"height_ratios": [4.2, 1], "hspace": 0.12})
    direction_panel(ax, agree=ours)
    sx.plot([0, 1], [0, 0], color=MUTED, lw=2)
    for v, lab, col, up, ha in [(0, "0\nunrelated", MUTED, False, "center"), (1, "1\nsame direction", MUTED, False, "center"),
                                (const, f"{const:.2f}\none arrow\nfor all cells", MUTED, False, "center"),
                                (ours, f"our prediction {ours:.2f}", CONV, True, "right"),
                                (ceil, f"best possible {ceil:.2f}", INK, True, "center")]:
        sx.plot([v, v], [-0.12, 0.12], color=col, lw=3 if up else 2)
        sx.text(v + (0.02 if ha == "right" else 0), 0.22 if up else -0.22, lab, ha=ha, va="bottom" if up else "top",
                fontsize=14, color=col, fontweight="bold" if up else "normal")
    sx.text(-0.04, 0.0, "agreement\nwith the real\ndirection", ha="right", va="center", fontsize=14)
    sx.set_xlim(-0.3, 1.12); sx.set_ylim(-1.0, 0.9); sx.axis("off")
    fig.savefig(F / "talk_direction_arrows.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def direction_route(D, F):
    t = pd.read_csv(D / "direction" / "dir2_pairs.tsv", sep="\t")
    t = t[t.space == "raw"].copy()
    conv = t.route == "conventional"
    t["fc"] = np.where(conv, t.cos_resid, t.cos_resid_wrong)
    t["fs"] = np.where(conv, t.cos_resid_wrong, t.cos_resid)
    new = t.cohort == "NEWCo"
    right = (t.fc > t.fs) == conv
    fig, ax = plt.subplots(figsize=(8.4, 6.4))
    lo, hi = min(t.fc.min(), t.fs.min()) - 0.03, max(t.fc.max(), t.fs.max()) + 0.03
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.3, ls="--")
    for m, k, ec in [("o", ~new, "none"), ("^", new, INK)]:
        ax.scatter(t.fc[k], t.fs[k], s=95, marker=m, c=[ROUTE[r] for r in t.route[k]], edgecolor=ec, lw=1.2, zorder=3)
    ax.text(lo + 0.01, hi - 0.005, "above the line:\nwe call it serrated", va="top", ha="left", fontsize=15, color=MUTED)
    ax.text(hi, lo + 0.005, "below the line:\nwe call it conventional", va="bottom", ha="right", fontsize=15, color=MUTED)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("how well this polyp's real cell directions match\nthe conventional directions we learned  →  better", fontsize=15)
    ax.set_ylabel("match with the serrated directions we learned  →  better", fontsize=15)
    h = [Line2D([], [], marker="o", ls="", color=CONV, ms=11, label="pathologist says conventional"),
         Line2D([], [], marker="o", ls="", color=SERR, ms=11, label="pathologist says serrated"),
         Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=1.6, ms=11,
                label=f"circle = one polyp, model trained without its person: {int(right[~new].sum())} of {int((~new).sum())} right"),
         Line2D([], [], marker="^", ls="", mfc="white", mec=INK, mew=1.6, ms=11,
                label=f"triangle = one polyp from a separate group of people: {int(right[new].sum())} of {int(new.sum())} right")]
    ax.legend(handles=h, frameon=False, fontsize=15, loc="lower left", bbox_to_anchor=(-0.02, 1.0), alignment="left")
    fig.savefig(F / "talk_direction_route.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def direction_tissue(D, F, cap="8270_5_HTA11_06134", n_top=15):
    """Predict carried onto one tissue slice (direction_spatial/dirsp_spots.tsv.gz, field_sm): how far each
    spot has moved along its predicted direction; the n_top normal-lining spots furthest along are ringed."""
    t = pd.read_csv(D / "direction_spatial" / "dirsp_spots.tsv.gz", sep="\t", index_col=0)
    s = t[t.capture == cap]
    col = ROUTE[s.route.iloc[0]]
    pol, nm = s.annotation.isin(["adenoma", "adenoma_border"]), s.annotation == "normal_mucosa"
    top = s[nm].nlargest(n_top, "field_sm")
    near = int((top.to_adenoma <= 3).sum())
    expect = n_top * (s[nm].to_adenoma <= 3).mean()
    above = int((s.loc[s.annotation == "adenoma", "field_sm"] > s.loc[nm, "field_sm"].quantile(0.9)).sum())
    print(f"direction_tissue {cap}: polyp spots above the lining's 90th percentile {above} of {int((s.annotation == 'adenoma').sum())}; "
          f"top {n_top} lining spots within 3 spots of the polyp {near} (expected {expect:.1f})")
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 7.6), gridspec_kw=dict(wspace=0.02))
    ax = axes[0]
    ax.scatter(s.x[nm], s.y[nm], s=120, color=HEAL, lw=0)
    ax.scatter(s.x[pol], s.y[pol], s=120, color=col, lw=0)
    ax.set_title("pathologist (truth)", fontsize=18)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=12, color=col, label=f"{s.route.iloc[0]} polyp"),
                       Line2D([], [], marker="o", ls="", ms=12, color=HEAL, label="healthy lining")],
              frameon=False, fontsize=15, loc="upper right", title="one dot = one tissue spot\n(about 10 cells)",
              title_fontsize=15, alignment="left")
    ax = axes[1]
    k = pol | nm
    lo, hi = s.loc[nm, "field_sm"].quantile(0.5), s.loc[k, "field_sm"].quantile(0.98)
    sc = ax.scatter(s.x[k], s.y[k], s=120, c=s.field_sm[k], cmap="PuRd", vmin=lo, vmax=hi, lw=0)
    ax.scatter(top.x, top.y, s=190, facecolor="none", edgecolor=INK, lw=2.2)
    ax.set_title("our model: moved along its predicted direction", fontsize=18)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=13, mfc="none", mec=INK, mew=2.2,
                              label=f"the {n_top} healthy-lining spots\nfurthest along (our call)")],
              frameon=False, fontsize=15, loc="upper right")
    for a in axes:
        a.set_aspect("equal"); a.invert_yaxis(); a.set_axis_off()
    cax = fig.add_axes([0.56, 0.07, 0.3, 0.025])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_ticks([lo, hi], labels=["not moved", "moved far"])
    cb.ax.tick_params(labelsize=14, length=0)
    cb.outline.set_visible(False)
    fig.savefig(F / "talk_direction_tissue.png", dpi=200, bbox_inches="tight")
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
    map_algo(D, F)
    map_own(D, F)
    recap(D, F)
    recap_tissue(D, F)
    dna_check(D, F)
    if (D / "direction" / "dir2_pairs.tsv").exists():
        direction_arrows(D, F)
        direction_route(D, F)
    if (D / "direction_spatial" / "dirsp_spots.tsv.gz").exists():
        direction_tissue(D, F)
    print("wrote", *sorted(F.glob("talk_*.png")))


if __name__ == "__main__":
    main(*sys.argv[1:3])
