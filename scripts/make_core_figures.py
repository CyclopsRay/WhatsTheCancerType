"""Core robustness figures (seconds; reads derived tables only).

  fig30_core_pooled.png     C1: pooled DIS+VAL route comparison and its relation to DIS-only
  fig31_core_stability.png  C2 leave-one-person-out stability + C3 HP vs SSL
  fig32_matching_null.png   C4: cell-matching nulls and bootstrap

Usage: make_core_figures.py DERIVED FIGDIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_report_figures import INK, MUTED, GRID, CONV, SERR, HEALTHY, FAINT, style, tag  # noqa: E402

CATS = ["shared", "conventional-specific", "serrated-specific"]
CAT_COLOR = {"shared": INK, "conventional-specific": CONV, "serrated-specific": SERR}
CAT_LABEL = {"shared": "shared", "conventional-specific": "conventional\nonly", "serrated-specific": "serrated\nonly"}
LABEL_OFFSET = {"APCDD1": (4, -6), "NKD1": (4, 3), "AXIN2": (4, -8), "LGR5": (-6, 9), "ASCL2": (10, -1),
                "TFF1": (5, 2), "TFF2": (-28, 2), "MUC5AC": (4, 2), "CTSE": (-30, 3), "ANXA10": (-42, -4),
                "REG4": (4, 2), "CLCA4": (-34, 2), "AQP8": (-30, -8)}
LABEL_GENES = list(LABEL_OFFSET)
DPI = 220


def rd(p):
    return pd.read_csv(p, sep="\t", index_col=0)


def fig30(D, F):
    P, Q = D / "paired", D / "core" / "pooled"
    rcD, rcV, rcP = rd(P / "route_compare_DIS_all.tsv"), rd(P / "route_compare_VAL_all.tsv"), rd(Q / "route_compare_POOL_all.tsv")
    fig = plt.figure(figsize=(12, 4.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.1], wspace=0.38)

    # a: category sizes per fit
    ax = fig.add_subplot(gs[0, 0])
    fits = [("DIS\n11 / 9", rcD), ("VAL\n8 / 6", rcV), ("pooled\n19 / 15", rcP)]
    w = 0.26
    for j, c in enumerate(CATS):
        for i, (lab, rc) in enumerate(fits):
            n = int((rc.category == c).sum())
            x = j + (i - 1) * w
            ax.bar(x, n, w * 0.92, color=CAT_COLOR[c], alpha=[0.35, 0.6, 1.0][i], lw=0)
            ax.text(x, n + 6, str(n), ha="center", va="bottom", fontsize=7.5, color=INK)
    ax.set_xticks(range(3), [CAT_LABEL[c] for c in CATS], fontsize=9)
    ax.set_ylabel("genes")
    ax.set_title("Gene sets per fit", fontsize=10.5, loc="left")
    from matplotlib.patches import Patch
    ax.legend([Patch(color=MUTED, alpha=a) for a in [0.35, 0.6, 1.0]],
              ["DIS (11 / 9 people)", "VAL (8 / 6)", "pooled (19 / 15)"], frameon=False, fontsize=8,
              loc="upper right")
    ax.set_ylim(0, max(int((rc.category == c).sum()) for _, rc in fits for c in CATS) * 1.25)
    tag(ax, "a")

    # b: pooled LFC conventional vs serrated
    ax = fig.add_subplot(gs[0, 1])
    bg = rcP[~rcP.category.isin(CATS)]
    ax.scatter(bg.log2FoldChange_conv, bg.log2FoldChange_serr, s=3, c=FAINT, lw=0, rasterized=True)
    for c in CATS:
        g = rcP[rcP.category == c]
        ax.scatter(g.log2FoldChange_conv, g.log2FoldChange_serr, s=6, c=CAT_COLOR[c], lw=0, alpha=0.8,
                   label=CAT_LABEL[c].replace("\n", " "), rasterized=True)
    lab = rcP[rcP.gene.isin(LABEL_GENES)]
    for _, r in lab.iterrows():
        ax.annotate(r.gene, (r.log2FoldChange_conv, r.log2FoldChange_serr), fontsize=7, color=INK,
                    xytext=LABEL_OFFSET[r.gene], textcoords="offset points",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=2))
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(-5, 7.5)
    ax.set_ylim(-4.5, 9.5)
    ax.set_xlabel("conventional: polyp vs own healthy (log2 fold)")
    ax.set_ylabel("serrated: polyp vs own healthy (log2 fold)")
    ax.set_title("Pooled fit, 19 + 15 people", fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left", markerscale=2.5)
    tag(ax, "b")

    # c: where DIS-only genes land in the pooled fit
    ax = fig.add_subplot(gs[0, 2])
    dest_order = ["same", "one route, difference not significant", "other", "not significant"]
    dest_color = {"same": None, "one route, difference not significant": HEALTHY, "other": MUTED, "not significant": FAINT}
    for j, c in enumerate(CATS):
        genes = rcD.index[rcD.category == c]
        now = rcP.reindex(genes).category.fillna("not significant")
        now = np.where(now == c, "same", np.where(now.isin(["one route, difference not significant", "not significant"]), now, "other"))
        left = 0
        for d in dest_order:
            k = int((now == d).sum())
            col = CAT_COLOR[c] if d == "same" else dest_color[d]
            ax.barh(j, k / len(genes), left=left, color=col, height=0.6, lw=0)
            if k / len(genes) > 0.08:
                ax.text(left + k / len(genes) / 2, j, str(k), ha="center", va="center", fontsize=8,
                        color="white" if d == "same" else INK)
            left += k / len(genes)
        ax.text(1.02, j, f"n = {len(genes)}", va="center", fontsize=8, color=MUTED)
    ax.set_yticks(range(3), [CAT_LABEL[c].replace("\n", " ") for c in CATS], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of the DIS-only set")
    ax.set_title("DIS-only sets in the pooled fit", fontsize=10.5, loc="left")
    from matplotlib.patches import Patch
    ax.legend([Patch(color=INK), Patch(color=MUTED), Patch(color=HEALTHY), Patch(color=FAINT)],
              ["same category", "other category", "one route only,\ndifference n.s.", "not significant"],
              frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.45, -0.16), ncol=2)
    tag(ax, "c")
    return fig


def fig31(D, F):
    S, Q = D / "core" / "summary", D / "core" / "pooled"
    fig = plt.figure(figsize=(12, 7.6))
    gs = fig.add_gridspec(2, 3, wspace=0.42, hspace=0.55)
    rng = np.random.default_rng(0)

    # a: Jaccard to full set per dropped person, pooled and DIS
    ax = fig.add_subplot(gs[0, 0:2])
    xt = []
    for k, scope in enumerate(["POOL", "DIS"]):
        p = S / f"c2_{scope}_category_by_drop.tsv"
        if not p.exists():
            continue
        t = pd.read_csv(p, sep="\t")
        for j, c in enumerate(CATS):
            x = k * 3.6 + j
            v = t[f"jac_{c}"].to_numpy()
            xj = x + rng.uniform(-0.15, 0.15, v.size)
            ax.scatter(xj, v, s=16, c=CAT_COLOR[c], lw=0.5, ec="white", zorder=3)
            ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=INK, lw=1.8, zorder=4)
            i = int(np.argmin(v))
            ax.annotate(t.dropped.iloc[i].replace("HTA11_", ""), (xj[i], v[i]), xytext=(x + 0.3, v[i] - 0.01),
                        textcoords="data", fontsize=7, color=MUTED, va="center",
                        arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=3))
            xt.append((x, CAT_LABEL[c]))
        ax.text(k * 3.6 + 1, 1.07, {"POOL": "pooled (33 people dropped one at a time)",
                                    "DIS": "DIS only (20 people)"}[scope], ha="center", fontsize=9, color=INK)
    ax.set_xticks([x for x, _ in xt], [l for _, l in xt], fontsize=8.5)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("overlap with the all-people set\n(Jaccard, one dot per dropped person)")
    ax.set_title("Leave one person out: do the gene sets hold?", fontsize=10.5, loc="left", pad=16)
    tag(ax, "a")

    # b: core set vs full set sizes
    ax = fig.add_subplot(gs[0, 2])
    p = S / "c2_POOL_category_membership.tsv"
    if p.exists():
        mem = pd.read_csv(p, sep="\t", index_col=0)
        n = int(mem.n_drops.iloc[0])
        for j, c in enumerate(CATS):
            full = int((mem.category == c).sum())
            core = int((mem[c] == n).sum())
            ax.bar(j - 0.18, full, 0.34, color=CAT_COLOR[c], alpha=0.35, lw=0)
            ax.bar(j + 0.18, core, 0.34, color=CAT_COLOR[c], lw=0)
            ax.text(j - 0.18, full + 5, str(full), ha="center", fontsize=8)
            ax.text(j + 0.18, core + 5, str(core), ha="center", fontsize=8)
        ax.set_xticks(range(3), [CAT_LABEL[c] for c in CATS], fontsize=8.5)
        ax.set_ylabel("genes (pooled fit)")
        from matplotlib.patches import Patch
        ax.legend([Patch(color=MUTED, alpha=0.35), Patch(color=MUTED)],
                  ["all people", f"kept in all {n} drops"], frameon=False, fontsize=8, loc="upper right")
        ax.set_ylim(0, (mem.category == "shared").sum() * 1.3)
    ax.set_title("Core sets", fontsize=10.5, loc="left")
    tag(ax, "b")

    # c: SSL vs HP log2FC on pooled serrated hits
    ax = fig.add_subplot(gs[1, 0])
    Ss, Hh = rd(Q / "de_POOL_serrated-SSL_all.tsv"), rd(Q / "de_POOL_serrated-HP_all.tsv")
    rcP = rd(Q / "route_compare_POOL_all.tsv")
    A = rd(Q / "de_POOL_serrated_all.tsv")
    hit = A.index[(A.padj < 0.05) & (A.log2FoldChange.abs() > 1)]
    com = hit.intersection(Ss.index).intersection(Hh.index)
    cat = rcP.reindex(com).category
    for c, col in [("other", HEALTHY), ("shared", INK), ("serrated-specific", SERR)]:
        m = (cat == c) if c != "other" else ~cat.isin(["shared", "serrated-specific"])
        ax.scatter(Ss.loc[com[m], "log2FoldChange"], Hh.loc[com[m], "log2FoldChange"], s=6, c=col, lw=0,
                   alpha=0.8, rasterized=True, label={"other": "other serrated hits", "shared": "shared",
                                                       "serrated-specific": "serrated only"}[c])
    r = np.corrcoef(Ss.loc[com, "log2FoldChange"], Hh.loc[com, "log2FoldChange"])[0, 1]
    lim = [-6, 10]
    ax.plot(lim, lim, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.text(0.97, 0.04, f"r = {r:.2f}\n{len(com)} genes", transform=ax.transAxes, ha="right", fontsize=8.5)
    n_ssl = pd.read_csv(Q / "meta_POOL_serrated-SSL.tsv", sep="\t").donor.nunique()
    n_hp = pd.read_csv(Q / "meta_POOL_serrated-HP.tsv", sep="\t").donor.nunique()
    ax.set_xlabel(f"SSL only, {n_ssl} people (log2 fold)")
    ax.set_ylabel(f"HP only, {n_hp} people (log2 fold)")
    ax.set_title("Serrated genes: SSL vs HP", fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", markerscale=2.5)
    tag(ax, "c")

    # d: route pattern kept per subtype
    ax = fig.add_subplot(gs[1, 1])
    sv = pd.read_csv(S / "c3_category_survival.tsv", sep="\t")
    for j, c in enumerate(CATS):
        for i, sub in enumerate(["SSL", "HP"]):
            v = sv[(sv.pooled_category == c) & (sv.subtype == sub)]
            x = j + (i - 0.5) * 0.36
            ax.bar(x, v.same_category_vs_conv.iloc[0], 0.33, color=CAT_COLOR[c], alpha=[0.5, 1.0][i], lw=0)
            ax.text(x, v.same_category_vs_conv.iloc[0] + 0.02, sub, ha="center", fontsize=7.5, color=MUTED)
            if c != "shared":
                ax.scatter(x, v.route_pattern_kept.iloc[0], marker="_", s=120, c=INK, zorder=4)
    ax.set_xticks(range(3), [CAT_LABEL[c] for c in CATS], fontsize=8.5)
    ax.set_ylabel("share of the pooled set")
    ax.set_title("Pooled sets refit per subtype", fontsize=10.5, loc="left")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax.legend([Patch(color=MUTED), Line2D([], [], marker="_", ls="", color=INK, ms=10)],
              ["same category again", "still larger in its own route"], frameon=False, fontsize=7.5,
              loc="upper left", bbox_to_anchor=(0, 1.0))
    ax.set_ylim(0, 1.25)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    tag(ax, "d")

    # e: SSC share change by subtype
    ax = fig.add_subplot(gs[1, 2])
    comp = pd.read_csv(S / "c3_newcell_share_by_subtype.tsv", sep="\t")
    for i, sub in enumerate(["SSL", "HP"]):
        v = comp[comp.subtype == sub].SSC_delta.to_numpy()
        ax.scatter(i + rng.uniform(-0.12, 0.12, v.size), v, s=24, c=SERR, alpha=[0.6, 1.0][i], lw=0.6, ec="white", zorder=3)
        ax.plot([i - 0.22, i + 0.22], [np.median(v)] * 2, color=INK, lw=2, zorder=4)
        ax.text(i + 0.26, np.median(v), f"{np.median(v):.0f}", va="center", fontsize=8.5)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xticks([0, 1], [f"SSL\n({(comp.subtype == 'SSL').sum()} people)", f"HP\n({(comp.subtype == 'HP').sum()} people)"])
    ax.set_xlim(-0.5, 1.6)
    ax.set_ylabel("SSC share, polyp minus own healthy\n(percentage points)")
    ax.set_title("New serrated cells", fontsize=10.5, loc="left")
    tag(ax, "e")
    return fig


def fig32(D, F):
    S, M = D / "core" / "summary", D / "core" / "matching"
    obs = pd.read_csv(M / "null_observed.tsv", sep="\t")
    obs["id"] = obs.object + "|" + obs.route + "|" + obs.donor
    hA, hB = pd.read_csv(M / "null_hitsA.tsv.gz", sep="\t"), pd.read_csv(M / "null_hitsB.tsv.gz", sep="\t")
    per = pd.read_csv(S / "c4_per_person.tsv", sep="\t")
    boot = pd.read_csv(M / "boot.tsv", sep="\t")
    fig = plt.figure(figsize=(12, 6.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.6], wspace=0.28, hspace=0.6)
    for row, (les, key, route) in enumerate([("ASC", "STM", "conventional"), ("SSC", "ABS", "serrated")]):
        col = CONV if route == "conventional" else SERR
        g = obs[obs.lesion == les]
        k = int((g.obs_best == key).sum())
        ax = fig.add_subplot(gs[row, 0])
        bins = np.arange(-0.5, len(g) + 1.5)
        cA, cB = hA[g.id].sum(1), hB[g.id].sum(1)
        ax.hist(cA, bins=bins, color=HEALTHY, alpha=0.8, lw=0, label="healthy labels shuffled")
        ax.hist(cB, bins=bins, histtype="step", color=INK, lw=1.4, label="random polyp cells")
        ax.axvline(k, color=col, lw=2.5)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
        ax.text(k - 0.3, ax.get_ylim()[1] * 0.6, f"observed\n{k} / {len(g)}", color=col, fontsize=9, va="center",
                ha="right")
        ax.set_xlim(-0.5, len(g) + 0.5)
        ax.set_xticks(range(0, len(g) + 1, 2))
        ax.set_xlabel(f"people whose {les} best matches healthy {key}")
        ax.set_ylabel("shuffles (of 1,000)")
        ax.set_title(f"{route.capitalize()} polyps: {les} → {key}", fontsize=10.5, loc="left")
        ax.legend(frameon=False, fontsize=7.5, loc="upper left")
        tag(ax, "ac"[row])

        ax = fig.add_subplot(gs[row, 1])
        p = per[per.lesion == les].dropna(subset=["obs_key_enrich"])
        p = p.sort_values("obs_key_enrich", ascending=False).reset_index(drop=True)
        for i, r in p.iterrows():
            b = boot[(boot.object == r.object) & (boot.donor == r.donor) & (boot.route == route)].key_enrich.dropna()
            if len(b):
                ax.plot([i, i], [b.quantile(0.025), b.quantile(0.975)], color=col, lw=1.2, alpha=0.6)
            ax.scatter(i, r.obs_key_enrich, s=30, c=col if r.obs_best == key else "white", ec=col, lw=1.2, zorder=3)
            ax.scatter(i, r.nullB_key_enrich_med, s=26, marker="_", c=INK, zorder=3)
            ax.scatter(i, r.rest_key_enrich, s=14, marker="x", c=MUTED, lw=0.8, zorder=3)
        ax.axhline(1, color=GRID, lw=0.8, zorder=0)
        top = max(p.obs_key_enrich.max(), boot[boot.route == route].key_enrich.quantile(0.99))
        ax.set_ylim(0, top * 1.45)
        ax.set_xticks(range(len(p)), [d.replace("HTA11_", "") for d in p.donor], rotation=60, fontsize=7.5)
        ax.set_ylabel(f"enrichment on healthy {key}\n(1 = as expected from its share)")
        ax.set_title(f"Per person: {les} vs random polyp cells, bootstrap 95 % range ({len(p)} people)",
                     fontsize=10.5, loc="left")
        from matplotlib.lines import Line2D
        ax.legend([Line2D([], [], marker="o", ls="", color=col), Line2D([], [], marker="o", ls="", mfc="white", color=col),
                   Line2D([], [], marker="_", ls="", color=INK, ms=10), Line2D([], [], marker="x", ls="", color=MUTED)],
                  [f"{les}, best match {key}", f"{les}, best match elsewhere", "random polyp cells (median)",
                   "rest of the polyp"], frameon=False, fontsize=7.5,
                  loc="upper right", ncol=2)
        tag(ax, "bd"[row])
    return fig


def main(D, F):
    D, F = Path(D), Path(F)
    style()
    for name, fn in [("fig30_core_pooled", fig30), ("fig31_core_stability", fig31), ("fig32_matching_null", fig32)]:
        try:
            fig = fn(D, F)
        except FileNotFoundError as e:
            print("skip", name, e)
            continue
        fig.savefig(F / f"{name}.png", dpi=DPI, bbox_inches="tight")
        plt.close(fig)
        print("wrote", F / f"{name}.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
