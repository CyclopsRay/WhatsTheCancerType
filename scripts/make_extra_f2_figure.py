"""Extra F2 figure (fig36_cancer_routes.png) from derived/extra_f2 tables (extra_cancer_routes.py).

Route axis = conventional-only-up score minus serrated-only-up score (higher = more conventional).
A  scRNA (DIS + VAL): each specimen's mean log2 change vs healthy lining of the conventional-only-up
   (y) and serrated-only-up (x) genes; polyps (in-sample, the sets come from them) as reference;
   the 7 untyped carcinoma specimens in black. Dashed line: midpoint between the route medians.
B  OSF abnormal-epithelium object: specimen median route axis (score_genes per cell).
   Two specimens (one MSS, one MSI) are typed through the non-epithelial object for the same specimen.
C  Visium: route axis in carcinoma spots, one point per person (mean over captures); polyp
   captures (adenoma spots) as reference. AUROC = MSS higher than MSI over people.

Usage: python make_extra_f2_figure.py F2_DIR FIG_DIR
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


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def strip(ax, groups, rng):
    """groups: list of (label, values, color, filled, hollow_mask)."""
    for i, (lab, v, color, filled, hollow) in enumerate(groups):
        v = np.asarray(v, float)
        x = i + rng.uniform(-0.13, 0.13, len(v))
        hollow = np.zeros(len(v), bool) if hollow is None else np.asarray(hollow)
        ax.scatter(x[~hollow], v[~hollow], s=34, c=color if filled else "white", edgecolors=color, lw=1.2, zorder=3)
        ax.scatter(x[hollow], v[hollow], s=34, c="white", edgecolors=color, lw=1.2, zorder=3)
        if len(v):
            ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=color, lw=2.2, zorder=2)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)


def main(f2, figdir):
    f2, figdir = Path(f2), Path(figdir)
    style()
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), gridspec_kw=dict(width_ratios=[1.15, 1, 1.1], wspace=0.32))

    # A: scRNA
    ax = axes[0]
    s = pd.read_csv(f2 / "scrna_specimen_scores.tsv", sep="\t").sort_values("ref", ascending=False)
    s = s.drop_duplicates("specimen")
    for route, color in [("conventional", CONV), ("serrated", SERR)]:
        p = s[s.route.eq(route)]
        ax.scatter(p.serr_up, p.conv_up, s=22, c=color, alpha=0.75, lw=0, label=f"{route} polyp", zorder=2)
    c = s[s.route.eq("crc")]
    own = c.ref.eq("own_healthy").to_numpy()
    ax.scatter(c.serr_up[own], c.conv_up[own], s=60, marker="D", c=INK, zorder=4, label="carcinoma")
    ax.scatter(c.serr_up[~own], c.conv_up[~own], s=60, marker="D", c="white", edgecolors=INK, lw=1.3, zorder=4,
               label="carcinoma (no own healthy)")
    for _, r in c.iterrows():
        ax.annotate(r.donor.replace("HTA11_", ""), (r.serr_up, r.conv_up), xytext=(5, 4),
                    textcoords="offset points", fontsize=7.5, color=INK)
    ref = s[s.route.isin(["conventional", "serrated"])].groupby("route")["axis"].median()
    mid = ref.mean()
    lo = min(ax.get_xlim()[0], ax.get_ylim()[0])
    hi = max(ax.get_xlim()[1], ax.get_ylim()[1])
    xx = np.array([lo, hi])
    ax.plot(xx, xx + mid, ls=(0, (4, 3)), color=MUTED, lw=1, zorder=1)
    ax.set_xlim(lo, hi), ax.set_ylim(lo, hi + 0.55)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0), ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlabel("serrated-only genes, log2 change vs healthy")
    ax.set_ylabel("conventional-only genes, log2 change vs healthy")
    ax.set_title("A  Single cells: 7 carcinomas, type unknown", loc="left", fontsize=10.5)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2, handletextpad=0.2, borderaxespad=0.1, columnspacing=1.0)

    # B: abnormal object
    ax = axes[1]
    a = pd.read_csv(f2 / "abnormal_specimen_scores.tsv", sep="\t")
    groups = []
    for lab, name, color, filled in [("TA/TVA", "TA/TVA\npolyp", CONV, True), ("SSL/HP", "SSL/HP\npolyp", SERR, True),
                                     ("MSS", "MSS\ncancer", INK, True), ("MSI", "MSI\ncancer", INK, False)]:
        g = a[a.Tumor_Type.eq(lab)]
        groups.append((f"{name}\n(n={len(g)})", g["axis"], color, filled, None))
    strip(ax, groups, rng)
    midb = a[a.Tumor_Type.isin(["TA/TVA", "SSL/HP"])].groupby("Tumor_Type")["axis"].median().mean()
    ax.axhline(midb, ls=(0, (4, 3)), color=MUTED, lw=1, zorder=1)
    ax.set_ylabel("route score (conventional − serrated)")
    ax.set_title("B  Single cells, typed tumours (specimens)", loc="left", fontsize=10.5)

    # C: Visium
    ax = axes[2]
    pe = pd.read_csv(f2 / "visium_person_scores.tsv", sep="\t")
    po = pd.read_csv(f2 / "visium_polyp_captures.tsv", sep="\t")
    st = pd.read_csv(f2 / "visium_mss_vs_msi.tsv", sep="\t")
    groups = []
    for lab, name, color, filled, df in [("TA/TVA", "TA/TVA\npolyp", CONV, True, po), ("SSL/HP", "SSL/HP\npolyp", SERR, True, po),
                                         ("MSS", "MSS\ncancer", INK, True, pe), ("MSI", "MSI\ncancer", INK, False, pe)]:
        g = df[df.route_label.eq(lab)]
        groups.append((f"{name}\n(n={len(g)})", g.axis_lesion, color, filled, None))
    strip(ax, groups, rng)
    midc = po.groupby("route_label").axis_lesion.median().mean()
    ax.axhline(midc, ls=(0, (4, 3)), color=MUTED, lw=1, zorder=1)
    r = st[(st.test == "MSS vs MSI") & (st.unit == "person") & (st.metric == "axis_lesion")].iloc[0]
    ax.text(3, 0.98, f"MSS vs MSI\nAUROC {r.auroc_MSS_higher:.2f}", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=8.5, color=INK)
    ax.set_ylabel("route score (conventional − serrated)")
    ax.set_title("C  Tissue sections (Visium)", loc="left", fontsize=10.5)

    fig.text(0.5, -0.11, "Dashed line: halfway between the two polyp routes; above = more like conventional polyps.\n"
             "B: one point per specimen.  C: polyps one point per section, cancers one point per person.",
             ha="center", fontsize=8.5, color=MUTED)
    figdir.mkdir(parents=True, exist_ok=True)
    out = figdir / "fig36_cancer_routes.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
