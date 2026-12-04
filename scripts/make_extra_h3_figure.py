"""Extra H3 figure: is the serrated cytotoxic signal real? (figures/fig44_immune.png)

a  inside T/NK cells, polyp - own normal per person (>= 10 T/NK cells per specimen)
b  epithelial cytotoxic reads per specimen: observed vs expected from T-cell reads x the
   specimen's own T/NK cytotoxic : T-gene ratio
c  epithelial cytotoxic reads, polyp - own healthy per person: observed, after the two ambient
   expectations, and with every barcode carrying a T-cell read removed
d  curated ligand-receptor pairs: ligand change in new cells vs own healthy epithelium, receptor
   change in polyp vs normal T/NK, per route
e  Visium, 4 sections with polyp and normal spots: log2 polyp / normal

Usage: make_extra_h3_figure.py H3_DIR FIGDIR [--test]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

INK, MUTED, GRID = "#1d1a29", "#6e6980", "#d9d6e0"
CONV, SERR, NORM = "#2a78d6", "#eb6834", "#9a96a6"
RC = {"conventional": CONV, "serrated": SERR, "normal": NORM}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.08, 1.04, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="right")


def strip(ax, dl, measures, labels, seed=0, scale=None):
    rng = np.random.default_rng(seed)
    scale = scale or {}
    for i, m in enumerate(measures):
        for j, route in enumerate(("conventional", "serrated")):
            x = dl[(dl.measure == m) & (dl.route == route)].delta.dropna().to_numpy() * scale.get(m, 1.0)
            pos = i + (j - 0.5) * 0.36
            ax.scatter(pos + rng.uniform(-0.07, 0.07, len(x)), x, s=16, color=RC[route], alpha=0.8, lw=0, zorder=3)
            if len(x):
                ax.plot([pos - 0.13, pos + 0.13], [np.median(x)] * 2, color=INK, lw=1.6, zorder=4)
                ax.text(pos, 1.0 + 0.05 * j, f"{int((x > 0).sum())}/{len(x)}", transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=6.5, color=RC[route])
    ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
    ax.set_xticks(range(len(measures)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_xlim(-0.6, len(measures) - 0.4)


def main(h3, figdir, test=False):
    h3, figdir = Path(h3), Path(figdir)
    t = "_test" if test else ""
    style()
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(2, 4, hspace=0.55, wspace=0.5, height_ratios=[1, 1.1])
    a = fig.add_subplot(gs[0, 0])
    a2 = fig.add_subplot(gs[0, 1])
    b = fig.add_subplot(gs[0, 2])
    c = fig.add_subplot(gs[0, 3])
    d = fig.add_subplot(gs[1, 0:3])
    e = fig.add_subplot(gs[1, 3])

    # a: inside T/NK, programmes (log2 CPM) and marker-called shares (percentage points)
    dl = pd.read_csv(h3 / f"h3_tnk_paired_deltas{t}.tsv", sep="\t")
    dl = dl[dl.min_T_cells == 10]
    strip(a, dl, ["prog_cytotoxic", "prog_exhaustion", "prog_residency"],
          ["cyto-\ntoxic", "exhaus-\ntion", "resi-\ndency"])
    a.set_ylabel("polyp − own normal (log2 CPM)")
    a.set_title("Inside T/NK cells: programmes", loc="left", fontsize=10, pad=20)
    tag(a, "a")
    sh = ["share_CD8", "share_CD4", "share_cytotoxic"]
    strip(a2, dl, sh, ["CD8", "CD4", "cyto-\ntoxic"], scale={m: 100 for m in sh})
    a2.set_ylabel("polyp − own normal\n(% points of T/NK cells)")
    a2.set_title("Inside T/NK cells: cell mix", loc="left", fontsize=10, pad=20)
    tag(a2, "b")

    # b: observed vs T-anchored expectation per specimen
    am = pd.read_csv(h3 / f"h3_ambient_specimens{t}.tsv", sep="\t")
    q = am.dropna(subset=["exp_T_own_per10k"])
    eps = 0.003
    for route in ("normal", "conventional", "serrated"):
        s = q[q.route == route]
        b.scatter(s.exp_T_own_per10k + eps, s.obs_per10k + eps, s=18, color=RC[route], alpha=0.85, lw=0, zorder=3,
                  label=route)
    lo, hi = 2e-3, 1.0
    b.plot([lo, hi], [lo, hi], color=MUTED, lw=0.8, ls="--")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlim(lo, hi)
    b.set_ylim(lo, hi)
    b.set_xlabel("expected from T-cell reads (per 10k)")
    b.set_ylabel("observed cytotoxic reads\nin epithelial cells (per 10k)")
    b.set_title(f"Epithelial cytotoxic reads, {len(q)} specimens", loc="left", fontsize=10, pad=20)
    tag(b, "c")

    # c: paired, observed vs residuals
    ad = pd.read_csv(h3 / f"h3_ambient_paired_deltas{t}.tsv", sep="\t")
    strip(c, ad, ["log2_obs_per10k", "resid_T_fb", "resid_M_fb", "log2_obs_per10k_noTread"],
          ["observed", "minus\nT-cell\nexpectation", "minus\nimmune\nsoup", "barcodes\nwithout\nT reads"])
    c.set_ylabel("polyp − own healthy (log2)")
    c.set_title("Epithelial cytotoxic reads, per person", loc="left", fontsize=10, pad=20)
    tag(c, "d")

    # d: ligand-receptor grid
    lr = pd.read_csv(h3 / f"h3_lr_pairs{t}.tsv", sep="\t")
    pairs = list(dict.fromkeys(lr.pair))
    cols = [("conventional", "dlig"), ("serrated", "dlig"), ("conventional", "drec"), ("serrated", "drec")]
    M = np.full((len(cols), len(pairs)), np.nan)
    mark = np.zeros_like(M, bool)
    for i, (route, side) in enumerate(cols):
        s = lr[lr.route == route].set_index("pair").reindex(pairs)
        M[i] = s[f"median_{side}"].to_numpy()
        mark[i] = (s.padj_lig < 0.05).to_numpy() if side == "dlig" else (s.p_rec < 0.05).to_numpy()
    lim = np.nanmax(np.abs(M))
    im = d.imshow(M, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isnan(M[i, j]):
                d.text(j, i, "–", ha="center", va="center", fontsize=7, color=MUTED)
            elif mark[i, j]:
                d.text(j, i, "●", ha="center", va="center", fontsize=7, color=INK)
    d.set_xticks(range(len(pairs)))
    d.set_xticklabels(pairs, rotation=60, ha="right", fontsize=7.5)
    n_lig = [int(lr[(lr.route == r)].n_lig.max()) for r in ("conventional", "serrated")]
    n_rec = [int(lr[(lr.route == r)].n_rec.max()) for r in ("conventional", "serrated")]
    d.set_yticks(range(4))
    d.set_yticklabels([f"ligand in new cells, conv. (n={n_lig[0]})", f"ligand in new cells, serr. (n={n_lig[1]})",
                       f"receptor in T/NK, conv. (n={n_rec[0]})", f"receptor in T/NK, serr. (n={n_rec[1]})"],
                      fontsize=8)
    for lab, col in zip(d.get_yticklabels(), [CONV, SERR, CONV, SERR]):
        lab.set_color(col)
    d.axhline(1.5, color="white", lw=3)
    d.spines[:].set_visible(False)
    d.tick_params(length=0)
    cax = d.inset_axes([1.01, 0.0, 0.012, 1.0])
    cb = fig.colorbar(im, cax=cax)
    cax.set_title("median Δ\nlog2 CPM", fontsize=7.5, loc="left")
    cb.outline.set_visible(False)
    d.set_title("Candidate signals, new cells → T/NK cells (hand-picked pairs)", loc="left", fontsize=10, pad=8)
    d.text(0, -0.55, "● ligand FDR < 0.05 or receptor p < 0.05     – receptor gene not in the data",
           transform=d.transAxes, fontsize=8, color=MUTED)
    tag(d, "e")

    # e: Visium
    v = pd.read_csv(h3 / f"h3_visium_sections{t}.tsv", sep="\t").sort_values(["route", "capture"])
    feats = ["cyto6", "Tcell", "CD8", "PTPRC"]
    labs = ["cytotoxic", "T cell", "CD8", "PTPRC"]
    w = 0.8 / max(len(v), 1)
    for k, (_, r) in enumerate(v.iterrows()):
        xs = np.arange(len(feats)) - 0.4 + w * (k + 0.5)
        ys = [r[f"{f}_log2_polyp_over_normal"] for f in feats]
        e.bar(xs, ys, width=w * 0.9, color=RC[r.route], alpha=0.85, zorder=3)
        for x, f in zip(xs, feats):
            y = r[f"{f}_log2_polyp_over_normal"]
            e.text(x, y + (0.08 if y >= 0 else -0.08), f"{int(r[f'{f}_umi_polyp'])}/{int(r[f'{f}_umi_normal'])}",
                   rotation=90, fontsize=6, ha="center", va="bottom" if y >= 0 else "top", color=MUTED)
    e.axhline(0, color=MUTED, lw=0.8)
    e.set_xticks(range(len(feats)))
    e.set_xticklabels(labs, fontsize=8)
    e.set_ylabel("log2 polyp / normal spots")
    e.set_title(f"Tissue, {len(v)} sections", loc="left", fontsize=10, pad=20)
    e.text(0, -0.2, "numbers: UMIs polyp / normal", transform=e.transAxes, fontsize=7.5, color=MUTED)
    lo_, hi_ = e.get_ylim()
    e.set_ylim(lo_ - 0.6, hi_ + 0.6)
    tag(e, "f")

    handles = [plt.Line2D([], [], marker="o", ls="", color=NORM, label="healthy"),
               plt.Line2D([], [], marker="o", ls="", color=CONV, label="conventional"),
               plt.Line2D([], [], marker="o", ls="", color=SERR, label="serrated")]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.995))
    for ax in (a, a2, c, e):
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    out = figdir / f"fig44_immune{t}.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "--test" in sys.argv)
