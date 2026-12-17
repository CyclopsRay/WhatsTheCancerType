"""Final-report tissue figure (Fig. 5 of draft_v2): one row per Visium section, five aligned views.

Columns: H&E image | pathologist annotation | gene map (conventional-only vs serrated-only gene
score per spot) | share of polyp-only cells (ASC + SSC, DestVI) with the person's own single cells
as reference | how far each spot has moved along the predicted direction of each route
(direction_spatial field_sm / wrong_sm), with the 15 healthy-lining spots furthest along the
section's own route ringed.

Columns 3 and 5 share one encoding: hue = the route with the larger value (blue conventional,
orange serrated), depth = that value above the section's healthy-lining median, continuous.

Rows: 8270_5 (serrated), 8270_1 and 8270_2 (conventional). 8270_3 is left out of the main panel: its
direction map does not follow the polyp (AUROC 0.37). Pass `weak` as a fourth argument to draw that
section alone, same columns and scales, as report_panel_tissue_weak.png (the failure case).

Spots are drawn as discs in image coordinates, so every column of a row shares one scale and
orientation with the H&E crop. A section can be turned 90 degrees clockwise to fit the column.

Usage: make_tissue_panel.py DERIVED_DIR ST_MASTER_DIR FIGURES_DIR [weak]  -> report_panel_tissue[_weak].png
"""
import sys
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import EllipseCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree

INK, MUTED = "#1d1a29", "#6e6980"
CONV, SERR, HEAL, FAINT = "#2a78d6", "#eb6834", "#8a8496", "#e4e1ea"
ROUTE = {"conventional": CONV, "serrated": SERR}
PURITY = LinearSegmentedColormap.from_list("purity", ["#ebe7f0", "#a8365c", "#4a1428"])
TWO = LinearSegmentedColormap.from_list("two", ["#7a2c0c", SERR, "#f3f1f6", CONV, "#113a73"])
POLYP = ["adenoma", "adenoma_border"]
# capture, turn 90 deg clockwise
ROWS = [("8270_5_HTA11_06134", False), ("8270_1_HTA11_07862", True), ("8270_2_HTA11_10711", False)]
ROWS_WEAK = [("8270_3_HTA11_07663", True)]  # serrated; direction AUROC 0.37 against the outline
N_TOP = 15
FS, FS_SMALL = 10, 9.5  # the report places the figure at 0.85 text width, so these print at ~8.5 pt
HEADS = ["H&E", "pathologist", "gene map", "polyp-only cells", "direction"]
POLYP_PIECE_ONLY = {"8270_1_HTA11_07862"}  # draw only the tissue piece(s) that hold polyp spots


def load_section(st_dir, cap, turn, margin=1.4):
    """H&E crop around the spots and spot positions in the same (possibly rotated) frame, fullres px."""
    h = h5py.File(Path(st_dir) / f"{cap}_master.h5ad", "r")
    lib = list(h["uns/spatial"].keys())[0]
    img = np.clip(h[f"uns/spatial/{lib}/images/hires"][:], 0, 1)
    sf = h[f"uns/spatial/{lib}/scalefactors/tissue_hires_scalef"][()]
    bc = [b.decode() if isinstance(b, bytes) else b for b in h["obs/_index"][:]]
    xy = pd.DataFrame(h["obsm/spatial"][:].astype(float), index=bc, columns=["x", "y"])
    pitch = float(np.median(cKDTree(xy.values).query(xy.values, 2)[0][:, 1]))
    m = margin * pitch
    x0, x1 = xy.x.min() - m, xy.x.max() + m
    y0, y1 = xy.y.min() - m, xy.y.max() + m
    r0, r1, c0, c1 = (int(round(v * sf)) for v in (y0, y1, x0, x1))
    crop = img[max(r0, 0):r1, max(c0, 0):c1]
    # exact fullres box the cropped pixels cover
    bx0, by0 = max(c0, 0) / sf, max(r0, 0) / sf
    bx1, by1 = bx0 + crop.shape[1] / sf, by0 + crop.shape[0] / sf
    if turn:  # clockwise: (x, y) -> (by1 - y, x - bx0)
        crop = np.rot90(crop, -1)
        u, v = by1 - xy.y, xy.x - bx0
        W, H = by1 - by0, bx1 - bx0
    else:
        u, v = xy.x - bx0, xy.y - by0
        W, H = bx1 - bx0, by1 - by0
    return crop, pd.DataFrame({"u": u, "v": v}), W, H, pitch


def discs(ax, pos, d, colors=None, values=None, cmap=None, norm=None, ring=False, lw=0.9):
    kw = dict(units="xy", offsets=pos[["u", "v"]].values, offset_transform=ax.transData)
    n = len(pos)
    col = EllipseCollection(np.full(n, d), np.full(n, d), np.zeros(n), **kw)
    if ring:
        col.set_facecolor("none"); col.set_edgecolor(INK); col.set_linewidth(lw)
    elif values is not None:
        col.set_array(np.asarray(values)); col.set_cmap(cmap); col.set_norm(norm); col.set_linewidth(0)
    else:
        col.set_facecolor(list(colors)); col.set_linewidth(0)
    ax.add_collection(col)
    return col


def two_route(conv, serr, normal, scale_on):
    """Signed value in [-1, 1]: + conventional, - serrated; size = the larger of the two values above
    the healthy-lining median, scaled by its 98th percentile over the spots in scale_on."""
    c, s = conv - conv[normal].median(), serr - serr[normal].median()
    big = np.maximum(c, s).clip(lower=0)
    hi = big[scale_on].quantile(0.98)
    return (big / hi).clip(upper=1) * np.where(c >= s, 1, -1)


def smooth(pos, values, pitch):
    """Mean over each spot and its touching neighbours."""
    nb = cKDTree(pos.values).query_ball_point(pos.values, 1.2 * pitch)
    v = np.asarray(values, float)
    return pd.Series([v[i].mean() for i in nb], index=pos.index)


def main(D, ST, F, which="main"):
    weak = which == "weak"
    D, F = Path(D), Path(F)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "text.color": INK,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})
    dirsp = pd.read_csv(D / "direction_spatial/dirsp_spots.tsv.gz", sep="\t", index_col=0)
    rows = []
    for cap, turn in (ROWS_WEAK if weak else ROWS):
        img, pos, W, H, pitch = load_section(ST, cap, turn)
        own = pd.read_csv(D / f"visium_mapping/props_{cap}_same.tsv.gz", sep="\t", index_col=0).reindex(pos.index)
        s = dirsp[dirsp.capture == cap].reindex(pos.index)
        m = pd.read_csv(D / f"visium/spots_{cap}.tsv.gz", sep="\t", index_col=0).reindex(pos.index)
        assert own.new_share.notna().all() and s.field_sm.notna().all() and m.conventional_up.notna().all(), cap
        rows.append(dict(cap=cap, img=img, pos=pos, W=W, H=H, pitch=pitch, own=own, s=s, m=m))
    for r in rows:  # which spots are drawn, and the box around them
        show = pd.Series(True, index=r["pos"].index)
        if r["cap"] in POLYP_PIECE_ONLY:
            import scipy.sparse as sp
            from scipy.sparse.csgraph import connected_components
            pairs = cKDTree(r["pos"].values).query_pairs(1.6 * r["pitch"], output_type="ndarray")
            g = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(show),) * 2)
            comp = pd.Series(connected_components(g, directed=False)[1], index=show.index)
            show = comp.isin(comp[r["s"].annotation.isin(POLYP)].unique())
        m = 1.4 * r["pitch"]
        p = r["pos"][show]
        r.update(show=show, box=(p.u.min() - m, p.u.max() + m, p.v.min() - m, p.v.max() + m))
    vmax = np.nanpercentile(np.concatenate([r["own"].new_share.values for r in rows]), 99)

    # layout: equal column widths, row height from the section's aspect
    fw, left, right, gap = 6.7, 0.40, 0.10, 0.08
    cw = (fw - left - right - 4 * gap) / 5
    head, foot, rgap = 0.34, 1.12, 0.12
    hs = [cw * (r["box"][3] - r["box"][2]) / (r["box"][1] - r["box"][0]) for r in rows]
    fh = head + sum(hs) + rgap * (len(rows) - 1) + foot
    fig = plt.figure(figsize=(fw, fh))
    y = fh - head
    for i, r in enumerate(rows):
        y -= hs[i]
        s, nm = r["s"], r["s"].annotation == "normal_mucosa"
        pol = s.annotation.isin(POLYP)
        route = s.route.iloc[0]
        d = 0.92 * r["pitch"]
        ann = s.annotation.map(lambda a: ROUTE[route] if a in POLYP else HEAL if a == "normal_mucosa" else FAINT)
        k = pol | nm
        right, wrong = s.field_sm, s.wrong_sm
        conv, serr = (right, wrong) if route == "conventional" else (wrong, right)
        moved = two_route(conv, serr, nm, k)
        genes = two_route(smooth(r["pos"], r["m"].conventional_up, r["pitch"]),
                          smooth(r["pos"], r["m"].serrated_up, r["pitch"]), nm, k)
        sign = 1 if route == "conventional" else -1
        print(f"{r['cap']}: polyp spots on the section's own route: direction {(np.sign(moved[pol]) == sign).mean():.2f}, "
              f"genes {(np.sign(genes[pol]) == sign).mean():.2f}; strongly moved (>0.3) polyp spots on own route "
              f"{(np.sign(moved[pol & (moved.abs() > 0.3)]) == sign).mean():.2f} of {int((pol & (moved.abs() > 0.3)).sum())}")
        top = s[nm].nlargest(N_TOP, "field_sm")
        near = int((top.to_adenoma <= 3).sum())
        print(f"{r['cap']}: {len(s)} spots, purity vmax {vmax:.2f}, top {N_TOP} lining within 3 spots of polyp {near}")
        sh = r["show"]
        k = k & sh  # the scales above use the whole section; only the shown spots are drawn
        for j in range(5):
            ax = fig.add_axes([(left + j * (cw + gap)) / fw, y / fh, cw / fw, hs[i] / fh])
            ax.set_xlim(r["box"][0], r["box"][1]); ax.set_ylim(r["box"][3], r["box"][2]); ax.set_aspect("equal"); ax.set_axis_off()
            if j == 0:
                ax.imshow(r["img"], extent=[0, r["W"], r["H"], 0], interpolation="lanczos")
            elif j == 1:
                discs(ax, r["pos"][sh], d, colors=ann[sh])
            elif j == 2:
                discs(ax, r["pos"][sh & ~k], d, colors=[FAINT] * int((sh & ~k).sum()))
                discs(ax, r["pos"][k], d, values=genes[k], cmap=TWO, norm=Normalize(-1, 1))
            elif j == 3:
                discs(ax, r["pos"][sh], d, values=r["own"].new_share.clip(0, vmax)[sh], cmap=PURITY, norm=Normalize(0, vmax))
            else:
                discs(ax, r["pos"][sh & ~k], d, colors=[FAINT] * int((sh & ~k).sum()))
                discs(ax, r["pos"][k], d, values=moved[k], cmap=TWO, norm=Normalize(-1, 1))
                discs(ax, r["pos"].loc[top.index[sh[top.index]]], 1.3 * r["pitch"], ring=True, lw=0.8)
            if i == 0:
                ax.text(0.5, 1.0 + 0.08 / hs[i], HEADS[j], transform=ax.transAxes, ha="center", va="bottom",
                        fontsize=FS)
            if j == 0:
                ax.text(-0.04, 0.5, "_".join(r["cap"].split("_")[:2]),
                        transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=FS,
                        color=ROUTE[route], fontweight="bold", linespacing=1.2)
        y -= rgap

    # footer, top-aligned under the columns: what a dot is, the colour key, two colour bars, the ring
    ft = (foot - 0.10) / fh
    fig.text(left / fw, ft, "one dot = one\ntissue spot\n(~10 cells)", fontsize=FS, va="top",
             linespacing=1.25)
    handles = [Line2D([], [], marker="o", ls="", ms=6, color=c, label=l) for c, l in
               [(CONV, "conventional"), (SERR, "serrated"), (HEAL, "healthy lining"),
                (FAINT, "other")]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=((left + cw + gap) / fw - 0.01, ft + 0.012),
               ncol=1, frameon=False, fontsize=FS_SMALL, handletextpad=0.1, labelspacing=0.35,
               borderaxespad=0, borderpad=0)
    cbh = 0.07
    for j, cmap, norm, what in [(2, TWO, Normalize(-1, 1), "genes"), (3, PURITY, Normalize(0, vmax), None),
                                (4, TWO, Normalize(-1, 1), "direction")]:
        x = (left + j * (cw + gap)) / fw
        cax = fig.add_axes([x, ft - cbh / fh, 0.92 * cw / fw, cbh / fh])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=cax, orientation="horizontal")
        cb.outline.set_visible(False)
        if j == 3:
            cb.set_ticks([0, 0.4, 0.8] if vmax >= 0.8 else [0, round(vmax, 1)])
            cb.ax.tick_params(labelsize=FS_SMALL, length=2, pad=1.5)
            cb.set_label("share of spot", fontsize=FS_SMALL, labelpad=2)
        else:
            cb.set_ticks([])
            ty = ft - (cbh + 0.05) / fh
            fig.text(x, ty, "serrated", fontsize=FS_SMALL, va="top", ha="left", color=SERR)
            fig.text(x + 0.92 * cw / fw, ty - 0.16 / fh, "conventional", fontsize=FS_SMALL, va="top", ha="right", color=CONV)
            if j == 4:
                fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=7, mfc="none", mec=INK, mew=1.0,
                                           label="lining furthest\nalong (top 15)")],
                           loc="upper left", bbox_to_anchor=(x - 0.005, ty - 0.40 / fh), frameon=False,
                           fontsize=FS_SMALL, handletextpad=0.3, borderaxespad=0, borderpad=0)
    out = F / ("report_panel_tissue_weak.png" if weak else "report_panel_tissue.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(out, f"{fw:.1f} x {fh:.2f} in")


if __name__ == "__main__":
    main(*sys.argv[1:5])
