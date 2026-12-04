"""Map arm (final sprint, M1 + M2): how well each per-spot signal draws the polyp on Visium.

Inputs (all saved earlier; no model is retrained here):
  ST_DIR/*_master.h5ad                  obs only: pathology_annotation, array_row/col, spatial xy,
                                        cnv_score, NMF programs (SSC/STM/ABS_VUMCrefNMF30), Tumor Type
  VIS_DIR/marker_calls_spots.tsv.gz     marker-gene polyp_score and call (job 332760)
  VIS_DIR/spots_<cap>.tsv.gz            DIS-signature gene-set scores (visium_scoring, job 325109)
  MAP_DIR/props_<cap>_{same,other}.tsv.gz  DestVI shares, own vs other-people reference (job 338316)

Signals (every one oriented so that higher = more polyp, fixed before looking at results):
  marker            marker-gene polyp_score = max(z_conv, z_serr) - z_mature
  new_same/other    DestVI ASC + SSC share ("purity"), own / other-people reference
  route_same/other  DestVI share of the section's route state (ASC if TA/TVA, SSC if SSL/HP)
  geneset_route     conventional_up or serrated_up DIS signature score, by section route
  geneset_shared    shared_up - shared_down DIS signature score (supplementary)
  cnv               authors' cnv_score
  nmf_route         authors' NMF program: SSC for serrated; STM for conventional (no ASC program)
  nmf_ssc, nmf_stm, nmf_abs_neg (= -ABS, absorptive loss)   supplementary
Route of a section comes from the pathology tumour type (a section-level diagnosis, not spot labels).

Per section and signal, raw and smoothed (mean of the spot and its 6 hex neighbours, all in-tissue
spots, label-free):
  auc               adenoma vs normal_mucosa spots (4 sections with normal spots)
  Otsu threshold    on that section's own in-tissue spot values (no labels at all)
  LOSO threshold    median of the Youden-optimal thresholds of the OTHER labelled sections
                    (for the 3 polyp-only sections: median over all 4 labelled sections)
  at each threshold: Dice and balanced accuracy (adenoma vs normal), sensitivity (adenoma spots
                    called polyp), share of muscle/lymphoid spots called polyp
  marker also at its a-priori threshold 0.
Border: mean signal in normal / adenoma_border / adenoma; AUC border vs normal and adenoma vs border.
Distance: signed distance to the annotated adenoma/normal boundary in spot spacings (+ inside the
adenoma, - in normal), for the 2 sections where normal touches the polyp (8270_2, 8270_5).
Route call per section from DestVI (adenoma spots and, label-free, all spots), marker genes and
DIS gene sets.

Writes OUT_DIR/map_spots.tsv.gz, map_signal_metrics.tsv, map_best_signal.tsv, map_own_vs_other.tsv,
map_border_intermediate.tsv, map_distance_bins.tsv, map_distance_summary.tsv, map_route_calls.tsv.

Usage: python map_analysis.py ST_DIR VIS_DIR MAP_DIR OUT_DIR [--test]
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, roc_curve

ROUTE_OF = {"TA/TVA": "conventional", "SSL/HP": "serrated"}
STATE_OF = {"conventional": "ASC", "serrated": "SSC"}
CONTIGUOUS = ["8270_2_HTA11_10711", "8270_5_HTA11_06134"]
HEADLINE = ["marker", "new_same", "new_other", "route_same", "route_other", "geneset_route", "cnv",
            "nmf_route"]
SUPP = ["geneset_shared", "nmf_ssc", "nmf_stm", "nmf_abs_neg"]
SIGNALS = HEADLINE + SUPP
HEX = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]


def load(st_dir, vis_dir, map_dir, caps):
    marks = pd.read_csv(vis_dir / "marker_calls_spots.tsv.gz", sep="\t", index_col=0)
    out = []
    for cap in caps:
        a = ad.read_h5ad(st_dir / f"{cap}_master.h5ad", backed="r")
        o = a.obs
        route = ROUTE_OF[str(o["Tumor Type"].iloc[0])]
        d = pd.DataFrame({"capture": cap, "route": route,
                          "annotation": o.pathology_annotation.astype(str).to_numpy(),
                          "array_row": o.array_row.astype(int).to_numpy(),
                          "array_col": o.array_col.astype(int).to_numpy(),
                          "x": np.asarray(a.obsm["spatial"])[:, 0], "y": np.asarray(a.obsm["spatial"])[:, 1],
                          "cnv": o.cnv_score.astype(float).to_numpy(),
                          "nmf_ssc": o.SSC_VUMCrefNMF30.astype(float).to_numpy(),
                          "nmf_stm": o.STM_VUMCrefNMF30.astype(float).to_numpy(),
                          "nmf_abs_neg": -o.ABS_VUMCrefNMF30.astype(float).to_numpy()},
                         index=o.index.astype(str))
        a.file.close()
        d = d[o.in_tissue.astype(int).to_numpy() == 1]
        d["nmf_route"] = d.nmf_ssc if route == "serrated" else d.nmf_stm
        m = marks[marks.capture == cap]
        d["marker"] = m.polyp_score.reindex(d.index)
        d["marker_call"] = m.call.reindex(d.index)
        g = pd.read_csv(vis_dir / f"spots_{cap}.tsv.gz", sep="\t", index_col=0)
        d["geneset_route"] = g[f"{route}_up"].reindex(d.index)
        d["geneset_shared"] = (g.shared_up - g.shared_down).reindex(d.index)
        for ref in ("same", "other"):
            p = pd.read_csv(map_dir / f"props_{cap}_{ref}.tsv.gz", sep="\t", index_col=0).reindex(d.index)
            d[f"new_{ref}"] = p.new_share
            d[f"route_{ref}"] = p[STATE_OF[route]]
            d[f"ASC_{ref}"], d[f"SSC_{ref}"] = p.ASC, p.SSC
        assert d[SIGNALS].notna().all().all(), f"missing values in {cap}"
        spacing = np.median(cKDTree(d[["x", "y"]].to_numpy()).query(d[["x", "y"]].to_numpy(), k=2)[0][:, 1])
        d["spacing_px"] = spacing
        d["dist_signed"] = signed_distance(d, spacing)
        for s in SIGNALS:
            d[f"{s}_sm"] = smooth(d, d[s].to_numpy())
        print(cap, route, len(d), f"spacing {spacing:.1f}px", d.annotation.value_counts().to_dict(), flush=True)
        out.append(d)
    return pd.concat(out)


def smooth(d, v):
    """Mean of each spot and its in-tissue hex neighbours (array coordinates)."""
    pos = {(r, c): i for i, (r, c) in enumerate(zip(d.array_row, d.array_col))}
    out = np.empty(len(v))
    for i, (r, c) in enumerate(zip(d.array_row, d.array_col)):
        nb = [i] + [pos[(r + dr, c + dc)] for dr, dc in HEX if (r + dr, c + dc) in pos]
        out[i] = v[nb].mean()
    return out


def signed_distance(d, spacing):
    """+ distance to the nearest normal spot for adenoma/border spots, - distance to the nearest
    adenoma spot for normal spots; in spot spacings. NaN elsewhere or if a class is missing."""
    xy = d[["x", "y"]].to_numpy()
    ann = d.annotation.to_numpy()
    out = np.full(len(d), np.nan)
    aden, norm = ann == "adenoma", ann == "normal_mucosa"
    if aden.sum() and norm.sum():
        pol = aden | (ann == "adenoma_border")
        out[pol] = cKDTree(xy[norm]).query(xy[pol])[0] / spacing
        out[norm] = -cKDTree(xy[aden]).query(xy[norm])[0] / spacing
    return out


def otsu(v, bins=256):
    v = v[np.isfinite(v)]
    hist, edges = np.histogram(v, bins=bins)
    mids = (edges[:-1] + edges[1:]) / 2
    w0 = np.cumsum(hist)
    w1 = w0[-1] - w0
    m0 = np.cumsum(hist * mids) / np.maximum(w0, 1)
    m1 = (np.sum(hist * mids) - np.cumsum(hist * mids)) / np.maximum(w1, 1)
    between = w0 * w1 * (m0 - m1) ** 2
    return edges[np.argmax(between[:-1]) + 1]


def youden(y, v):
    fpr, tpr, thr = roc_curve(y, v)
    return thr[np.argmax(tpr - fpr)]


def at_threshold(s, col, thr):
    ann = s.annotation.to_numpy()
    call = s[col].to_numpy() > thr
    aden, norm = ann == "adenoma", ann == "normal_mucosa"
    other = np.isin(ann, ["smooth_muscle", "lymphoid_follicle"])
    sens = call[aden].mean()
    r = dict(sens=sens, other_called=call[other].mean() if other.any() else np.nan)
    if norm.any():
        spec = (~call[norm]).mean()
        tp, fp, fn = (call & aden).sum(), (call & norm).sum(), (~call & aden).sum()
        r.update(spec=spec, bal_acc=(sens + spec) / 2, dice=2 * tp / (2 * tp + fp + fn))
    return r


def metrics(d):
    labelled = [c for c, s in d.groupby("capture", sort=False) if (s.annotation == "normal_mucosa").any()]
    # Youden thresholds per labelled section, per signal and smoothing
    yt = {}
    for c in labelled:
        s = d[d.capture == c]
        m = s.annotation.isin(["adenoma", "normal_mucosa"])
        y = (s.annotation[m] == "adenoma").astype(int)
        for sig in SIGNALS:
            for col in (sig, f"{sig}_sm"):
                yt[(c, col)] = youden(y, s.loc[m, col])
    rows = []
    for c, s in d.groupby("capture", sort=False):
        m = s.annotation.isin(["adenoma", "normal_mucosa"])
        has_norm = c in labelled
        y = (s.annotation[m] == "adenoma").astype(int)
        for sig in SIGNALS:
            for sm, col in ((False, sig), (True, f"{sig}_sm")):
                r = dict(capture=c, route=s.route.iloc[0], signal=sig, smoothed=sm,
                         n_adenoma=int((s.annotation == "adenoma").sum()),
                         n_normal=int((s.annotation == "normal_mucosa").sum()),
                         auc=roc_auc_score(y, s.loc[m, col]) if has_norm else np.nan,
                         mean_adenoma=s.loc[s.annotation == "adenoma", col].mean(),
                         mean_normal=s.loc[s.annotation == "normal_mucosa", col].mean() if has_norm else np.nan)
                thr_otsu = otsu(s[col].to_numpy())
                thr_loso = np.median([yt[(o, col)] for o in labelled if o != c])
                for name, thr in (("otsu", thr_otsu), ("loso", thr_loso)) + \
                        ((("fixed0", 0.0),) if sig == "marker" else ()):
                    r[f"thr_{name}"] = thr
                    r.update({f"{k}_{name}": v for k, v in at_threshold(s, col, thr).items()})
                rows.append(r)
    return pd.DataFrame(rows)


def best_signal(t):
    rows = []
    lab = t[t.auc.notna() & t.signal.isin(HEADLINE)]
    for sm in (False, True):
        for metric in ("auc", "dice_otsu", "bal_acc_otsu", "dice_loso", "bal_acc_loso"):
            sub = lab[lab.smoothed == sm]
            win = sub.loc[sub.groupby("capture")[metric].idxmax(), ["capture", "signal", metric]]
            for _, w in win.iterrows():
                rows.append(dict(smoothed=sm, metric=metric, capture=w.capture, best=w.signal,
                                 value=round(w[metric], 3)))
    return pd.DataFrame(rows)


def own_vs_other(t, d):
    rows = []
    for c, s in d.groupby("capture", sort=False):
        aden = s.annotation == "adenoma"
        for kind in ("new", "route"):
            r = dict(capture=c, route=s.route.iloc[0], purity=kind)
            for ref in ("same", "other"):
                r[f"mean_adenoma_{ref}"] = s.loc[aden, f"{kind}_{ref}"].mean()
                for sm in (False, True):
                    q = t[(t.capture == c) & (t.signal == f"{kind}_{ref}") & (t.smoothed == sm)].iloc[0]
                    tag = "_sm" if sm else ""
                    r[f"auc_{ref}{tag}"] = q.auc
                    r[f"dice_otsu_{ref}{tag}"] = q.get("dice_otsu", np.nan)
                    r[f"sens_loso_{ref}{tag}"] = q.sens_loso
            r["own_wins_auc"] = r["auc_same"] > r["auc_other"] if pd.notna(r["auc_same"]) else np.nan
            r["own_wins_auc_sm"] = r["auc_same_sm"] > r["auc_other_sm"] if pd.notna(r["auc_same"]) else np.nan
            r["own_higher_adenoma_share"] = r["mean_adenoma_same"] > r["mean_adenoma_other"]
            rows.append(r)
    return pd.DataFrame(rows)


def auc_or_nan(a, b):
    if len(a) < 5 or len(b) < 5:
        return np.nan
    return roc_auc_score(np.r_[np.zeros(len(b)), np.ones(len(a))], np.r_[b, a])


def border(d):
    rows = []
    for c, s in d.groupby("capture", sort=False):
        b = s[s.annotation == "adenoma_border"]
        if b.empty:
            continue
        a, n = s[s.annotation == "adenoma"], s[s.annotation == "normal_mucosa"]
        for sig in ["new_same", "new_other", "route_same", "route_other", "marker", "geneset_route", "cnv"]:
            for col in (sig, f"{sig}_sm"):
                mn, mb, ma = n[col].mean(), b[col].mean(), a[col].mean()
                rows.append(dict(capture=c, signal=sig, smoothed=col.endswith("_sm"), n_border=len(b),
                                 mean_normal=mn, mean_border=mb, mean_adenoma=ma,
                                 median_normal=n[col].median(), median_border=b[col].median(),
                                 median_adenoma=a[col].median(),
                                 intermediate=bool(mn < mb < ma),
                                 auc_border_vs_normal=auc_or_nan(b[col].to_numpy(), n[col].to_numpy()),
                                 auc_adenoma_vs_border=auc_or_nan(a[col].to_numpy(), b[col].to_numpy())))
    return pd.DataFrame(rows)


def distance(d):
    bins, summ = [], []
    sigs = ["new_same", "new_other", "route_same", "route_other", "marker", "geneset_route"]
    for c in CONTIGUOUS:
        s = d[(d.capture == c) & d.dist_signed.notna()]
        if s.empty:
            continue
        s = s.assign(bin=np.clip(np.round(s.dist_signed), -12, 12).astype(int))
        for sig in sigs:
            for col in (sig, f"{sig}_sm"):
                g = s.groupby(["bin", "annotation"])[col].agg(["mean", "median", "count"]).reset_index()
                bins.append(g.assign(capture=c, signal=sig, smoothed=col.endswith("_sm")))
                n = s[s.annotation == "normal_mucosa"]
                a = s[s.annotation == "adenoma"]
                dn, da = -n.dist_signed, a.dist_signed
                rho_n, p_n = spearmanr(dn, n[col])
                rho_a, p_a = spearmanr(da, a[col])
                summ.append(dict(capture=c, signal=sig, smoothed=col.endswith("_sm"),
                                 n_normal=len(n), n_normal_le2=int((dn <= 2).sum()),
                                 n_normal_gt5=int((dn > 5).sum()),
                                 normal_le2=n.loc[dn <= 2, col].mean(), normal_gt5=n.loc[dn > 5, col].mean(),
                                 rho_normal_dist=rho_n, p_normal=p_n,
                                 n_adenoma=len(a), adenoma_le2=a.loc[da <= 2, col].mean(),
                                 adenoma_gt5=a.loc[da > 5, col].mean(), rho_adenoma_depth=rho_a,
                                 p_adenoma=p_a, max_normal_dist=dn.max(), max_adenoma_depth=da.max()))
    return pd.concat(bins), pd.DataFrame(summ)


def route_calls(d):
    rows = []
    for c, s in d.groupby("capture", sort=False):
        aden = s.annotation == "adenoma"
        r = dict(capture=c, truth=s.route.iloc[0], n_adenoma=int(aden.sum()))
        for ref in ("same", "other"):
            for where, mask in (("adenoma", aden), ("all", np.ones(len(s), bool))):
                asc, ssc = s.loc[mask, f"ASC_{ref}"].mean(), s.loc[mask, f"SSC_{ref}"].mean()
                call = "conventional" if asc > ssc else "serrated"
                if max(asc, ssc) < 0.01:
                    call = "none"
                r[f"destvi_{ref}_{where}"] = call
                r[f"destvi_{ref}_{where}_asc_ssc"] = f"{asc:.3f}/{ssc:.3f}"
        called = s.loc[aden, "marker_call"]
        vc = called[called.isin(["conventional", "serrated"])].value_counts()
        r["marker"] = vc.idxmax() if len(vc) else "none"
        r["marker_share"] = vc.max() / vc.sum() if len(vc) else np.nan
        rows.append(r)
    t = pd.DataFrame(rows)
    for col in [c for c in t.columns if c.startswith("destvi_") and not c.endswith("asc_ssc")] + ["marker"]:
        t[f"{col}_ok"] = t[col] == t.truth
    return t


def main(st_dir, vis_dir, map_dir, out_dir, test=False):
    st_dir, vis_dir, map_dir, out_dir = map(Path, (st_dir, vis_dir, map_dir, out_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    caps = sorted(p.name.replace("_master.h5ad", "") for p in st_dir.glob("*_master.h5ad"))
    if test:
        caps = [c for c in caps if c.startswith("8270")]
    tag = "_test" if test else ""
    d = load(st_dir, vis_dir, map_dir, caps)
    d.to_csv(out_dir / f"map_spots{tag}.tsv.gz", sep="\t")
    t = metrics(d)
    t.round(4).to_csv(out_dir / f"map_signal_metrics{tag}.tsv", sep="\t", index=False)
    b = best_signal(t)
    b.to_csv(out_dir / f"map_best_signal{tag}.tsv", sep="\t", index=False)
    o = own_vs_other(t, d)
    o.round(4).to_csv(out_dir / f"map_own_vs_other{tag}.tsv", sep="\t", index=False)
    br = border(d)
    br.round(4).to_csv(out_dir / f"map_border_intermediate{tag}.tsv", sep="\t", index=False)
    db, ds = distance(d)
    db.round(4).to_csv(out_dir / f"map_distance_bins{tag}.tsv", sep="\t", index=False)
    ds.round(4).to_csv(out_dir / f"map_distance_summary{tag}.tsv", sep="\t", index=False)
    rc = route_calls(d)
    rc.to_csv(out_dir / f"map_route_calls{tag}.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 400)
    short = lambda c: c.split("_HTA11")[0]
    h = t[t.signal.isin(HEADLINE)].copy()
    h["capture"] = h.capture.map(short)
    for sm in (False, True):
        print(f"\n== AUC adenoma vs normal (smoothed={sm})")
        print(h[h.smoothed == sm].pivot(index="capture", columns="signal", values="auc")[HEADLINE].round(3))
        for met in ("dice_otsu", "bal_acc_otsu", "dice_loso", "bal_acc_loso", "sens_otsu", "sens_loso"):
            print(f"-- {met} (smoothed={sm})")
            print(h[h.smoothed == sm].pivot(index="capture", columns="signal", values=met)[HEADLINE].round(3))
    print("\n== best signal counts")
    print(b.groupby(["smoothed", "metric"]).best.value_counts().to_string())
    print("\n== own vs other\n", o.round(3).to_string(index=False))
    print("\n== border\n", br[~br.smoothed].round(3).to_string(index=False))
    print("\n== distance\n", ds.round(3).to_string(index=False))
    print("\n== route calls\n", rc.to_string(index=False))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:4], test="--test" in sys.argv)
