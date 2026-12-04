"""Extra E2 — a label-free healthy-reference anomaly score on Visium spots.

Does a score that only knows healthy lining find the polyp in tissue? Every spot is scored by how
far it lies from a healthy reference; the pathologist's annotation is used only to judge.

Shared space: genes present in all 7 Visium sections and in the DIS / VAL / non-epithelial scRNA
objects; log-normalised to 1e4 over those genes; 2,000 HVGs picked on the reference units only;
z-scored with reference statistics (clipped at +-10); 30 PCs fitted on 80 % of the reference units
(20 % held out to measure shift). Scores (higher = less healthy-like):
  knn      mean distance to the 15 nearest reference units (30-PC space)
  knn_adj  log knn minus a linear fit of log knn on log depth, fitted on held-out reference units
  recon    residual norm off the 30-PC subspace / sqrt(genes) (linear autoencoder)
References:
  R1  normal_mucosa spots of the OTHER labelled sections (all 4 for the polyp-only 7319 sections);
      norms plain | centred (every section centred on its own all-spot mean)
  R2  pseudo-spots of healthy scRNA cells: 10 cells = 4-9 healthy epithelial cells of one person +
      pooled NL non-epithelial cells, binomially thinned to depths drawn from the section's spots;
      own (the section's person) | other (other people of the same object); norms plain | centred |
      offset (per-gene platform offset learned on the OTHER labelled sections' normal spots vs
      their pseudo-spots of the same kind)
  R0  label-using ceiling (not label-free): a random half of the section's own normal_mucosa spots
      is the reference; AUC on adenoma vs the other half
  R3  within-section, no reference (negative control): local (kNN to all other spots), mode (kNN to
      the largest of 5 k-means clusters), median (distance from the median PC vector), lowrank
      (residual off 10 PCs)
Sensitivity (added after the test run, post hoc): the same with log-normalised HVGs centred but
not scaled to unit variance: R1 plainunscaled, R2 offsetunscaled, R0 unscaled, R3 localunscaled.
Primary scores (fixed before running): R1 knn plain; R2 own knn offset; R3 local.
Depth-equalised twin of every score (suffix __eq; added after the test run showed |rho| with depth
up to 0.9): the scored section's spots, the reference spots and the pseudo-spots are all binomially
thinned to one depth D = the section's 25th-percentile in-tissue depth (no labels); spots below D
are not scored (NaN). knn_adj is not computed for __eq (no depth spread left).

Writes OUT_DIR/e2_spots{_test}.tsv.gz (per spot, raw and hex-smoothed scores), e2_metrics{_test}.tsv
(per section x score: AUCs, annotation percentiles, flag rates, shift, depth rho),
e2_vs_map{_test}.tsv (primary scores next to the Map M2 signals).

Usage: python extra_spot_anomaly.py DATA_DIR CELLS_DIR ST_DIR MAP_DIR OUT_DIR [--test]
"""
import re
import sys
import zlib
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

from next_common import OBJECTS, NONEPI, SEED, obs_col, lognorm, pick_hvg
from map_analysis import HEX, ROUTE_OF

MIN_R1, MIN_R0 = 150, 40
EQ_Q = 0.25  # depth-equalised variant: every unit thinned to the section's 25th-percentile spot depth
KNN, N_PC, N_PC_LOW, N_PS, CELLS_PER_SPOT, EPI_MIN, EPI_MAX, MIN_OTHER = 15, 30, 10, 1500, 10, 4, 9, 50
LABELLED = ["8270_1", "8270_2", "8270_3", "8270_5"]
OTHER_ANN = ["normal_mucosa", "smooth_muscle", "lymphoid_follicle"]
ANNS = ["adenoma", "adenoma_border", "normal_mucosa", "smooth_muscle", "lymphoid_follicle"]
PRIMARY = {"R1": "R1_plain_knn", "R2": "R2own_offset_knn", "R3": "R3_local"}
VIS_PEOPLE = ["HTA11_8622", "HTA11_1938", "HTA11_7862", "HTA11_10711", "HTA11_7663", "HTA11_6134"]
MAP_SIGNALS = ["marker", "new_same", "new_other", "route_same", "geneset_route", "cnv", "nmf_route"]


def short(cap):
    return "_".join(cap.split("_")[:2])


def donor_of(cap):
    return "HTA11_" + str(int(re.search(r"HTA11_(\d+)", cap).group(1)))


def first_index(names, genes):
    return pd.Series(np.arange(len(names)), index=names)[~names.duplicated()].reindex(genes).to_numpy()


# ---------------------------------------------------------------- loading
def load_sections(st_dir):
    secs = {}
    for p in sorted(st_dir.glob("*_master.h5ad")):
        cap = p.name.replace("_master.h5ad", "")
        a = ad.read_h5ad(p)
        a = a[a.obs.in_tissue.astype(int) == 1].copy()
        o = a.obs
        X = sp.csr_matrix(a.X, dtype=np.float32)
        secs[cap] = dict(X=X, genes=pd.Index(a.var_names.astype(str)),
                         route=ROUTE_OF[str(o["Tumor Type"].iloc[0])], donor=donor_of(cap),
                         obs=pd.DataFrame({"annotation": o.pathology_annotation.astype(str).to_numpy(),
                                           "array_row": o.array_row.astype(int).to_numpy(),
                                           "array_col": o.array_col.astype(int).to_numpy(),
                                           "x": np.asarray(a.obsm["spatial"])[:, 0],
                                           "y": np.asarray(a.obsm["spatial"])[:, 1],
                                           "umi": np.asarray(X.sum(1)).ravel()},
                                          index=o.index.astype(str)))
        print(cap, secs[cap]["route"], X.shape, secs[cap]["obs"].annotation.value_counts().to_dict(), flush=True)
    return secs


def read_rows(h, rows, block=50000):
    """Selected rows of raw/X (CSR in h5), read in blocks of consecutive rows to bound memory."""
    g = h["raw/X"]
    indptr = g["indptr"][:]
    shape = tuple(g.attrs["shape"])
    rows = np.sort(rows)
    parts = []
    for b0 in range(0, shape[0], block):
        r = rows[(rows >= b0) & (rows < b0 + block)]
        if len(r) == 0:
            continue
        b1 = min(b0 + block, shape[0])
        lo, hi = indptr[b0], indptr[b1]
        blk = sp.csr_matrix((g["data"][lo:hi], g["indices"][lo:hi], indptr[b0:b1 + 1] - lo),
                            shape=(b1 - b0, shape[1]))
        parts.append(blk[r - b0].astype(np.float32))
    return sp.vstack(parts).tocsr()


def load_healthy(data_dir, cells_dir, test):
    """Healthy epithelial cells per object (cells table route == normal) and NL non-epithelial cells."""
    epi = {}
    for obj, fn in OBJECTS.items():
        cells = pd.read_csv(Path(cells_dir) / f"{obj}_cells.tsv.gz", sep="\t", usecols=["donor_id", "route"])
        rows = np.where((cells.route == "normal").to_numpy())[0]
        if test:  # keep every Visium person, thin the rest
            keep = cells.donor_id.iloc[rows].isin(VIS_PEOPLE)
            r2 = np.random.default_rng(SEED)
            rows = np.sort(np.r_[rows[keep.to_numpy()], r2.choice(rows[~keep.to_numpy()], 4000, replace=False)])
        with h5py.File(Path(data_dir) / fn, "r") as h:
            X = read_rows(h, rows)
            names = pd.Index(obs_col(h, "feature_name"))
        epi[obj] = dict(X=X, donor=cells.donor_id.to_numpy()[rows], names=names)
        print(obj, "healthy epithelial", X.shape, flush=True)
    with h5py.File(Path(data_dir) / NONEPI, "r") as h:
        cls = obs_col(h, "Sample_Classification", "obs")
        rows = np.where(cls == "NL")[0]
        X = read_rows(h, rows)
        names = pd.Index(obs_col(h, "feature_name"))
        dn = obs_col(h, "donor_id", "obs")[rows]
    print("NL non-epithelial", X.shape, flush=True)
    return epi, dict(X=X, donor=dn, names=names)


# ---------------------------------------------------------------- pseudo-spots
def thin(M, depth, rng):
    """Binomial thinning of each row of integer counts M to the target depth (rows below it kept)."""
    M = M.tocsr().astype(np.float64)
    tot = np.asarray(M.sum(1)).ravel()
    p = np.minimum(1.0, depth / np.maximum(tot, 1))
    rep = np.repeat(p, np.diff(M.indptr))
    M.data = rng.binomial(np.rint(M.data).astype(np.int64), rep).astype(np.float64)
    M.eliminate_zeros()
    return M.astype(np.float32)


def pseudo_spots(kind, person, obj, epi, non, rng, n=N_PS):
    """Unthinned sums of 10 cells, universe genes. kind own: epithelial cells of `person`; other: one
    random other person (>= MIN_OTHER healthy cells) per pseudo-spot."""
    E = epi[obj]
    if kind == "own":
        pools = [np.where(E["donor"] == person)[0]]
        if len(pools[0]) == 0:
            return None
    else:
        vc = pd.Series(E["donor"]).value_counts()
        others = [d for d, k in vc.items() if d != person and k >= MIN_OTHER]
        pools = [np.where(E["donor"] == d)[0] for d in others]
    n_epi = rng.integers(EPI_MIN, EPI_MAX + 1, n)
    ri, ci, rj, cj = [], [], [], []
    for i in range(n):
        pool = pools[rng.integers(len(pools))]
        ri += [i] * n_epi[i]
        ci += list(rng.choice(pool, n_epi[i], replace=len(pool) < n_epi[i]))
        k = CELLS_PER_SPOT - n_epi[i]
        rj += [i] * k
        cj += list(rng.integers(0, non["Xu"].shape[0], k))
    Ae = sp.csr_matrix((np.ones(len(ri), np.float32), (ri, ci)), shape=(n, E["Xu"].shape[0]))
    An = sp.csr_matrix((np.ones(len(rj), np.float32), (rj, cj)), shape=(n, non["Xu"].shape[0]))
    return (Ae @ E["Xu"] + An @ non["Xu"]).tocsr()


def rowsum(M):
    return np.asarray(M.sum(1)).ravel()


def colmean(L):
    return np.asarray(L.mean(0)).ravel()


# ---------------------------------------------------------------- scoring
def zspace(Lref, Lsec, fit, mode, scale=True):
    """z-scored HVG matrices for ref and section with reference sd. plain: reference mean for both;
    centred: each side centred on its own mean (section: all scored spots, no labels)."""
    mu = Lref[fit].mean(0)
    sd = Lref[fit].std(0) + 1e-3 if scale else 1.0
    Zr = (Lref - mu) / sd
    Zs = (Lsec - (Lsec.mean(0) if mode == "centred" else mu)) / sd
    return np.clip(Zr, -10, 10), np.clip(Zs, -10, 10)


def ref_scores(Zr, Zs, fit, hold, depth_hold, depth_sec, adj=True):
    pca = PCA(N_PC, random_state=SEED).fit(Zr[fit])
    Pr, Ps = pca.transform(Zr), pca.transform(Zs)
    nn = NearestNeighbors(n_neighbors=KNN).fit(Pr[fit])
    k_sec = nn.kneighbors(Ps)[0].mean(1)
    k_hold = nn.kneighbors(Pr[hold])[0].mean(1)
    rec = lambda Z, P: np.linalg.norm(Z - pca.inverse_transform(P), axis=1) / np.sqrt(Z.shape[1])
    out = {"knn": (k_sec, k_hold), "recon": (rec(Zs, Ps), rec(Zr[hold], Pr[hold]))}
    if adj:
        ld_hold, ld_sec = np.log(np.maximum(depth_hold, 1)), np.log(np.maximum(depth_sec, 1))
        b = np.polyfit(ld_hold, np.log(k_hold), 1)
        out["knn_adj"] = (np.log(k_sec) - np.polyval(b, ld_sec), np.log(k_hold) - np.polyval(b, ld_hold))
    return out


def within_section(Xc, names, rng):
    gi = pick_hvg(Xc, names, rng=rng)
    L = lognorm(Xc)[:, gi].toarray()
    out = {}
    Pu = PCA(N_PC, random_state=SEED).fit_transform(L - L.mean(0))
    out["R3_localunscaled"] = NearestNeighbors(n_neighbors=KNN + 1).fit(Pu).kneighbors(Pu)[0][:, 1:].mean(1)
    Z = np.clip((L - L.mean(0)) / (L.std(0) + 1e-3), -10, 10)
    P = PCA(N_PC, random_state=SEED).fit_transform(Z)
    d, _ = NearestNeighbors(n_neighbors=KNN + 1).fit(P).kneighbors(P)
    out["R3_local"] = d[:, 1:].mean(1)
    lab = KMeans(5, random_state=SEED, n_init=10).fit_predict(P)
    m = np.where(lab == np.bincount(lab).argmax())[0]
    d, i = NearestNeighbors(n_neighbors=KNN + 1).fit(P[m]).kneighbors(P)
    d = np.where(m[i] == np.arange(len(P))[:, None], np.nan, d)
    out["R3_mode"] = np.array([row[~np.isnan(row)][:KNN].mean() for row in d])
    out["R3_median"] = np.linalg.norm(P - np.median(P, 0), axis=1)
    Zm = np.clip((L - np.median(L, 0)) / (L.std(0) + 1e-3), -10, 10)
    pl = PCA(N_PC_LOW, random_state=SEED).fit(Zm)
    out["R3_lowrank"] = np.linalg.norm(Zm - pl.inverse_transform(pl.transform(Zm)), axis=1) / np.sqrt(Zm.shape[1])
    return out, len(m) / len(P)


def smooth_nan(d, v):
    """map_analysis.smooth, ignoring NaN neighbours; NaN where the spot itself is NaN."""
    pos = {(r, c): i for i, (r, c) in enumerate(zip(d.array_row, d.array_col))}
    out = np.full(len(v), np.nan)
    for i, (r, c) in enumerate(zip(d.array_row, d.array_col)):
        if np.isnan(v[i]):
            continue
        nb = [i] + [pos[(r + dr, c + dc)] for dr, dc in HEX if (r + dr, c + dc) in pos]
        out[i] = np.nanmean(v[nb])
    return out


# ---------------------------------------------------------------- metrics
def auc(y_pos, y_neg):
    if len(y_pos) < 5 or len(y_neg) < 5:
        return np.nan
    return roc_auc_score(np.r_[np.zeros(len(y_neg)), np.ones(len(y_pos))], np.r_[y_neg, y_pos])


def section_metrics(cap, s, col, hold):
    s = s[s[col].notna()]
    ann = s.annotation.to_numpy()
    r = dict(capture=cap, route=s.route.iloc[0], score=col, eq=col.endswith("__eq"), n_scored=len(s))
    for sm, c in ((False, col), (True, f"{col}_sm")):
        v = s[c].to_numpy()
        tag = "_sm" if sm else ""
        r[f"auc_epi{tag}"] = auc(v[ann == "adenoma"], v[ann == "normal_mucosa"])
        r[f"auc_all{tag}"] = auc(v[ann == "adenoma"], v[np.isin(ann, OTHER_ANN)])
        r[f"auc_border_vs_normal{tag}"] = auc(v[ann == "adenoma_border"], v[ann == "normal_mucosa"])
    v = s[col].to_numpy()
    pct = pd.Series(v).rank(pct=True).to_numpy()
    for a in ANNS:
        r[f"n_{a}"] = int((ann == a).sum())
        r[f"pct_{a}"] = np.median(pct[ann == a]) if (ann == a).any() else np.nan
    umi = s.umi.to_numpy()
    r["rho_depth"] = spearmanr(v, umi)[0]
    nm = ann == "normal_mucosa"
    r["rho_depth_normal"] = spearmanr(v[nm], umi[nm])[0] if nm.sum() >= 10 else np.nan
    r["rho_depth_adenoma"] = spearmanr(v[ann == "adenoma"], umi[ann == "adenoma"])[0]
    if hold is not None:
        q = np.quantile(hold, 0.95)
        r["flag95_all"] = (v > q).mean()
        for a in ANNS:
            r[f"flag95_{a}"] = (v[ann == a] > q).mean() if (ann == a).any() else np.nan
        if nm.any():
            logscale = "_knn_adj" in col
            mn, mh = np.median(v[nm]), np.median(hold)
            r["shift_ratio"] = np.exp(mn - mh) if logscale else mn / mh
            r["auc_normal_vs_ref"] = auc(v[nm], hold)
        r["auc_adenoma_vs_ref"] = auc(v[ann == "adenoma"], hold)
    return r


# ---------------------------------------------------------------- main
def main(data_dir, cells_dir, st_dir, map_dir, out_dir, test=False):
    data_dir, cells_dir, st_dir, map_dir, out_dir = map(Path, (data_dir, cells_dir, st_dir, map_dir, out_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    n_ps = 300 if test else N_PS
    secs = load_sections(st_dir)
    epi, non = load_healthy(data_dir, cells_dir, test)
    universe = None
    for s in secs.values():
        universe = s["genes"] if universe is None else universe.intersection(s["genes"])
    for E in list(epi.values()) + [non]:
        universe = universe.intersection(E["names"].unique())
    universe = pd.Index(sorted(universe))
    print("gene universe", len(universe), flush=True)
    for cap, s in secs.items():
        s["Xu"] = s["X"][:, first_index(s["genes"], universe)].tocsr()
        s["depth"] = rowsum(s["Xu"])
        s["normal"] = (s["obs"].annotation == "normal_mucosa").to_numpy()
        s["D"] = float(np.quantile(s["depth"], EQ_Q))
        print(cap, "depth median", np.median(s["depth"]), f"equalised depth D (q{EQ_Q})", s["D"],
              "by annotation", s["obs"].assign(dep=s["depth"]).groupby("annotation").dep.median().to_dict(), flush=True)
    for E in list(epi.values()) + [non]:
        E["Xu"] = E["X"][:, first_index(E["names"], universe)].tocsr()
    obj_of = {}
    for cap, s in secs.items():
        for o in OBJECTS:
            c = pd.read_csv(cells_dir / f"{o}_cells.tsv.gz", sep="\t", usecols=["donor_id"])
            if (c.donor_id == s["donor"]).any():
                obj_of[cap] = o
        print(cap, s["donor"], obj_of[cap], flush=True)
    labelled = [c for c in secs if short(c) in LABELLED]
    caps = list(secs) if not test else [c for c in secs if short(c) in ("8270_1", "8270_5", "7319_4")]

    # pseudo-spot sums per section and kind (unthinned; thinned per use)
    ps = {}
    for cap, s in secs.items():
        rng = np.random.default_rng(zlib.crc32(cap.encode()))
        for kind in ("own", "other"):
            M = pseudo_spots(kind, s["donor"], obj_of[cap], epi, non, rng, n_ps)
            if M is None:
                print(cap, kind, "no healthy cells of this person: skipped", flush=True)
                continue
            ps[(cap, kind)] = M
            print(cap, kind, "pseudo-spot sums", M.shape, "median depth before thinning", np.median(rowsum(M)), flush=True)

    def view(src, target, D, eq, rng, normal_only=False):
        """Counts of section `src` as used when scoring section `target`: (counts, row index)."""
        s = secs[src]
        rows = np.where(s["normal"])[0] if normal_only else np.arange(s["Xu"].shape[0])
        X = s["Xu"][rows]
        if eq:
            keep = s["depth"][rows] >= D
            rows, X = rows[keep], thin(X[keep], np.full(keep.sum(), D), rng)
        return X, rows

    def pseudo(src, kind, D, eq, rng):
        M = ps[(src, kind)]
        target = np.full(M.shape[0], D) if eq else rng.choice(secs[src]["depth"], M.shape[0], replace=True)
        return thin(M, target, rng)

    spot_tabs, mrows = [], []
    for cap in caps:
        s = secs[cap]
        d = s["obs"].copy()
        d.insert(0, "capture", cap)
        d["route"], d["donor"], d["depth_universe"] = s["route"], s["donor"], s["depth"]
        holds, extra = {}, {}
        for eq in (False, True):
            sfx = "__eq" if eq else ""
            D = s["D"]
            rng = np.random.default_rng(zlib.crc32(cap.encode()) + 1 + int(eq))
            Xs, srows = view(cap, cap, D, eq, rng)
            Ls_full = lognorm(Xs)
            sdepth = rowsum(Xs)
            # R1: normal spots of the other labelled sections
            others = [c for c in labelled if c != cap]
            parts = [view(c, cap, D, eq, rng, normal_only=True) for c in others]
            Rc = sp.vstack([p[0] for p in parts]).tocsr()
            Rsrc = np.concatenate([[k] * len(p[1]) for k, p in enumerate(parts)])
            cen_src = [colmean(lognorm(view(c, cap, D, eq, rng)[0])) for c in others]
            Rl, Rdepth = lognorm(Rc), rowsum(Rc)
            extra[f"R1_ref_spots{sfx}"] = Rc.shape[0]
            if Rc.shape[0] < MIN_R1:
                print(cap, "R1", sfx, "only", Rc.shape[0], "reference spots: skipped", flush=True)
                others = []
            perm = rng.permutation(Rc.shape[0])
            hold, fit = np.sort(perm[: len(perm) // 5]), np.sort(perm[len(perm) // 5:])
            gi = pick_hvg(Rc, universe, rng=rng)
            Lr, Ls = Rl[:, gi].toarray(), Ls_full[:, gi].toarray()
            for norm in (("plain", "centred", "plainunscaled") if others else ()):
                if norm == "centred":  # every section centred on its own all-spot mean (no labels)
                    cen = np.vstack(cen_src)[Rsrc][:, gi]
                    Zr, Zs = zspace(Lr - cen, Ls - Ls.mean(0), fit, "plain")
                else:
                    Zr, Zs = zspace(Lr, Ls, fit, "plain", scale=norm == "plain")
                for k, (v, h) in ref_scores(Zr, Zs, fit, hold, Rdepth[hold], sdepth, adj=not eq).items():
                    col = f"R1_{norm}_{k}{sfx}"
                    d[col], holds[col] = _fill(len(d), srows, v), h
            # R2: pseudo-spots of healthy scRNA cells
            for kind in ("own", "other"):
                if (cap, kind) not in ps:
                    continue
                M = pseudo(cap, kind, D, eq, rng)
                Lp, pdepth = lognorm(M), rowsum(M)
                perm = rng.permutation(M.shape[0])
                hold, fit = np.sort(perm[: len(perm) // 5]), np.sort(perm[len(perm) // 5:])
                gi = pick_hvg(M, universe, rng=rng)
                Lr, Ls = Lp[:, gi].toarray(), Ls_full[:, gi].toarray()
                off_src = [c for c in labelled if c != cap and (c, kind) in ps]
                gaps = []
                for c in off_src:  # platform offset: other section's normal spots minus its pseudo-spots
                    Xn, _ = view(c, cap, D, eq, rng, normal_only=True)
                    gaps.append(colmean(lognorm(Xn))[gi] - colmean(lognorm(pseudo(c, kind, D, eq, rng)))[gi])
                off = np.mean(gaps, 0)
                for norm in ("plain", "centred", "offset", "offsetunscaled"):
                    if norm.startswith("offset"):
                        Zr, Zs = zspace(Lr + off, Ls, fit, "plain", scale=norm == "offset")
                    else:
                        Zr, Zs = zspace(Lr, Ls, fit, norm)
                    for k, (v, h) in ref_scores(Zr, Zs, fit, hold, pdepth[hold], sdepth, adj=not eq).items():
                        col = f"R2{kind}_{norm}_{k}{sfx}"
                        d[col], holds[col] = _fill(len(d), srows, v), h
                extra[f"offset_sources_{kind}"] = ",".join(short(c) for c in off_src)
                extra[f"offset_mean_abs_{kind}{sfx}"] = float(np.mean(np.abs(off)))
            # R0: label-using ceiling, half of the section's OWN normal spots as reference (scored on the rest)
            nrm = np.where(s["normal"][srows])[0]
            if len(nrm) >= 2 * MIN_R0:
                half = np.sort(rng.permutation(nrm)[: len(nrm) // 2])
                pr = rng.permutation(len(half))
                hold, fit = np.sort(pr[: len(pr) // 5]), np.sort(pr[len(pr) // 5:])
                Xr = Xs[half]
                gi = pick_hvg(Xr, universe, rng=rng)
                Lr, Ls = Ls_full[half][:, gi].toarray(), Ls_full[:, gi].toarray()
                for norm, scale in (("", True), ("unscaled_", False)):
                    Zr, Zs = zspace(Lr, Ls, fit, "plain", scale=scale)
                    for k, (v, h) in ref_scores(Zr, Zs, fit, hold, sdepth[half][hold], sdepth, adj=False).items():
                        v = v.copy()
                        v[half] = np.nan
                        col = f"R0_own_section_{norm}{k}{sfx}"
                        d[col], holds[col] = _fill(len(d), srows, v), h
            # R3: within-section control
            r3, share = within_section(Xs, universe, rng)
            for k, v in r3.items():
                d[f"{k}{sfx}"] = _fill(len(d), srows, v)
            extra[f"mode_cluster_share{sfx}"] = share
            extra[f"n_scored{sfx}"] = len(srows)
        d = d.copy()
        scores = [c for c in d.columns if c.startswith(("R0_", "R1_", "R2", "R3_"))]
        for c in scores:
            d[f"{c}_sm"] = smooth_nan(d, d[c].to_numpy())
        for c in scores:
            r = section_metrics(cap, d, c, holds.get(c))
            r.update(donor=s["donor"], D=s["D"])
            if c.startswith("R2"):
                r["offset_sources"] = extra.get(f"offset_sources_{'own' if c.startswith('R2own') else 'other'}")
            mrows.append(r)
        print(cap, extra, flush=True)
        spot_tabs.append(d)
        t = pd.DataFrame([m for m in mrows if m["capture"] == cap]).set_index("score")
        print(cap, "\n", t[["n_scored", "auc_epi", "auc_epi_sm", "auc_all", "rho_depth"] +
                           [c for c in ["shift_ratio", "auc_normal_vs_ref"] if c in t]].round(3).to_string(), flush=True)

    spots = pd.concat(spot_tabs)
    spots.to_csv(out_dir / f"e2_spots{tag}.tsv.gz", sep="\t")
    met = pd.DataFrame(mrows)
    met.round(4).to_csv(out_dir / f"e2_metrics{tag}.tsv", sep="\t", index=False)

    # primary scores (and their depth-equalised twins) next to the Map M2 signals
    mp = pd.read_csv(map_dir / "map_signal_metrics.tsv", sep="\t")
    rows = []
    for cap in [c for c in caps if c in labelled]:
        for sm in (False, True):
            r = dict(capture=short(cap), route=secs[cap]["route"], smoothed=sm)
            for col in list(PRIMARY.values()) + [f"{c}__eq" for c in PRIMARY.values()]:
                q = met[(met.capture == cap) & (met.score == col)]
                r[col] = q[f"auc_epi{'_sm' if sm else ''}"].iloc[0] if len(q) else np.nan
            for sig in MAP_SIGNALS:
                q = mp[(mp.capture == cap) & (mp.signal == sig) & (mp.smoothed == sm)]
                r[f"map_{sig}"] = q.auc.iloc[0] if len(q) else np.nan
            rows.append(r)
    vs = pd.DataFrame(rows)
    vs.round(4).to_csv(out_dir / f"e2_vs_map{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 500)
    lab = met[met.auc_epi.notna()]
    print("\n== AUC adenoma vs normal, raw\n", lab.pivot(index="score", columns="capture", values="auc_epi").round(3))
    print("\n== AUC adenoma vs normal, smoothed\n", lab.pivot(index="score", columns="capture", values="auc_epi_sm").round(3))
    print("\n== vs map\n", vs.round(3).to_string(index=False))


def _fill(n, rows, v):
    out = np.full(n, np.nan)
    out[rows] = v
    return out


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:5], test="--test" in sys.argv)
