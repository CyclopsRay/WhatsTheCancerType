"""Extra F3: does the neighbourhood around the epithelium differ by route?

Chen et al. 2021 reported a cytotoxic immune microenvironment in serrated polyps. This script asks
whether a within-person paired look (polyp vs the same person's healthy lining) shows it, at three
levels: non-epithelial cells (scRNA), epithelial pseudobulk, and Visium spots.

Inputs
  DATA_DIR/vanderbilt_dis_val_non_epithelial.h5ad   raw integer counts in raw/X (read with h5py)
  PB_DIR/{DIS,VAL}_specimens.tsv, *_genes.tsv, *_pb_specimen.npz(+rows)   epithelial pseudobulk
  CORE_DIR/pooled_specimens.tsv, route_compare_POOL_all.tsv               pooled units + gene DE
  ST_DIR/*_master.h5ad                                                    Visium, raw counts in X

Decisions fixed before any class comparison (see report/extra_parts/f3.record.md)
  * Cell_Type has only 7 coarse labels (T, PLA, B, MYE, FIB, MAS, END); NK cells sit inside "T".
  * Cytotoxic T/NK cell: a T-labelled cell with >= 2 UMIs summed over GZMA GZMB GZMH PRF1 NKG7 GNLY
    (GZMK is not in the gene list). CD8 T cell: CD8A or CD8B >= 1 UMI.
  * The unit is the person x class: cells of all specimens of one person and one class are pooled.
    A unit enters when it holds >= MIN_CELLS non-epithelial cells (MIN_CELLS = 20); programme
    scores in one compartment need >= MIN_COMP cells of that compartment (10).
  * Programme score = mean over the programme's genes of log2(CPM + 1) of the pooled pseudobulk.
  * Epithelial: per specimen (>= 30 cells, as Core), averaged within unit x route; unit and route
    from Core's pooled_specimens.tsv (19 conventional / 15 serrated paired units).
  * Visium: per spot normalize_total(1e4) + log1p, sc.tl.score_genes (random_state 0).

Usage: python extra_neighbourhood.py DATA_DIR PB_DIR CORE_DIR ST_DIR OUT_DIR [--test]
"""
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
MIN_CELLS, MIN_COMP, MIN_EPI = 20, 10, 30
ROUTE = {"NL": "normal", "AD": "conventional", "SER": "serrated", "MSS": "MSS", "MSI-H": "MSI-H"}
ROUTES = ["conventional", "serrated"]
CYTO_CALL = ["GZMA", "GZMB", "GZMH", "PRF1", "NKG7", "GNLY"]
PROG = {
    "cytotoxic": ["GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "NKG7", "GNLY", "IFNG", "CD8A", "CD8B",
                  "KLRD1", "CST7"],
    "exhaustion": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "CXCL13", "ENTPD1", "LAYN"],
    "interferon": ["ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF1", "IFITM1",
                   "GBP1", "CXCL9", "CXCL10", "IDO1"],
    "mhc1": ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "PSMB9"],
    "mhc2": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74"],
    "fib_activation": ["FAP", "POSTN", "ACTA2", "TAGLN", "COL1A1", "COL3A1", "MMP2", "THY1", "INHBA",
                       "CTHRC1"],
    "lymphoid": ["PTPRC", "CD3D", "CD3E", "MS4A1", "CD79A", "CD19", "CR2", "CCR7", "CCL19", "CCL21",
                 "LTB"],
}
# compartment -> programmes scored in its pooled pseudobulk
COMP_PROG = {"T": ["cytotoxic", "exhaustion", "interferon"],
             "MYE": ["interferon", "mhc1", "mhc2"],
             "FIB": ["fib_activation", "interferon"],
             "ALL": ["cytotoxic", "interferon", "mhc1", "mhc2"]}
EPI_PROG = ["interferon", "mhc1", "mhc2", "cytotoxic"]
VIS_PROG = ["cytotoxic", "exhaustion", "interferon", "mhc1", "mhc2", "fib_activation", "lymphoid"]
AUTHOR_COLS = ["Cytotoxicity", "Exhaustion", "MHC", "Interferon", "T cell CD8", "NK cell",
               "IFN stimulated EPI"]
TYPES = ["T", "cytoT", "CD8T", "B", "PLA", "MYE", "MAS", "FIB", "END"]


# ---------------------------------------------------------------- non-epithelial cells
def cat(h, path):
    o = h[path]
    if isinstance(o, h5py.Group):
        return pd.Categorical.from_codes(o["codes"][:], o["categories"][:].astype(str)).astype(str)
    return o[:].astype(str)


def gene_index(names):
    idx = {}
    for i, n in enumerate(names):
        idx.setdefault(n, i)
    return idx


def load_nonepi(path):
    with h5py.File(path, "r") as h:
        obs = pd.DataFrame({c: cat(h, f"obs/{c}") for c in
                            ["HTAN Specimen ID", "donor_id", "Sample_Classification", "Tumor_Type",
                             "Cell_Type", "tissue"]})
        g = h["raw/X"]
        X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
        names = cat(h, "raw/var/feature_name")
    assert np.allclose(X.data[:10000], np.round(X.data[:10000])), "raw/X is not integer counts"
    idx = gene_index(names)
    obs["cls"] = obs.Sample_Classification.map(ROUTE)
    cyto = np.asarray(X[:, [idx[g] for g in CYTO_CALL]].sum(1)).ravel() >= 2
    cd8 = np.asarray(X[:, [idx["CD8A"], idx["CD8B"]]].sum(1)).ravel() > 0
    isT = obs.Cell_Type.to_numpy() == "T"
    obs["cytoT"], obs["CD8T"] = isT & cyto, isT & cd8
    obs["unit"] = obs.donor_id + "|" + obs.cls
    return obs, X, names, idx


def inventory(obs, pb_dir):
    epi = pd.concat([pd.read_csv(pb_dir / f"{o}_specimens.tsv", sep="\t").assign(object=o)
                     for o in ("DIS", "VAL")]).set_index("HTAN Specimen ID")
    ct = pd.crosstab(obs["HTAN Specimen ID"], obs.Cell_Type)
    s = obs.groupby("HTAN Specimen ID").agg(donor_id=("donor_id", "first"), cls=("cls", "first"),
                                            Tumor_Type=("Tumor_Type", "first"),
                                            n_nonepi=("cls", "size"))
    s = s.join(ct).join(epi[["object", "n_cells", "route"]].rename(
        columns={"n_cells": "n_epi", "route": "epi_route"}))
    s["nonepi_per_epi"] = s.n_nonepi / s.n_epi
    return s.reset_index()


def unit_table(obs, inv):
    """Person x class pooled cell counts per type, plus epithelial cells of the same specimens."""
    g = obs.groupby("unit")
    u = g.agg(donor_id=("donor_id", "first"), cls=("cls", "first"), n=("cls", "size"),
              n_specimens=("HTAN Specimen ID", "nunique"),
              tumor_types=("Tumor_Type", lambda x: ",".join(sorted(set(x)))))
    u = u.join(pd.crosstab(obs.unit, obs.Cell_Type))
    u["cytoT"] = g.cytoT.sum()
    u["CD8T"] = g.CD8T.sum()
    inv = inv.assign(unit=inv.donor_id + "|" + inv.cls)
    u["n_epi"] = inv.groupby("unit").n_epi.sum(min_count=1)
    u["n_spec_with_epi"] = inv.groupby("unit").n_epi.count()
    return u


def pairing_counts(u):
    rows = []
    for thr in (1, 10, 20, 50):
        ok = u[u.n >= thr]
        by = ok.groupby("donor_id").cls.agg(set)
        r = dict(min_nonepi_cells=thr)
        for route in ROUTES:
            r[f"paired_{route}"] = int(sum(("normal" in c and route in c) for c in by))
        r["both_routes_and_normal"] = int(sum({"normal", *ROUTES} <= c for c in by))
        for c in ["normal", *ROUTES, "MSS", "MSI-H"]:
            r[f"people_{c}"] = int((ok.cls == c).sum())
        rows.append(r)
    return pd.DataFrame(rows)


def shares(u):
    f = pd.DataFrame(index=u.index)
    for t in TYPES:
        f[t] = u[t] / u.n
    f["cytoT_of_T"] = u.cytoT / u["T"].where(u["T"] >= MIN_COMP)
    f["CD8T_of_T"] = u.CD8T / u["T"].where(u["T"] >= MIN_COMP)
    # density proxy: cells per epithelial cell of the same specimens (biased by sorting / QC)
    full = u.n_spec_with_epi == u.n_specimens
    f["T_per_epi"] = (u["T"] / u.n_epi).where(full)
    f["cytoT_per_epi"] = (u.cytoT / u.n_epi).where(full)
    f["nonepi_per_epi"] = (u.n / u.n_epi).where(full)
    return f


def paired_deltas(val, u, min_n=MIN_CELLS):
    """val: Series indexed by unit. Returns long table donor, route, polyp, normal, delta."""
    ok = u[(u.n >= min_n)]
    rows = []
    for d, g in ok.groupby("donor_id"):
        cls = dict(zip(g.cls, g.index))
        if "normal" not in cls:
            continue
        for route in ROUTES:
            if route in cls:
                p, n = val.get(cls[route], np.nan), val.get(cls["normal"], np.nan)
                if np.isfinite(p) and np.isfinite(n):
                    rows.append(dict(donor_id=d, route=route, polyp=p, normal=n, delta=p - n))
    return pd.DataFrame(rows, columns=["donor_id", "route", "polyp", "normal", "delta"])


def test_deltas(dl, label):
    """Per route: signed-rank on deltas; across routes: Mann-Whitney of deltas."""
    r = dict(measure=label)
    for route in ROUTES:
        x = dl.loc[dl.route == route, "delta"].to_numpy()
        r[f"n_{route}"] = len(x)
        r[f"median_delta_{route}"] = np.median(x) if len(x) else np.nan
        r[f"up_{route}"] = int((x > 0).sum())
        r[f"p_{route}"] = wilcoxon(x).pvalue if len(x) >= 3 and np.any(x != 0) else np.nan
    a = dl.loc[dl.route == "serrated", "delta"]
    b = dl.loc[dl.route == "conventional", "delta"]
    r["p_serr_vs_conv_delta"] = mannwhitneyu(a, b).pvalue if len(a) >= 2 and len(b) >= 2 else np.nan
    return r


def unpaired(val, u, label, min_n=MIN_CELLS):
    ok = u[u.n >= min_n]
    v = val.reindex(ok.index)
    r = dict(measure=label)
    for c in ["normal", *ROUTES, "MSS", "MSI-H"]:
        x = v[ok.cls == c].dropna()
        r[f"n_{c}"], r[f"median_{c}"] = len(x), x.median() if len(x) else np.nan
    a, b = v[ok.cls == "serrated"].dropna(), v[ok.cls == "conventional"].dropna()
    r["p_serr_vs_conv"] = mannwhitneyu(a, b).pvalue if len(a) >= 2 and len(b) >= 2 else np.nan
    for route in ROUTES:
        x = v[ok.cls == route].dropna()
        n = v[ok.cls == "normal"].dropna()
        r[f"p_{route}_vs_normal"] = mannwhitneyu(x, n).pvalue if len(x) >= 2 and len(n) >= 2 else np.nan
    return r


def bh(df, cols):
    for c in cols:
        m = df[c].notna()
        df[c.replace("p_", "padj_", 1)] = np.nan
        if m.any():
            df.loc[m, c.replace("p_", "padj_", 1)] = multipletests(df.loc[m, c], method="fdr_bh")[1]
    return df


def prog_score(counts_row_sums, X_unit, idx, genes):
    """Mean log2(CPM+1) over the programme genes present."""
    present = [idx[g] for g in genes if g in idx]
    cpm = X_unit[:, present] / counts_row_sums[:, None] * 1e6
    return np.log2(cpm + 1).mean(1)


def programmes_nonepi(obs, X, idx, u):
    """Pooled pseudobulk per unit x compartment -> programme scores."""
    rows = []
    for comp, progs in COMP_PROG.items():
        mask = np.ones(len(obs), bool) if comp == "ALL" else (obs.Cell_Type.to_numpy() == comp)
        codes, units = pd.factorize(obs.unit[mask])
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                          shape=(len(units), len(codes)))
        pb = (G @ X[mask]).toarray()
        ncell = np.bincount(codes)
        tot = pb.sum(1)
        for p in progs:
            sc_ = prog_score(tot, pb, idx, PROG[p])
            for k, un in enumerate(units):
                rows.append(dict(unit=un, compartment=comp, programme=p, n_comp_cells=int(ncell[k]),
                                 score=sc_[k]))
    t = pd.DataFrame(rows)
    return t[t.n_comp_cells >= MIN_COMP]


# ---------------------------------------------------------------- epithelial pseudobulk
def epithelial(pb_dir, core_dir):
    ps = pd.read_csv(core_dir / "pooled_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    rows = []
    for obj in ("DIS", "VAL"):
        genes = pd.read_csv(pb_dir / f"{obj}_genes.tsv", sep="\t")
        idx = gene_index(genes.gene.astype(str))
        pb = sp.load_npz(pb_dir / f"{obj}_pb_specimen.npz").toarray()
        spec = pd.read_csv(pb_dir / f"{obj}_pb_specimen_rows.tsv", sep="\t")["specimen"].to_numpy()
        tot = pb.sum(1)
        for p in EPI_PROG:
            s = prog_score(tot, pb, idx, PROG[p])
            rows += [dict(specimen=sp_, programme=p, score=v) for sp_, v in zip(spec, s)]
    t = pd.DataFrame(rows).join(ps, on="specimen")
    t = t[t.n_cells >= MIN_EPI].dropna(subset=["unit"])
    per = t.groupby(["unit", "route", "programme"]).score.mean().reset_index()
    out, tests = [], []
    for p in EPI_PROG:
        q = per[per.programme == p]
        dl = []
        for unit, g in q.groupby("unit"):
            v = dict(zip(g.route, g.score))
            if "normal" in v:
                for route in ROUTES:
                    if route in v:
                        dl.append(dict(donor_id=unit, route=route, polyp=v[route], normal=v["normal"],
                                       delta=v[route] - v["normal"]))
        dl = pd.DataFrame(dl)
        out.append(dl.assign(programme=p))
        tests.append(test_deltas(dl, f"epithelium {p}"))
    return pd.concat(out), bh(pd.DataFrame(tests), ["p_conventional", "p_serrated", "p_serr_vs_conv_delta"])


EPI_FILES = {"DIS": "vanderbilt_dis_epithelial.h5ad", "VAL": "vanderbilt_val_epithelial.h5ad"}
IMMUNE_CALL = ["PTPRC", "CD3E", "CD3D", "CD2", "CD7"]


def epi_cells(data_dir, core_dir, test=False):
    """Where does the cytotoxic signal in the epithelial pseudobulk come from? Per epithelial cell:
    UMIs of the 6 cytotoxic call genes and of 5 pan-lymphocyte genes, read in row chunks from raw/X.
    Per specimen: share of cells with >= 1 / >= 2 cytotoxic UMIs, share of 'lymphocyte-like' cells
    (cytotoxic >= 2 and immune >= 1), cytotoxic UMIs per 10k, and the share of all cytotoxic UMIs
    carried by the lymphocyte-like cells."""
    rows = []
    for obj, fname in EPI_FILES.items():
        with h5py.File(data_dir / fname, "r") as h:
            spec = cat(h, "obs/HTAN Specimen ID")
            ctype = cat(h, "obs/Cell_Type")
            idx = gene_index(cat(h, "raw/var/feature_name"))
            g = h["raw/X"]
            indptr = g["indptr"][:]
            ncol = int(g.attrs["shape"][1])
            cy = np.array([idx[x] for x in CYTO_CALL])
            im = np.array([idx[x] for x in IMMUNE_CALL if x in idx])
            n = len(indptr) - 1 if not test else min(len(indptr) - 1, 6000)
            cyto, imm, tot = np.zeros(n), np.zeros(n), np.zeros(n)
            step = 5000
            for s0 in range(0, n, step):
                s1 = min(n, s0 + step)
                a, b = indptr[s0], indptr[s1]
                M = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[s0:s1 + 1] - a),
                                  shape=(s1 - s0, ncol))
                tot[s0:s1] = np.asarray(M.sum(1)).ravel()
                cyto[s0:s1] = np.asarray(M[:, cy].sum(1)).ravel()
                imm[s0:s1] = np.asarray(M[:, im].sum(1)).ravel()
        c = pd.DataFrame({"specimen": spec[:n], "Cell_Type": ctype[:n], "cyto": cyto, "imm": imm, "tot": tot})
        c["lymph_like"] = (c.cyto >= 2) & (c.imm >= 1)
        print(obj, "cells", n, "cyto>=1", round((c.cyto >= 1).mean(), 4), "lymph-like",
              round(c.lymph_like.mean(), 4), flush=True)
        print(pd.crosstab(c.Cell_Type, c.cyto >= 2, normalize="index").round(4), flush=True)
        for sp_, s in c.groupby("specimen"):
            rows.append(dict(specimen=sp_, object=obj, n_cells=len(s),
                             frac_cyto1=(s.cyto >= 1).mean(), frac_cyto2=(s.cyto >= 2).mean(),
                             frac_lymph_like=s.lymph_like.mean(),
                             cyto_per10k=1e4 * s.cyto.sum() / s.tot.sum(),
                             cyto_share_in_lymph_like=s.loc[s.lymph_like, "cyto"].sum() / max(s.cyto.sum(), 1),
                             cyto_per10k_without_lymph_like=1e4 * s.loc[~s.lymph_like, "cyto"].sum()
                             / s.loc[~s.lymph_like, "tot"].sum()))
    t = pd.DataFrame(rows)
    ps = pd.read_csv(core_dir / "pooled_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    t = t.join(ps[["unit", "route"]], on="specimen")
    t = t[t.n_cells >= MIN_EPI].dropna(subset=["unit"])
    tests, dls = [], []
    for m in ["frac_cyto1", "frac_cyto2", "frac_lymph_like", "cyto_per10k", "cyto_per10k_without_lymph_like",
              "cyto_share_in_lymph_like"]:
        per = t.groupby(["unit", "route"])[m].mean().reset_index()
        dl = []
        for unit, g in per.groupby("unit"):
            v = dict(zip(g.route, g[m]))
            if "normal" in v:
                dl += [dict(donor_id=unit, route=r, polyp=v[r], normal=v["normal"], delta=v[r] - v["normal"])
                       for r in ROUTES if r in v]
        dl = pd.DataFrame(dl, columns=["donor_id", "route", "polyp", "normal", "delta"])
        dls.append(dl.assign(measure=m))
        tests.append(test_deltas(dl, f"epithelial cells {m}"))
    return t, pd.concat(dls), bh(pd.DataFrame(tests), ["p_conventional", "p_serrated", "p_serr_vs_conv_delta"])


def epi_gene_lookup(core_dir):
    rc = pd.read_csv(core_dir / "route_compare_POOL_all.tsv", sep="\t", index_col=0)
    rows = []
    for p in EPI_PROG:
        for g in PROG[p]:
            m = rc[rc.gene == g]
            if len(m):
                r = m.iloc[0]
                rows.append(dict(programme=p, gene=g, lfc_conv=r.log2FoldChange_conv, padj_conv=r.padj_conv,
                                 lfc_serr=r.log2FoldChange_serr, padj_serr=r.padj_serr,
                                 diff_padj=r.diff_padj, category=r.category))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Visium
def visium(st_dir, caps):
    import anndata as ad
    import scanpy as sc
    out = []
    for cap in caps:
        a = ad.read_h5ad(st_dir / f"{cap}_master.h5ad")
        a = a[a.obs.in_tissue.astype(int) == 1].copy()
        a.var_names_make_unique()
        route = {"TA/TVA": "conventional", "SSL/HP": "serrated"}[str(a.obs["Tumor Type"].iloc[0])]
        raw = sp.csr_matrix(a.X)
        umi = {"u_total": np.asarray(raw.sum(1)).ravel()}
        for p, genes in list(PROG.items()) + [("cytocall", CYTO_CALL)]:
            cols = [a.var_names.get_loc(g) for g in genes if g in a.var_names]
            umi[f"u_{p}"] = np.asarray(raw[:, cols].sum(1)).ravel()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        d = pd.DataFrame({"capture": cap, "route": route,
                          "annotation": a.obs.pathology_annotation.astype(str).to_numpy(),
                          "array_row": a.obs.array_row.astype(int).to_numpy(),
                          "array_col": a.obs.array_col.astype(int).to_numpy(),
                          "x": np.asarray(a.obsm["spatial"])[:, 0], "y": np.asarray(a.obsm["spatial"])[:, 1]},
                         index=a.obs_names.astype(str))
        for p in VIS_PROG:
            genes = [g for g in PROG[p] if g in a.var_names]
            sc.tl.score_genes(a, genes, score_name=f"s_{p}", random_state=0)
            d[p] = a.obs[f"s_{p}"].to_numpy()
        for c in AUTHOR_COLS:
            d[f"auth_{c}"] = a.obs[c].astype(float).to_numpy() if c in a.obs else np.nan
        for k, val in umi.items():
            d[k] = val
        xy = d[["x", "y"]].to_numpy()
        spacing = np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])
        pol = d.annotation.isin(["adenoma", "adenoma_border"]).to_numpy()
        dist = np.full(len(d), np.nan)
        if pol.any() and (~pol).any():
            dist[pol] = cKDTree(xy[~pol]).query(xy[pol])[0] / spacing
            dist[~pol] = -cKDTree(xy[pol]).query(xy[~pol])[0] / spacing
        d["dist_signed"] = dist
        d["spacing_px"] = spacing
        print(cap, route, len(d), d.annotation.value_counts().to_dict(), flush=True)
        out.append(d)
    return pd.concat(out)


def auc(a, b):
    if len(a) < 5 or len(b) < 5:
        return np.nan
    return roc_auc_score(np.r_[np.zeros(len(b)), np.ones(len(a))], np.r_[b, a])


def visium_summaries(v):
    scores = VIS_PROG + [f"auth_{c}" for c in AUTHOR_COLS]
    by_ann = v.groupby(["capture", "route", "annotation"])[scores].mean()
    by_ann["n_spots"] = v.groupby(["capture", "route", "annotation"]).size()
    rows, ctrl, edge = [], [], []
    for c, s in v.groupby("capture", sort=True):
        ann = s.annotation
        for p in scores:
            a, n = s.loc[ann == "adenoma", p], s.loc[ann == "normal_mucosa", p]
            rows.append(dict(capture=c, route=s.route.iloc[0], score=p, n_adenoma=len(a), n_normal=len(n),
                             mean_adenoma=a.mean(), mean_normal=n.mean() if len(n) else np.nan,
                             diff_adenoma_minus_normal=a.mean() - n.mean() if len(n) else np.nan,
                             auc_adenoma_vs_normal=auc(a.to_numpy(), n.to_numpy())))
            if (ann == "lymphoid_follicle").any():
                lf, rest = s.loc[ann == "lymphoid_follicle", p], s.loc[ann != "lymphoid_follicle", p]
                ctrl.append(dict(capture=c, score=p, n_follicle=len(lf), mean_follicle=lf.mean(),
                                 mean_rest=rest.mean(), auc_follicle_vs_rest=auc(lf.to_numpy(), rest.to_numpy())))
            # polyp edge (<= 2 spacings from non-polyp tissue) vs core (> 4)
            pa = s[ann == "adenoma"]
            e, k = pa.loc[pa.dist_signed <= 2, p], pa.loc[pa.dist_signed > 4, p]
            nm = s[ann == "normal_mucosa"]
            ne, nf = nm.loc[-nm.dist_signed <= 2, p], nm.loc[-nm.dist_signed > 5, p]
            rho = spearmanr(pa.dist_signed, pa[p])[0] if len(pa) > 5 else np.nan
            edge.append(dict(capture=c, route=s.route.iloc[0], score=p, n_edge=len(e), n_core=len(k),
                             mean_edge=e.mean(), mean_core=k.mean(), edge_minus_core=e.mean() - k.mean(),
                             rho_depth=rho, n_normal_near=len(ne), n_normal_far=len(nf),
                             normal_near=ne.mean() if len(ne) else np.nan,
                             normal_far=nf.mean() if len(nf) else np.nan))
    return by_ann.reset_index(), pd.DataFrame(rows), pd.DataFrame(ctrl), pd.DataFrame(edge)


PB_PROG = VIS_PROG + ["cytocall"]


def region_pb(v, keys):
    """Region pseudobulk: summed programme UMIs per 10k summed UMIs, per group."""
    cols = ["u_total"] + [f"u_{p}" for p in PB_PROG]
    g = v.groupby(keys)[cols].sum()
    out = pd.DataFrame({f"pb_{p}": 1e4 * g[f"u_{p}"] / g.u_total for p in PB_PROG})
    out["n_spots"] = v.groupby(keys).size()
    out["umi_cytocall"] = g.u_cytocall.astype(int)
    out["umi_total"] = g.u_total.astype(int)
    out["spots_with_cytocall_umi"] = v.assign(c=v.u_cytocall > 0).groupby(keys).c.mean()
    return out.reset_index()


def region_contrasts(rp):
    """Per section: adenoma vs normal_mucosa ratio (log2) of the region pseudobulk."""
    rows = []
    for c, s in rp.groupby("capture"):
        s = s.set_index("annotation")
        r = dict(capture=c, route=s.route.iloc[0])
        for p in PB_PROG:
            r[f"adenoma_{p}"] = s.loc["adenoma", f"pb_{p}"]
            if "normal_mucosa" in s.index:
                r[f"normal_{p}"] = s.loc["normal_mucosa", f"pb_{p}"]
                r[f"log2_adenoma_over_normal_{p}"] = np.log2(s.loc["adenoma", f"pb_{p}"] /
                                                             s.loc["normal_mucosa", f"pb_{p}"])
            if "lymphoid_follicle" in s.index:
                r[f"log2_follicle_over_adenoma_{p}"] = np.log2(s.loc["lymphoid_follicle", f"pb_{p}"] /
                                                               s.loc["adenoma", f"pb_{p}"])
        rows.append(r)
    return pd.DataFrame(rows)


def visium_bins(v):
    s = v[v.dist_signed.notna()].assign(bin=lambda d: np.clip(np.round(d.dist_signed), -10, 10).astype(int))
    g = s.groupby(["capture", "route", "bin"])[VIS_PROG].mean()
    g["n"] = s.groupby(["capture", "route", "bin"]).size()
    g["n_normal"] = s.assign(nm=s.annotation == "normal_mucosa").groupby(["capture", "route", "bin"]).nm.sum()
    pb = region_pb(s, ["capture", "route", "bin"]).set_index(["capture", "route", "bin"])
    return g.join(pb.drop(columns="n_spots")).reset_index()


# ---------------------------------------------------------------- main
def main(data_dir, pb_dir, core_dir, st_dir, out_dir, test=False):
    data_dir, pb_dir, core_dir, st_dir, out_dir = map(Path, (data_dir, pb_dir, core_dir, st_dir, out_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 500)

    # 1. inventory
    obs, X, names, idx = load_nonepi(data_dir / "vanderbilt_dis_val_non_epithelial.h5ad")
    missing = {p: [g for g in gs if g not in idx] for p, gs in PROG.items()}
    print("genes missing from the non-epithelial object:", missing, flush=True)
    inv = inventory(obs, pb_dir)
    inv.to_csv(out_dir / f"f3_inventory_specimens{tag}.tsv", sep="\t", index=False)
    u = unit_table(obs, inv)
    u.to_csv(out_dir / f"f3_units{tag}.tsv", sep="\t")
    pc = pairing_counts(u)
    pc.to_csv(out_dir / f"f3_pairing_counts{tag}.tsv", sep="\t", index=False)
    print("\n== specimens by class\n", inv.groupby("cls").agg(
        specimens=("n_nonepi", "size"), people=("donor_id", "nunique"), cells=("n_nonepi", "sum"),
        median=("n_nonepi", "median"), with_epi=("n_epi", lambda x: x.notna().sum()),
        median_ratio=("nonepi_per_epi", "median")), flush=True)
    print("\n== pairing counts\n", pc.to_string(index=False), flush=True)
    print("\n== cells per class x type\n", pd.crosstab(obs.cls, obs.Cell_Type, margins=True), flush=True)

    # 2. composition
    f = shares(u)
    f.to_csv(out_dir / f"f3_unit_shares{tag}.tsv", sep="\t")
    measures = TYPES + ["cytoT_of_T", "CD8T_of_T", "T_per_epi", "cytoT_per_epi", "nonepi_per_epi"]
    dls, pt, ut = [], [], []
    for m in measures:
        dl = paired_deltas(f[m], u)
        dls.append(dl.assign(measure=m))
        pt.append(test_deltas(dl, m))
        ut.append(unpaired(f[m], u, m))
    comp_dl = pd.concat(dls)
    comp_dl.to_csv(out_dir / f"f3_composition_paired_deltas{tag}.tsv", sep="\t", index=False)
    comp_p = bh(pd.DataFrame(pt), ["p_conventional", "p_serrated", "p_serr_vs_conv_delta"])
    comp_u = bh(pd.DataFrame(ut), ["p_serr_vs_conv", "p_conventional_vs_normal", "p_serrated_vs_normal"])
    comp_p.to_csv(out_dir / f"f3_composition_paired{tag}.tsv", sep="\t", index=False)
    comp_u.to_csv(out_dir / f"f3_composition_unpaired{tag}.tsv", sep="\t", index=False)
    print("\n== composition, paired\n", comp_p.round(3).to_string(index=False), flush=True)
    print("\n== composition, unpaired (people)\n", comp_u.round(3).to_string(index=False), flush=True)

    # 3a. programmes in non-epithelial compartments
    pr = programmes_nonepi(obs, X, idx, u)
    pr.to_csv(out_dir / f"f3_programmes_units{tag}.tsv", sep="\t", index=False)
    dls, pt, ut = [], [], []
    for (comp, p), g in pr.groupby(["compartment", "programme"], sort=False):
        val = g.set_index("unit").score
        lab = f"{comp} {p}"
        dl = paired_deltas(val, u)
        dls.append(dl.assign(measure=lab))
        pt.append(test_deltas(dl, lab))
        ut.append(unpaired(val, u, lab))
    pd.concat(dls).to_csv(out_dir / f"f3_programmes_paired_deltas{tag}.tsv", sep="\t", index=False)
    prog_p = bh(pd.DataFrame(pt), ["p_conventional", "p_serrated", "p_serr_vs_conv_delta"])
    prog_u = bh(pd.DataFrame(ut), ["p_serr_vs_conv", "p_conventional_vs_normal", "p_serrated_vs_normal"])
    prog_p.to_csv(out_dir / f"f3_programmes_paired{tag}.tsv", sep="\t", index=False)
    prog_u.to_csv(out_dir / f"f3_programmes_unpaired{tag}.tsv", sep="\t", index=False)
    print("\n== programmes, paired\n", prog_p.round(3).to_string(index=False), flush=True)
    print("\n== programmes, unpaired\n", prog_u.round(3).to_string(index=False), flush=True)

    # 3b. epithelial pseudobulk
    edl, ep = epithelial(pb_dir, core_dir)
    edl.to_csv(out_dir / f"f3_epithelial_paired_deltas{tag}.tsv", sep="\t", index=False)
    ep.to_csv(out_dir / f"f3_epithelial_paired{tag}.tsv", sep="\t", index=False)
    gl = epi_gene_lookup(core_dir)
    gl.to_csv(out_dir / f"f3_epithelial_gene_lookup{tag}.tsv", sep="\t", index=False)
    print("\n== epithelial programmes, paired\n", ep.round(4).to_string(index=False), flush=True)
    print("\n== epithelial genes (Core pooled DE)\n", gl.round(3).to_string(index=False), flush=True)
    ec, ecd, ect = epi_cells(data_dir, core_dir, test)
    ec.to_csv(out_dir / f"f3_epithelial_cyto_cells_specimens{tag}.tsv", sep="\t", index=False)
    ecd.to_csv(out_dir / f"f3_epithelial_cyto_cells_paired_deltas{tag}.tsv", sep="\t", index=False)
    ect.to_csv(out_dir / f"f3_epithelial_cyto_cells_paired{tag}.tsv", sep="\t", index=False)
    print("\n== epithelial cells carrying cytotoxic UMIs, paired\n", ect.round(4).to_string(index=False), flush=True)

    # 4. Visium
    import anndata as ad
    caps = []
    # the folder also holds carcinoma and non-HTA11 captures (added for extra F2): keep HTA11 polyps
    for p in sorted(st_dir.glob("*HTA11*_master.h5ad")):
        b = ad.read_h5ad(p, backed="r")
        if str(b.obs["Tumor Type"].iloc[0]) in ("TA/TVA", "SSL/HP"):
            caps.append(p.name.replace("_master.h5ad", ""))
        b.file.close()
    print("polyp captures:", caps, flush=True)
    if test:
        caps = [c for c in caps if c.startswith("8270_2")]
    v = visium(st_dir, caps)
    v.to_csv(out_dir / f"f3_visium_spots{tag}.tsv.gz", sep="\t")
    by_ann, an, ctrl, edge = visium_summaries(v)
    by_ann.round(4).to_csv(out_dir / f"f3_visium_by_annotation{tag}.tsv", sep="\t", index=False)
    an.round(4).to_csv(out_dir / f"f3_visium_adenoma_vs_normal{tag}.tsv", sep="\t", index=False)
    ctrl.round(4).to_csv(out_dir / f"f3_visium_follicle_control{tag}.tsv", sep="\t", index=False)
    edge.round(4).to_csv(out_dir / f"f3_visium_edge_core{tag}.tsv", sep="\t", index=False)
    bins = visium_bins(v)
    bins.round(4).to_csv(out_dir / f"f3_visium_distance_bins{tag}.tsv", sep="\t", index=False)
    rp = region_pb(v, ["capture", "route", "annotation"])
    rp.round(4).to_csv(out_dir / f"f3_visium_region_pb{tag}.tsv", sep="\t", index=False)
    rc = region_contrasts(rp)
    rc.round(4).to_csv(out_dir / f"f3_visium_region_contrasts{tag}.tsv", sep="\t", index=False)
    # edge vs core and near vs far normal, region pseudobulk
    s = v[v.dist_signed.notna()].copy()
    s["zone"] = np.select([(s.annotation == "adenoma") & (s.dist_signed <= 2),
                           (s.annotation == "adenoma") & (s.dist_signed > 4),
                           (s.annotation == "normal_mucosa") & (s.dist_signed >= -2),
                           (s.annotation == "normal_mucosa") & (s.dist_signed < -5)],
                          ["polyp_edge", "polyp_core", "normal_near", "normal_far"], "other")
    zp = region_pb(s[s.zone != "other"], ["capture", "route", "zone"])
    zp.round(4).to_csv(out_dir / f"f3_visium_zone_pb{tag}.tsv", sep="\t", index=False)
    print("\n== region pseudobulk (per 10k UMIs)\n", rp.round(3).to_string(index=False), flush=True)
    print("\n== region contrasts\n", rc.round(3).T.to_string(), flush=True)
    print("\n== zone pseudobulk\n", zp.round(3).to_string(index=False), flush=True)
    print("\n== visium by annotation\n", by_ann.round(3).to_string(index=False), flush=True)
    print("\n== visium adenoma vs normal\n", an.round(3).to_string(index=False), flush=True)
    print("\n== follicle control\n", ctrl.round(3).to_string(index=False), flush=True)
    print("\n== edge vs core\n", edge.round(3).to_string(index=False), flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:5], test="--test" in sys.argv)
