"""Extra F2: does carcinoma look like either polyp route?

Scores the pooled DIS+VAL paired gene sets (Core C1, `route_compare_POOL_all.tsv`) on carcinoma:
  conventional-only up/down, serrated-only up/down, shared up/down (sign from the route's log2FC).
Headline quantity everywhere: route axis = conventional-only-up score - serrated-only-up score
(higher = more conventional-like). Resemblance only, never lineage.

Modes
  scrna     7 untyped carcinoma (UNC) specimens in DIS/VAL: specimen pseudobulk, mean log2 change of
            each set vs the same person's healthy lining (or the object's healthy mean if unpaired);
            Spearman of the carcinoma change with the conventional / serrated polyp log2FC over the
            route-specific genes; Cell_Type composition; stem / mature axis per cell (raw/X via h5py).
            Polyps of each route are scored the same way as an in-sample reference.
  abnormal  OSF scRNA/abnormal_epithelium.h5ad: scanpy score_genes per cell (normalize_total + log1p
            on the object's 16,464 genes), summarised by Tumor_Type at cell and specimen level.
  visium    OSF ST_master captures (carcinoma + polyp): score_genes per spot; per capture means in
            carcinoma spots, minus normal_mucosa spots where >= 10 exist; depth-thinned rescoring
            (1,000 UMI per spot); MSS vs MSI over people (Mann-Whitney, AUROC + bootstrap);
            site, depth and interferon-gene confound checks.
  genes     per-gene MSS-vs-MSI AUROC over Visium people for the set genes, and a random gene-set
            null (1,000 expression-matched pairs of sets) for the route-axis AUROC.
  mlh1      MLH1 / EPM2AIP1 expression as an MSI proxy: calibrated on the typed abnormal object and
            Visium carcinoma spots, then read on the 7 untyped scRNA carcinomas.
  all       the five in turn.

Usage: python extra_cancer_routes.py MODE --data DATA --derived DERIVED --out OUT [--test]
"""
import argparse
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

SETS = ["conv_up", "conv_down", "serr_up", "serr_down", "shared_up", "shared_down"]
STEM = ["LGR5", "OLFM4", "SMOC2", "ASCL2"]
MATURE = ["CA1", "SLC26A3", "AQP8", "CEACAM7"]
MMR = {"MLH1", "MSH2", "MSH6", "PMS2", "EPM2AIP1"}
IFN_HALLMARKS = ["Interferon Gamma Response", "Interferon Alpha Response", "Allograft Rejection"]
THIN_DEPTH = 1000
N_BOOT = 2000
OBJECTS = {"DIS": "vanderbilt_dis_epithelial.h5ad", "VAL": "vanderbilt_val_epithelial.h5ad"}
# abnormal-object specimens with no Tumor_Type, typed through the non-epithelial object's label for
# the same specimen number (HTA11_99999965062_69753 MSI-H; HTA11_99999970781_79442 MSS).
RECOVERED = {"WD69753": "MSI", "WD79442": "MSS"}


# ---------------------------------------------------------------- gene sets
def gene_sets(derived):
    rc = pd.read_csv(derived / "core/pooled/route_compare_POOL_all.tsv", sep="\t")
    sh = rc.category.eq("shared")
    cv = rc.category.eq("conventional-specific")
    se = rc.category.eq("serrated-specific")
    up_c, up_s = rc.log2FoldChange_conv > 0, rc.log2FoldChange_serr > 0
    masks = {"conv_up": cv & up_c, "conv_down": cv & ~up_c, "serr_up": se & up_s,
             "serr_down": se & ~up_s, "shared_up": sh & up_c, "shared_down": sh & ~up_c}
    sets = {k: rc.loc[m, ["gene_id", "gene"]].reset_index(drop=True) for k, m in masks.items()}
    return sets, rc


def hallmark(data, names):
    out = set()
    for line in open(data / "genesets/MSigDB_Hallmark_2020.gmt"):
        f = line.rstrip("\n").split("\t")
        if f[0] in names:
            out |= set(f[2:])
    return out


def write_sets(sets, data, out):
    ifn = hallmark(data, IFN_HALLMARKS)
    rows = []
    for k, df in sets.items():
        g = set(df.gene)
        rows.append(dict(set=k, n_genes=len(df), n_ifn_hallmark=len(g & ifn), ifn_genes=",".join(sorted(g & ifn)),
                         n_mmr=len(g & MMR), mmr_genes=",".join(sorted(g & MMR)),
                         genes=",".join(df.gene.astype(str))))
    t = pd.DataFrame(rows)
    t.to_csv(out / "gene_sets.tsv", sep="\t", index=False)
    print(t.drop(columns="genes").to_string(), flush=True)
    return ifn


# ---------------------------------------------------------------- scRNA (DIS / VAL)
def read_obs_col(h, c):
    o = h["obs"][c]
    if isinstance(o, h5py.Group):
        return pd.Categorical.from_codes(o["codes"][:], o["categories"][:].astype(str)).astype(str)
    return o[:]


def scrna(args, sets, rc):
    pbdir = args.derived / "pseudobulk"
    rs_ids = rc.loc[rc.category.isin(["conventional-specific", "serrated-specific"]), "gene_id"]
    lfc = rc.set_index("gene_id")[["log2FoldChange_conv", "log2FoldChange_serr"]]
    rows, comp_rows, crypt_rows = [], [], []
    objs = ["DIS"] if args.test else list(OBJECTS)
    for obj in objs:
        meta = pd.read_csv(pbdir / f"{obj}_specimens.tsv", sep="\t")
        genes = pd.read_csv(pbdir / f"{obj}_genes.tsv", sep="\t")
        keys = pd.read_csv(pbdir / f"{obj}_pb_specimen_rows.tsv", sep="\t").specimen.to_numpy()
        X = sp.load_npz(pbdir / f"{obj}_pb_specimen.npz").toarray().astype(float)
        L = pd.DataFrame(np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1), index=keys, columns=genes.gene_id)
        L = L.T.groupby(level=0).sum().T if L.columns.duplicated().any() else L
        meta = meta.set_index("HTAN Specimen ID").loc[keys]
        normal = meta.index[meta.route.eq("normal")]
        ref_obj = L.loc[normal].mean()
        comp = pd.read_csv(pbdir / f"{obj}_composition.tsv", sep="\t", index_col=0)
        for spec, m in meta.iterrows():
            if m.route not in ("crc", "conventional", "serrated"):
                continue
            own = meta.index[(meta.donor_id == m.donor_id) & meta.route.eq("normal")]
            for ref_type, ref in [("object_healthy", ref_obj), ("own_healthy", L.loc[own].mean() if len(own) else None)]:
                if ref is None:
                    continue
                d = L.loc[spec] - ref
                r = dict(object=obj, specimen=spec, donor=m.donor_id, route=m.route, tissue=m.tissue,
                         n_cells=m.n_cells, median_counts=m.median_counts, ref=ref_type, n_own_normals=len(own))
                for k, df in sets.items():
                    ids = [g for g in df.gene_id if g in d.index]
                    r[k] = d[ids].mean()
                    r[f"n_{k}"] = len(ids)
                ids = [g for g in rs_ids if g in d.index]
                r["rho_conv"] = spearmanr(d[ids], lfc.loc[ids, "log2FoldChange_conv"])[0]
                r["rho_serr"] = spearmanr(d[ids], lfc.loc[ids, "log2FoldChange_serr"])[0]
                r["rho_diff"] = spearmanr(d[ids], lfc.loc[ids, "log2FoldChange_conv"] - lfc.loc[ids, "log2FoldChange_serr"])[0]
                rows.append(r)
            c = comp.loc[spec]
            comp_rows.append(dict(object=obj, specimen=spec, donor=m.donor_id, route=m.route, tissue=m.tissue,
                                  n_cells=int(c.sum()), **{f"pct_{k}": 100 * v / c.sum() for k, v in c.items()}))
        # stem / mature axis per carcinoma cell (same formula as crypt_axis_scores.py)
        cells = pd.read_csv(pbdir / f"{obj}_cells.tsv.gz", sep="\t",
                            usecols=["HTAN Specimen ID", "donor_id", "route", "Cell_Type"])
        idx = np.where(cells.route.eq("crc").to_numpy())[0]
        with h5py.File(args.data / "vanderbilt_cellxgene" / OBJECTS[obj], "r") as h:
            g = h["raw/X"]
            Xc = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))[idx]
        lib = np.asarray(Xc.sum(1)).ravel()
        df = cells.iloc[idx].copy()
        for name, gs in [("stem", STEM), ("mature", MATURE)]:
            cols = [np.where(genes.gene.to_numpy() == gg)[0][0] for gg in gs]
            df[name] = np.log2(np.asarray(Xc[:, cols].todense()) / lib[:, None] * 1e6 + 1).mean(1)
        prev = pd.read_csv(args.derived / f"label_free/{obj}_crypt_scores.tsv.gz", sep="\t")
        crypt_rows.append(pd.concat([prev, df[prev.columns]]).assign(object=obj))
        print(obj, "scored", len(meta), "specimens;", len(idx), "carcinoma cells", flush=True)
    scores = pd.DataFrame(rows)
    scores["axis"] = scores.conv_up - scores.serr_up
    scores.to_csv(args.out / "scrna_specimen_scores.tsv", sep="\t", index=False)
    comp = pd.DataFrame(comp_rows).fillna(0)
    comp.to_csv(args.out / "scrna_composition.tsv", sep="\t", index=False)
    cr = pd.concat(crypt_rows)
    key = ["object", "HTAN Specimen ID", "donor_id", "route"]
    allc = cr.groupby(key)[["stem", "mature"]].median()
    allc[["stem_mean", "mature_mean"]] = cr.groupby(key)[["stem", "mature"]].mean().to_numpy()
    allc["n"] = cr.groupby(key).size()
    allc.reset_index().to_csv(args.out / "scrna_crypt_specimen.tsv", sep="\t", index=False)
    st = cr.groupby(["object", "HTAN Specimen ID", "route", "Cell_Type"])[["stem", "mature"]].median()
    st["n"] = cr.groupby(["object", "HTAN Specimen ID", "route", "Cell_Type"]).size()
    st = st[st.n >= 20].reset_index()
    st.to_csv(args.out / "scrna_crypt_specimen_state.tsv", sep="\t", index=False)
    summarise_scrna(scores, comp, allc.reset_index(), args.out)


def summarise_scrna(scores, comp, crypt, out):
    # reference = own healthy where it exists, else the object's healthy mean (decided a priori)
    s = scores.sort_values("ref", ascending=False)  # own_healthy before object_healthy
    best = s.drop_duplicates("specimen").copy()
    pol = best[best.route.isin(["conventional", "serrated"])]
    med = pol.groupby("route")[["axis", "rho_diff"] + SETS].median()
    mid = med.loc[["conventional", "serrated"], "axis"].mean()
    crc = best[best.route.eq("crc")].copy()
    crc["call_axis"] = np.where(crc.axis > mid, "conventional-like", "serrated-like")
    crc["call_rho"] = np.where(crc.rho_conv > crc.rho_serr, "conventional-like", "serrated-like")
    c = comp.set_index("specimen")
    crc = crc.join(c[["pct_ASC", "pct_SSC", "pct_STM", "pct_ABS"]], on="specimen")
    crc = crc.join(crypt.set_index("HTAN Specimen ID")[["stem", "mature", "stem_mean", "mature_mean"]], on="specimen")
    crc.to_csv(out / "scrna_crc_summary.tsv", sep="\t", index=False)
    ref = pol.groupby("route").agg(n=("specimen", "size"), axis_med=("axis", "median"),
                                   conv_up_med=("conv_up", "median"), serr_up_med=("serr_up", "median"),
                                   shared_up_med=("shared_up", "median"), rho_diff_med=("rho_diff", "median"))
    cc = comp.groupby("route")[["pct_ASC", "pct_SSC", "pct_STM", "pct_ABS"]].median()
    cy = crypt.groupby("route")[["stem", "mature", "stem_mean", "mature_mean"]].median()
    ref = ref.join(cc).join(cy)
    ref.to_csv(out / "scrna_polyp_reference.tsv", sep="\t")
    print("polyp reference (in-sample):\n", ref.round(3).to_string(), "\nmidpoint axis", round(mid, 3), flush=True)
    print(crc[["specimen", "tissue", "ref", "n_cells", "conv_up", "serr_up", "shared_up", "axis", "rho_conv",
               "rho_serr", "call_axis", "call_rho", "pct_ASC", "pct_SSC", "stem_mean", "mature_mean"]].round(3).to_string(),
          flush=True)


# ---------------------------------------------------------------- shared spot / cell scorer
def score_matrix(X, var_ids, sets, rng_seed=0, extra=None):
    """scanpy score_genes on a counts matrix (cells/spots x genes) after normalize_total + log1p."""
    import anndata as ad
    import scanpy as sc
    a = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32))
    a.var_names = pd.Index(var_ids).astype(str)
    a.var_names_make_unique()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    res = {}
    allsets = dict(sets)
    if extra:
        allsets.update(extra)
    for k, ids in allsets.items():
        present = [g for g in ids if g in a.var_names]
        if len(present) < 3:
            res[k] = np.full(a.n_obs, np.nan)
            continue
        sc.tl.score_genes(a, present, score_name=k, random_state=rng_seed)
        res[k] = a.obs[k].to_numpy()
        res[f"n_{k}"] = len(present)
    return res


def set_ids(sets, ifn=None):
    out = {k: df.gene_id.tolist() for k, df in sets.items()}
    if ifn is not None:  # sensitivity: drop interferon / allograft hallmark genes and MMR genes
        for k in ("conv_up", "serr_up"):
            df = sets[k]
            out[f"{k}_noIFN"] = df.loc[~df.gene.isin(ifn | MMR), "gene_id"].tolist()
    return out


# ---------------------------------------------------------------- abnormal object
def abnormal(args, sets, ifn):
    import anndata as ad
    a = ad.read_h5ad(args.data / "osf_hftq2/scRNA/abnormal_epithelium.h5ad")
    if args.test:
        a = a[np.random.default_rng(0).choice(a.n_obs, 1500, replace=False)].copy()
    X = a.X
    print("abnormal X integer-valued:", bool(np.all(np.mod(X[:2000], 1) == 0)), "genes", a.n_vars, flush=True)
    res = score_matrix(X, a.var.gene_id.to_numpy(), set_ids(sets, ifn))
    o = a.obs[["HTAN Specimen ID", "Patient", "Tumor_Type", "Cell_Type"]].copy()
    o["Tumor_Type"] = o.Tumor_Type.astype(object)
    o["type_source"] = np.where(o.Tumor_Type.notna(), "Tumor_Type", "")
    for s, t in RECOVERED.items():
        m = o["HTAN Specimen ID"].astype(str).eq(s)
        o.loc[m, "Tumor_Type"] = t
        o.loc[m, "type_source"] = "non-epithelial label"
    o["total_counts"] = np.asarray(X.sum(1)).ravel()
    for k, v in res.items():
        if not k.startswith("n_"):
            o[k] = v
    o["axis"] = o.conv_up - o.serr_up
    o["axis_noIFN"] = o.conv_up_noIFN - o.serr_up_noIFN
    o.to_csv(args.out / "abnormal_cells.tsv.gz", sep="\t")
    o = o[o.Tumor_Type.notna()]
    cols = ["axis", "axis_noIFN", "conv_up", "serr_up", "shared_up", "conv_down", "serr_down", "shared_down"]
    g = o.groupby(["HTAN Specimen ID", "Patient", "Tumor_Type", "type_source"], dropna=False, observed=True)
    spec = g[cols].median()
    spec["n_cells"] = g.size()
    spec["median_counts"] = g.total_counts.median()
    spec["pct_ASC"] = g.Cell_Type.apply(lambda x: 100 * (x == "ASC").mean())
    spec["pct_SSC"] = g.Cell_Type.apply(lambda x: 100 * (x == "SSC").mean())
    spec = spec.reset_index()
    spec.to_csv(args.out / "abnormal_specimen_scores.tsv", sep="\t", index=False)
    cell = o.groupby("Tumor_Type")[cols].median().assign(n_cells=o.groupby("Tumor_Type").size())
    cell.to_csv(args.out / "abnormal_celltype_scores.tsv", sep="\t")
    stats = []
    for lab, sub in [("labelled only", o[o.type_source.eq("Tumor_Type")]), ("with recovered labels", o)]:
        a_, b_ = sub.loc[sub.Tumor_Type.eq("MSS"), "axis"], sub.loc[sub.Tumor_Type.eq("MSI"), "axis"]
        if len(a_) and len(b_):
            u = mannwhitneyu(a_, b_)
            stats.append(dict(unit="cell", labels=lab, n_MSS=len(a_), n_MSI=len(b_),
                              auroc_MSS_higher=u.statistic / (len(a_) * len(b_)), mwu_p=u.pvalue))
    ref = spec[spec.Tumor_Type.isin(["TA/TVA", "SSL/HP"])].groupby("Tumor_Type")["axis"].median()
    mid = ref.mean()
    car = spec[spec.Tumor_Type.isin(["MSS", "MSI"])].copy()
    car["call_axis"] = np.where(car.axis > mid, "conventional-like", "serrated-like")
    car.to_csv(args.out / "abnormal_carcinoma_calls.tsv", sep="\t", index=False)
    print("polyp specimen medians", ref.round(3).to_dict(), "midpoint", round(mid, 3), flush=True)
    for lab, sub in [("labelled only", car[car.type_source.eq("Tumor_Type")]), ("with recovered labels", car)]:
        a_, b_ = sub.loc[sub.Tumor_Type.eq("MSS"), "axis"], sub.loc[sub.Tumor_Type.eq("MSI"), "axis"]
        if len(a_) and len(b_):
            stats.append(dict(unit="specimen", labels=lab, n_MSS=len(a_), n_MSI=len(b_),
                              auroc_MSS_higher=auroc(a_, b_), mwu_p=mannwhitneyu(a_, b_).pvalue))
    pd.DataFrame(stats).to_csv(args.out / "abnormal_mss_vs_msi.tsv", sep="\t", index=False)
    print("cell level by Tumor_Type:\n", cell.round(3).to_string(), flush=True)
    print("specimen level:\n", spec.round(3).to_string(), flush=True)
    print(pd.DataFrame(stats).to_string(), flush=True)


# ---------------------------------------------------------------- Visium
def wes_labels(data):
    t = pd.read_csv(data / "osf_hftq2/WES/master_depth15_clinicalData.txt", sep="\t")
    t["block"] = t.Tumor_Sample_Barcode.str.replace(r"_ROI\d+$", "", regex=True)
    lab = t.groupby("block").Subtype.agg(lambda x: ",".join(sorted(set(x))))
    pat = t.assign(p=np.where(t.Patient_ID.eq("Bulk"), t.Patient_ID_Bulk, t.Patient_ID)).groupby("block").p.first()
    return lab, pat


def thin(X, depth, rng):
    X = sp.csr_matrix(X)
    tot = np.asarray(X.sum(1)).ravel()
    keep = tot >= depth
    X = X[keep].astype(np.int64)
    p = np.repeat(depth / tot[keep], np.diff(X.indptr))
    X.data = rng.binomial(X.data, p)
    X.eliminate_zeros()
    return X, keep


def visium(args, sets, ifn):
    import anndata as ad
    lab, pat = wes_labels(args.data)
    files = sorted((args.data / "osf_hftq2/ST_master").glob("*_master.h5ad"))
    if args.test:
        files = [f for f in files if f.name.startswith(("7003_3", "7003_1", "8270_1"))]
    ids = set_ids(sets, ifn)
    rng = np.random.default_rng(0)
    caps, spots_all = [], []
    for f in files:
        a = ad.read_h5ad(f)
        cap = f.name.replace("_master.h5ad", "")
        o = a.obs
        m = re.search(r"(WD\d+|SG\d+|SR\d+|HTA11_\d+)", cap)
        block = m.group(1) if m else ""
        X = a.X
        integer = bool(np.all(np.mod((X[:200].toarray() if sp.issparse(X) else X[:200]), 1) == 0))
        res = score_matrix(X, a.var.gene_ids.to_numpy(), ids)
        tot = np.asarray(X.sum(1)).ravel()
        Xt, keep = thin(X, THIN_DEPTH, rng)
        res_t = score_matrix(Xt, a.var.gene_ids.to_numpy(), {k: ids[k] for k in ("conv_up", "serr_up")})
        df = pd.DataFrame({"capture": cap, "annotation": o.pathology_annotation.astype(str).to_numpy(),
                           "total_counts": tot})
        for k, v in res.items():
            if not k.startswith("n_"):
                df[k] = v
        df["axis"] = df.conv_up - df.serr_up
        df["axis_noIFN"] = df.conv_up_noIFN - df.serr_up_noIFN
        df["axis_thin"] = np.nan
        df.loc[keep, "axis_thin"] = res_t["conv_up"] - res_t["serr_up"]
        for c in ["CRC1_VUMCrefNMF30", "CRC2_VUMCrefNMF30", "SSC_VUMCrefNMF30", "STM_VUMCrefNMF30"]:
            if c in o:
                df[c] = o[c].to_numpy()
        spots_all.append(df)
        lesion = "carcinoma" if df.annotation.eq("carcinoma").any() else "adenoma"
        r = dict(capture=cap, block=block, tumor_type=str(o["Tumor Type"].iloc[0]),
                 wes_label=lab.get(block, lab.get(f"MAP.{block[6:]}_polyp", "")), patient=str(o["Patient"].iloc[0]),
                 wes_patient=pat.get(block, ""), location=str(o["Tumor Location"].iloc[0]),
                 stage=str(o["Tumor Stage"].iloc[0]), cin=str(o["CIN Status"].iloc[0]), counts_integer=integer,
                 lesion=lesion, n_spots=len(df))
        for ann in ["carcinoma", "adenoma", "normal_mucosa", "carcinoma_border", "smooth_muscle"]:
            r[f"n_{ann}"] = int(df.annotation.eq(ann).sum())
        les = df[df.annotation.eq(lesion)]
        nor = df[df.annotation.eq("normal_mucosa")]
        r["median_umi_lesion"] = les.total_counts.median()
        r["frac_lesion_spots_thinned"] = les.axis_thin.notna().mean()
        for k in SETS + ["axis", "axis_noIFN", "axis_thin"]:
            r[f"{k}_lesion"] = les[k].mean()
            r[f"{k}_normal"] = nor[k].mean() if len(nor) >= 10 else np.nan
            r[f"{k}_rel"] = r[f"{k}_lesion"] - r[f"{k}_normal"]
        if lesion == "carcinoma" and df.annotation.eq("adenoma").sum() >= 10:
            r["axis_adenoma_in_section"] = df.loc[df.annotation.eq("adenoma"), "axis"].mean()
        for k in ("conv_up", "serr_up"):
            r[f"n_genes_{k}"] = res.get(f"n_{k}")
        caps.append(r)
        print(cap, r["tumor_type"], r["wes_label"], r["location"], r["lesion"], r["n_" + lesion],
              "normal", r["n_normal_mucosa"], "axis", round(r["axis_lesion"], 3), flush=True)
    caps = pd.DataFrame(caps)
    caps.to_csv(args.out / "visium_capture_scores.tsv", sep="\t", index=False)
    pd.concat(spots_all).to_csv(args.out / "visium_spot_scores.tsv.gz", sep="\t", index=False)
    summarise_visium(caps, args.out)


def auroc(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return mannwhitneyu(a, b).statistic / (len(a) * len(b))


def boot_auroc(a, b, rng, n=N_BOOT):
    a, b = np.asarray(a), np.asarray(b)
    v = [auroc(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(n)]
    return np.percentile(v, [2.5, 97.5])


def summarise_visium(caps, out):
    rng = np.random.default_rng(1)
    caps = caps.copy()
    caps["route_label"] = np.select(
        [caps.tumor_type.eq("MSS"), caps.tumor_type.eq("MSI-H") | caps.tumor_type.eq("MSI"),
         caps.tumor_type.eq("TA/TVA"), caps.tumor_type.eq("SSL/HP")], ["MSS", "MSI", "TA/TVA", "SSL/HP"], "other")
    caps["proximal"] = caps.location.str.contains("Cecum|Ascending|Hepatic|Transverse", case=False)
    num = [c for c in caps.columns if c.endswith(("_lesion", "_normal", "_rel")) or c in
           ("median_umi_lesion", "axis_adenoma_in_section")]
    car = caps[caps.lesion.eq("carcinoma") & caps.route_label.isin(["MSS", "MSI"])]
    people = car.groupby(["patient", "route_label"]).agg(
        n_captures=("capture", "size"), location=("location", "first"), proximal=("proximal", "first"),
        cin=("cin", "first"), stage=("stage", "first"), **{c: (c, "mean") for c in num}).reset_index()
    people["n_captures_with_normal"] = car.groupby("patient").axis_normal.apply(lambda x: x.notna().sum()).reindex(
        people.patient).to_numpy()
    people.to_csv(out / "visium_person_scores.tsv", sep="\t", index=False)
    pol = caps[caps.lesion.eq("adenoma") & caps.route_label.isin(["TA/TVA", "SSL/HP"])]
    pol.to_csv(out / "visium_polyp_captures.tsv", sep="\t", index=False)
    ref = pol.groupby("route_label")[["axis_lesion", "axis_rel", "axis_thin_lesion", "axis_noIFN_lesion"]].median()
    print("polyp captures (reference):\n", pol[["capture", "route_label", "axis_lesion", "axis_rel"]].round(3)
          .to_string(), flush=True)
    stats = []

    def compare(name, unit, df, col):
        d = df.dropna(subset=[col])
        a_, b_ = d.loc[d.route_label.eq("MSS"), col], d.loc[d.route_label.eq("MSI"), col]
        if len(a_) < 2 or len(b_) < 2:
            stats.append(dict(test=name, unit=unit, metric=col, n_MSS=len(a_), n_MSI=len(b_)))
            return
        lo, hi = boot_auroc(a_, b_, rng)
        stats.append(dict(test=name, unit=unit, metric=col, n_MSS=len(a_), n_MSI=len(b_),
                          median_MSS=a_.median(), median_MSI=b_.median(), auroc_MSS_higher=auroc(a_, b_),
                          boot_lo=lo, boot_hi=hi, mwu_p=mannwhitneyu(a_, b_).pvalue))

    for col in ["axis_lesion", "axis_rel", "axis_thin_lesion", "axis_noIFN_lesion", "conv_up_lesion",
                "serr_up_lesion", "shared_up_lesion", "conv_down_lesion", "serr_down_lesion",
                "conv_up_rel", "serr_up_rel", "shared_up_rel"]:
        compare("MSS vs MSI", "person", people, col)
    compare("MSS vs MSI", "capture", car, "axis_lesion")
    compare("MSS vs MSI, proximal only", "person", people[people.proximal], "axis_lesion")
    compare("MSS vs MSI, distal only", "person", people[~people.proximal], "axis_lesion")
    st = pd.DataFrame(stats)
    st.to_csv(out / "visium_mss_vs_msi.tsv", sep="\t", index=False)
    print(st.round(3).to_string(), flush=True)

    # calls: midpoint between the polyp-route medians (same scoring), decided before looking
    calls = []
    for col in ["axis_lesion", "axis_rel", "axis_thin_lesion"]:
        if ref.shape[0] < 2 or ref[col].isna().any():
            continue
        mid = ref.loc[["TA/TVA", "SSL/HP"], col].mean()
        d = people.dropna(subset=[col])
        for lab_ in ["MSS", "MSI"]:
            x = d.loc[d.route_label.eq(lab_), col]
            calls.append(dict(metric=col, group=lab_, threshold=mid, n=len(x),
                              n_conventional_like=int((x > mid).sum()), n_serrated_like=int((x <= mid).sum())))
    calls = pd.DataFrame(calls)
    calls.to_csv(out / "visium_calls.tsv", sep="\t", index=False)
    print(calls.to_string(), flush=True)

    # confounds
    conf = []
    site = pd.crosstab(people.route_label, people.proximal.map({True: "proximal", False: "distal"}))
    site.to_csv(out / "visium_site_by_msi.tsv", sep="\t")
    rho, p = spearmanr(people.median_umi_lesion, people.axis_lesion)
    conf.append(dict(check="axis vs median UMI in carcinoma spots (people)", rho=rho, p=p, n=len(people)))
    a_, b_ = people.loc[people.route_label.eq("MSS"), "median_umi_lesion"], people.loc[people.route_label.eq("MSI"), "median_umi_lesion"]
    conf.append(dict(check="median UMI, MSS vs MSI (AUROC MSS higher)", rho=auroc(a_, b_), p=mannwhitneyu(a_, b_).pvalue,
                     n=len(people)))
    pr = people.proximal.astype(float)
    rho, p = spearmanr(pr, people.axis_lesion)
    conf.append(dict(check="axis vs proximal site (people)", rho=rho, p=p, n=len(people)))
    rho, p = spearmanr(people.axis_lesion, people.axis_thin_lesion)
    conf.append(dict(check="axis full depth vs thinned to 1,000 UMI (people)", rho=rho, p=p, n=len(people)))
    rho, p = spearmanr(people.axis_lesion, people.axis_noIFN_lesion)
    conf.append(dict(check="axis vs axis without IFN/allograft/MMR genes (people)", rho=rho, p=p, n=len(people)))
    d = people.dropna(subset=["axis_rel"])
    if len(d) > 3:
        rho, p = spearmanr(d.axis_lesion, d.axis_rel)
        conf.append(dict(check="axis absolute vs relative to own normal (people with normal)", rho=rho, p=p, n=len(d)))
    a2 = caps.dropna(subset=["axis_adenoma_in_section"]) if "axis_adenoma_in_section" in caps else caps.iloc[:0]
    for _, r in a2.iterrows():
        conf.append(dict(check=f"{r.capture} ({r.route_label}): carcinoma axis minus adenoma-in-section axis",
                         rho=r.axis_lesion - r.axis_adenoma_in_section, p=np.nan, n=int(r.n_adenoma)))
    conf = pd.DataFrame(conf)
    conf.to_csv(out / "visium_confounds.tsv", sep="\t", index=False)
    print(site.to_string(), "\n", conf.round(3).to_string(), flush=True)
    print(people[["patient", "route_label", "n_captures", "location", "cin", "axis_lesion", "axis_rel",
                  "axis_thin_lesion", "conv_up_lesion", "serr_up_lesion", "median_umi_lesion"]].round(3).to_string(),
          flush=True)


# ---------------------------------------------------------------- main
def visium_genes(args, sets):
    """Which genes carry the MSS/MSI difference, and is it specific to the route sets?

    Per carcinoma capture: mean normalize_total(1e4)+log1p expression of every gene over carcinoma
    spots; per person: mean over captures. Per set gene: AUROC MSS > MSI over people. Null: 1,000
    random gene-set pairs matched gene-by-gene on expression bin (25 quantile bins of the mean over
    people) to conv_up / serr_up; score = mean per-gene z over people; AUROC of the random axis.
    """
    import anndata as ad
    rng = np.random.default_rng(2)
    files = sorted((args.data / "osf_hftq2/ST_master").glob("*_master.h5ad"))
    rows, keys = [], []
    for f in files:
        a = ad.read_h5ad(f)
        o = a.obs
        les = o.pathology_annotation.astype(str).eq("carcinoma").to_numpy()
        tt = str(o["Tumor Type"].iloc[0])
        if les.sum() == 0 or tt not in ("MSS", "MSI-H"):
            continue
        X = sp.csr_matrix(a.X[les], dtype=np.float64)
        tot = np.asarray(X.sum(1)).ravel()
        X = sp.diags(1e4 / tot) @ X
        X.data = np.log1p(X.data)
        rows.append(pd.Series(np.asarray(X.mean(0)).ravel(), index=a.var.gene_ids.to_numpy()).groupby(level=0).mean())
        keys.append((f.name.replace("_master.h5ad", ""), str(o["Patient"].iloc[0]), "MSS" if tt == "MSS" else "MSI"))
    E = pd.concat(rows, axis=1).T
    E.index = pd.MultiIndex.from_tuples(keys, names=["capture", "patient", "label"])
    E = E.dropna(axis=1)  # genes present in every capture
    P = E.groupby(level=["patient", "label"]).mean()
    lab = P.index.get_level_values("label").to_numpy()
    mss = lab == "MSS"
    sym = pd.concat([df.set_index("gene_id").gene for df in sets.values()])
    sym = sym[~sym.index.duplicated()]
    gene_rows = []
    for k in ("conv_up", "serr_up", "shared_up", "conv_down", "serr_down"):
        for g in sets[k].gene_id:
            if g not in P.columns:
                continue
            v = P[g].to_numpy()
            gene_rows.append(dict(set=k, gene_id=g, gene=sym.get(g, g), mean_MSS=v[mss].mean(), mean_MSI=v[~mss].mean(),
                                  auroc_MSS_higher=auroc(v[mss], v[~mss])))
    gt = pd.DataFrame(gene_rows)
    gt.to_csv(args.out / "visium_gene_auroc.tsv", sep="\t", index=False)
    summ = gt.groupby("set").agg(n=("gene", "size"), frac_MSS_higher=("auroc_MSS_higher", lambda x: (x > 0.5).mean()),
                                 median_auroc=("auroc_MSS_higher", "median"))
    print(summ.round(3).to_string(), flush=True)
    for k, asc in [("conv_up", False), ("serr_up", True)]:
        print(k, "top:", gt[gt.set.eq(k)].sort_values("auroc_MSS_higher", ascending=asc).head(15)
              [["gene", "auroc_MSS_higher", "mean_MSS", "mean_MSI"]].round(3).to_string(), flush=True)
    # matched random-set null on the person-level z score
    expressed = P.columns[(P.mean() > 0.01).to_numpy()]
    Z = (P[expressed] - P[expressed].mean()) / P[expressed].std().replace(0, np.nan)
    Z = Z.dropna(axis=1)
    bins = pd.qcut(P[Z.columns].mean(), 25, labels=False, duplicates="drop")
    pool = {b: Z.columns[(bins == b).to_numpy()].to_numpy() for b in np.unique(bins)}

    def axis_of(cu, su):
        return Z[cu].mean(1).to_numpy() - Z[su].mean(1).to_numpy()

    cu = [g for g in sets["conv_up"].gene_id if g in Z.columns]
    su = [g for g in sets["serr_up"].gene_id if g in Z.columns]
    obs = auroc(axis_of(cu, su)[mss], axis_of(cu, su)[~mss])
    null = []
    for _ in range(1000):
        rc_ = [rng.choice(pool[bins[g]]) for g in cu]
        rs_ = [rng.choice(pool[bins[g]]) for g in su]
        ax_ = axis_of(rc_, rs_)
        null.append(auroc(ax_[mss], ax_[~mss]))
    null = np.array(null)
    res = pd.DataFrame([dict(n_people=len(P), n_MSS=int(mss.sum()), n_MSI=int((~mss).sum()), n_conv_up=len(cu),
                             n_serr_up=len(su), auroc_observed=obs, null_median=np.median(null),
                             null_q95=np.quantile(null, 0.95), null_q99=np.quantile(null, 0.99),
                             frac_null_ge_observed=(null >= obs).mean(),
                             frac_null_extreme_two_sided=(np.abs(null - 0.5) >= abs(obs - 0.5)).mean())])
    res.to_csv(args.out / "visium_random_set_null.tsv", sep="\t", index=False)
    pd.Series(null, name="auroc_null").to_csv(args.out / "visium_random_set_null_values.tsv", sep="\t", index=False)
    print(res.round(4).to_string(), flush=True)


def mlh1(args):
    """MLH1 as an MSI proxy for the 7 untyped scRNA carcinomas (sporadic MSI-H usually silences
    MLH1 by promoter methylation). Calibrated on the typed data: abnormal object (cells, specimens)
    and Visium carcinoma spots (people). Expression = log2(CPM + 1) / log1p(CP10k)."""
    import anndata as ad
    rows = []
    for obj in OBJECTS:
        pb = args.derived / "pseudobulk"
        genes = pd.read_csv(pb / f"{obj}_genes.tsv", sep="\t")
        keys = pd.read_csv(pb / f"{obj}_pb_specimen_rows.tsv", sep="\t").specimen.to_numpy()
        meta = pd.read_csv(pb / f"{obj}_specimens.tsv", sep="\t").set_index("HTAN Specimen ID").loc[keys]
        X = sp.load_npz(pb / f"{obj}_pb_specimen.npz").tocsr()
        lib = np.asarray(X.sum(1)).ravel()
        for g in ("MLH1", "EPM2AIP1"):
            j = np.where(genes.gene.to_numpy() == g)[0][0]
            v = np.log2(np.asarray(X[:, j].todense()).ravel() / lib * 1e6 + 1)
            for s, val in zip(keys, v):
                rows.append(dict(source=f"scRNA {obj}", unit=s, donor=meta.loc[s, "donor_id"], label=meta.loc[s, "route"],
                                 gene=g, value=val))
    a = ad.read_h5ad(args.data / "osf_hftq2/scRNA/abnormal_epithelium.h5ad")
    lib = a.X.sum(1)
    tt = a.obs.Tumor_Type.astype(object).copy()
    for s, t in RECOVERED.items():
        tt[a.obs["HTAN Specimen ID"].astype(str).eq(s)] = t
    for g in ("MLH1", "EPM2AIP1"):
        if g not in a.var_names:
            continue
        cp = a[:, g].X.ravel() / lib * 1e6
        df = pd.DataFrame({"spec": a.obs["HTAN Specimen ID"].astype(str).to_numpy(), "tt": tt.to_numpy(), "cp": cp})
        df = df[df.tt.notna()]
        for (s, t), d in df.groupby(["spec", "tt"]):
            rows.append(dict(source="abnormal object", unit=s, donor="", label=t, gene=g, value=np.log2(d.cp.mean() + 1)))
    for f in sorted((args.data / "osf_hftq2/ST_master").glob("*_master.h5ad")):
        b = ad.read_h5ad(f)
        les = b.obs.pathology_annotation.astype(str).eq("carcinoma").to_numpy()
        if les.sum() == 0:
            continue
        X = sp.csr_matrix(b.X[les], dtype=np.float64)
        lib = np.asarray(X.sum(1)).ravel()
        for g in ("MLH1", "EPM2AIP1"):
            if g not in b.var_names:
                continue
            j = np.where(b.var_names == g)[0][0]
            v = np.asarray(X[:, j].todense()).ravel() / lib * 1e6
            rows.append(dict(source="Visium", unit=f.name.replace("_master.h5ad", ""), donor=str(b.obs.Patient.iloc[0]),
                             label=str(b.obs["Tumor Type"].iloc[0]).replace("MSI-H", "MSI"), gene=g,
                             value=np.log2(v.mean() + 1)))
    t = pd.DataFrame(rows)
    t.to_csv(args.out / "mlh1_proxy.tsv", sep="\t", index=False)
    vis = t[t.source.eq("Visium")].groupby(["donor", "label", "gene"]).value.mean().reset_index()
    out = []
    for src, d in [("Visium (people)", vis), ("abnormal object (specimens)", t[t.source.eq("abnormal object")])]:
        for g in ("MLH1", "EPM2AIP1"):
            x = d[d.gene.eq(g)]
            a_, b_ = x[x.label.eq("MSS")].value, x[x.label.eq("MSI")].value
            if len(a_) and len(b_):
                out.append(dict(source=src, gene=g, n_MSS=len(a_), n_MSI=len(b_), median_MSS=a_.median(),
                                median_MSI=b_.median(), max_MSI=b_.max(), min_MSS=a_.min(), auroc_MSS_higher=auroc(a_, b_)))
    out = pd.DataFrame(out)
    out.to_csv(args.out / "mlh1_calibration.tsv", sep="\t", index=False)
    print(out.round(3).to_string(), flush=True)
    sc_ = t[t.source.str.startswith("scRNA") & t.gene.eq("MLH1")]
    print(sc_[sc_.label.eq("crc")].round(3).to_string(), flush=True)
    print(sc_.groupby("label").value.describe().round(3).to_string(), flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["scrna", "abnormal", "visium", "genes", "mlh1", "all"])
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--derived", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--test", action="store_true")
    args = p.parse_args()
    if args.test:
        args.out = args.out / "test"
    args.out.mkdir(parents=True, exist_ok=True)
    sets, rc = gene_sets(args.derived)
    ifn = write_sets(sets, args.data, args.out)
    if args.mode in ("scrna", "all"):
        scrna(args, sets, rc)
    if args.mode in ("abnormal", "all"):
        abnormal(args, sets, ifn)
    if args.mode in ("visium", "all"):
        visium(args, sets, ifn)
    if args.mode in ("genes", "all"):
        visium_genes(args, sets)
    if args.mode in ("mlh1", "all"):
        mlh1(args)


if __name__ == "__main__":
    main()
