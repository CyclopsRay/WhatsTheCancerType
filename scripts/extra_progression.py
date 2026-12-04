"""Extra G2: along normal -> polyp -> carcinoma, which polyp genes keep going, hold, or reverse,
and what appears only in carcinoma?

Step 1 (normal -> polyp) is the Core C1 pooled DIS+VAL paired fit, per route
(`derived/core/pooled/route_compare_POOL_all.tsv`). Step 2 (polyp -> carcinoma) is new here and is
an UNPAIRED comparison between different people:

  carcinoma  lesion epithelium of typed carcinomas from the OSF `abnormal_epithelium.h5ad`
             (integer counts on 16,464 genes; MSS 5 specimens, MSI 2, incl. the two specimens typed
             through the non-epithelial object as in F2), one pseudobulk per specimen.
  polyp      lesion cells (Cell_Type ASC or SSC) of DIS / VAL polyps, one pseudobulk per person and
             route (a person's polyps of one route summed), >= 30 lesion cells.
Lesion cells on both sides: the abnormal object holds only CSC / ASC / SSC cells, so comparing it
with whole polyp epithelium would mostly measure "normal-like cells removed". Both sides are raw
counts of the same kind: the abnormal object's polyp cells are the very DIS / VAL barcodes with the
same counts (checked 2026-12-04), restricted to its gene list. Genes = DIS n VAL n abnormal ids.

Fits (PyDESeq2, contrast carcinoma vs polyp, design ~condition unless stated):
  MSS_all    MSS (5) vs every conventional-polyp person                  primary, conventional route
  MSS_indep  MSS (5) vs conventional-polyp people NOT in the step-1 fit  removes shared polyp noise
  MSI_all    MSI (2) vs every serrated-polyp person                      descriptive only (< 3)
  UNC_conv   7 untyped DIS/VAL carcinomas (lesion cells) vs conventional polyps, ~object + condition
  UNC_serr   same vs serrated polyps                                     same objects, all genes
Classes for each pooled set gene (direction = sign of its step-1 log2FC in the route):
  significance rule  continues = step-2 padj < 0.05, |log2FC| > 1, same sign; reverses = same but
                     opposite sign; holds = everything else that was tested; not tested = gene absent
                     or filtered in step 2.
  effect-size rule   the same without the padj condition (the only rule used for MSI).
Baseline: 1,000 draws of expression-matched genes (20 bins of step-2 baseMean) that were not
step-1 hits in the route; each drawn gene inherits the direction of the set gene it replaces.
Carcinoma-only genes: step-2 hit (padj < 0.05, |log2FC| > 1) and not significant in step 1 for the
route (padj >= 0.05, or not tested there); Hallmark over-representation with gseapy.enrich (offline
GMT, background = genes tested in step 2).
Visium (sanity check): pseudobulk per capture of carcinoma spots / adenoma spots (>= 30 spots);
(a) MSS carcinoma people vs conventional polyp captures, MSI vs serrated; (b) carcinoma minus
adenoma spots inside the same carcinoma section. Direction agreement with the scRNA step 2.

Modes: de | classify | visium | all.  --test: one fit on 2,000 genes, 3 Visium captures, out/test.
Usage: python extra_progression.py MODE --data DATA --derived DERIVED --out OUT [--cpus N] [--test]
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

warnings.filterwarnings("ignore")
MIN_CELLS = 30
PADJ, LFC = 0.05, 1.0
N_NULL = 1000
N_BINS = 20
LESION = ["ASC", "SSC"]
RECOVERED = {"WD69753": "MSI", "WD79442": "MSS"}  # as in extra_cancer_routes.py
ROUTE_SETS = {"conventional": ["shared", "conventional-specific"],
              "serrated": ["shared", "serrated-specific"]}
FITS = {  # name: (carcinoma group, polyp route, polyp filter, design, route for classification)
    "MSS_all": ("MSS", "conventional", "all", "~condition", "conventional"),
    "MSS_indep": ("MSS", "conventional", "indep", "~condition", "conventional"),
    "MSI_all": ("MSI", "serrated", "all", "~condition", "serrated"),
    "UNC_conv": ("UNC", "conventional", "all", "~object + condition", "conventional"),
    "UNC_serr": ("UNC", "serrated", "all", "~object + condition", "serrated"),
}
DESCRIPTIVE = {"MSI_all"}  # fewer than 3 carcinoma specimens


# ---------------------------------------------------------------- inputs
def step1_people(derived, route):
    m = pd.read_csv(derived / f"core/pooled/meta_POOL_{route}.tsv", sep="\t", index_col=0)
    return set(m.donor.str.split("|").str[1])


def load_state_pb(derived, obj):
    pb = derived / "pseudobulk"
    genes = pd.read_csv(pb / f"{obj}_genes.tsv", sep="\t")
    rows = pd.read_csv(pb / f"{obj}_pb_specimen_state_rows.tsv", sep="\t")["specimen_state"].to_numpy()
    X = sp.load_npz(pb / f"{obj}_pb_specimen_state.npz").tocsr()
    spec = pd.read_csv(pb / f"{obj}_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    comp = pd.read_csv(pb / f"{obj}_composition.tsv", sep="\t", index_col=0)
    return genes, pd.Series(np.arange(len(rows)), index=rows), X, spec, comp


def lesion_units(derived, gene_ids):
    """Polyp lesion pseudobulk per person x route; carcinoma (UNC) lesion pseudobulk per specimen."""
    p1 = {r: step1_people(derived, r) for r in ("conventional", "serrated")}
    recs, mats = {}, {}
    for obj in ("DIS", "VAL"):
        genes, rowix, X, spec, comp = load_state_pb(derived, obj)
        col = pd.Series(np.arange(len(genes)), index=genes.gene_id)[gene_ids].to_numpy()
        for s, m in spec.iterrows():
            if m.route not in ("conventional", "serrated", "crc"):
                continue
            idx = [rowix[f"{s}|{st}"] for st in LESION if f"{s}|{st}" in rowix.index]
            n = int(comp.reindex([s])[LESION].fillna(0).to_numpy().sum())
            v = np.asarray(X[idx][:, col].sum(0)).ravel() if idx else np.zeros(len(col))
            key = (m.donor_id, m.route) if m.route != "crc" else (m.donor_id, "UNC")
            r = recs.setdefault(key, dict(person=m.donor_id, group=key[1], kind="polyp" if m.route != "crc" else
                                          "carcinoma", n_cells=0, n_specimens=0, specimens=[], objects={},
                                          polyp_types=set(), tissue=m.tissue))
            r["n_cells"] += n
            r["n_specimens"] += 1
            r["specimens"].append(s)
            r["objects"][obj] = r["objects"].get(obj, 0) + n
            r["polyp_types"].add(str(m.Polyp_Type))
            mats[key] = mats.get(key, 0) + v
    rows = []
    for key, r in recs.items():
        rows.append(dict(unit=f"{r['group']}|{r['person']}", person=r["person"], group=r["group"], kind=r["kind"],
                         object=max(r["objects"], key=r["objects"].get), n_cells=r["n_cells"],
                         n_specimens=r["n_specimens"], specimens=",".join(r["specimens"]),
                         polyp_types=",".join(sorted(r["polyp_types"])), tissue=r["tissue"],
                         in_step1=r["person"] in p1.get(r["group"], set()),
                         person_in_any_step1=r["person"] in (p1["conventional"] | p1["serrated"])))
    units = pd.DataFrame(rows).set_index("unit")
    counts = pd.DataFrame(np.vstack([mats[(u.split("|")[1], u.split("|")[0])] for u in units.index]),
                          index=units.index, columns=gene_ids)
    return units, counts


def abnormal_units(data, gene_ids):
    import anndata as ad
    a = ad.read_h5ad(data / "osf_hftq2/scRNA/abnormal_epithelium.h5ad")
    o = a.obs
    tt = o.Tumor_Type.astype(object).copy()
    spec = o["HTAN Specimen ID"].astype(str)
    for s, t in RECOVERED.items():
        tt[spec.eq(s)] = t
    tt = tt.replace({"MSI-H": "MSI"})
    col = pd.Series(np.arange(a.n_vars), index=a.var.gene_id.to_numpy())[gene_ids].to_numpy()
    X = np.asarray(a.X)
    rows, mats = [], []
    for s in sorted(spec[tt.isin(["MSS", "MSI"])].unique()):
        m = spec.eq(s).to_numpy()
        lab = tt[m].iloc[0]
        pat = o.Patient[m].astype(str).iloc[0]
        rows.append(dict(unit=f"{lab}|{s}", person=pat if pat != "nan" else f"unknown_{s}", group=lab,
                         kind="carcinoma", object="abnormal", n_cells=int(m.sum()), n_specimens=1, specimens=s,
                         polyp_types="", tissue="", in_step1=False, person_in_any_step1=False,
                         cell_types=",".join(f"{k}:{v}" for k, v in o.Cell_Type[m].value_counts().items()),
                         type_source="Tumor_Type" if s not in RECOVERED else "non-epithelial label"))
        mats.append(X[m][:, col].sum(0))
    units = pd.DataFrame(rows).set_index("unit")
    return units, pd.DataFrame(np.vstack(mats), index=units.index, columns=gene_ids)


def run_deseq(counts, meta, design, n_cpus):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats
    keep = (counts >= 10).sum(0) >= 3
    c = counts.loc[:, keep].round().astype(int)
    inf = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(counts=c, metadata=meta, design=design, refit_cooks=True, inference=inf, quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", "carcinoma", "polyp"], inference=inf, quiet=True)
    ds.summary()
    return ds.results_df


def log2cpm(counts):
    return np.log2(counts.div(counts.sum(1), axis=0) * 1e6 + 1)


def mode_de(args):
    out = args.out
    dv = None
    for obj in ("DIS", "VAL"):
        g = pd.read_csv(args.derived / f"pseudobulk/{obj}_genes.tsv", sep="\t")
        dv = g if dv is None else dv[dv.gene_id.isin(g.gene_id)]
    sym = dv.set_index("gene_id").gene
    import anndata as ad
    abn_ids = set(ad.read_h5ad(args.data / "osf_hftq2/scRNA/abnormal_epithelium.h5ad", backed="r").var.gene_id)
    g_all = dv.gene_id.to_numpy()
    g_abn = np.array([g for g in g_all if g in abn_ids])
    print("genes DIS&VAL", len(g_all), "& abnormal", len(g_abn), flush=True)
    pol, pol_counts = lesion_units(args.derived, g_all)
    car, car_counts = abnormal_units(args.data, g_abn)
    units = pd.concat([pol, car])
    units["passes_min_cells"] = units.n_cells >= MIN_CELLS
    units.to_csv(out / "units.tsv", sep="\t")
    print(units.groupby(["kind", "group", "passes_min_cells"]).agg(
        n=("person", "size"), people=("person", "nunique"), cells=("n_cells", "sum")).to_string(), flush=True)
    # per-unit log2 CPM on the abnormal gene list (descriptive tables, figure)
    both = pd.concat([pol_counts[g_abn], car_counts])
    lc = log2cpm(both.loc[units.index[units.passes_min_cells]])
    lc.T.assign(gene=sym.reindex(lc.columns).to_numpy()).to_csv(out / "unit_log2cpm_abngenes.tsv.gz", sep="\t")
    fits = ["MSS_all"] if args.test else list(FITS)
    summ = []
    for name in fits:
        cgroup, route, filt, design, _ = FITS[name]
        p = units[(units.kind == "polyp") & (units.group == route) & units.passes_min_cells]
        if filt == "indep":
            p = p[~p.person_in_any_step1]
        c = units[(units.group == cgroup) & units.passes_min_cells]
        genes = g_all if cgroup == "UNC" else g_abn
        X = pd.concat([pol_counts, car_counts.reindex(columns=g_all)]).loc[list(p.index) + list(c.index), genes]
        if args.test:
            X = X.iloc[:, :2000]
        meta = pd.DataFrame({"condition": ["polyp"] * len(p) + ["carcinoma"] * len(c),
                             "object": list(p.object) + list(c.object)}, index=X.index)
        res = run_deseq(X, meta, design, args.cpus)
        res["gene"] = sym.reindex(res.index).to_numpy()
        res.index.name = "gene_id"
        # rank-test check across units (log2 CPM over the fit's genes)
        L = log2cpm(X)[res.index]
        u = mannwhitneyu(L.loc[c.index].to_numpy(), L.loc[p.index].to_numpy(), axis=0)
        res["mwu_p"] = u.pvalue
        res["auroc_carcinoma_higher"] = u.statistic / (len(c) * len(p))
        res["mean_log2cpm_carcinoma"] = L.loc[c.index].mean().to_numpy()
        res["mean_log2cpm_polyp"] = L.loc[p.index].mean().to_numpy()
        res.to_csv(out / f"de_{name}.tsv", sep="\t")
        meta.assign(n_cells=units.n_cells.reindex(meta.index)).to_csv(out / f"meta_{name}.tsv", sep="\t")
        hit = (res.padj < PADJ) & (res.log2FoldChange.abs() > LFC)
        summ.append(dict(fit=name, carcinoma=cgroup, polyp_route=route, polyp_units=filt, design=design,
                         n_carcinoma=len(c), n_polyp_people=len(p), n_carcinoma_cells=int(c.n_cells.sum()),
                         n_polyp_cells=int(p.n_cells.sum()), genes_in=X.shape[1], genes_tested=int(res.padj.notna().sum()),
                         hits_up=int((hit & (res.log2FoldChange > 0)).sum()),
                         hits_down=int((hit & (res.log2FoldChange < 0)).sum()),
                         descriptive_only=name in DESCRIPTIVE))
        print(summ[-1], flush=True)
    pd.DataFrame(summ).to_csv(out / "fit_summary.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- classification
def classify_genes(s1, res, route):
    """s1: route_compare table indexed by gene_id; res: step-2 DESeq results."""
    suf = "conv" if route == "conventional" else "serr"
    d = pd.DataFrame({"gene": s1.gene, "category": s1.category, "lfc1": s1[f"log2FoldChange_{suf}"],
                      "padj1": s1[f"padj_{suf}"]})
    d = d.join(res[["baseMean", "log2FoldChange", "lfcSE", "padj", "mwu_p", "auroc_carcinoma_higher"]]
               .rename(columns={"log2FoldChange": "lfc2", "padj": "padj2", "lfcSE": "lfcSE2", "baseMean": "baseMean2"}))
    d["tested2"] = d.lfc2.notna()
    same = np.sign(d.lfc1) == np.sign(d.lfc2)
    big = d.lfc2.abs() > LFC
    sig = big & (d.padj2 < PADJ)
    for rule, cond in [("sig", sig), ("effect", big)]:
        d[f"class_{rule}"] = np.select([~d.tested2, cond & same, cond & ~same], ["not tested", "continues", "reverses"],
                                       "holds")
    return d


def null_draws(d, set_mask, route_hit1, rng):
    """Expression-matched random genes (not step-1 hits) inheriting each set gene's direction."""
    pool = d[d.tested2 & ~route_hit1 & ~set_mask]
    bins = pd.qcut(np.log10(d.loc[d.tested2, "baseMean2"] + 1), N_BINS, labels=False, duplicates="drop")
    pb = bins.reindex(pool.index)
    S = d[set_mask & d.tested2]
    sb = bins.reindex(S.index)
    draw = np.empty((N_NULL, len(S)), dtype=int)
    pos = {b: np.where(pb.to_numpy() == b)[0] for b in np.unique(sb)}
    for j, b in enumerate(sb.to_numpy()):
        draw[:, j] = rng.choice(pos[b], N_NULL)
    sign1 = np.sign(S.lfc1.to_numpy())[None, :]
    l2 = pool.lfc2.to_numpy()[draw]
    p2 = pool.padj2.fillna(1).to_numpy()[draw]
    same = np.sign(l2) == sign1
    out = {}
    for rule in ("sig", "effect"):
        ch = np.abs(l2) > LFC
        if rule == "sig":
            ch &= p2 < PADJ
        out[rule] = {"continues": (ch & same).mean(1), "reverses": (ch & ~same).mean(1),
                     "holds": (~ch).mean(1)}
    return out


def mode_classify(args):
    out = args.out
    rng = np.random.default_rng(0)
    s1 = pd.read_csv(args.derived / "core/pooled/route_compare_POOL_all.tsv", sep="\t").set_index("gene_id")
    fits = pd.read_csv(out / "fit_summary.tsv", sep="\t").fit.tolist()
    counts_rows, null_rows, top_rows, conly_rows, enr_rows, corr_rows, gene_tables = [], [], [], [], [], [], []
    for name in fits:
        route = FITS[name][4]
        res = pd.read_csv(out / f"de_{name}.tsv", sep="\t", index_col=0)
        res.index.name = "gene_id"
        d = classify_genes(s1, res, route)
        d["fit"] = name
        gene_tables.append(d[d.category.isin(ROUTE_SETS[route])].reset_index())
        hit1 = (d.padj1 < PADJ) & (d.lfc1.abs() > LFC)
        # overall relation of the two steps
        for lab, m in [("all genes tested in both", d.tested2 & d.lfc1.notna()),
                       ("step-1 hits of the route", d.tested2 & hit1)]:
            r, p = spearmanr(d.loc[m, "lfc1"], d.loc[m, "lfc2"])
            corr_rows.append(dict(fit=name, route=route, genes=lab, n=int(m.sum()), spearman_lfc1_lfc2=r, p=p))
        for cat in ROUTE_SETS[route] + ["both sets"]:
            cm = d.category.isin(ROUTE_SETS[route]) if cat == "both sets" else d.category.eq(cat)
            for direction in ("all", "up", "down"):
                m = cm & ((d.lfc1 > 0) if direction == "up" else (d.lfc1 < 0) if direction == "down" else True)
                if m.sum() == 0:
                    continue
                nd = null_draws(d, m, hit1, rng)
                sub = d[m]
                r_ = spearmanr(sub.loc[sub.tested2, "lfc1"], sub.loc[sub.tested2, "lfc2"])[0] if sub.tested2.sum() > 2 else np.nan
                for rule in ("sig", "effect"):
                    vc = sub[f"class_{rule}"].value_counts()
                    nt = int(sub.tested2.sum())
                    row = dict(fit=name, route=route, set=cat, direction=direction, rule=rule, n_set=len(sub),
                               n_tested=nt, n_not_tested=len(sub) - nt, spearman_lfc1_lfc2=r_,
                               descriptive_only=name in DESCRIPTIVE)
                    for k in ("continues", "holds", "reverses"):
                        row[f"n_{k}"] = int(vc.get(k, 0))
                        row[f"share_{k}"] = vc.get(k, 0) / nt if nt else np.nan
                        nv = nd[rule][k]
                        row[f"null_mean_{k}"] = nv.mean()
                        row[f"null_lo_{k}"] = np.quantile(nv, 0.025)
                        row[f"null_hi_{k}"] = np.quantile(nv, 0.975)
                        row[f"p_ge_{k}"] = (np.sum(nv >= row[f"share_{k}"]) + 1) / (N_NULL + 1)
                    counts_rows.append(row)
        # top named genes per class (primary rule: sig for powered fits, effect for MSI)
        rule = "effect" if name in DESCRIPTIVE else "sig"
        for cat in ROUTE_SETS[route]:
            sub = d[d.category.eq(cat)]
            for k in ("continues", "reverses"):
                t = sub[sub[f"class_{rule}"].eq(k)].sort_values("lfc2", key=lambda x: -x.abs()).head(12)
                for gid, r in t.iterrows():
                    top_rows.append(dict(fit=name, set=cat, cls=k, rule=rule, gene=r.gene, lfc1=r.lfc1, lfc2=r.lfc2,
                                         padj2=r.padj2))
            t = sub[sub[f"class_{rule}"].eq("holds") & (sub.lfc2.abs() < 0.5)].sort_values(
                "lfc1", key=lambda x: -x.abs()).head(12)
            for gid, r in t.iterrows():
                top_rows.append(dict(fit=name, set=cat, cls="holds (|lfc2|<0.5)", rule=rule, gene=r.gene, lfc1=r.lfc1,
                                     lfc2=r.lfc2, padj2=r.padj2))
        # carcinoma-only genes
        r2 = res.copy()
        r2["gene"] = r2.gene.fillna(pd.Series(r2.index, index=r2.index))
        sig2 = (r2.padj < PADJ) & (r2.log2FoldChange.abs() > LFC)
        suf = "conv" if route == "conventional" else "serr"
        p1 = s1[f"padj_{suf}"].reindex(r2.index)
        l1 = s1[f"log2FoldChange_{suf}"].reindex(r2.index)
        rule_c = (r2.log2FoldChange.abs() > LFC) if name in DESCRIPTIVE else sig2
        conly = rule_c & ~(p1 < PADJ)
        c = r2[conly].assign(lfc1=l1[conly], padj1=p1[conly], step1_tested=p1[conly].notna(), fit=name,
                             rule="effect" if name in DESCRIPTIVE else "sig")
        conly_rows.append(c.reset_index())
        if name not in DESCRIPTIVE:
            bg = r2.loc[r2.padj.notna(), "gene"].astype(str).unique().tolist()
            for direction, gl in [("up", c[c.log2FoldChange > 0].gene), ("down", c[c.log2FoldChange < 0].gene)]:
                er = enrich(list(gl.astype(str)), bg, args.data / "genesets/MSigDB_Hallmark_2020.gmt")
                if er is not None:
                    enr_rows.append(er.assign(fit=name, direction=direction, n_genes=len(gl), n_background=len(bg)))
        print(name, "carcinoma-only", int(conly.sum()), flush=True)
    counts = pd.DataFrame(counts_rows)
    counts.to_csv(out / "class_counts.tsv", sep="\t", index=False)
    pd.DataFrame(top_rows).to_csv(out / "class_top_genes.tsv", sep="\t", index=False)
    pd.concat(gene_tables).to_csv(out / "class_genes.tsv.gz", sep="\t", index=False)
    pd.concat(conly_rows).to_csv(out / "carcinoma_only_genes.tsv", sep="\t", index=False)
    pd.DataFrame(corr_rows).to_csv(out / "step_correlation.tsv", sep="\t", index=False)
    if enr_rows:
        pd.concat(enr_rows).to_csv(out / "carcinoma_only_hallmark.tsv", sep="\t", index=False)
    cols = ["fit", "set", "direction", "rule", "n_set", "n_tested", "n_continues", "n_holds", "n_reverses",
            "share_continues", "null_mean_continues", "p_ge_continues", "share_reverses", "null_mean_reverses"]
    print(counts.loc[counts.direction.eq("all"), cols].round(3).to_string(), flush=True)
    replication(out, fits)
    missing_genes(args, s1)


def enrich(genes, background, gmt):
    import gseapy
    if len(genes) < 3:
        return None
    try:
        e = gseapy.enrich(gene_list=genes, gene_sets=str(gmt), background=background, outdir=None, no_plot=True,
                          cutoff=1.0)
    except Exception as ex:  # gseapy raises when nothing overlaps
        print("enrich failed:", ex, flush=True)
        return None
    return e.results


def replication(out, fits):
    """Do the powered fits agree with each other? (MSS_all vs MSS_indep vs UNC_conv; MSI vs UNC_serr)."""
    g = pd.read_csv(out / "class_genes.tsv.gz", sep="\t")
    rows = []
    for a, b in [("MSS_all", "MSS_indep"), ("MSS_all", "UNC_conv"), ("MSI_all", "UNC_serr")]:
        if a not in fits or b not in fits:
            continue
        A = g[g.fit.eq(a)].set_index("gene_id")
        B = g[g.fit.eq(b)].set_index("gene_id")
        j = A.join(B[["lfc2", "class_sig", "class_effect"]], rsuffix="_b", how="inner").dropna(subset=["lfc2", "lfc2_b"])
        ra = "effect" if a in DESCRIPTIVE else "sig"
        for cls in ("continues", "reverses"):
            m = j[f"class_{ra}"].eq(cls)
            rows.append(dict(a=a, b=b, rule_a=ra, cls=cls, n_a=int(m.sum()),
                             same_lfc2_sign_in_b=(np.sign(j.loc[m, "lfc2"]) == np.sign(j.loc[m, "lfc2_b"])).mean()
                             if m.any() else np.nan,
                             same_class_sig_in_b=j.loc[m, "class_sig_b"].eq(cls).mean() if m.any() else np.nan,
                             same_class_effect_in_b=j.loc[m, "class_effect_b"].eq(cls).mean() if m.any() else np.nan))
        rows.append(dict(a=a, b=b, rule_a="all set genes", cls="spearman lfc2", n_a=len(j),
                         same_lfc2_sign_in_b=spearmanr(j.lfc2, j.lfc2_b)[0]))
    c = pd.read_csv(out / "carcinoma_only_genes.tsv", sep="\t")
    allres = {f: pd.read_csv(out / f"de_{f}.tsv", sep="\t", index_col=0) for f in fits}
    for a, b in [("MSS_all", "MSS_indep"), ("MSS_all", "UNC_conv"), ("MSI_all", "UNC_serr")]:
        if a not in fits or b not in fits:
            continue
        A = c[c.fit.eq(a)].set_index("gene_id")
        rb = allres[b].reindex(A.index)
        for direction, m in [("up", A.log2FoldChange > 0), ("down", A.log2FoldChange < 0)]:
            x = rb[m.to_numpy()]
            x = x[x.log2FoldChange.notna()]
            rows.append(dict(a=a, b=b, rule_a="carcinoma-only " + direction, cls="carcinoma-only", n_a=int(m.sum()),
                             same_lfc2_sign_in_b=(np.sign(x.log2FoldChange) == (1 if direction == "up" else -1)).mean(),
                             same_class_sig_in_b=((x.padj < PADJ) & (x.log2FoldChange.abs() > LFC) &
                                                  (np.sign(x.log2FoldChange) == (1 if direction == "up" else -1))).mean(),
                             n_tested_in_b=int(x.log2FoldChange.notna().sum())))
    t = pd.DataFrame(rows)
    t.to_csv(out / "replication.tsv", sep="\t", index=False)
    print(t.round(3).to_string(), flush=True)


def missing_genes(args, s1):
    """Set genes absent from the abnormal object's gene list: direction and polyp-lesion expression."""
    import anndata as ad
    ids = set(ad.read_h5ad(args.data / "osf_hftq2/scRNA/abnormal_epithelium.h5ad", backed="r").var.gene_id)
    rows = []
    for cat in ("shared", "conventional-specific", "serrated-specific"):
        sub = s1[s1.category.eq(cat)]
        suf = "serr" if cat == "serrated-specific" else "conv"
        miss = ~sub.index.isin(ids)
        up = sub[f"log2FoldChange_{suf}"] > 0
        rows.append(dict(set=cat, n=len(sub), n_missing=int(miss.sum()), missing_up=int((miss & up).sum()),
                         missing_down=int((miss & ~up).sum()), present_up=int((~miss & up).sum()),
                         present_down=int((~miss & ~up).sum()),
                         missing_genes=",".join(sub.loc[miss, "gene"].astype(str))))
    t = pd.DataFrame(rows)
    t.to_csv(args.out / "set_genes_missing_in_abnormal.tsv", sep="\t", index=False)
    print(t.drop(columns="missing_genes").to_string(), flush=True)


# ---------------------------------------------------------------- Visium
def mode_visium(args):
    import anndata as ad
    caps = pd.read_csv(args.derived / "extra_f2/visium_capture_scores.tsv", sep="\t")
    caps = caps[caps.tumor_type.isin(["MSS", "MSI-H", "TA/TVA", "SSL/HP"])]
    if args.test:
        caps = caps[caps.capture.str.startswith(("7003_1", "8270_1", "6723_2"))]
    rows, mats, ref = [], [], None
    for _, c in caps.iterrows():
        a = ad.read_h5ad(args.data / f"osf_hftq2/ST_master/{c.capture}_master.h5ad")
        ann = a.obs.pathology_annotation.astype(str).to_numpy()
        gid = a.var.gene_ids.to_numpy()
        if ref is None:
            ref = pd.Index(gid)
        X = sp.csr_matrix(a.X)
        for comp in ("carcinoma", "adenoma"):
            m = ann == comp
            if m.sum() < MIN_CELLS:
                continue
            v = pd.Series(np.asarray(X[m].sum(0)).ravel(), index=gid).groupby(level=0).sum().reindex(ref).fillna(0)
            mats.append(v.to_numpy())
            rows.append(dict(row=f"{c.capture}|{comp}", capture=c.capture, compartment=comp, n_spots=int(m.sum()),
                             tumor_type=c.tumor_type.replace("MSI-H", "MSI"), patient=c.patient, location=c.location))
        print(c.capture, c.tumor_type, {k: int((ann == k).sum()) for k in ("carcinoma", "adenoma")}, flush=True)
    meta = pd.DataFrame(rows).set_index("row")
    meta.to_csv(args.out / "visium_rows.tsv", sep="\t")
    M = sp.csr_matrix(np.vstack(mats))
    sp.save_npz(args.out / "visium_pb.npz", M)
    pd.Series(ref, name="gene_id").to_csv(args.out / "visium_genes.tsv", sep="\t", index=False)


def visium_check(args):
    out = args.out
    meta = pd.read_csv(out / "visium_rows.tsv", sep="\t", index_col=0)
    genes = pd.read_csv(out / "visium_genes.tsv", sep="\t").gene_id
    M = sp.load_npz(out / "visium_pb.npz").toarray()
    L = pd.DataFrame(np.log2(M / M.sum(1, keepdims=True) * 1e6 + 1), index=meta.index, columns=genes)
    cpm = pd.DataFrame(M / M.sum(1, keepdims=True) * 1e6, index=meta.index, columns=genes)

    def person_mean(mask):
        return L[mask.to_numpy()].groupby(meta.loc[mask, "patient"].to_numpy()).mean()

    contrasts = {}
    car = meta.compartment.eq("carcinoma")
    ade = meta.compartment.eq("adenoma")
    for lab, pol in [("MSS", "TA/TVA"), ("MSI", "SSL/HP")]:
        a_ = person_mean(car & meta.tumor_type.eq(lab))
        b_ = person_mean(ade & meta.tumor_type.eq(pol))
        expr = (cpm[(car & meta.tumor_type.eq(lab)) | (ade & meta.tumor_type.eq(pol))].mean() >= 10)
        contrasts[f"{lab} carcinoma vs {pol} polyp captures"] = (a_.mean() - b_.mean(), len(a_), len(b_), expr)
        # within section: carcinoma minus adenoma spots of the same carcinoma capture
        sec = [s for s in meta[ade & meta.tumor_type.eq(lab)].capture if f"{s}|carcinoma" in meta.index]
        if len(sec):
            dif = pd.DataFrame({s: L.loc[f"{s}|carcinoma"] - L.loc[f"{s}|adenoma"] for s in sec}).T
            per = dif.groupby(meta.loc[[f"{s}|carcinoma" for s in sec], "patient"].to_numpy()).mean()
            expr = cpm.loc[[f"{s}|{k}" for s in sec for k in ("carcinoma", "adenoma")]].mean() >= 10
            contrasts[f"{lab} carcinoma vs adenoma spots, same section"] = (per.mean(), len(per), len(sec), expr)
    s1 = pd.read_csv(args.derived / "core/pooled/route_compare_POOL_all.tsv", sep="\t").set_index("gene_id")
    rows = []
    for fit, lab in [("MSS_all", "MSS"), ("MSI_all", "MSI")]:
        f = out / f"de_{fit}.tsv"
        if not f.exists():
            continue
        res = pd.read_csv(f, sep="\t", index_col=0)
        cl = pd.read_csv(out / "class_genes.tsv.gz", sep="\t")
        cl = cl[cl.fit.eq(fit)].set_index("gene_id")
        co = pd.read_csv(out / "carcinoma_only_genes.tsv", sep="\t")
        co = co[co.fit.eq(fit)].set_index("gene_id")
        rule = "effect" if fit in DESCRIPTIVE else "sig"
        hit = (res.log2FoldChange.abs() > LFC) & ((res.padj < PADJ) if rule == "sig" else True)
        cont = cl[cl[f"class_{rule}"].eq("continues")].sort_values("lfc2", key=lambda x: -x.abs())
        rev = cl[cl[f"class_{rule}"].eq("reverses")].sort_values("lfc2", key=lambda x: -x.abs())
        lists = {"continues, top 50": cont.head(50).index, "continues, all": cont.index,
                 "continues, shared": cont.index[cont.category.eq("shared")],
                 "continues, route-specific": cont.index[~cont.category.eq("shared")],
                 "reverses, all": rev.index,
                 "reverses, shared": rev.index[rev.category.eq("shared")],
                 "reverses, route-specific": rev.index[~rev.category.eq("shared")],
                 "carcinoma-only up, top 50": co[co.log2FoldChange > 0].sort_values("log2FoldChange", ascending=False).head(50).index,
                 "carcinoma-only down, top 50": co[co.log2FoldChange < 0].sort_values("log2FoldChange").head(50).index,
                 "all step-2 hits": res.index[hit],
                 "no step-2 change (|lfc2|<0.25), reference": res.index[res.log2FoldChange.abs() < 0.25]}
        for cname, (diff, n_a, n_b, expr) in contrasts.items():
            if not cname.startswith(lab):
                continue
            for lname, ids in lists.items():
                ids = [g for g in ids if g in diff.index]
                ok = [g for g in ids if expr.get(g, False)]
                s2 = np.sign(res.loc[ok, "log2FoldChange"])
                agree = (np.sign(diff[ok]) == s2).mean() if ok else np.nan
                rows.append(dict(fit=fit, contrast=cname, n_carcinoma_people=n_a, n_reference=n_b, genes=lname,
                                 n_genes=len(ids), n_expressed=len(ok), share_same_direction=agree))
            ok = [g for g in res.index[res.log2FoldChange.notna()] if g in diff.index and expr.get(g, False)]
            rows.append(dict(fit=fit, contrast=cname, n_carcinoma_people=n_a, n_reference=n_b,
                             genes="spearman scRNA lfc2 vs Visium difference, expressed genes", n_genes=len(ok),
                             n_expressed=len(ok), share_same_direction=spearmanr(res.loc[ok, "log2FoldChange"], diff[ok])[0]))
            gg = pd.DataFrame({"visium_diff": diff, "expressed": expr.reindex(diff.index)})
            gg["contrast"] = cname
            gg.index.name = "gene_id"
            gg.reset_index().to_csv(out / f"visium_diff_{cname.split()[0]}_{'section' if 'section' in cname else 'captures'}.tsv.gz",
                                    sep="\t", index=False)
    t = pd.DataFrame(rows)
    t.to_csv(out / "visium_direction_check.tsv", sep="\t", index=False)
    print(t.round(3).to_string(), flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["de", "classify", "visium", "all"])
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--derived", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cpus", type=int, default=4)
    p.add_argument("--test", action="store_true")
    args = p.parse_args()
    if args.test:
        args.out = args.out / "test"
    args.out.mkdir(parents=True, exist_ok=True)
    if args.mode in ("de", "all"):
        mode_de(args)
    if args.mode in ("classify", "all"):
        mode_classify(args)
    if args.mode in ("visium", "all"):
        mode_visium(args)
    if args.mode in ("classify", "visium", "all") and (args.out / "visium_pb.npz").exists():
        visium_check(args)


if __name__ == "__main__":
    main()
