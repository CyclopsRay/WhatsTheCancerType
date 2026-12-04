"""Extra H3: is the serrated cytotoxic signal of F3 real?

F3 (scripts/extra_neighbourhood.py) found serrated polyps more cytotoxic than the person's own
lining in direction only. Chen et al. 2021 reported a cytotoxic microenvironment in serrated
polyps; anything here is a within-person check of their finding, not a new claim.

Parts
  1  Inside T/NK cells only: per-specimen T/NK pseudobulk, programme scores (cytotoxic,
     exhaustion, tissue residency, circulating), marker-called subtype shares (CD8, CD4, FOXP3+,
     NK-like, gamma-delta), cytotoxic programme inside CD8-called cells. Polyp vs own normal,
     paired within route; route difference.
  2  Ambient / doublet check of the epithelial cytotoxic reads: observed cytotoxic UMIs in
     epithelial cells vs an expectation built from the same specimen's non-epithelial cells
     (T-cell anchor and non-T immune "soup" anchor); Poisson concentration and T-marker
     co-expression per barcode; new cells vs other epithelial cells of the same polyp with a
     within-specimen label permutation.
  3  Ligand-receptor candidates between new epithelial cells (ASC / SSC) and T/NK cells, from a
     hand-curated list (below; not a database). Ligand in new cells vs own healthy epithelium,
     receptor in polyp vs normal T/NK, per route; within-specimen label-permutation nulls.
  4  Visium: cytotoxic and T-cell marker UMIs, polyp vs normal spots, 4 HTA11 sections with both.

Rules fixed before any route comparison was read (report/followup_parts/H3_record.md)
  * T/NK = Cell_Type "T" (the object has no NK label). Primary minimum: >= 10 T/NK cells per
    specimen pseudobulk (sensitivity 5 and 20). CD8-internal scores need >= 10 CD8-called cells.
  * Unit = person x class; value = mean over the person's qualifying specimens of that class.
  * Score = mean over genes of log2(CPM + 1) of the pseudobulk (as F3).
  * Epithelial specimens: Core pooled_specimens.tsv, >= 30 cells (as Core / F3).
  * New cells: ASC in conventional polyps, SSC in serrated polyps; >= 20 per specimen.
  * Tests: Wilcoxon signed-rank on per-person deltas within route; Mann-Whitney of conventional vs
    serrated deltas; BH within each table.

Usage: python extra_immune.py DATA_DIR CORE_DIR ST_DIR OUT_DIR [--test]
"""
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, poisson, spearmanr, wilcoxon
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extra_neighbourhood import bh, cat, gene_index, test_deltas  # noqa: E402

warnings.filterwarnings("ignore")
ROUTE = {"NL": "normal", "AD": "conventional", "SER": "serrated", "MSS": "MSS", "MSI-H": "MSI-H"}
ROUTES = ["conventional", "serrated"]
NEW = {"conventional": "ASC", "serrated": "SSC"}
MIN_T, SENS_T, MIN_CD8, MIN_NONEPI, MIN_EPI, MIN_NEW, MIN_OTHER = 10, (5, 20), 10, 20, 30, 20, 20
N_PERM = 1000

CYTO6 = ["GZMA", "GZMB", "GZMH", "PRF1", "NKG7", "GNLY"]          # F3 call genes
PROG_T = {
    "cytotoxic": ["GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "NKG7", "GNLY", "IFNG", "CST7", "CTSW"],
    "exhaustion": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "CXCL13", "ENTPD1", "LAYN"],
    "residency": ["ITGAE", "CD69", "ITGA1", "CXCR6", "ZNF683"],
    "circulating": ["CCR7", "SELL", "KLF2", "S1PR1", "TCF7"],
}
GENES_T = sorted(set(sum(PROG_T.values(), [])) | {
    "CD8A", "CD8B", "CD4", "CD40LG", "FOXP3", "IL2RA", "IL7R", "CCL5", "KLRD1", "TRDC", "IL2RB", "KLRK1",
    "CXCR3", "TNFRSF9", "MKI67", "KLRB1", "CD160"})
PANT = ["TRAC", "TRBC1", "TRBC2", "CD3D", "CD3E", "CD3G", "CD2", "CD7"]   # T-cell anchor genes
# non-T immune genes (plasma, B, myeloid, mast) = anchor for a whole-"soup" expectation
SOUP_M = ["IGKC", "IGHA1", "IGHA2", "IGLC2", "JCHAIN", "MZB1", "MS4A1", "CD79A", "TYROBP", "FCER1G",
          "C1QA", "C1QB", "AIF1", "TPSAB1", "CPA3"]

# Ligand-receptor pairs: CURATED BY HAND for this analysis from well-known T/NK-epithelium axes
# (chemokine, checkpoint, antigen presentation, NKG2D, adhesion, cytokine). Not taken from any
# database (no CellPhoneDB / OmniPath / CellChat). Multi-gene sides are scored as the mean
# log2(CPM + 1) of their genes. Sender = new epithelial cells, receiver = T/NK cells.
LR_PAIRS = [
    ("CXCL9-CXCR3", ["CXCL9"], ["CXCR3"]),
    ("CXCL10-CXCR3", ["CXCL10"], ["CXCR3"]),
    ("CXCL11-CXCR3", ["CXCL11"], ["CXCR3"]),
    ("CXCL16-CXCR6", ["CXCL16"], ["CXCR6"]),
    ("CCL20-CCR6", ["CCL20"], ["CCR6"]),
    ("CCL25-CCR9", ["CCL25"], ["CCR9"]),
    ("CD274-PDCD1", ["CD274"], ["PDCD1"]),
    ("PDCD1LG2-PDCD1", ["PDCD1LG2"], ["PDCD1"]),
    ("HLA-I-CD8", ["HLA-A", "HLA-B", "HLA-C", "B2M"], ["CD8A", "CD8B"]),
    ("HLA-E-KLRC1/KLRD1", ["HLA-E"], ["KLRC1", "KLRD1"]),
    ("HLA-II-CD4", ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"], ["CD4"]),
    ("MICA/MICB-KLRK1", ["MICA", "MICB"], ["KLRK1"]),
    ("ULBP/RAET1-KLRK1", ["ULBP1", "ULBP2", "ULBP3", "RAET1E", "RAET1L"], ["KLRK1"]),
    ("CEACAM1-HAVCR2", ["CEACAM1"], ["HAVCR2"]),
    ("LGALS9-HAVCR2", ["LGALS9"], ["HAVCR2"]),
    ("NECTIN2-TIGIT", ["NECTIN2"], ["TIGIT"]),
    ("PVR-TIGIT", ["PVR"], ["TIGIT"]),
    ("NECTIN2/PVR-CD226", ["NECTIN2", "PVR"], ["CD226"]),
    ("CD70-CD27", ["CD70"], ["CD27"]),
    ("TNFSF9-TNFRSF9", ["TNFSF9"], ["TNFRSF9"]),
    ("IL15-IL2RB", ["IL15", "IL15RA"], ["IL2RB"]),
    ("CDH1-ITGAE", ["CDH1"], ["ITGAE"]),
    ("ICAM1-ITGAL", ["ICAM1"], ["ITGAL", "ITGB2"]),
    ("CD58-CD2", ["CD58"], ["CD2"]),
]
LIG_GENES = sorted({g for _, l, _ in LR_PAIRS for g in l})
REC_GENES = sorted({g for _, _, r in LR_PAIRS for g in r})
EPI_GENES = sorted(set(CYTO6) | set(PROG_T["cytotoxic"]) | set(PANT) | set(SOUP_M) | set(LIG_GENES) |
                   {"PTPRC", "CD8A", "CD8B"})
EPI_FILES = {"DIS": "vanderbilt_dis_epithelial.h5ad", "VAL": "vanderbilt_val_epithelial.h5ad"}


def log2cpm(counts, tot):
    return np.log2(np.asarray(counts, float) / np.maximum(tot, 1) * 1e6 + 1)


def score(pb, tot, idx, genes):
    """Mean log2(CPM + 1) over the genes present (pb: specimens x genes, tot: library sizes)."""
    cols = [idx[g] for g in genes if g in idx]
    if not cols:
        return np.full(pb.shape[0], np.nan)
    return log2cpm(pb[:, cols], tot[:, None]).mean(1)


def group_sum(X, labels):
    codes, groups = pd.factorize(pd.Series(labels))
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(groups), len(codes)))
    return groups.astype(str), sp.csr_matrix(G @ X), np.bincount(codes, minlength=len(groups))


def pair_long(v, col):
    """v: DataFrame with person, cls, col. Long table of polyp - own normal per route."""
    rows = []
    for person, g in v.dropna(subset=[col]).groupby("person"):
        d = dict(zip(g.cls, g[col]))
        if "normal" in d:
            rows += [dict(donor_id=person, route=r, polyp=d[r], normal=d["normal"], delta=d[r] - d["normal"])
                     for r in ROUTES if r in d]
    return pd.DataFrame(rows, columns=["donor_id", "route", "polyp", "normal", "delta"])


def unpaired(v, col):
    r = dict(measure=col)
    for c in ["normal", *ROUTES, "MSS", "MSI-H"]:
        x = v.loc[v.cls == c, col].dropna()
        r[f"n_{c}"], r[f"median_{c}"] = len(x), x.median() if len(x) else np.nan
    a, b = v.loc[v.cls == "serrated", col].dropna(), v.loc[v.cls == "conventional", col].dropna()
    r["p_serr_vs_conv"] = mannwhitneyu(a, b).pvalue if len(a) > 1 and len(b) > 1 else np.nan
    for route in ROUTES:
        x, n = v.loc[v.cls == route, col].dropna(), v.loc[v.cls == "normal", col].dropna()
        r[f"p_{route}_vs_normal"] = mannwhitneyu(x, n).pvalue if len(x) > 1 and len(n) > 1 else np.nan
    return r


def paired_table(v, measures, extra=None):
    dls, rows = [], []
    for m in measures:
        dl = pair_long(v, m)
        dls.append(dl.assign(measure=m))
        r = test_deltas(dl, m)
        if extra:
            r.update(extra)
        rows.append(r)
    t = bh(pd.DataFrame(rows), ["p_conventional", "p_serrated", "p_serr_vs_conv_delta"])
    return t, pd.concat(dls)


def perm_two_groups(C, tot, lab, n_perm, rng):
    """Within-specimen label permutation. C: cells x k counts, tot: per-cell UMIs, lab: bool group.
    Statistic per column: log2(CPM+1) of group pseudobulk minus that of the rest, and the
    per-cell mean-count difference. Two-sided permutation p for both."""
    C = np.asarray(C, float)
    n, n1 = len(lab), int(lab.sum())
    Ct, Tt = C.sum(0), tot.sum()

    def stats(s1, t1):
        lr = log2cpm(s1, t1) - log2cpm(Ct - s1, Tt - t1)
        md = s1 / n1 - (Ct - s1) / (n - n1)
        return lr, md

    o_lr, o_md = stats(C[lab].sum(0), tot[lab].sum())
    P = np.zeros((n_perm, n), np.float32)
    for i in range(n_perm):
        P[i, rng.permutation(n)[:n1]] = 1
    n_lr, n_md = stats(P @ C, (P @ tot)[:, None])
    p_lr = (1 + (np.abs(n_lr - n_lr.mean(0)) >= np.abs(o_lr - n_lr.mean(0))).sum(0)) / (n_perm + 1)
    p_md = (1 + (np.abs(n_md - n_md.mean(0)) >= np.abs(o_md - n_md.mean(0))).sum(0)) / (n_perm + 1)
    return o_lr, p_lr, o_md, p_md


# ================================================================ part 1: T/NK cells
def load_nonepi(path):
    with h5py.File(path, "r") as h:
        obs = pd.DataFrame({c: cat(h, f"obs/{c}") for c in
                            ["HTAN Specimen ID", "donor_id", "Sample_Classification", "Tumor_Type", "Cell_Type"]})
        g = h["raw/X"]
        X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
        names = cat(h, "raw/var/feature_name")
    assert np.allclose(X.data[:10000], np.round(X.data[:10000]))
    obs["cls"] = obs.Sample_Classification.map(ROUTE)
    return obs, X, gene_index(names)


def tnk_calls(XT, idx):
    """Marker calls on T-labelled cells. Fixed from marker detection rates only (record)."""
    def s(genes):
        cols = [idx[g] for g in genes if g in idx]
        return np.asarray(XT[:, cols].sum(1)).ravel()
    tr, gd = s(["TRAC", "TRBC1", "TRBC2", "CD3D", "CD3E", "CD3G"]), s(["TRDC", "TRGC1", "TRGC2"])
    cd8, cd4, fox = s(["CD8A", "CD8B"]), s(["CD4", "CD40LG"]), s(["FOXP3"])
    nk = s(["KLRD1", "NKG7", "GNLY", "NCAM1", "KLRF1", "FCGR3A"])
    c = pd.DataFrame({"cytotoxic": s(CYTO6) >= 2})            # F3 call, kept for continuity
    c["NKlike"] = (tr == 0) & (gd == 0) & (nk >= 2)            # no TCR/CD3 read, NK genes >= 2
    c["Treg"] = fox >= 1
    c["CD8"] = (cd8 >= 1) & ~c.NKlike & ~c.Treg
    c["CD4"] = (cd4 >= 1) & (cd8 == 0) & ~c.NKlike & ~c.Treg
    c["gd"] = s(["TRDC"]) >= 1                                 # overlapping, reported alone
    c["unassigned"] = ~(c.NKlike | c.Treg | c.CD8 | c.CD4)
    return c


SUBTYPES = ["CD8", "CD4", "Treg", "NKlike", "gd", "unassigned", "cytotoxic"]


def tnk_specimens(obs, X, idx):
    isT = (obs.Cell_Type == "T").to_numpy()
    XT, oT = X[isT], obs[isT].reset_index(drop=True)
    calls = tnk_calls(XT, idx)
    summ = pd.concat([oT[["cls"]], calls], axis=1).groupby("cls").mean()
    summ["n_cells"] = oT.groupby("cls").size()
    spec, pb, n = group_sum(XT, oT["HTAN Specimen ID"])
    pb = pb.toarray()
    tot = pb.sum(1)
    meta = oT.groupby("HTAN Specimen ID")[["donor_id", "cls", "Tumor_Type"]].first().loc[spec]
    t = meta.reset_index(drop=True).rename(columns={"donor_id": "person"})
    t.insert(0, "specimen", np.asarray(spec))
    t["n_T"] = n
    t["umi_T"] = tot
    cnt = pd.concat([oT[["HTAN Specimen ID"]], calls], axis=1).groupby("HTAN Specimen ID").sum().loc[spec]
    for s_ in SUBTYPES:
        t[f"share_{s_}"] = cnt[s_].to_numpy() / n
    t["n_CD8"] = cnt["CD8"].to_numpy()
    for p, genes in PROG_T.items():
        t[f"prog_{p}"] = score(pb, tot, idx, genes)
    for g in GENES_T:
        t[f"gene_{g}"] = log2cpm(pb[:, idx[g]], tot) if g in idx else np.nan
    # cytotoxic programme inside CD8-called cells only (separates CD8 share from CD8 state)
    m8 = calls.CD8.to_numpy()
    s8, pb8, n8 = group_sum(XT[m8], oT.loc[m8, "HTAN Specimen ID"])
    pb8 = pb8.toarray()
    c8 = pd.Series(score(pb8, pb8.sum(1), idx, PROG_T["cytotoxic"]), index=s8)
    t["CD8_prog_cytotoxic"] = c8.reindex(t.specimen).to_numpy()
    t.loc[t.n_CD8 < MIN_CD8, "CD8_prog_cytotoxic"] = np.nan
    # receptor scores for part 3
    for name, _, rec in LR_PAIRS:
        t[f"rec_{name}"] = score(pb, tot, idx, rec)
    return t, summ, calls


def units_from_specimens(t, thr, cols):
    ok = t[t.n_T >= thr]
    v = ok.groupby(["person", "cls"])[cols].mean()
    v["n_specimens"] = ok.groupby(["person", "cls"]).size()
    v["n_T"] = ok.groupby(["person", "cls"]).n_T.sum()
    return v.reset_index()


# ================================================================ part 2: epithelial cells
def read_epi_cells(data_dir, out_dir, tag, test):
    f_npz, f_obs = out_dir / f"h3_epi_cells{tag}.npz", out_dir / f"h3_epi_cells{tag}.tsv.gz"
    if f_npz.exists() and f_obs.exists():
        return pd.read_csv(f_obs, sep="\t"), sp.load_npz(f_npz).tocsr()
    obs_all, mats = [], []
    for obj, fname in EPI_FILES.items():
        with h5py.File(data_dir / fname, "r") as h:
            o = pd.DataFrame({"specimen": cat(h, "obs/HTAN Specimen ID"), "Cell_Type": cat(h, "obs/Cell_Type")})
            idx = gene_index(cat(h, "raw/var/feature_name"))
            g = h["raw/X"]
            indptr = g["indptr"][:]
            ncol = int(g.attrs["shape"][1])
            present = [(j, idx[x]) for j, x in enumerate(EPI_GENES) if x in idx]
            jj, cols = np.array([p[0] for p in present]), np.array([p[1] for p in present])
            print(obj, "genes missing:", [x for x in EPI_GENES if x not in idx], flush=True)
            n = len(indptr) - 1 if not test else min(len(indptr) - 1, 6000)
            out = np.zeros((n, len(EPI_GENES)), np.float32)
            tot = np.zeros(n)
            step = 5000
            for s0 in range(0, n, step):
                s1 = min(n, s0 + step)
                a, b = indptr[s0], indptr[s1]
                M = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[s0:s1 + 1] - a), shape=(s1 - s0, ncol))
                tot[s0:s1] = np.asarray(M.sum(1)).ravel()
                out[s0:s1][:, jj] = M[:, cols].toarray()
        o = o.iloc[:n].assign(object=obj, tot=tot)
        obs_all.append(o)
        mats.append(sp.csr_matrix(out))
    obs, C = pd.concat(obs_all, ignore_index=True), sp.vstack(mats).tocsr()
    assert np.allclose(C.data[:5000], np.round(C.data[:5000]))
    sp.save_npz(f_npz, C)
    obs.to_csv(f_obs, sep="\t", index=False)
    return obs, C


def ambient(eobs, C, nobs, NX, nidx, core_dir):
    """Per epithelial specimen: observed cytotoxic UMIs vs expectations from non-epithelial cells."""
    gi = {g: i for i, g in enumerate(EPI_GENES)}
    cy = np.asarray(C[:, [gi[g] for g in CYTO6]].sum(1)).ravel()
    pt = np.asarray(C[:, [gi[g] for g in PANT]].sum(1)).ravel()
    sm = np.asarray(C[:, [gi[g] for g in SOUP_M]].sum(1)).ravel()
    e = eobs.assign(cy=cy, pt=pt, sm=sm)
    e["Tlike"] = (e.cy >= 1) & (e.pt >= 1)

    # non-epithelial side per specimen and per class (pooled fallback)
    def nsum(genes, mask):
        cols = [nidx[g] for g in genes if g in nidx]
        return pd.Series(np.asarray(NX[mask][:, cols].sum(1)).ravel(), index=nobs.index[mask])
    isT = (nobs.Cell_Type == "T").to_numpy()
    allm = np.ones(len(nobs), bool)
    ns = pd.DataFrame({"spec": nobs["HTAN Specimen ID"], "cls": nobs.cls, "isT": isT})
    ns["cyT"] = nsum(CYTO6, allm).where(isT, 0)
    ns["ptT"] = nsum(PANT, allm).where(isT, 0)
    ns["cyA"] = nsum(CYTO6, allm)
    ns["smA"] = nsum(SOUP_M, allm)
    per = ns.groupby("spec").agg(n_T=("isT", "sum"), n_nonepi=("isT", "size"), cyT=("cyT", "sum"),
                                 ptT=("ptT", "sum"), cyA=("cyA", "sum"), smA=("smA", "sum"))
    cl = ns.groupby("cls")[["cyT", "ptT", "cyA", "smA"]].sum()
    R_T_cls, R_M_cls = cl.cyT / cl.ptT, cl.cyA / cl.smA
    print("class-pooled cyto/panT in T/NK:", R_T_cls.round(3).to_dict(), "cyto/soupM:", R_M_cls.round(4).to_dict(),
          flush=True)

    ps = pd.read_csv(core_dir / "pooled_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    ps = ps[(ps.n_cells >= MIN_EPI) & ps.route.isin(["normal", *ROUTES])]
    rows = []
    for spec, s in e[e.specimen.isin(ps.index)].groupby("specimen"):
        route, unit = ps.loc[spec, "route"], ps.loc[spec, "unit"]
        T = s.tot.sum()
        O, PT, SM = s.cy.sum(), s.pt.sum(), s.sm.sum()
        r = dict(specimen=spec, unit=unit, route=route, object=s.object.iloc[0], n_cells=len(s), umi=T,
                 cyto_umi=O, panT_umi=PT, soupM_umi=SM)
        q = per.loc[spec] if spec in per.index else None
        rT_own = q.cyT / q.ptT if q is not None and q.n_T >= MIN_T and q.ptT > 0 else np.nan
        rM_own = q.cyA / q.smA if q is not None and q.n_nonepi >= MIN_NONEPI and q.smA > 0 else np.nan
        r.update(n_T=q.n_T if q is not None else 0, n_nonepi=q.n_nonepi if q is not None else 0,
                 ratio_T_own=rT_own, ratio_M_own=rM_own)
        for k, ratio, anchor in [("T_own", rT_own, PT), ("T_fb", rT_own if np.isfinite(rT_own) else R_T_cls[route], PT),
                                 ("M_own", rM_own, SM), ("M_fb", rM_own if np.isfinite(rM_own) else R_M_cls[route], SM)]:
            E = anchor * ratio
            r[f"exp_{k}_per10k"] = 1e4 * E / T
            r[f"resid_{k}"] = np.log2((O + 1) / (E + 1)) if np.isfinite(E) else np.nan
        r["obs_per10k"] = 1e4 * O / T
        r["panT_per10k"] = 1e4 * PT / T
        r["soupM_per10k"] = 1e4 * SM / T
        r["nonepi_per_epi"] = (q.n_nonepi / len(s)) if q is not None else 0.0
        r["T_per_epi"] = (q.n_T / len(s)) if q is not None else 0.0
        # concentration / doublet checks (Poisson with the specimen's own rates)
        lam_c, lam_t = s.tot * O / T, s.tot * PT / T
        r["n_cells_cyto2"] = int((s.cy >= 2).sum())
        r["exp_cells_cyto2"] = float(poisson.sf(1, lam_c).sum())
        r["n_Tlike"] = int(s.Tlike.sum())
        r["exp_Tlike"] = float(((1 - np.exp(-lam_c)) * (1 - np.exp(-lam_t))).sum())
        r["frac_Tlike"] = s.Tlike.mean()
        r["share_cyto_in_Tlike"] = s.loc[s.Tlike, "cy"].sum() / O if O > 0 else np.nan
        k1 = max(1, int(np.ceil(0.01 * len(s))))
        r["share_cyto_top1pct"] = np.sort(s.cy.to_numpy())[::-1][:k1].sum() / O if O > 0 else np.nan
        noT = s[s.pt == 0]
        r["obs_per10k_noTread"] = 1e4 * noT.cy.sum() / noT.tot.sum()
        r["frac_cells_with_Tread"] = (s.pt >= 1).mean()
        rows.append(r)
    a = pd.DataFrame(rows)
    a["OE_cells_cyto2"] = (a.n_cells_cyto2 + 0.5) / (a.exp_cells_cyto2 + 0.5)
    a["OE_Tlike"] = (a.n_Tlike + 0.5) / (a.exp_Tlike + 0.5)
    for c in ["obs_per10k", "exp_T_fb_per10k", "exp_M_fb_per10k", "panT_per10k", "soupM_per10k", "obs_per10k_noTread"]:
        a[f"log2_{c}"] = np.log2(a[c] + 0.01)
    return a, e, R_T_cls, R_M_cls


AMB_MEASURES = ["log2_obs_per10k", "log2_exp_T_fb_per10k", "resid_T_fb", "resid_T_own", "log2_exp_M_fb_per10k",
                "resid_M_fb", "resid_M_own", "log2_panT_per10k", "log2_soupM_per10k", "log2_obs_per10k_noTread",
                "share_cyto_in_Tlike", "share_cyto_top1pct", "OE_Tlike", "OE_cells_cyto2", "frac_cells_with_Tread"]


def ambient_correlations(a):
    rows = []
    for x, y, sub in [("exp_T_own_per10k", "obs_per10k", "own T/NK >= 10"),
                      ("exp_M_own_per10k", "obs_per10k", "own non-epithelial >= 20"),
                      ("exp_T_fb_per10k", "obs_per10k", "all (class fallback)"),
                      ("panT_per10k", "obs_per10k", "all"),
                      ("soupM_per10k", "obs_per10k", "all"),
                      ("T_per_epi", "obs_per10k", "specimens in non-epithelial object")]:
        d = a[[x, y, "route"]].dropna()
        if sub.startswith("specimens"):
            d = d[a.loc[d.index, "n_nonepi"] > 0]
        for route in ["all", "normal", *ROUTES]:
            q = d if route == "all" else d[d.route == route]
            rho, p = spearmanr(q[x], q[y]) if len(q) > 3 else (np.nan, np.nan)
            rows.append(dict(x=x, y=y, subset=sub, route=route, n=len(q), spearman=rho, p=p,
                             median_obs_over_exp=np.median((q[y] + 1e-3) / (q[x] + 1e-3)) if x.startswith("exp") else np.nan))
    return pd.DataFrame(rows)


def new_vs_other(e, C, core_dir, n_perm, rng, cols, label):
    """In each polyp specimen: new cells vs other epithelial cells, within-specimen label permutation."""
    ps = pd.read_csv(core_dir / "pooled_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    rows = []
    for spec, s in e.groupby("specimen"):
        if spec not in ps.index or ps.loc[spec, "route"] not in ROUTES or ps.loc[spec, "n_cells"] < MIN_EPI:
            continue
        route = ps.loc[spec, "route"]
        lab = (s.Cell_Type == NEW[route]).to_numpy()
        if lab.sum() < MIN_NEW or (~lab).sum() < MIN_OTHER:
            continue
        M = C[s.index.to_numpy()][:, cols].toarray() if sp.issparse(C) else C[s.index.to_numpy()][:, cols]
        o_lr, p_lr, o_md, p_md = perm_two_groups(M, s.tot.to_numpy(), lab, n_perm, rng)
        for j in range(M.shape[1]):
            rows.append(dict(specimen=spec, unit=ps.loc[spec, "unit"], route=route, feature=label[j],
                             n_new=int(lab.sum()), n_other=int((~lab).sum()),
                             median_umi_new=float(np.median(s.tot[lab])), median_umi_other=float(np.median(s.tot[~lab])),
                             umi_feature_new=float(M[lab, j].sum()), umi_feature_other=float(M[~lab, j].sum()),
                             log2cpm_new_minus_other=o_lr[j], p_perm_log2cpm=p_lr[j],
                             percell_new_minus_other=o_md[j], p_perm_percell=p_md[j]))
    return pd.DataFrame(rows)


def summarise_new_vs_other(t):
    rows = []
    for (f, route), g in t.groupby(["feature", "route"]):
        per = g.groupby("unit")[["log2cpm_new_minus_other", "percell_new_minus_other"]].mean()
        r = dict(feature=f, route=route, n_specimens=len(g), n_people=len(per),
                 specimens_new_higher=int((g.log2cpm_new_minus_other > 0).sum()),
                 specimens_perm_p05_new_higher=int(((g.p_perm_log2cpm < 0.05) & (g.log2cpm_new_minus_other > 0)).sum()),
                 specimens_perm_p05_new_lower=int(((g.p_perm_log2cpm < 0.05) & (g.log2cpm_new_minus_other < 0)).sum()),
                 median_log2cpm_diff_people=per.log2cpm_new_minus_other.median(),
                 people_new_higher=int((per.log2cpm_new_minus_other > 0).sum()),
                 median_percell_diff_people=per.percell_new_minus_other.median(),
                 people_new_higher_percell=int((per.percell_new_minus_other > 0).sum()))
        x = per.log2cpm_new_minus_other.to_numpy()
        r["p_signedrank_people"] = wilcoxon(x).pvalue if len(x) >= 3 and np.any(x != 0) else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


# ================================================================ part 3: ligand-receptor
def ligand_specimens(e, C, core_dir):
    gi = {g: i for i, g in enumerate(EPI_GENES)}
    ps = pd.read_csv(core_dir / "pooled_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
    ps = ps[(ps.n_cells >= MIN_EPI) & ps.route.isin(["normal", *ROUTES])]
    rows = []
    for spec, s in e[e.specimen.isin(ps.index)].groupby("specimen"):
        route = ps.loc[spec, "route"]
        sel = s if route == "normal" else s[s.Cell_Type == NEW[route]]
        if route != "normal" and len(sel) < MIN_NEW:
            continue
        pb = np.asarray(C[sel.index.to_numpy()].sum(0)).ravel()[None, :]
        tot = np.array([sel.tot.sum()])
        r = dict(specimen=spec, unit=ps.loc[spec, "unit"], person=ps.loc[spec, "unit"].split("|")[1],
                 cls=route, sender="healthy epithelium" if route == "normal" else NEW[route], n_cells=len(sel))
        for name, lig, _ in LR_PAIRS:
            r[f"lig_{name}"] = score(pb, tot, gi, lig)[0]
        rows.append(r)
    return pd.DataFrame(rows)


def receptor_specificity(nobs, NX, nidx, n_perm, rng):
    rows = []
    for spec, s in nobs.groupby("HTAN Specimen ID"):
        lab = (s.Cell_Type == "T").to_numpy()
        if lab.sum() < MIN_T or (~lab).sum() < MIN_T:
            continue
        M = NX[s.index.to_numpy()]
        tot = np.asarray(M.sum(1)).ravel()
        cols, names = [], []
        for name, _, rec in LR_PAIRS:
            c = [nidx[g] for g in rec if g in nidx]
            if c:
                cols.append(np.asarray(M[:, c].sum(1)).ravel())
                names.append(name)
        o_lr, p_lr, _, _ = perm_two_groups(np.column_stack(cols), tot, lab, n_perm, rng)
        rows += [dict(specimen=spec, cls=s.cls.iloc[0], pair=n, n_T=int(lab.sum()), n_other=int((~lab).sum()),
                      log2cpm_T_minus_other=o_lr[j], p_perm=p_lr[j]) for j, n in enumerate(names)]
    t = pd.DataFrame(rows)
    return t.groupby("pair").agg(n_specimens=("p_perm", "size"),
                                 median_log2cpm_T_minus_other=("log2cpm_T_minus_other", "median"),
                                 specimens_T_enriched_p05=("p_perm", lambda p: int(((p < 0.05) & (t.loc[p.index, "log2cpm_T_minus_other"] > 0)).sum()))
                                 ).reset_index()


def lr_tables(lig, tnk, nobs, NX, nidx, lig_spec, out_dir, tag):
    rows, persons = [], []
    lu = lig.groupby(["unit", "person", "cls"])[[c for c in lig.columns if c.startswith("lig_")]].mean().reset_index()
    lu["n_specimens"] = lig.groupby(["unit", "person", "cls"]).size().to_numpy()
    lu = lu.rename(columns={"person": "donor"}).rename(columns={"unit": "person"})
    ru = units_from_specimens(tnk, MIN_T, [c for c in tnk.columns if c.startswith("rec_")])
    for name, lig_g, rec_g in LR_PAIRS:
        dl = pair_long(lu, f"lig_{name}")
        dl["donor"] = dl.donor_id.str.split("|").str[1]
        dr = pair_long(ru, f"rec_{name}")
        rl, rr = test_deltas(dl, name), test_deltas(dr, name)
        spec = lig_spec[lig_spec.feature == name] if len(lig_spec) else pd.DataFrame()
        for route in ROUTES:
            a, b = dl[dl.route == route], dr[dr.route == route]
            j = a.merge(b, left_on=["donor", "route"], right_on=["donor_id", "route"], suffixes=("_L", "_R"))
            j["sum_delta"] = j.delta_L + j.delta_R
            persons.append(j.assign(pair=name))
            s_ = spec[spec.route == route] if len(spec) else spec
            rows.append(dict(
                pair=name, route=route, ligand=",".join(lig_g), receptor=",".join(rec_g),
                receptor_genes_missing=",".join(g for g in rec_g if g not in nidx),
                n_lig=rl[f"n_{route}"], median_dlig=rl[f"median_delta_{route}"], up_lig=rl[f"up_{route}"],
                p_lig=rl[f"p_{route}"], p_lig_route_diff=rl["p_serr_vs_conv_delta"],
                n_rec=rr[f"n_{route}"], median_drec=rr[f"median_delta_{route}"], up_rec=rr[f"up_{route}"],
                p_rec=rr[f"p_{route}"], p_rec_route_diff=rr["p_serr_vs_conv_delta"],
                n_both=len(j), up_both=int(((j.delta_L > 0) & (j.delta_R > 0)).sum()),
                median_sum_delta=j.sum_delta.median() if len(j) else np.nan,
                spec_new_vs_other_n=len(s_),
                spec_new_vs_other_higher_p05=int(((s_.p_perm_log2cpm < 0.05) & (s_.log2cpm_new_minus_other > 0)).sum()) if len(s_) else 0,
                spec_new_vs_other_lower_p05=int(((s_.p_perm_log2cpm < 0.05) & (s_.log2cpm_new_minus_other < 0)).sum()) if len(s_) else 0,
                median_new_vs_other=s_.log2cpm_new_minus_other.median() if len(s_) else np.nan))
    t = pd.DataFrame(rows)
    for c in ["p_lig", "p_rec"]:
        m = t[c].notna()
        t[c.replace("p_", "padj_")] = np.nan
        t.loc[m, c.replace("p_", "padj_")] = multipletests(t.loc[m, c], method="fdr_bh")[1]

    def status(r):
        lm = r.padj_lig < 0.05 if np.isfinite(r.padj_lig) else False
        rm = r.p_rec < 0.05 if np.isfinite(r.p_rec) else False
        ls, rs = np.sign(r.median_dlig), np.sign(r.median_drec)
        if lm and rm:
            return "both up" if ls > 0 and rs > 0 else "both down" if ls < 0 and rs < 0 else "opposite"
        if lm:
            return "ligand " + ("up" if ls > 0 else "down") + " only"
        if rm:
            return "receptor " + ("up" if rs > 0 else "down") + " only"
        return "neither"
    t["status"] = t.apply(status, axis=1)
    rs = receptor_specificity(nobs, NX, nidx, N_PERM if not tag else 200, np.random.default_rng(1))
    t = t.merge(rs, on="pair", how="left")
    return t, pd.concat(persons, ignore_index=True)


# ================================================================ part 4: Visium
VIS_SETS = {"cyto6": CYTO6, "cyto_all": PROG_T["cytotoxic"], "Tcell": PANT[:-1], "CD8": ["CD8A", "CD8B"],
            "PTPRC": ["PTPRC"]}


def visium(st_dir, test, n_perm, rng):
    import anndata as ad
    caps = []
    for p in sorted(st_dir.glob("*HTA11*_master.h5ad")):
        b = ad.read_h5ad(p, backed="r")
        if str(b.obs["Tumor Type"].iloc[0]) in ("TA/TVA", "SSL/HP") and \
                (b.obs.pathology_annotation.astype(str) == "normal_mucosa").any():
            caps.append(p)
        b.file.close()
    if test:
        caps = [c for c in caps if c.name.startswith("8270_2")]
    rows = []
    for p in caps:
        a = ad.read_h5ad(p)
        a = a[a.obs.in_tissue.astype(int) == 1].copy()
        a.var_names_make_unique()
        route = {"TA/TVA": "conventional", "SSL/HP": "serrated"}[str(a.obs["Tumor Type"].iloc[0])]
        X = sp.csr_matrix(a.X)
        ann = a.obs.pathology_annotation.astype(str).to_numpy()
        keep = np.isin(ann, ["adenoma", "normal_mucosa"])
        X, lab = X[keep], ann[keep] == "adenoma"
        tot = np.asarray(X.sum(1)).ravel()
        cols, names = [], []
        for k, genes in VIS_SETS.items():
            c = [a.var_names.get_loc(g) for g in genes if g in a.var_names]
            cols.append(np.asarray(X[:, c].sum(1)).ravel())
            names.append(k)
        M = np.column_stack(cols)
        o_lr, p_lr, _, _ = perm_two_groups(M, tot, lab, n_perm, rng)
        r = dict(capture=p.name.replace("_master.h5ad", ""), route=route, n_polyp_spots=int(lab.sum()),
                 n_normal_spots=int((~lab).sum()), umi_polyp=int(tot[lab].sum()), umi_normal=int(tot[~lab].sum()))
        for j, k in enumerate(names):
            up, un = M[lab, j].sum(), M[~lab, j].sum()
            r[f"{k}_umi_polyp"], r[f"{k}_umi_normal"] = int(up), int(un)
            r[f"{k}_per10k_polyp"], r[f"{k}_per10k_normal"] = 1e4 * up / tot[lab].sum(), 1e4 * un / tot[~lab].sum()
            r[f"{k}_log2_polyp_over_normal"] = np.log2(((up + 0.5) / tot[lab].sum()) / ((un + 0.5) / tot[~lab].sum()))
            r[f"{k}_p_spot_perm"] = p_lr[j]
        # cytotoxic per T-cell / per immune UMI: are the immune cells there more cytotoxic?
        for base in ["Tcell", "PTPRC"]:
            i, b = names.index("cyto6"), names.index(base)
            r[f"cyto6_per_{base}_polyp"] = M[lab, i].sum() / max(M[lab, b].sum(), 1)
            r[f"cyto6_per_{base}_normal"] = M[~lab, i].sum() / max(M[~lab, b].sum(), 1)
        rows.append(r)
        print(r["capture"], route, {k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()
                                    if "log2" in k or "umi_" in k}, flush=True)
    return pd.DataFrame(rows)


# ================================================================ main
def main(data_dir, core_dir, st_dir, out_dir, test=False):
    data_dir, core_dir, st_dir, out_dir = map(Path, (data_dir, core_dir, st_dir, out_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    n_perm = 200 if test else N_PERM
    rng = np.random.default_rng(0)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 500)

    def save(df, name, idx=False):
        df.to_csv(out_dir / f"h3_{name}{tag}.tsv", sep="\t", index=idx)

    # ---------------- part 1
    nobs, NX, nidx = load_nonepi(data_dir / "vanderbilt_dis_val_non_epithelial.h5ad")
    print("non-epithelial genes missing:", [g for g in GENES_T + REC_GENES if g not in nidx], flush=True)
    tnk, summ, _ = tnk_specimens(nobs, NX, nidx)
    save(tnk, "tnk_specimens")
    save(summ.round(4), "tnk_call_fractions", idx=True)
    print("\n== T/NK marker calls, fraction of T/NK cells by class\n", summ.round(3), flush=True)
    main_m = [f"prog_{p}" for p in PROG_T] + [f"share_{s}" for s in SUBTYPES] + ["CD8_prog_cytotoxic"]
    tabs, dls = [], []
    for thr in (MIN_T, *SENS_T):
        v = units_from_specimens(tnk, thr, main_m)
        t, dl = paired_table(v, main_m, dict(min_T_cells=thr))
        tabs.append(t)
        dls.append(dl.assign(min_T_cells=thr))
        if thr == MIN_T:
            save(v, "tnk_units")
            ut = pd.DataFrame([unpaired(v, m) for m in main_m])
            ut = bh(ut, ["p_serr_vs_conv", "p_conventional_vs_normal", "p_serrated_vs_normal"])
            save(ut, "tnk_unpaired")
            gm = [f"gene_{g}" for g in GENES_T]
            vg = units_from_specimens(tnk, thr, gm)
            tg, dg = paired_table(vg, gm)
            save(tg, "tnk_genes_paired")
            save(dg, "tnk_genes_paired_deltas")
    tp = pd.concat(tabs)
    save(tp, "tnk_paired")
    save(pd.concat(dls), "tnk_paired_deltas")
    print("\n== T/NK paired (min T/NK cells per specimen 10 / 5 / 20)\n", tp.round(3).to_string(index=False), flush=True)
    print("\n== T/NK unpaired (min 10)\n", ut.round(3).to_string(index=False), flush=True)
    print("\n== T/NK genes paired (min 10)\n", tg.round(3).to_string(index=False), flush=True)

    # ---------------- part 2
    eobs, C = read_epi_cells(data_dir, out_dir, tag, test)
    print("epithelial cells read:", len(eobs), flush=True)
    a, e, R_T_cls, R_M_cls = ambient(eobs, C, nobs.reset_index(drop=True), NX, nidx, core_dir)
    save(a, "ambient_specimens")
    pd.DataFrame({"cyto_over_panT_in_TNK": R_T_cls, "cyto_over_soupM_in_nonepi": R_M_cls}).to_csv(
        out_dir / f"h3_ambient_class_ratios{tag}.tsv", sep="\t")
    au = a.groupby(["unit", "route"])[AMB_MEASURES].mean().reset_index().rename(columns={"unit": "person", "route": "cls"})
    at, adl = paired_table(au, AMB_MEASURES)
    save(at, "ambient_paired")
    save(adl, "ambient_paired_deltas")
    ac = ambient_correlations(a)
    save(ac, "ambient_correlations")
    print("\n== ambient specimens, medians by route\n",
          a.groupby("route")[["obs_per10k", "exp_T_fb_per10k", "exp_M_fb_per10k", "resid_T_fb", "resid_T_own",
                              "resid_M_fb", "resid_M_own", "share_cyto_in_Tlike", "OE_Tlike", "OE_cells_cyto2",
                              "share_cyto_top1pct"]].median().round(3).T, flush=True)
    print("\n== ambient paired\n", at.round(4).to_string(index=False), flush=True)
    print("\n== ambient correlations\n", ac.round(3).to_string(index=False), flush=True)

    gi = {g: i for i, g in enumerate(EPI_GENES)}
    Cd = C.tocsr()
    cyto_col = sp.csr_matrix(np.column_stack([np.asarray(Cd[:, [gi[g] for g in CYTO6]].sum(1)).ravel(),
                                              np.asarray(Cd[:, [gi[g] for g in PANT]].sum(1)).ravel()]))
    nv = new_vs_other(e.reset_index(drop=True), cyto_col, core_dir, n_perm, rng, [0, 1], ["cyto6", "panT"])
    save(nv, "new_vs_other_cyto")
    ns_ = summarise_new_vs_other(nv)
    save(ns_, "new_vs_other_cyto_summary")
    print("\n== new cells vs other epithelial cells of the same polyp (cytotoxic / T reads)\n",
          ns_.round(3).to_string(index=False), flush=True)

    # ---------------- part 3
    lig_cols = []
    for name, lig, _ in LR_PAIRS:
        lig_cols.append(np.asarray(Cd[:, [gi[g] for g in lig]].sum(1)).ravel())
    # specificity null uses the summed ligand UMIs of each pair
    lig_mat = sp.csr_matrix(np.column_stack(lig_cols))
    ls = new_vs_other(e.reset_index(drop=True), lig_mat, core_dir, n_perm, rng, list(range(len(LR_PAIRS))),
                      [n for n, _, _ in LR_PAIRS])
    save(ls, "lr_ligand_specificity")
    lig = ligand_specimens(e.reset_index(drop=True), Cd, core_dir)
    save(lig, "lr_ligand_specimens")
    lr, lp = lr_tables(lig, tnk, nobs.reset_index(drop=True), NX, nidx, ls, out_dir, tag)
    save(lr, "lr_pairs")
    save(lp, "lr_person")
    print("\n== ligand-receptor candidates\n", lr.round(3).to_string(index=False), flush=True)

    # ---------------- part 4
    vt = visium(st_dir, test, n_perm, rng)
    save(vt, "visium_sections")
    print("\n== Visium polyp vs normal spots\n", vt.round(3).T.to_string(), flush=True)


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--test"]
    main(*args[:4], test="--test" in sys.argv)
