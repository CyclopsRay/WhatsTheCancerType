"""Extra H2: dose-response check. Does the paired polyp-minus-own-normal change scale with how
advanced the polyp is (size, histology subtype, grade), within route?

Steps (OUT = /nfs-stor/yuqi.lei/HTA11/derived/extra_h2):
  portal  OUT            Slurm (loads the 388 MB HTAN portal JSON, ~4 GB RAM): dump the HTA11
                         biospecimen / demographics / diagnosis records to small TSVs.
  meta    OUT            login node, seconds: per-polyp metadata for the people in the pooled
                         paired fit, from h5ad obs + portal TSVs + Supplementary Table 4;
                         completeness table per variable and route.
  summaries OUT          login node, seconds: per-polyp paired summaries (polyp - own normal):
                         leave-that-person-out gene-set scores, Wnt / gastric programme scores,
                         new-cell share, number of DE-set genes beyond 2-fold.
  tests   OUT            login node, seconds: Spearman vs size, rank tests vs subtype, nuisance
                         checks (site, age, sex), person-level bootstrap CIs, BH correction.
  deseq   OUT NCPU [--test]  Slurm: paired PyDESeq2 interaction fits, TA vs TVA and HP vs SSL
                         (design ~ unit + group, group = normal / subtype A polyp / subtype B polyp;
                         the A-vs-B polyp contrast is the difference in polyp-minus-own-normal change).

Inputs: derived/core/pooled/meta_POOL_{conventional,serrated}.tsv (the exact specimens of the
pooled fit), derived/core/lopo/lopo_POOL_* (leave-one-person-out refits), derived/pseudobulk,
data/vanderbilt_cellxgene/*.h5ad (obs only, via h5py), data/htan_portal/processed_syn_data.json,
record/001_temporal_recording/sources/table4.xlsx.
"""
import json
import warnings
import sys
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROOT = Path("/nfs-stor/yuqi.lei/HTA11")
D = ROOT / "derived"
PB = D / "pseudobulk"
CORE = D / "core"
H5 = {"DIS": ROOT / "data/vanderbilt_cellxgene/vanderbilt_dis_epithelial.h5ad",
      "VAL": ROOT / "data/vanderbilt_cellxgene/vanderbilt_val_epithelial.h5ad"}
PORTAL = ROOT / "data/htan_portal/processed_syn_data.json"
TABLE4 = HERE.parent / "record/001_temporal_recording/sources/table4.xlsx"
ROUTES = ["conventional", "serrated"]
PROXIMAL = {"hepatic cecum", "ascending colon", "hepatic flexure of colon", "transverse colon"}
CATS = ["shared", "conventional-specific", "serrated-specific"]
# a-priori programmes (not taken from our DE fits)
WNT = ["AXIN2", "NKD1", "LGR5", "ASCL2", "APCDD1", "NOTUM", "SP5", "RNF43", "ZNRF3",
       "LEF1", "NKD2", "DKK1", "DKK4", "TCF7"]           # same list as extra_drivers_expanded.py (G1)
GASTRIC = ["MUC5AC", "TFF1", "TFF2", "ANXA10", "AQP5", "CLDN18", "CTSE", "MUC17"]  # visium_marker_calls + F4
NEWCELL = {"conventional": "ASC", "serrated": "SSC"}
SUBTYPE_PAIRS = {"conventional": ("TA", "TVA"), "serrated": ("HP", "SSL")}
N_BOOT = 2000


# ------------------------------------------------------------------ portal (Slurm)
BIOS_FIELDS = ["HTANParentID", "TumorTissueType", "HistologicMorphologyCode", "BiospecimenDimension1",
               "BiospecimenDimension2", "BiospecimenDimension3", "DimensionsUnit", "CollectionDaysfromIndex",
               "DegreeofDysplasia", "DysplasiaFraction", "PreinvasiveMorphology", "PercentTumorCells",
               "PercentTumorNuclei", "TumorInfiltratingLymphocytes", "AcquisitionMethodType",
               "PreservationMethod", "StorageMethod", "SpecimenLaterality", "BiospecimenType"]
DEMO_FIELDS = ["Gender", "Race", "Ethnicity", "YearOfBirth", "VitalStatus"]
DIAG_FIELDS = ["AgeatDiagnosis", "PrimaryDiagnosis", "SiteofResectionorBiopsy", "TissueorOrganofOrigin",
               "Morphology", "TumorGrade", "TumorLargestDimensionDiameter", "GreatestTumorDimension",
               "AJCCPathologicStage", "PrecancerousConditionType"]


def step_portal(out):
    d = json.load(open(PORTAL))
    for key, fields, name in [("biospecimenByBiospecimenID", BIOS_FIELDS, "biospecimen"),
                              ("demographicsByParticipantID", DEMO_FIELDS, "demographics"),
                              ("diagnosisByParticipantID", DIAG_FIELDS, "diagnosis")]:
        rows = []
        for k, r in d[key].items():
            if not str(k).startswith("HTA11_"):
                continue
            if isinstance(r, list):
                r = r[0] if r else {}
            rows.append({"id": k, **{f: r.get(f) for f in fields}})
        t = pd.DataFrame(rows).set_index("id").sort_index()
        t.to_csv(out / f"portal_hta11_{name}.tsv", sep="\t")
        print(name, len(t), flush=True)


# ------------------------------------------------------------------ meta (login)
def h5_obs(path, cols):
    import h5py
    with h5py.File(path, "r") as h:
        o = h["obs"]
        res = {}
        for c in cols:
            g = o[c]
            if isinstance(g, h5py.Group):
                cats = g["categories"][:].astype(str)
                codes = g["codes"][:]
                res[c] = np.where(codes >= 0, cats[np.maximum(codes, 0)], None)
            else:
                res[c] = g[:].astype(str)
    return pd.DataFrame(res)


def read_table4():
    from inspect_paper_supplements import xlsx_sheets
    sh = dict(xlsx_sheets(TABLE4))

    def frame(name):
        rows = [r["values"] for r in sh[name]]
        head = rows[0]
        return pd.DataFrame([{head[k]: v for k, v in r.items() if k in head} for r in rows[1:]])

    coh = frame("HTAN_Vanderbilt")
    sc = frame("scRNAseq_human_polyps")
    wes = frame("WES_human_polyps")
    return coh, sc, wes


def num(x):
    return pd.to_numeric(pd.Series(x), errors="coerce").to_numpy()


def paired_polyps():
    """Polyp specimens of the pooled paired fit with their unit (object|person) and route."""
    spec = pd.read_csv(CORE / "pooled/pooled_specimens.tsv", sep="\t", index_col=0)
    rows = []
    for r in ROUTES:
        m = pd.read_csv(CORE / f"pooled/meta_POOL_{r}.tsv", sep="\t", index_col=0)
        for s, row in m.iterrows():
            rows.append(dict(specimen=s, unit=row.donor, condition=row.condition, route_fit=r))
    m = pd.DataFrame(rows)
    m = m.join(spec[["object", "route", "Polyp_Type", "tissue", "n_cells"]], on="specimen")
    m["person"] = m.unit.str.split("|").str[1]
    return m


def step_meta(out):
    fit = paired_polyps()
    pol = fit[fit.condition == "polyp"].drop_duplicates("specimen").copy()
    nor = fit[fit.condition == "normal"].drop_duplicates("specimen")
    # h5ad obs
    obs = []
    for o, p in H5.items():
        t = h5_obs(p, ["HTAN Specimen ID", "donor_id", "development_stage", "sex", "tissue", "Polyp_Type",
                       "disease", "self_reported_ethnicity"]).drop_duplicates("HTAN Specimen ID")
        t["object"] = o
        obs.append(t)
    obs = pd.concat(obs).set_index("HTAN Specimen ID")
    obs["age_h5ad"] = num(obs.development_stage.str.extract(r"^(\d+)-year")[0])
    bios = pd.read_csv(out / "portal_hta11_biospecimen.tsv", sep="\t", index_col=0, dtype=str)
    demo = pd.read_csv(out / "portal_hta11_demographics.tsv", sep="\t", index_col=0, dtype=str)
    diag = pd.read_csv(out / "portal_hta11_diagnosis.tsv", sep="\t", index_col=0, dtype=str)
    coh, sc, wes = read_table4()
    coh = coh.drop_duplicates("HTAN_SPECID").set_index("HTAN_SPECID")
    scg = sc.assign(clonal=num(sc["Clonal SNVs (%)"]), vaf=num(sc["Median_VAF"])).groupby("HTAN_SPECID")[
        ["clonal", "vaf"]].mean()
    wes = wes.drop_duplicates("HTAN_SPECID").set_index("HTAN_SPECID")

    def add(df, ids, is_polyp):
        df = df.copy()
        b = bios.reindex(ids)
        df["portal_dim1_cm"] = num(b.BiospecimenDimension1.where(b.DimensionsUnit == "cm"))
        df["portal_morph"] = b.HistologicMorphologyCode.to_numpy()
        df["portal_tissue_type"] = b.TumorTissueType.to_numpy()
        df["portal_dysplasia"] = b.DegreeofDysplasia.to_numpy()
        df["portal_dysplasia_fraction"] = b.DysplasiaFraction.to_numpy()
        df["portal_preinvasive"] = b.PreinvasiveMorphology.to_numpy()
        days = num(b.CollectionDaysfromIndex)
        df["portal_age_collection"] = np.where(days > 0, days / 365.25, np.nan)
        o = obs.reindex(ids)
        df["age_h5ad"] = o.age_h5ad.to_numpy()
        df["sex"] = o.sex.to_numpy()
        df["h5ad_polyp_type"] = o.Polyp_Type.to_numpy()
        df["h5ad_disease"] = o.disease.to_numpy()
        c = coh.reindex(ids)
        df["t4_age"] = num(c.Age)
        df["t4_gender"] = c.Gender.to_numpy()
        df["t4_polyp_type"] = c["Polyp Type"].to_numpy()
        df["t4_segment"] = c.SEGMENT.to_numpy()
        df["t4_side"] = c.SIDE.to_numpy()
        df["t4_family_history"] = c.familyhistory.to_numpy()
        df["t4_race"] = c.RACE.to_numpy()
        if is_polyp:
            df["t4_sc_clonal_snv_pct"] = scg.reindex(ids).clonal.to_numpy()
            df["t4_sc_median_vaf"] = scg.reindex(ids).vaf.to_numpy()
            df["t4_wes_apc_count"] = num(wes.reindex(ids).APC_mut_count)
            df["t4_wes_tmb"] = num(wes.reindex(ids).TMB)
        return df

    pol = add(pol, pol.specimen.to_numpy(), True)
    p = demo.reindex(pol.person)
    pol["portal_gender"] = p.Gender.to_numpy()
    pol["portal_year_of_birth"] = num(p.YearOfBirth)
    g = diag.reindex(pol.person)
    for f in ["TumorGrade", "TumorLargestDimensionDiameter", "AgeatDiagnosis", "Morphology"]:
        pol[f"portal_diag_{f}"] = g[f].to_numpy()
    pol["subtype"] = pol.Polyp_Type.replace({"TV": "TVA"})
    pol["site2"] = np.where(pol.tissue.isin(PROXIMAL), "proximal", "distal")
    pol["size_cm"] = pol.portal_dim1_cm
    pol["age"] = pol.age_h5ad
    pol = pol.drop(columns=["condition"]).rename(columns={"route_fit": "route_check"})
    pol.to_csv(out / "h2_polyp_meta.tsv", sep="\t", index=False)
    # normals: what the portal dimension field holds there (is it lesion size or biopsy size?)
    nn = add(nor, nor.specimen.to_numpy(), False)
    nn.to_csv(out / "h2_normal_meta.tsv", sep="\t", index=False)

    # completeness per route (polyp specimens, and people)
    def filled(s):
        s = pd.Series(s)
        bad = s.isna() | s.astype(str).str.strip().isin(["", "None", "nan", "Not Reported", "Unknown",
                                                         "Not Applicable", ".", "0"])
        return ~bad

    vars_ = [("polyp size (portal BiospecimenDimension1, cm)", "size_cm"),
             ("dysplasia grade (portal DegreeofDysplasia)", "portal_dysplasia"),
             ("dysplasia fraction (portal)", "portal_dysplasia_fraction"),
             ("preinvasive morphology (portal)", "portal_preinvasive"),
             ("tumour grade (portal diagnosis)", "portal_diag_TumorGrade"),
             ("largest diameter (portal diagnosis)", "portal_diag_TumorLargestDimensionDiameter"),
             ("histology subtype (h5ad Polyp_Type)", "subtype"),
             ("histology code (portal ICD-O-3)", "portal_morph"),
             ("histology (Table 4 Polyp Type)", "t4_polyp_type"),
             ("site (h5ad tissue)", "tissue"),
             ("site (Table 4 SEGMENT)", "t4_segment"),
             ("age (h5ad development_stage)", "age_h5ad"),
             ("age (Table 4)", "t4_age"),
             ("age at collection (portal days from index)", "portal_age_collection"),
             ("sex (h5ad)", "sex"),
             ("family history (Table 4)", "t4_family_history"),
             ("scRNA clonal SNVs % (Table 4)", "t4_sc_clonal_snv_pct"),
             ("WES APC mutation count (Table 4)", "t4_wes_apc_count")]
    comp = []
    for label, col in vars_:
        for r in ROUTES:
            sub = pol[pol.route == r]
            f = filled(sub[col]).to_numpy()
            vals = sub.loc[f, col]
            if pd.api.types.is_numeric_dtype(vals) and len(vals):
                desc = f"median {vals.median():.2f} [{vals.min():.2f}-{vals.max():.2f}], {vals.nunique()} distinct"
            else:
                vc = vals.astype(str).value_counts()
                desc = ", ".join(f"{k} {v}" for k, v in vc.items())
            comp.append(dict(variable=label, column=col, route=r, n_polyps=len(sub), n_with_value=int(f.sum()),
                             n_people=sub.person.nunique(), n_people_with_value=sub.person[f].nunique(),
                             values=desc))
    comp = pd.DataFrame(comp)
    comp.to_csv(out / "h2_completeness.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 120)
    print(comp.to_string(index=False))
    # cross-checks
    print("\nsubtype (h5ad) x Table 4 Polyp Type:\n", pd.crosstab(pol.subtype, pol.t4_polyp_type.fillna("NA")))
    print("subtype x portal morph:\n", pd.crosstab(pol.subtype, pol.portal_morph.fillna("NA")))
    print("age h5ad vs Table 4 diff:", (pol.age_h5ad - pol.t4_age).describe().to_dict())
    print("age h5ad vs portal collection age diff:", (pol.age_h5ad - pol.portal_age_collection).describe().to_dict())
    print("sex vs Table 4 gender agree:", (pol.sex.str.lower() == pol.t4_gender.str.lower())[pol.t4_gender.notna()].mean())
    print("normal-specimen dim1 (cm):", nn.portal_dim1_cm.describe().to_dict())
    print("polyp dim1 by subtype:\n", pol.groupby("subtype").size_cm.describe())


# ------------------------------------------------------------------ summaries (login)
def lopo_sets():
    """Gene-set membership per dropped person from the leave-one-person-out refits."""
    from paired_analysis import route_compare
    from core_summary import lopo_tables, frame
    L = CORE / "lopo"
    genes = pd.read_csv(L / "lopo_POOL_genes.tsv", sep="\t")
    T = {r: lopo_tables(L, "POOL", r) for r in ROUTES}
    people = sorted((set(T["conventional"]["padj"].columns) | set(T["serrated"]["padj"].columns)) - {"FULL"})
    sets, hits = {}, {}
    for p in ["FULL"] + people:
        fc = frame(T["conventional"], p if p in T["conventional"]["padj"].columns else "FULL")
        fs = frame(T["serrated"], p if p in T["serrated"]["padj"].columns else "FULL")
        rc = route_compare(fc, fs, genes)
        sets[p] = {}
        for c in CATS:
            for d, sgn in [("up", 1), ("down", -1)]:
                col = "log2FoldChange_serr" if c == "serrated-specific" else "log2FoldChange_conv"
                sets[p][f"{c}_{d}"] = set(rc.index[(rc.category == c) & (np.sign(rc[col]) == sgn)])
        # route hits (with sign) for the 2-fold count
        hits[p] = {r: frame(T[r], p if p in T[r]["padj"].columns else "FULL") for r in ROUTES}
    return sets, hits, genes


def logcpm_pooled():
    import scipy.sparse as sp
    out, genes = [], None
    for o in ["DIS", "VAL"]:
        g = pd.read_csv(PB / f"{o}_genes.tsv", sep="\t")
        rows = pd.read_csv(PB / f"{o}_pb_specimen_rows.tsv", sep="\t")["specimen"]
        X = pd.DataFrame(sp.load_npz(PB / f"{o}_pb_specimen.npz").toarray(), index=rows, columns=g.gene_id)
        out.append(X)
        genes = g if genes is None else genes[genes.gene_id.isin(g.gene_id)]
    keep = genes.gene_id.to_numpy()
    X = pd.concat([x[keep] for x in out])
    return np.log2(X.div(X.sum(1), axis=0) * 1e6 + 1), genes


def step_summaries(out):
    pol = pd.read_csv(out / "h2_polyp_meta.tsv", sep="\t")
    fit = paired_polyps()
    lc, genes = logcpm_pooled()
    sym2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    comp = pd.concat([pd.read_csv(PB / f"{o}_composition.tsv", sep="\t", index_col=0) for o in ["DIS", "VAL"]])
    frac = comp.div(comp.sum(1), axis=0)
    sets, hits, _ = lopo_sets()
    prog = {"wnt": [sym2id[g] for g in WNT if g in sym2id.index],
            "gastric": [sym2id[g] for g in GASTRIC if g in sym2id.index]}
    rows = []
    for _, p in pol.iterrows():
        nl = fit[(fit.unit == p.unit) & (fit.condition == "normal")].specimen.unique()
        delta = lc.loc[p.specimen] - lc.loc[nl].mean()
        key = p.person if p.person in sets else "FULL"
        r = dict(specimen=p.specimen, person=p.person, route=p.route, n_normals=len(nl), lopo_key=key)
        for name, S in [("lopo", sets[key]), ("full", sets["FULL"])]:
            for c in ["shared_up", "conventional-specific_up", "serrated-specific_up", "shared_down"]:
                ids = [g for g in S[c] if g in delta.index]
                r[f"{name}_{c}"] = float(delta[ids].mean())
                r[f"n_{name}_{c}"] = len(ids)
        for k, ids in prog.items():
            r[f"prog_{k}"] = float(delta[ids].mean())
        r["n_prog_wnt"], r["n_prog_gastric"] = len(prog["wnt"]), len(prog["gastric"])
        for st in ["ASC", "SSC"]:
            r[f"{st}_polyp_pct"] = 100 * frac.loc[p.specimen, st]
            r[f"{st}_normal_pct"] = 100 * frac.loc[nl, st].mean()
            r[f"d_{st}_pp"] = r[f"{st}_polyp_pct"] - r[f"{st}_normal_pct"]
        r["d_newcell_pp"] = r[f"d_{NEWCELL[p.route]}_pp"]
        # number of the person's route DE hits (leave-that-person-out fit) beyond 2-fold, same sign
        h = hits[key][p.route]
        hs = h[(h.padj < 0.05) & (h.log2FoldChange.abs() > 1)]
        ids = hs.index.intersection(delta.index)
        same = np.sign(delta[ids]) == np.sign(hs.loc[ids, "log2FoldChange"])
        r["n_route_hits"] = len(ids)
        r["n_hits_2fold"] = int(((delta[ids].abs() > 1) & same).sum())
        r["frac_hits_2fold"] = r["n_hits_2fold"] / max(len(ids), 1)
        rows.append(r)
    S = pd.DataFrame(rows)
    S = S.merge(pol[["specimen", "subtype", "size_cm", "site2", "tissue", "age", "sex", "object", "n_cells"]],
                on="specimen")
    S.to_csv(out / "h2_summaries.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(S[["specimen", "route", "subtype", "size_cm", "lopo_shared_up", "lopo_conventional-specific_up",
             "lopo_serrated-specific_up", "prog_wnt", "prog_gastric", "d_newcell_pp", "n_hits_2fold"]]
          .round(2).to_string(index=False))
    # circularity check: lopo vs full-set score
    for c in ["shared_up", "conventional-specific_up", "serrated-specific_up"]:
        print(c, "lopo vs full score Spearman",
              round(pd.Series(S[f"lopo_{c}"]).corr(S[f"full_{c}"], method="spearman"), 3),
              "set size lopo median", S[f"n_lopo_{c}"].median())


# ------------------------------------------------------------------ tests (login)
SUMMARY_COLS = {"lopo_shared_up": "shared-up score", "lopo_conventional-specific_up": "conventional-only-up score",
                "lopo_serrated-specific_up": "serrated-only-up score", "prog_wnt": "Wnt programme",
                "prog_gastric": "gastric programme", "d_newcell_pp": "new-cell share (pp)",
                "n_hits_2fold": "DE genes beyond 2-fold"}


def cliff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.mean(np.sign(a[:, None] - b[None, :])))


def partial_spearman(x, y, z):
    """Pearson correlation of rank residuals (x, y on z); t-test with n - 3 df."""
    from scipy.stats import rankdata, t as tdist
    rx, ry, rz = (rankdata(np.asarray(v, float)) for v in (x, y, z))
    Z = np.column_stack([np.ones_like(rz), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    n = len(rx)
    tt = r * np.sqrt((n - 3) / max(1 - r * r, 1e-12))
    return r, float(2 * tdist.sf(abs(tt), n - 3))


def person_boot(df, stat, rng, n=N_BOOT):
    """Bootstrap over people (a person's polyps travel together)."""
    people = df.person.unique()
    idx = {p: np.where(df.person.to_numpy() == p)[0] for p in people}
    vals = []
    for _ in range(n):
        pick = rng.choice(people, len(people), replace=True)
        rows = np.concatenate([idx[p] for p in pick])
        try:
            v = stat(df.iloc[rows])
        except Exception:
            v = np.nan
        vals.append(v)
    v = np.array(vals, float)
    v = v[np.isfinite(v)]
    return (np.percentile(v, 2.5), np.percentile(v, 97.5)) if len(v) > 100 else (np.nan, np.nan)


def step_tests(out):
    from scipy.stats import spearmanr, mannwhitneyu, kruskal
    from statsmodels.stats.multitest import multipletests
    S = pd.read_csv(out / "h2_summaries.tsv", sep="\t")
    rng = np.random.default_rng(0)
    rows = []

    def sp_stat(x):
        return lambda d: spearmanr(d[x], d["_y"])[0]

    for r in ROUTES:
        R = S[S.route == r]
        a, b = SUBTYPE_PAIRS[r]
        for col, lab in SUMMARY_COLS.items():
            d = R[["person", col, "size_cm", "age", "subtype", "site2", "sex"]].rename(columns={col: "_y"})
            # size and age: Spearman
            for var, family in [("size_cm", "dose"), ("age", "nuisance")]:
                dd = d.dropna(subset=[var, "_y"])
                if len(dd) >= 4 and dd[var].nunique() > 1:
                    rho, p = spearmanr(dd[var], dd["_y"])
                    lo, hi = person_boot(dd, sp_stat(var), rng)
                else:
                    rho = p = lo = hi = np.nan
                rows.append(dict(route=r, summary=lab, column=col, variable=var, family=family, test="Spearman",
                                 n_polyps=len(dd), n_people=dd.person.nunique(), effect=rho, ci_lo=lo, ci_hi=hi,
                                 p=p, groups=""))
            # binary: subtype (dose), site and sex (nuisance)
            for var, (ga, gb), family in [("subtype", (a, b), "dose"), ("site2", ("distal", "proximal"), "nuisance"),
                                          ("sex", ("female", "male"), "nuisance")]:  # noqa
                dd = d.dropna(subset=[var, "_y"])
                xa, xb = dd.loc[dd[var] == ga, "_y"], dd.loc[dd[var] == gb, "_y"]
                if len(xa) >= 2 and len(xb) >= 2:
                    p = mannwhitneyu(xb, xa, alternative="two-sided").pvalue
                    eff = cliff(xb, xa)
                    lo, hi = person_boot(dd, lambda q, v=var, ga=ga, gb=gb: cliff(q.loc[q[v] == gb, "_y"],
                                                                                    q.loc[q[v] == ga, "_y"]), rng)
                    med = float(xb.median() - xa.median())
                else:
                    p = eff = lo = hi = med = np.nan
                rows.append(dict(route=r, summary=lab, column=col, variable=var, family=family,
                                 test=f"Mann-Whitney, Cliff delta ({gb} vs {ga})", n_polyps=len(dd),
                                 n_people=dd.person.nunique(), effect=eff, ci_lo=lo, ci_hi=hi, p=p,
                                 groups=f"{ga} {len(xa)} / {gb} {len(xb)}; median diff {med:+.3f}"))
    T = pd.DataFrame(rows)
    T["p_BH_family"] = np.nan
    for (r, fam), g in T.groupby(["route", "family"]):
        ok = g.p.notna()
        if ok.any():
            T.loc[g.index[ok], "p_BH_family"] = multipletests(g.p[ok], method="fdr_bh")[1]
    ok = T.p.notna()
    T.loc[ok, "p_BH_all"] = multipletests(T.p[ok], method="fdr_bh")[1]
    T.to_csv(out / "h2_tests.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260)
    pd.set_option("display.max_colwidth", 60)
    print(T.round(3).to_string(index=False))

    # sensitivity: one polyp per person (mean of a person's polyps within route)
    rows = []
    for r in ROUTES:
        R = S[S.route == r]
        a, b = SUBTYPE_PAIRS[r]
        num_cols = list(SUMMARY_COLS) + ["size_cm"]
        P = R.groupby("person").agg({**{c: "mean" for c in num_cols},
                                     "subtype": lambda x: "/".join(sorted(set(x)))}).reset_index()
        for col, lab in SUMMARY_COLS.items():
            dd = P.dropna(subset=["size_cm", col])
            rho, p = spearmanr(dd.size_cm, dd[col]) if len(dd) >= 4 else (np.nan, np.nan)
            single = P[P.subtype.isin([a, b])]
            xa, xb = single.loc[single.subtype == a, col], single.loc[single.subtype == b, col]
            pm = mannwhitneyu(xb, xa).pvalue if len(xa) >= 2 and len(xb) >= 2 else np.nan
            rows.append(dict(route=r, summary=lab, n_people_size=len(dd), size_rho=rho, size_p=p,
                             subtype_groups=f"{a} {len(xa)} / {b} {len(xb)} (mixed persons dropped)",
                             subtype_cliff=cliff(xb, xa) if len(xa) and len(xb) else np.nan, subtype_p=pm))
    P = pd.DataFrame(rows)
    P.to_csv(out / "h2_tests_person_level.tsv", sep="\t", index=False)
    print(P.round(3).to_string(index=False))

    # sensitivity scenarios for the two dose variables (polyp level)
    rows = []
    scen = {"all": lambda R: R,
            "without the 8.8 cm HP (HTA11_8920)": lambda R: R[~R.specimen.str.startswith("HTA11_8920_")],
            "lesional only (new-cell share up >= 5 pp)": lambda R: R[R.d_newcell_pp >= 5],
            "one polyp per person (largest kept)": lambda R: R.sort_values("size_cm", ascending=False)
            .drop_duplicates("person"),
            "TA only": lambda R: R[R.subtype == "TA"],
            "HP only": lambda R: R[R.subtype == "HP"],
            "SSL only": lambda R: R[R.subtype == "SSL"]}
    skip = {"conventional": {"without the 8.8 cm HP (HTA11_8920)", "HP only", "SSL only"},
            "serrated": {"TA only"}}
    for r in ROUTES:
        a, b = SUBTYPE_PAIRS[r]
        for sname, fn in scen.items():
            if sname in skip[r]:
                continue
            R = fn(S[S.route == r])
            for col, lab in SUMMARY_COLS.items():
                dd = R.dropna(subset=["size_cm", col])
                ok = len(dd) >= 4 and dd.size_cm.nunique() > 1
                rho, p = spearmanr(dd.size_cm, dd[col]) if ok else (np.nan, np.nan)
                # partial Spearman of size and the summary given the new-cell share (lesion-content proxy)
                if ok and col != "d_newcell_pp":
                    prho, pp = partial_spearman(dd.size_cm, dd[col], dd.d_newcell_pp)
                else:
                    prho = pp = np.nan
                xa, xb = R.loc[R.subtype == a, col], R.loc[R.subtype == b, col]
                pm = mannwhitneyu(xb, xa).pvalue if len(xa) >= 2 and len(xb) >= 2 else np.nan
                rows.append(dict(route=r, scenario=sname, summary=lab, n_size=len(dd), size_rho=rho, size_p=p,
                                 size_partial_rho_given_newcell=prho, size_partial_p=pp,
                                 subtype_groups=f"{a} {len(xa)} / {b} {len(xb)}",
                                 subtype_cliff=cliff(xb, xa) if len(xa) and len(xb) else np.nan, subtype_p=pm))
    Q = pd.DataFrame(rows)
    Q.to_csv(out / "h2_tests_sensitivity.tsv", sep="\t", index=False)
    print(Q.round(3).to_string(index=False))

    # size vs nuisance (is size confounded with subtype / site?)
    rows = []
    for r in ROUTES:
        R = S[S.route == r].dropna(subset=["size_cm"])
        a, b = SUBTYPE_PAIRS[r]
        for var, (ga, gb) in [("subtype", (a, b)), ("site2", ("distal", "proximal")), ("sex", ("female", "male"))]:
            xa, xb = R.loc[R[var] == ga, "size_cm"], R.loc[R[var] == gb, "size_cm"]
            p = mannwhitneyu(xb, xa).pvalue if len(xa) >= 2 and len(xb) >= 2 else np.nan
            rows.append(dict(route=r, variable=var, groups=f"{ga} {len(xa)} / {gb} {len(xb)}",
                             median_a=xa.median(), median_b=xb.median(), p=p))
        rho, p = spearmanr(R.size_cm, R.age)
        rows.append(dict(route=r, variable="age (Spearman)", groups=f"n {len(R)}", median_a=rho, median_b=np.nan, p=p))
        rho, p = spearmanr(R.size_cm, R.n_cells)
        rows.append(dict(route=r, variable="cells in polyp specimen (Spearman)", groups=f"n {len(R)}",
                         median_a=rho, median_b=np.nan, p=p))
    C = pd.DataFrame(rows)
    C.to_csv(out / "h2_size_confounds.tsv", sep="\t", index=False)
    print(C.round(3).to_string(index=False))
    deseq_overlap(out)


def deseq_overlap(out):
    """Are the subtype-difference genes the polyp change itself, more of it, or new genes?"""
    rc = pd.read_csv(CORE / "pooled/route_compare_POOL_all.tsv", sep="\t", index_col=0)
    rows, top = [], []
    for r in ROUTES:
        a, b = SUBTYPE_PAIRS[r]
        f = out / f"h2_deseq_{r}_{b}_vs_{a}.tsv"
        if not f.exists():
            continue
        x = pd.read_csv(f, sep="\t", index_col=0)
        hit = x[(x.padj < 0.05) & (x.log2FoldChange.abs() > 1)].copy()
        sfx = "conv" if r == "conventional" else "serr"
        j = hit.join(rc[[f"log2FoldChange_{sfx}", f"padj_{sfx}", "category"]])
        route_hit = (j[f"padj_{sfx}"] < 0.05) & (j[f"log2FoldChange_{sfx}"].abs() > 1)
        same = np.sign(j.log2FoldChange) == np.sign(j[f"log2FoldChange_{sfx}"])
        for d, m in [("up", j.log2FoldChange > 0), ("down", j.log2FoldChange < 0), ("all", j.log2FoldChange.notna())]:
            jj = j[m]
            rows.append(dict(route=r, contrast=f"{b} vs {a}", direction=d, n_hits=len(jj),
                             route_hit=int(route_hit[m].sum()),
                             route_hit_same_sign=int((route_hit & same)[m].sum()),
                             route_hit_opposite=int((route_hit & ~same)[m].sum()),
                             not_route_hit=int((~route_hit)[m].sum())))
        # across all genes: does the subtype difference follow the polyp change? (Spearman)
        from scipy.stats import spearmanr
        jj = x.join(rc[[f"log2FoldChange_{sfx}", f"padj_{sfx}"]], how="inner").dropna(
            subset=["log2FoldChange", f"log2FoldChange_{sfx}"])
        rh = (jj[f"padj_{sfx}"] < 0.05) & (jj[f"log2FoldChange_{sfx}"].abs() > 1)
        rho_all = spearmanr(jj.log2FoldChange, jj[f"log2FoldChange_{sfx}"])[0]
        rho_hits = spearmanr(jj.log2FoldChange[rh], jj[f"log2FoldChange_{sfx}"][rh])[0]
        rows.append(dict(route=r, contrast=f"{b} vs {a}", direction=f"Spearman with polyp-vs-normal log2FC: "
                         f"all genes {rho_all:.3f} (n {len(jj)}), route hits {rho_hits:.3f} (n {int(rh.sum())})"))
        for d in ["up", "down"]:
            h = j[j.log2FoldChange > 0] if d == "up" else j[j.log2FoldChange < 0]
            h = h.reindex(h.log2FoldChange.abs().sort_values(ascending=False).index).head(15)
            for g, q in h.iterrows():
                top.append(dict(route=r, contrast=f"{b} vs {a}", direction=d, gene=q.gene,
                                log2FC_subtype=q.log2FoldChange, padj=q.padj,
                                log2FC_polyp_vs_normal=q[f"log2FoldChange_{sfx}"], pooled_category=q.category))
    R = pd.DataFrame(rows)
    R.to_csv(out / "h2_deseq_overlap.tsv", sep="\t", index=False)
    pd.DataFrame(top).to_csv(out / "h2_deseq_top_genes.tsv", sep="\t", index=False)
    print(R.to_string(index=False))
    print(pd.DataFrame(top).round(2).to_string(index=False))


# ------------------------------------------------------------------ deseq (Slurm)
def step_deseq(out, n_cpus, test):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    from pydeseq2.default_inference import DefaultInference
    from core_de import load_specimen_level
    spec, genes, counts = load_specimen_level(["DIS", "VAL"])
    fit = paired_polyps()
    gname = genes.set_index("gene_id")["gene"]
    summ = []
    for r in (["serrated"] if test else ROUTES):
        a, b = SUBTYPE_PAIRS[r]
        f = fit[fit.route_fit == r].drop_duplicates("specimen")
        s = spec.loc[f.specimen]
        grp = np.where(s.route == "normal", "normal", s.Polyp_Type.replace({"TV": "TVA"}))
        meta = pd.DataFrame({"unit": s.unit.values, "group": grp}, index=s.index)
        people = {g: meta[meta.group == g].unit.nunique() for g in [a, b]}
        print(r, "people per subtype", people, "specimens", len(meta), flush=True)
        if min(people.values()) < 3:
            print("  fewer than 3 people in a subtype: descriptive only, no fit")
            summ.append(dict(route=r, contrast=f"{b} vs {a}", **{f"people_{k}": v for k, v in people.items()},
                             fitted=False))
            continue
        X = counts.loc[meta.index]
        keep = (X >= 10).sum(0) >= 3
        X = X.loc[:, keep].round().astype(int)
        if test:
            X = X.iloc[:, :2000]
        inf = DefaultInference(n_cpus=n_cpus)
        dds = DeseqDataSet(counts=X, metadata=meta, design="~unit + group", refit_cooks=True,
                           inference=inf, quiet=True)
        dds.deseq2()
        res = {}
        for lab, (x, y) in {f"{b}_vs_{a}": (b, a), f"{a}_vs_normal": (a, "normal"),
                            f"{b}_vs_normal": (b, "normal")}.items():
            ds = DeseqStats(dds, contrast=["group", x, y], inference=inf, quiet=True)
            ds.summary()
            res[lab] = ds.results_df
        main = res[f"{b}_vs_{a}"].join(gname)
        for lab in [f"{a}_vs_normal", f"{b}_vs_normal"]:
            main = main.join(res[lab][["log2FoldChange", "padj"]].add_suffix(f"_{lab}"))
        tag = "_test" if test else ""
        main.sort_values("pvalue").to_csv(out / f"h2_deseq_{r}_{b}_vs_{a}{tag}.tsv", sep="\t")
        hit = (main.padj < 0.05) & (main.log2FoldChange.abs() > 1)
        summ.append(dict(route=r, contrast=f"{b} vs {a}", **{f"people_{k}": v for k, v in people.items()},
                         specimens=len(meta), genes_tested=int(main.padj.notna().sum()),
                         padj05=int((main.padj < 0.05).sum()), hits_padj05_lfc1=int(hit.sum()),
                         hits_up=int((hit & (main.log2FoldChange > 0)).sum()),
                         hits_down=int((hit & (main.log2FoldChange < 0)).sum()), fitted=True))
        print(summ[-1], flush=True)
        print(main[hit].sort_values("log2FoldChange").gene.tolist()[:60], flush=True)
    pd.DataFrame(summ).to_csv(out / f"h2_deseq_summary{'_test' if test else ''}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    step, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    if step == "portal":
        step_portal(out)
    elif step == "meta":
        step_meta(out)
    elif step == "summaries":
        step_summaries(out)
    elif step == "tests":
        step_tests(out)
    elif step == "deseq":
        step_deseq(out, int(sys.argv[3]), "--test" in sys.argv)
    else:
        raise SystemExit(__doc__)
