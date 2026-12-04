"""Extra F4: change inside the ordinary cell types, and the published k = 30 NMF programmes.

Questions
  (a) Is the polyp-vs-own-healthy route signal only the new cells (ASC / SSC), or do the polyp's
      ordinary epithelial states (ABS, GOB, TAC, STM) change too?
  (b) Do the authors' k = 30 NMF gene programmes separate the two routes?

Model code is imported, not copied: run_deseq / route_compare / sig from paired_analysis.py
(design ~donor + condition, genes >= 10 counts in >= 3 pseudobulks, hit = padj < 0.05 and
|log2FC| > 1), load_specimen_level from core_de.py (pooled DIS + VAL, unit = object|donor, genes =
DIS ∩ VAL ids), read_obs / read_raw from build_pseudobulk.py.

Modes (OUT = /nfs-stor/yuqi.lei/HTA11/derived/extra_f4):
  cells   OUT            per-cell new-cell marker scores; trimmed specimen x state pseudobulks
                         (Slurm: reads raw/X of both epithelial objects with h5py)
  de      OUT N_CPUS V   pooled within-state paired fits; V = primary | trim   (Slurm)
  summary OUT            steps 1-4 tables (route overlap, decomposition, trimming, NMF)
Add --test to `de` to fit ABS conventional only.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, wilcoxon, mannwhitneyu
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paired_analysis import load, run_deseq, route_compare, sig, PADJ, LFC  # noqa: E402
from core_de import load_specimen_level  # noqa: E402

warnings.filterwarnings("ignore")
PB = Path("/nfs-stor/yuqi.lei/HTA11/derived/pseudobulk")
CORE = Path("/nfs-stor/yuqi.lei/HTA11/derived/core/pooled")
DATA = Path("/nfs-stor/yuqi.lei/HTA11/data/vanderbilt_cellxgene")
NMF = Path("/nfs-stor/yuqi.lei/HTA11/data/osf_hftq2/scRNA/VUMC_NMF/"
           "VUMC_NMF.gene_spectra_score.k_30.dt_0_1.txt")
ROUTES = ["conventional", "serrated"]
NEW = {"conventional": "ASC", "serrated": "SSC"}
STATES = ["ABS", "GOB", "TAC", "STM"]                       # ordinary states tested
ORDINARY = ["ABS", "GOB", "TAC", "STM", "CT", "EE", "TUF"]  # all ordinary states (decomposition)
ALL_STATES = ORDINARY + ["ASC", "SSC"]
MIN_STATE = 20        # cells per specimen x state pseudobulk
TRIMS = [0.10, 0.20]
N_MARKERS, N_TOP_NMF = 50, 50
TEXTBOOK = {"Wnt": ["APCDD1", "NKD1", "AXIN2", "LGR5", "ASCL2"],
            "gastric": ["TFF1", "TFF2", "MUC5AC", "CTSE", "ANXA10"]}
TEXTBOOK_ALL = TEXTBOOK["Wnt"] + TEXTBOOK["gastric"]
# Hand labels from each programme's top-10 genes (our reading, not the authors' names); E = epithelial.
NMF_LABEL = {
    "P1": ("colonocyte (PIGR, SATB2)", True), "P2": ("endothelial venule", False),
    "P3": ("B cell", False), "P4": ("fibroblast, TNC / MMP1", False),
    "P5": ("KRT7 / PSCA / AQP5", True), "P6": ("lipid macrophage", False), "P7": ("T cell", False),
    "P8": ("monocyte", False), "P9": ("CEACAM6 / CLDN4 / GDF15", True),
    "P10": ("BEST4 / CA7 (CT)", True), "P11": ("gastric (TFF1, REG4, CTSE)", True),
    "P12": ("MTRNR2L / CYP11A1", True), "P13": ("L-type EE (PYY, GCG)", True),
    "P14": ("C1Q macrophage", False), "P15": ("plasma cell", False), "P16": ("fibroblast", False),
    "P17": ("NF-kB inflammatory (IL1B)", False), "P18": ("goblet (TFF3, MUC2)", True),
    "P19": ("mast cell", False), "P20": ("dendritic cell", False),
    "P21": ("Wnt / stem (NOTUM, NKD1, APCDD1)", True), "P22": ("mature colonocyte (AQP8, CLCA4)", True),
    "P23": ("tuft (POU2F3)", True), "P24": ("fibroblast", False), "P25": ("pericyte", False),
    "P26": ("NK / cytotoxic", False), "P27": ("endothelial", False), "P28": ("T / NK", False),
    "P29": ("EC cell (TPH1, CHGA)", True), "P30": ("germinal-centre B", False)}


# ----------------------------------------------------------------------------- shared loading
def load_all():
    """Pooled specimen table, shared genes, specimen x state counts and composition."""
    spec, genes, _ = load_specimen_level(["DIS", "VAL"])
    keep = genes.gene_id.to_numpy()
    cs, comp = [], []
    for o in ["DIS", "VAL"]:
        _, _, c, _, counts_s = load(PB, o)
        cs.append(counts_s[keep])
        comp.append(c)
    cs = pd.concat(cs)
    comp = pd.concat(comp).reindex(columns=ALL_STATES).fillna(0)
    assert not spec.index.duplicated().any()
    return spec, genes, cs, comp


def state_specimens(spec, comp, state, route):
    """Specimens of route + normal with >= MIN_STATE cells of the state, units with both kinds."""
    n = comp.reindex(spec.index)[state].fillna(0)
    s = spec[(n >= MIN_STATE) & spec.route.isin(["normal", route])]
    both = s.groupby("unit")["route"].agg(lambda r: {"normal", route} <= set(r))
    return s[s.unit.isin(both[both].index)]


def marker_sets(spec, genes, cs):
    """Top N_MARKERS genes of each new state (route polyps, pooled) over the same ordinary state in
    healthy specimens (pooled). Textbook, MT-, RPL/RPS genes excluded."""
    sym = genes.set_index("gene_id")["gene"]
    bad = sym.isin(TEXTBOOK_ALL) | sym.str.startswith(("MT-", "RPL", "RPS"))
    out = []
    for route, new in NEW.items():
        pol = spec.index[spec.route == route]
        nv = cs.reindex([f"{i}|{new}" for i in pol]).dropna().sum(0)
        ncpm = nv / nv.sum() * 1e6
        for st in STATES:
            nor = spec.index[spec.route == "normal"]
            rv = cs.reindex([f"{i}|{st}" for i in nor]).dropna().sum(0)
            rcpm = rv / rv.sum() * 1e6
            lfc = np.log2((ncpm + 1) / (rcpm + 1))
            lfc[(ncpm < 20) | bad.reindex(lfc.index).fillna(True).to_numpy()] = -np.inf
            top = lfc.sort_values(ascending=False).index[:N_MARKERS]
            out += [dict(new=new, state=st, rank=k + 1, gene_id=g, gene=sym[g], log2_ratio=lfc[g],
                         cpm_new=ncpm[g], cpm_healthy_state=rcpm[g]) for k, g in enumerate(top)]
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------- mode: cells
def mode_cells(out):
    import h5py
    from build_pseudobulk import read_obs, read_raw, OBJECTS
    out = out / "cells"
    out.mkdir(parents=True, exist_ok=True)
    spec, genes, cs, comp = load_all()
    mk = marker_sets(spec, genes, cs)
    mk.to_csv(out / "marker_sets.tsv", sep="\t", index=False)
    rng = np.random.default_rng(0)
    leak = []
    for obj, fname in OBJECTS.items():
        with h5py.File(DATA / fname, "r") as h:
            obs = read_obs(h, ["HTAN Specimen ID", "donor_id", "Cell_Type"])
            gid = h["raw/var/_index"][:].astype(str)
            X = read_raw(h)
        obs = obs.rename(columns={"HTAN Specimen ID": "specimen", "Cell_Type": "state"})
        so = spec[spec.object == obj]
        obs["route"] = obs.specimen.map(so.route)
        lib = np.asarray(X.sum(1)).ravel()
        col = pd.Series(np.arange(len(gid)), index=gid)
        for new in ["ASC", "SSC"]:
            obs[f"score_{new}"] = np.nan
            for st in STATES:
                m = mk[(mk.new == new) & (mk.state == st)].gene_id
                Xm = X[:, col[m].to_numpy()].toarray()
                sc = np.log1p(Xm / lib[:, None] * 1e4).mean(1)
                sel = (obs.state == st).to_numpy()
                obs.loc[sel, f"score_{new}"] = sc[sel]
        obs["jitter"] = rng.random(len(obs)) * 1e-9
        obs[["specimen", "donor_id", "state", "route", "score_ASC", "score_SSC"]].to_csv(
            out / f"{obj}_scores.tsv.gz", sep="\t", index=False)

        # trimmed pseudobulk rows: specimen|state|NEW|q, polyps by their route's score, normals by both
        rows, labels = [], []
        o4 = obs[obs.state.isin(STATES) & obs.route.isin(["normal"] + ROUTES)]
        for (s_id, st), g in o4.groupby(["specimen", "state"]):
            route = g.route.iloc[0]
            news = ["ASC", "SSC"] if route == "normal" else [NEW[route]]
            for new in news:
                order = (g[f"score_{new}"] + g.jitter).sort_values().index.to_numpy()
                for q in TRIMS:
                    k = int(np.ceil(q * len(order)))
                    keep = order[:len(order) - k]
                    rows.append(np.asarray(X[keep].sum(0)).ravel())
                    labels.append(f"{s_id}|{st}|{new}|{int(q * 100)}")
        sp.save_npz(out / f"{obj}_pb_trim.npz", sp.csr_matrix(np.vstack(rows)))
        pd.DataFrame({"gene_id": gid}).to_csv(out / f"{obj}_pb_trim_genes.tsv", sep="\t", index=False)
        pd.Series(labels, name="row").to_csv(out / f"{obj}_pb_trim_rows.tsv", sep="\t", index=False)

        # descriptive leakage: share of a person's polyp state cells above the 95th percentile of
        # the same person's healthy cells of that state (5 % expected with no shift)
        for d, gd in o4.groupby("donor_id"):
            for route in ROUTES:
                new = NEW[route]
                for st in STATES:
                    hp = gd[(gd.route == "normal") & (gd.state == st)][f"score_{new}"]
                    pp = gd[(gd.route == route) & (gd.state == st)][f"score_{new}"]
                    if len(hp) >= MIN_STATE and len(pp) >= MIN_STATE:
                        thr = np.quantile(hp, 0.95)
                        leak.append(dict(object=obj, donor=d, route=route, state=st, new=new,
                                         n_polyp=len(pp), n_healthy=len(hp),
                                         frac_above_h95=float((pp > thr).mean()),
                                         median_polyp=float(pp.median()),
                                         median_healthy=float(hp.median())))
        print(obj, "cells", X.shape[0], "trim rows", len(labels), flush=True)
        del X
    pd.DataFrame(leak).to_csv(out / "leakage_per_person.tsv", sep="\t", index=False)


def load_trim(out, genes):
    keep = genes.gene_id.to_numpy()
    mats = []
    for obj in ["DIS", "VAL"]:
        m = sp.load_npz(out / "cells" / f"{obj}_pb_trim.npz").toarray()
        g = pd.read_csv(out / "cells" / f"{obj}_pb_trim_genes.tsv", sep="\t").gene_id
        r = pd.read_csv(out / "cells" / f"{obj}_pb_trim_rows.tsv", sep="\t")["row"]
        mats.append(pd.DataFrame(m, index=r, columns=g)[keep])
    return pd.concat(mats)


# ----------------------------------------------------------------------------- mode: de
def mode_de(out, n_cpus, variant, test):
    od = out / "de"
    od.mkdir(parents=True, exist_ok=True)
    spec, genes, cs, comp = load_all()
    gname = genes.set_index("gene_id")["gene"]
    trim = load_trim(out, genes) if variant == "trim" else None
    variants = (["primary"] if variant == "primary" else
                [f"{w}trim{int(q * 100)}" for w in ["polyp", "both"] for q in TRIMS])
    jobs = [("ABS", "conventional")] if test else [(s, r) for s in STATES for r in ROUTES]
    summary, res_all = [], {}
    for st, route in jobs:
        s = state_specimens(spec, comp, st, route)
        meta = pd.DataFrame({"donor": s.unit.values,
                             "condition": np.where(s.route == "normal", "normal", "polyp")},
                            index=s.index)
        for v in variants:
            if v == "primary":
                X = cs.loc[[f"{i}|{st}" for i in s.index]]
            else:
                q = v.split("trim")[1]
                X = pd.concat([trim.loc[[f"{i}|{st}|{NEW[route]}|{q}"]] if
                               (v.startswith("both") or r != "normal") else cs.loc[[f"{i}|{st}"]]
                               for i, r in zip(s.index, s.route)])
            X.index = s.index
            res = run_deseq(X, meta, n_cpus).join(gname)
            tag = "_test" if test else ""
            res.to_csv(od / f"de_{st}_{route}_{v}{tag}.tsv", sep="\t")
            meta.to_csv(od / f"meta_{st}_{route}.tsv", sep="\t")
            res_all[(st, route, v)] = res
            h = sig(res)
            summary.append(dict(state=st, route=route, variant=v, n_people=meta.donor.nunique(),
                                n_people_DIS=int(s[s.object == "DIS"].unit.nunique()),
                                n_people_VAL=int(s[s.object == "VAL"].unit.nunique()),
                                n_specimens=len(meta), genes_tested=int(res.padj.notna().sum()),
                                sig_up=int((res.loc[h].log2FoldChange > 0).sum()),
                                sig_down=int((res.loc[h].log2FoldChange < 0).sum())))
            print(summary[-1], flush=True)
    tag = "_test" if test else ""
    pd.DataFrame(summary).to_csv(od / f"de_summary_{variant}{tag}.tsv", sep="\t", index=False)
    if variant == "primary" and not test:
        for st in STATES:
            route_compare(res_all[(st, "conventional", "primary")],
                          res_all[(st, "serrated", "primary")], genes).to_csv(
                od / f"route_compare_{st}_primary.tsv", sep="\t")


# ----------------------------------------------------------------------------- mode: summary
def read_de(out, st, route, v="primary"):
    return pd.read_csv(out / "de" / f"de_{st}_{route}_{v}.tsv", sep="\t", index_col=0)


def is_hit(res, sign=None, loose=False):
    ok = (res.padj < PADJ) if loose else ((res.padj < PADJ) & (res.log2FoldChange.abs() > LFC))
    if sign is not None:
        ok &= np.sign(res.log2FoldChange) == sign
    return ok.fillna(False)


def step1(out, so, genes):
    rc = pd.read_csv(CORE / "route_compare_POOL_all.tsv", sep="\t", index_col=0)
    whole = {r: pd.read_csv(CORE / f"de_POOL_{r}_all.tsv", sep="\t", index_col=0) for r in ROUTES}
    de = {(st, r): read_de(out, st, r) for st in STATES for r in ROUTES}

    # (i) hits per state x route + whole-specimen reference
    ds = pd.read_csv(out / "de" / "de_summary_primary.tsv", sep="\t")
    ds.to_csv(so / "s1_hits.tsv", sep="\t", index=False)
    print("\n== S1 within-state hits (primary, >= %d cells)\n" % MIN_STATE, ds.to_string(index=False))

    # (ii) fold-change agreement with the whole-specimen fit
    cor = []
    for (st, r), res in de.items():
        w = whole[r]
        j = res[["log2FoldChange"]].join(w[["log2FoldChange", "padj"]], rsuffix="_whole",
                                         how="inner").dropna(subset=["log2FoldChange"])
        hw = j.index.intersection(sig(w))
        hs = sig(res)
        both = hs.intersection(j.index)
        cor.append(dict(state=st, route=r, genes_both=len(j),
                        spearman_all=spearmanr(j.log2FoldChange, j.log2FoldChange_whole)[0],
                        whole_hits_tested=len(hw),
                        spearman_whole_hits=spearmanr(j.loc[hw, "log2FoldChange"],
                                                      j.loc[hw, "log2FoldChange_whole"])[0],
                        whole_hits_same_sign=float((np.sign(j.loc[hw, "log2FoldChange"]) ==
                                                    np.sign(j.loc[hw, "log2FoldChange_whole"])).mean()),
                        state_hits=len(hs),
                        state_hits_also_whole_hit=int(len(both.intersection(sig(w)))),
                        state_hits_same_sign_whole=float((np.sign(j.loc[both, "log2FoldChange"]) ==
                                                          np.sign(j.loc[both, "log2FoldChange_whole"])).mean())
                        if len(both) else np.nan))
    cor = pd.DataFrame(cor)
    cor.to_csv(so / "s1_lfc_vs_whole.tsv", sep="\t", index=False)
    print("\n== S1 within-state vs whole-specimen log2FC\n", cor.round(3).to_string(index=False))

    # (iii) whole-specimen categories: are they hits inside ordinary states?
    rows, gene_rows = [], []
    cats = {"shared": ROUTES, "conventional-specific": ["conventional"], "serrated-specific": ["serrated"]}
    for cat, routes in cats.items():
        g = rc[rc.category == cat]
        for r in routes:
            col = "log2FoldChange_conv" if r == "conventional" else "log2FoldChange_serr"
            for direction, sgn in [("up", 1), ("down", -1)]:
                gg = g.index[np.sign(g[col]) == sgn]
                if len(gg) == 0:
                    continue
                strict = pd.DataFrame({st: is_hit(de[(st, r)], sgn).reindex(gg).fillna(False)
                                       for st in STATES})
                loose = pd.DataFrame({st: is_hit(de[(st, r)], sgn, loose=True).reindex(gg).fillna(False)
                                      for st in STATES})
                tested = pd.DataFrame({st: de[(st, r)].padj.reindex(gg).notna() for st in STATES})
                rows.append(dict(category=cat, route=r, direction=direction, n_genes=len(gg),
                                 tested_any_state=int(tested.any(axis=1).sum()),
                                 hit_any_state=int(strict.any(axis=1).sum()),
                                 frac_hit_any_state=float(strict.any(axis=1).mean()),
                                 padj05_same_sign_any_state=int(loose.any(axis=1).sum()),
                                 frac_padj05_any_state=float(loose.any(axis=1).mean()),
                                 **{f"hit_{st}": int(strict[st].sum()) for st in STATES}))
                for gid in gg:
                    gene_rows.append(dict(gene_id=gid, gene=rc.gene[gid], category=cat, route=r,
                                          direction=direction,
                                          whole_lfc=g.loc[gid, col],
                                          **{f"lfc_{st}": de[(st, r)].log2FoldChange.get(gid, np.nan)
                                             for st in STATES},
                                          **{f"padj_{st}": de[(st, r)].padj.get(gid, np.nan)
                                             for st in STATES},
                                          hit_any_state=bool(strict.loc[gid].any())))
    cat_t = pd.DataFrame(rows)
    cat_t.to_csv(so / "s1_category_inside_states.tsv", sep="\t", index=False)
    pd.DataFrame(gene_rows).to_csv(so / "s1_category_genes.tsv", sep="\t", index=False)
    print("\n== S1 whole-specimen categories that are hits inside ordinary states\n",
          cat_t.round(3).to_string(index=False))

    # (iv) route split inside each state
    rs = []
    for st in STATES:
        r2 = pd.read_csv(out / "de" / f"route_compare_{st}_primary.tsv", sep="\t", index_col=0)
        vc = r2.category.value_counts()
        wcat = rc.category.reindex(r2.index)
        rs.append(dict(state=st, **{c: int(vc.get(c, 0)) for c in
                                    ["shared", "conventional-specific", "serrated-specific",
                                     "one route, difference not significant", "opposite"]},
                       conv_specific_also_whole=int(((r2.category == "conventional-specific") &
                                                     (wcat == "conventional-specific")).sum()),
                       serr_specific_also_whole=int(((r2.category == "serrated-specific") &
                                                     (wcat == "serrated-specific")).sum())))
    rs = pd.DataFrame(rs)
    rs.to_csv(so / "s1_route_split_by_state.tsv", sep="\t", index=False)
    print("\n== S1 route split inside each ordinary state\n", rs.to_string(index=False))

    # (v) textbook genes
    sym2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    tb = []
    for grp, gl in TEXTBOOK.items():
        for gsym in gl:
            gid = sym2id.get(gsym)
            for r in ROUTES:
                row = dict(group=grp, gene=gsym, route=r,
                           whole_lfc=whole[r].log2FoldChange.get(gid, np.nan),
                           whole_padj=whole[r].padj.get(gid, np.nan),
                           whole_category=rc.category.get(gid, "not tested"))
                for st in STATES:
                    row[f"{st}_lfc"] = de[(st, r)].log2FoldChange.get(gid, np.nan)
                    row[f"{st}_padj"] = de[(st, r)].padj.get(gid, np.nan)
                tb.append(row)
    tb = pd.DataFrame(tb)
    tb.to_csv(so / "s1_textbook.tsv", sep="\t", index=False)
    print("\n== S1 textbook genes (log2FC / padj)\n", tb.round(3).to_string(index=False))
    return rc, whole


def textbook_levels(spec, genes, cs, so):
    """Pooled CPM of the textbook genes per state: route polyps vs healthy (descriptive)."""
    sym2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    ids = [sym2id[g] for g in TEXTBOOK_ALL if g in sym2id]
    rows = []
    for kind in ["normal"] + ROUTES:
        sids = spec.index[spec.route == kind]
        for st in ALL_STATES:
            v = cs.reindex([f"{i}|{st}" for i in sids]).dropna()
            if len(v) == 0:
                continue
            tot = v.sum(0)
            cpm = tot / tot.sum() * 1e6
            rows += [dict(kind=kind, state=st, gene=g, cpm=cpm[gid])
                     for g, gid in zip(TEXTBOOK_ALL, ids)]
    t = pd.DataFrame(rows).pivot_table(index=["gene"], columns=["kind", "state"], values="cpm")
    t.to_csv(so / "s1_textbook_cpm_by_state.tsv", sep="\t")
    return t


def decompose(spec, cs, route):
    """Split of the specimen pseudobulk CPM change, per unit (person), as the brief defines it.

    y = sum_s w_s e_s over the 9 states, w_s = UMI share of state s, e_s = state CPM (exact for
    the specimen CPM). With dw = w_P - w_H and de = e_P - e_H:
      y_P - y_H = sum dw e_H          composition: shares change, expression held at healthy
                + sum w_H de          expression: shares held at healthy, expression changes
                + sum dw de           interaction
    Headline share = Shapley: composition + interaction / 2 (= sum dw (e_P + e_H) / 2).
    Bounds: composition with expression held at healthy (sum dw e_H) or at polyp (sum dw e_P).
    ASC and SSC have no healthy counterpart: their whole contribution change
    w_P e_P - w_H e_H (arrival with their own profile; healthy lining holds < 1 % of them) is
    composition, so the three terms above run over the 7 ordinary states only. An ordinary state
    absent on one side (0 cells) takes the other side's profile (its weight there is 0). The
    composition term is also reported split into new states (ASC + SSC) and ordinary states."""
    meta = pd.read_csv(CORE / f"meta_POOL_{route}.tsv", sep="\t", index_col=0)
    io = [ALL_STATES.index(s) for s in ORDINARY]
    inew = [ALL_STATES.index(s) for s in ["ASC", "SSC"]]
    G = cs.shape[1]

    def mat(sids):
        C = np.zeros((len(ALL_STATES), G))
        for i in sids:
            for k, st in enumerate(ALL_STATES):
                key = f"{i}|{st}"
                if key in cs.index:
                    C[k] += cs.loc[key].to_numpy()
        return C

    def parts(C):
        Ns = C.sum(1)
        e = np.divide(C, Ns[:, None], out=np.zeros_like(C), where=Ns[:, None] > 0) * 1e6
        return dict(y=C.sum(0) / Ns.sum() * 1e6, e=e, w=Ns / Ns.sum(), Ns=Ns)

    keys = ["delta", "comp", "comp_new", "comp_ord", "expr", "inter"]
    res = {k: [] for k in keys + ["yH"]}
    units, info = [], []
    for u, g in meta.groupby("donor"):
        H = parts(mat(g.index[g.condition == "normal"]))
        acc = {k: [] for k in keys}
        for p in g.index[g.condition == "polyp"]:
            P = parts(mat([p]))
            # new states: their whole contribution change is composition (no healthy counterpart)
            comp_new = (P["w"][inew, None] * P["e"][inew] - H["w"][inew, None] * H["e"][inew]).sum(0)
            eP, eH = P["e"][io].copy(), H["e"][io].copy()
            aP, aH = P["Ns"][io] == 0, H["Ns"][io] == 0
            eP[aP], eH[aH] = eH[aP], eP[aH]
            dw = (P["w"][io] - H["w"][io])[:, None]
            de = eP - eH
            comp_ord = (dw * eH).sum(0)
            v = dict(delta=P["y"] - H["y"], comp=comp_new + comp_ord, comp_new=comp_new,
                     comp_ord=comp_ord, expr=(H["w"][io, None] * de).sum(0),
                     inter=(dw * de).sum(0))
            err = np.abs(v["delta"] - (v["comp"] + v["expr"] + v["inter"])).max()
            assert err < 1e-6 * max(1.0, np.abs(v["delta"]).max()), err
            for k in keys:
                acc[k].append(v[k])
            info.append(dict(unit=u, polyp=p, new_share_polyp=P["w"][inew].sum(),
                             new_share_healthy=H["w"][inew].sum()))
        for k in keys:
            res[k].append(np.mean(acc[k], axis=0))
        res["yH"].append(H["y"])
        units.append(u)
    return {k: pd.DataFrame(np.vstack(v), index=units, columns=cs.columns) for k, v in res.items()}, \
        pd.DataFrame(info)


def step2(spec, cs, rc, whole, so):
    gene_tabs, sums, people, infos = [], [], [], []
    for r in ROUTES:
        d, info = decompose(spec, cs, r)
        info["route"] = r
        infos.append(info)
        hits = sig(whole[r])
        lfc = whole[r].log2FoldChange
        m = {k: v.mean(0) for k, v in d.items()}
        D = m["delta"][hits]
        t = pd.DataFrame({"gene": whole[r].gene.reindex(hits), "whole_lfc": lfc.reindex(hits),
                          "category": rc.category.reindex(hits).fillna("not in route table"),
                          "mean_delta_cpm": D, "mean_healthy_cpm": m["yH"][hits],
                          "composition_share": (m["comp"][hits] + m["inter"][hits] / 2) / D,
                          "comp_expr_at_healthy": m["comp"][hits] / D,
                          "comp_expr_at_polyp": (m["comp"][hits] + m["inter"][hits]) / D,
                          "new_states_share": m["comp_new"][hits] / D,
                          "ordinary_mix_share": m["comp_ord"][hits] / D,
                          "expression_share": m["expr"][hits] / D,
                          "interaction_share": m["inter"][hits] / D})
        t["route"] = r
        t["direction"] = np.where(t.whole_lfc > 0, "up", "down")
        # the mean CPM change must agree in sign with the fit for the share to be read
        t["sign_ok"] = np.sign(t.mean_delta_cpm) == np.sign(t.whole_lfc)
        gene_tabs.append(t)
        for cat in ["all hits", "shared", "conventional-specific", "serrated-specific"]:
            for direction in ["up", "down", "both"]:
                tt = t[t.sign_ok]
                if cat != "all hits":
                    tt = tt[tt.category == cat]
                if direction != "both":
                    tt = tt[tt.direction == direction]
                if len(tt) < 3:
                    continue
                sums.append(dict(route=r, category=cat, direction=direction, n_genes=len(tt),
                                 median_composition_shapley=tt.composition_share.median(),
                                 median_comp_expr_at_healthy=tt.comp_expr_at_healthy.median(),
                                 median_comp_expr_at_polyp=tt.comp_expr_at_polyp.median(),
                                 median_new_states=tt.new_states_share.median(),
                                 median_ordinary_mix=tt.ordinary_mix_share.median(),
                                 median_expression=tt.expression_share.median(),
                                 median_interaction=tt.interaction_share.median(),
                                 frac_genes_composition_gt_half=float((tt.composition_share > 0.5).mean())))
        # person level: over the route's hit genes where the person's change has the fit's sign
        s = np.sign(lfc.reindex(hits))
        for u in d["delta"].index:
            dl = d["delta"].loc[u, hits]
            ok = np.sign(dl) == s
            comp = (d["comp"].loc[u, hits] + d["inter"].loc[u, hits] / 2)[ok] / dl[ok]
            people.append(dict(route=r, unit=u, n_hits_same_sign=int(ok.sum()),
                               frac_hits_same_sign=float(ok.mean()),
                               median_composition_share=float(comp.median()),
                               frac_genes_composition_gt_half=float((comp > 0.5).mean()),
                               new_share_polyp=float(info[info.unit == u].new_share_polyp.mean())))
    gt = pd.concat(gene_tabs)
    gt.to_csv(so / "s2_decomposition_genes.tsv", sep="\t")
    st = pd.DataFrame(sums)
    st.to_csv(so / "s2_decomposition_summary.tsv", sep="\t", index=False)
    pp = pd.DataFrame(people)
    pp.to_csv(so / "s2_decomposition_people.tsv", sep="\t", index=False)
    pd.concat(infos).to_csv(so / "s2_new_cell_share.tsv", sep="\t", index=False)
    print("\n== S2 decomposition, gene-level (mean over people), sign-consistent hits\n",
          st.round(3).to_string(index=False))
    print("\nhits whose mean CPM change disagrees in sign with the fit (excluded):",
          gt.groupby("route").sign_ok.apply(lambda x: int((~x).sum())).to_dict())
    print("new-state UMI share, median over polyps:",
          pd.concat(infos).groupby("route")[["new_share_polyp", "new_share_healthy"]].median().round(3)
          .to_dict())
    pq = pp.groupby("route")[["median_composition_share", "frac_genes_composition_gt_half",
                              "frac_hits_same_sign"]].describe().T
    print("\n== S2 per person (Shapley composition share over the person's sign-consistent hits)\n",
          pq.round(3).to_string())
    print("Spearman, person composition share vs new-state UMI share:",
          {r: round(spearmanr(g.median_composition_share, g.new_share_polyp)[0], 2)
           for r, g in pp.groupby("route")})
    tb = gt[gt.gene.isin(TEXTBOOK_ALL)][["route", "gene", "category", "whole_lfc", "mean_healthy_cpm",
                                         "mean_delta_cpm", "composition_share", "comp_expr_at_healthy",
                                         "comp_expr_at_polyp", "new_states_share", "expression_share"]]
    tb.to_csv(so / "s2_textbook.tsv", sep="\t")
    print("\n== S2 textbook genes\n", tb.round(3).to_string())
    return gt


def step3(out, so):
    ds = pd.read_csv(out / "de" / "de_summary_trim.tsv", sep="\t")
    rows = []
    for st in STATES:
        for r in ROUTES:
            p = read_de(out, st, r)
            hp = sig(p)
            for v in [f"{w}trim{int(q * 100)}" for w in ["polyp", "both"] for q in TRIMS]:
                t = read_de(out, st, r, v)
                j = p.loc[hp, ["log2FoldChange"]].join(t[["log2FoldChange", "padj"]], rsuffix="_t")
                same = np.sign(j.log2FoldChange) == np.sign(j.log2FoldChange_t)
                rows.append(dict(state=st, route=r, variant=v, primary_hits=len(hp),
                                 variant_hits=len(sig(t)),
                                 kept_hit=int(len(hp.intersection(sig(t)))),
                                 frac_kept_hit=len(hp.intersection(sig(t))) / max(len(hp), 1),
                                 frac_same_sign=float(same.mean()) if len(hp) else np.nan,
                                 frac_same_sign_padj05=float((same & (j.padj < PADJ)).mean())
                                 if len(hp) else np.nan,
                                 median_lfc_ratio=float((j.log2FoldChange_t / j.log2FoldChange).median())
                                 if len(hp) else np.nan))
    t3 = pd.DataFrame(rows)
    t3.to_csv(so / "s3_trim_survival.tsv", sep="\t", index=False)
    print("\n== S3 trimmed refits: do primary within-state hits survive?\n", t3.round(3).to_string(index=False))
    # textbook genes under trimming
    tb = []
    for st in STATES:
        for r in ROUTES:
            for v in ["primary"] + [f"{w}trim{int(q * 100)}" for w in ["polyp", "both"] for q in TRIMS]:
                t = read_de(out, st, r, v)
                for g in TEXTBOOK_ALL:
                    x = t[t.gene == g]
                    tb.append(dict(state=st, route=r, variant=v, gene=g,
                                   lfc=x.log2FoldChange.iloc[0] if len(x) else np.nan,
                                   padj=x.padj.iloc[0] if len(x) else np.nan))
    tb = pd.DataFrame(tb)
    tb.to_csv(so / "s3_textbook_trim.tsv", sep="\t", index=False)
    piv = tb.pivot_table(index=["route", "gene", "state"], columns="variant", values="lfc")
    print("\n== S3 textbook log2FC by trimming variant\n", piv.round(2).to_string())
    lk = pd.read_csv(out / "cells" / "leakage_per_person.tsv", sep="\t")
    ls = lk.groupby(["route", "state"]).agg(n_people=("donor", "size"),
                                            median_frac_above_h95=("frac_above_h95", "median"),
                                            q25=("frac_above_h95", lambda x: x.quantile(.25)),
                                            q75=("frac_above_h95", lambda x: x.quantile(.75))).reset_index()
    ls.to_csv(so / "s3_leakage_summary.tsv", sep="\t", index=False)
    print("\n== S3 share of polyp cells above the person's healthy 95th percentile of the new-cell "
          "score (5 % expected without shift)\n", ls.round(3).to_string(index=False))
    print("\ntrim fits summary\n", ds.to_string(index=False))


def ambient_check(spec, cs, comp, whole, out, so):
    """Ambient-RNA check (added; not in the brief). If the within-state change were only ambient
    RNA (every droplet takes up a fraction a of the specimen's soup, ~ its pseudobulk), the state's
    CPM change would be a * the whole-specimen CPM change, with a small (typically 0.02-0.10) and the
    same for every gene and state. rho = mean over people of the state's CPM change / mean over
    people of the whole-specimen CPM change, for genes that are hits both inside the state and in
    the whole specimen with the same sign. Units = people with >= MIN_STATE cells of the state in
    both their polyp(s) and their healthy specimen(s) (CPMs over the summed specimens)."""
    rows, gene_rows = [], []
    sym = pd.Series(cs.columns, index=cs.columns)
    for r in ROUTES:
        meta = pd.read_csv(CORE / f"meta_POOL_{r}.tsv", sep="\t", index_col=0)
        wh = sig(whole[r])
        for st in STATES:
            res = read_de(out, st, r)
            sym = res.gene
            hs = sig(res)
            g = [x for x in hs.intersection(wh)
                 if np.sign(res.log2FoldChange[x]) == np.sign(whole[r].log2FoldChange[x])]
            dst, dwh = [], []
            for u, mu in meta.groupby("donor"):
                pol, nor = mu.index[mu.condition == "polyp"], mu.index[mu.condition == "normal"]
                if comp.loc[pol, st].sum() < MIN_STATE or comp.loc[nor, st].sum() < MIN_STATE:
                    continue

                def cpm(ids, state=None):
                    keys = [f"{i}|{s}" for i in ids for s in ([state] if state else ALL_STATES)]
                    v = cs.reindex(keys).dropna().sum(0)
                    return v / v.sum() * 1e6
                dst.append(cpm(pol, st)[g] - cpm(nor, st)[g])
                dwh.append(cpm(pol)[g] - cpm(nor)[g])
            rho = pd.concat(dst, axis=1).mean(1) / pd.concat(dwh, axis=1).mean(1)
            rows.append(dict(state=st, route=r, n_people=len(dst), n_genes=len(g),
                             median_rho=rho.median(), q25=rho.quantile(.25), q75=rho.quantile(.75),
                             frac_rho_below_0_1=float((rho < 0.1).mean()),
                             frac_rho_above_0_3=float((rho > 0.3).mean())))
            gene_rows += [dict(state=st, route=r, gene_id=x, gene=sym.get(x), rho=rho[x]) for x in g]
    t = pd.DataFrame(rows)
    t.to_csv(so / "s3_ambient_ratio.tsv", sep="\t", index=False)
    gr = pd.DataFrame(gene_rows)
    gr.to_csv(so / "s3_ambient_ratio_genes.tsv", sep="\t", index=False)
    print("\n== S3b ambient check: state CPM change / whole-specimen CPM change (hits in both)\n",
          t.round(3).to_string(index=False))
    tb = gr[gr.gene.isin(TEXTBOOK_ALL)].pivot_table(index=["route", "gene"], columns="state",
                                                     values="rho")
    print("\ntextbook genes, rho by state\n", tb.round(2).to_string())


def nmf_scores(spec, genes, counts_by_row, rows_meta, top):
    """Mean z (per object, over the rows given) of log2 CPM+1 of each programme's top genes."""
    cpm = np.log2(counts_by_row.div(counts_by_row.sum(1), axis=0) * 1e6 + 1)
    sc = []
    for obj in ["DIS", "VAL"]:
        idx = rows_meta.index[rows_meta.object == obj]
        x = cpm.loc[idx]
        z = (x - x.mean()) / x.std().replace(0, np.nan)
        sc.append(pd.DataFrame({p: z[g].mean(1) for p, g in top.items()}, index=idx))
    return pd.concat(sc)


def paired_deltas(scores, rows_meta, route):
    m = rows_meta[rows_meta.route.isin(["normal", route])]
    both = m.groupby("unit")["route"].agg(lambda r: {"normal", route} <= set(r))
    m = m[m.unit.isin(both[both].index)]
    s = scores.loc[m.index]
    pol = s[m.route == route].groupby(m.unit[m.route == route]).mean()
    nor = s[m.route == "normal"].groupby(m.unit[m.route == "normal"]).mean()
    d = pol - nor
    d["object"] = [u.split("|")[0] for u in d.index]
    return d


def nmf_tests(deltas, progs):
    rows = []
    for r in ROUTES:
        d = deltas[r]
        for p in progs:
            x = d[p].dropna()
            dis, val = d[d.object == "DIS"][p], d[d.object == "VAL"][p]
            rows.append(dict(route=r, programme=p, n_people=len(x), median_delta=x.median(),
                             people_up=int((x > 0).sum()),
                             p=wilcoxon(x).pvalue if len(x) >= 3 and (x != 0).any() else np.nan,
                             median_DIS=dis.median(), median_VAL=val.median(),
                             n_DIS=len(dis), n_VAL=len(val)))
    t = pd.DataFrame(rows)
    t["fdr"] = multipletests(t.p.fillna(1), method="fdr_bh")[1]
    rd = []
    for p in progs:
        a, b = deltas["conventional"][p].dropna(), deltas["serrated"][p].dropna()
        rd.append(dict(programme=p, median_conv=a.median(), median_serr=b.median(),
                       p_route=mannwhitneyu(a, b).pvalue if len(a) >= 3 and len(b) >= 3 else np.nan))
    rd = pd.DataFrame(rd)
    rd["fdr_route"] = multipletests(rd.p_route.fillna(1), method="fdr_bh")[1]
    return t, rd


def nmf_top(genes, n_top):
    sp_ = pd.read_csv(NMF, sep="\t", index_col=0)
    sp_.index = [f"P{int(i)}" for i in sp_.index]
    sym2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    return {p: [sym2id[g] for g in row.sort_values(ascending=False).index[:n_top] if g in sym2id]
            for p, row in sp_.iterrows()}


def step4(spec, genes, cs, comp, so):
    sp_ = pd.read_csv(NMF, sep="\t", index_col=0)
    sp_.index = [f"P{int(i)}" for i in sp_.index]
    sym2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    top, top_names, cover = {}, [], []
    for p, row in sp_.iterrows():
        ranked = row.sort_values(ascending=False)
        ids = [sym2id[g] for g in ranked.index[:N_TOP_NMF] if g in sym2id]
        top[p] = ids
        cover.append(len(ids))
        top_names.append(dict(programme=p, label=NMF_LABEL[p][0], epithelial=NMF_LABEL[p][1],
                              n_genes_found=len(ids), top10=", ".join(ranked.index[:10])))
    top_names = pd.DataFrame(top_names)
    top_names.to_csv(so / "s4_nmf_programmes.tsv", sep="\t", index=False)
    print("\n== S4 NMF: top-%d genes found in our gene ids: min %d, median %d"
          % (N_TOP_NMF, min(cover), int(np.median(cover))))

    # whole specimen (>= 30 cells, as the DE)
    whole_counts = pd.concat([load(PB, o)[3] for o in ["DIS", "VAL"]])[genes.gene_id]
    m = spec[spec.n_cells >= 30]
    sc_w = nmf_scores(spec, genes, whole_counts.loc[m.index], m, top)
    sc_w.join(m[["unit", "object", "route", "Polyp_Type"]]).to_csv(
        so / "s4_nmf_scores_specimen.tsv", sep="\t")
    deltas = {r: paired_deltas(sc_w, m, r) for r in ROUTES}
    progs = list(top)
    t, rd = nmf_tests(deltas, progs)
    t = t.merge(top_names[["programme", "label", "epithelial", "top10"]], on="programme")
    rd = rd.merge(top_names[["programme", "label", "epithelial", "top10"]], on="programme")
    # secondary: FDR over the epithelial programmes only (13 x 2 and 13)
    e = t.epithelial
    t["fdr_epithelial_only"] = np.nan
    t.loc[e, "fdr_epithelial_only"] = multipletests(t.loc[e, "p"].fillna(1), method="fdr_bh")[1]
    e = rd.epithelial
    rd["fdr_route_epithelial_only"] = np.nan
    rd.loc[e, "fdr_route_epithelial_only"] = multipletests(rd.loc[e, "p_route"].fillna(1),
                                                           method="fdr_bh")[1]
    # DIS -> VAL sign agreement
    t["dis_val_same_sign"] = np.sign(t.median_DIS) == np.sign(t.median_VAL)
    t.to_csv(so / "s4_nmf_paired.tsv", sep="\t", index=False)
    rd.to_csv(so / "s4_nmf_route_difference.tsv", sep="\t", index=False)
    for r in ROUTES:
        deltas[r].to_csv(so / f"s4_nmf_deltas_{r}.tsv", sep="\t")
    print("people per route:", {r: len(deltas[r]) for r in ROUTES})
    piv = t.pivot_table(index="programme", columns="route",
                        values=["median_delta", "fdr", "people_up", "n_people"])
    piv.columns = [f"{a}_{b[:4]}" for a, b in piv.columns]
    out = piv.join(rd.set_index("programme")[["p_route", "fdr_route", "fdr_route_epithelial_only",
                                               "label"]])
    out = out.loc[sorted(out.index, key=lambda s: int(s[1:]))]
    print("\n== S4 NMF paired polyp - healthy, per route (score units: mean z)\n",
          out.round(3).to_string())
    sigr = t[t.fdr < 0.05]
    print("\nFDR<0.05 programme x route:", len(sigr), "of", len(t),
          "| of these DIS->VAL same sign:", int(sigr.dis_val_same_sign.sum()),
          "| all 60 same sign:", int(t.dis_val_same_sign.sum()))
    print("route-separating (fdr_route<0.05):", rd[rd.fdr_route < 0.05].programme.tolist(),
          "| epithelial-only FDR<0.05:", rd[rd.fdr_route_epithelial_only < 0.05].programme.tolist())
    sens = []
    for n_top in [20, 100]:
        tp = nmf_top(genes, n_top)
        dd = {r: paired_deltas(nmf_scores(spec, genes, whole_counts.loc[m.index], m, tp), m, r)
              for r in ROUTES}
        ts_, rd_ = nmf_tests(dd, progs)
        for _, x in rd_.iterrows():
            y = ts_[ts_.programme == x.programme].set_index("route")
            sens.append(dict(n_top=n_top, programme=x.programme, median_conv=x.median_conv,
                             median_serr=x.median_serr, fdr_route=x.fdr_route,
                             fdr_conv=y.fdr["conventional"], fdr_serr=y.fdr["serrated"]))
    sens = pd.DataFrame(sens)
    sens.to_csv(so / "s4_nmf_topn_sensitivity.tsv", sep="\t", index=False)
    for n_top, g in sens.groupby("n_top"):
        print(f"top-{n_top} genes: route-separating", g[g.fdr_route < 0.05].programme.tolist(),
              "| programme x route FDR<0.05:", int((g.fdr_conv < 0.05).sum() + (g.fdr_serr < 0.05).sum()))

    # per ordinary state (>= MIN_STATE cells)
    st_rows = []
    for st in STATES:
        mm = spec[comp[st].reindex(spec.index).fillna(0) >= MIN_STATE]
        X = cs.loc[[f"{i}|{st}" for i in mm.index]]
        X.index = mm.index
        scs = nmf_scores(spec, genes, X, mm, top)
        dd = {r: paired_deltas(scs, mm, r) for r in ROUTES}
        ts, rds = nmf_tests(dd, progs)
        ts["state"], rds["state"] = st, st
        st_rows.append((ts, rds))
    ts = pd.concat([a for a, _ in st_rows])
    rds = pd.concat([b for _, b in st_rows])
    ts.to_csv(so / "s4_nmf_paired_by_state.tsv", sep="\t", index=False)
    rds.to_csv(so / "s4_nmf_route_difference_by_state.tsv", sep="\t", index=False)
    sep = rd[rd.fdr_route < 0.05].programme.tolist()
    if sep:
        print("\n== S4 route-separating programmes inside ordinary states (median delta / FDR)\n",
              ts[ts.programme.isin(sep)].pivot_table(index=["programme", "state"], columns="route",
                                                     values=["median_delta", "fdr", "n_people"])
              .round(3).to_string())
        print(rds[rds.programme.isin(sep)].pivot_table(index="programme", columns="state",
                                                       values="fdr_route").round(3).to_string())
    print("\nper-state counts FDR<0.05 (route x state):")
    print(ts[ts.fdr < 0.05].groupby(["state", "route"]).size().to_string())
    print("per-state route-separating counts:",
          rds[rds.fdr_route < 0.05].groupby("state").size().to_dict())


def mode_summary(out):
    so = out / "summary"
    so.mkdir(parents=True, exist_ok=True)
    spec, genes, cs, comp = load_all()
    rc, whole = step1(out, so, genes)
    t = textbook_levels(spec, genes, cs, so)
    print("\n== S1 textbook CPM by state (pooled)\n", t.round(1).to_string())
    step2(spec, cs, rc, whole, so)
    if (out / "de" / "de_summary_trim.tsv").exists():
        step3(out, so)
    ambient_check(spec, cs, comp, whole, out, so)
    step4(spec, genes, cs, comp, so)


if __name__ == "__main__":
    test = "--test" in sys.argv
    a = [x for x in sys.argv[1:] if x != "--test"]
    mode, out = a[0], Path(a[1])
    out.mkdir(parents=True, exist_ok=True)
    if mode == "cells":
        mode_cells(out)
    elif mode == "de":
        mode_de(out, int(a[2]), a[3], test)
    elif mode == "summary":
        mode_summary(out)
    else:
        raise SystemExit(f"unknown mode {mode}")
