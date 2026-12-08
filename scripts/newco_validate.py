"""Held-out cohort test on NEWCo (third Vanderbilt cohort, Synapse syn51069188).

Pre-registered in report/12_11_record.md (2026-12-08) before any NEWCo result was seen. Nothing
fitted on DIS / VAL is refitted; NEWCo labels are used only to evaluate. Recipes are imported, not
copied: paired fit from core_de / paired_analysis, PCA-kNN and logistic regression from
detect_supervised, conformal summaries from extra_specimen_call, matching from cell_matching.

Modes (D = derived dir, OUT = D/newco/validate):
  de     D OUT N_CPUS            T1  paired PyDESeq2 per route on NEWCo (same filters and thresholds)
  cells  DATA D OUT [--test]     T2a frozen two-fold DIS+VAL PCA-kNN / logistic models scored on NEWCo;
                                 T2b, T4a, T4b leave-one-person-out inside NEWCo (H1 / D3 recipe)
  match  D OUT N_JOBS            T4c same-person unbalanced OT on NEWCo (step-4 recipe)
  analyse D OUT                  all summaries and pass / fail against the written criteria (login node)
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import wilcoxon
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROUTES2 = ["conventional", "serrated"]
ROUTES3 = ["normal"] + ROUTES2
NEW = {"conventional": "ASC", "serrated": "SSC"}
MIN_UNIT, MIN_NORMAL, MIN_POLYP, MAX_TRAIN = 50, 100, 50, 60000
SEED = 0


def newco_cells(D):
    c = pd.read_csv(Path(D) / "newco" / "NEWCo_cells.tsv.gz", sep="\t")
    X = sp.load_npz(Path(D) / "newco" / "newco_counts.npz").tocsr()
    g = pd.read_csv(Path(D) / "newco" / "newco_genes.tsv", sep="\t")
    keep = np.where(c.route.isin(ROUTES3).to_numpy())[0]
    c = c.iloc[keep].reset_index(drop=True)
    c["row"] = keep
    return X[keep], c, pd.Index(g.gene.astype(str))


def eligible(obs):
    n = obs.groupby(["donor_id", "route"]).size().unstack(fill_value=0)
    return [d for d, r in n.iterrows() if r.get("normal", 0) >= MIN_NORMAL
            and max(r.get("conventional", 0), r.get("serrated", 0)) >= MIN_POLYP]


# ----------------------------------------------------------------------------- T1
def mode_de(D, out, n_cpus):
    import core_de
    from paired_analysis import load, route_compare
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    spec, genes, _, counts, _ = load(Path(D) / "newco" / "pseudobulk", "NEWCo")
    frozen = pd.read_csv(Path(D) / "core" / "pooled" / "route_compare_POOL_all.tsv", sep="\t", index_col=0)
    ids = [g for g in counts.columns if g in frozen.index]
    counts = counts[ids]
    genes = genes[genes.gene_id.isin(ids)]
    spec = spec.copy()
    spec["person"], spec["unit"], spec["object"] = spec.donor_id, "NEWCo|" + spec.donor_id, "NEWCo"
    spec = spec[spec.route.isin(ROUTES3)]
    counts = counts.loc[spec.index]
    print("genes shared with the frozen table", len(ids), flush=True)
    res = {}
    for tag, route, sub in [("conventional", "conventional", None), ("serrated", "serrated", None),
                            ("serrated-noTS", "serrated", ["HP", "SSL"])]:
        r, meta, _ = core_de.fit(spec, counts, route, n_cpus, sub)
        r = r.join(genes.set_index("gene_id")["gene"])
        r.to_csv(out / f"de_NEWCo_{tag}_all.tsv", sep="\t")
        meta.to_csv(out / f"meta_NEWCo_{tag}.tsv", sep="\t")
        res[tag] = r
        print(core_de.summary_row(tag, route, r, meta), flush=True)
    route_compare(res["conventional"], res["serrated"], genes).to_csv(out / "route_compare_NEWCo_all.tsv", sep="\t")
    route_compare(res["conventional"], res["serrated-noTS"], genes).to_csv(
        out / "route_compare_NEWCo_noTS.tsv", sep="\t")


# ----------------------------------------------------------------------------- T2 / T4a / T4b / T4d
def common_names(*name_lists):
    keep = None
    for n in name_lists:
        u = pd.Index(n[~pd.Index(n).duplicated()])
        keep = u if keep is None else keep.intersection(u)
    return keep


def take(X, names, keep):
    n = pd.Index(names)
    first = ~n.duplicated()
    pos = pd.Series(np.where(first)[0], index=n[first])
    return X[:, pos[keep].to_numpy()]


def mode_cells(data_dir, D, out, test=False):
    from next_common import load_object
    from detect_supervised import fit_space, knn_to, specimen_control
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    rng = np.random.default_rng(SEED)
    Xn, cn, nn_ = newco_cells(D)
    cn["object"] = "NEWCo"
    print("NEWCo cells", Xn.shape, flush=True)

    # ---- T2a frozen: two folds of DIS+VAL people
    parts = []
    for obj in ["DIS", "VAL"]:
        X, obs, names = load_object(data_dir, Path(D) / "pseudobulk", obj)
        obs = obs.copy()
        obs["object"], obs["row"] = obj, np.arange(len(obs))
        parts.append((X.tocsr(), obs, pd.Index(names).astype(str)))
    keep = common_names(parts[0][2], parts[1][2], nn_)
    print("genes common to DIS, VAL, NEWCo", len(keep), flush=True)
    Xdv = sp.vstack([take(X, n, keep) for X, _, n in parts]).tocsr()
    odv = pd.concat([o for _, o, _ in parts], ignore_index=True)
    Xnk = take(Xn, nn_, keep).tocsr()
    people = np.array(sorted(odv.donor_id.unique()))
    perm = np.random.default_rng(SEED + 11).permutation(people)
    fold_of = {p: i % 2 for i, p in enumerate(perm)}
    odv["fold"] = odv.donor_id.map(fold_of)
    frozen = []
    for k in [0, 1]:
        tr = np.where((odv.fold == k).to_numpy())[0]
        if len(tr) > MAX_TRAIN:
            tr = np.sort(rng.choice(tr, MAX_TRAIN, replace=False))
        score = fit_space(Xdv[tr], (odv.route.to_numpy()[tr] != "normal").astype(int), keep, rng)
        ho = np.where((odv.fold != k).to_numpy())[0]
        if test:
            ho = ho[:3000]
        lr, knn, _ = score(Xdv[ho])
        t = odv.iloc[ho][["object", "row", "HTAN Specimen ID", "donor_id", "route", "Cell_Type"]].copy()
        t["model"], t["sup_lr"], t["pca_knn"] = k, lr, knn
        frozen.append(t)
        nrows = np.arange(Xnk.shape[0]) if not test else np.arange(3000)
        lr, knn, _ = score(Xnk[nrows])
        t = cn.iloc[nrows][["object", "row", "HTAN Specimen ID", "donor_id", "route", "Cell_Type"]].copy()
        t["model"], t["sup_lr"], t["pca_knn"] = k, lr, knn
        frozen.append(t)
        print("frozen model", k, "trained on", len(tr), "cells", flush=True)
    pd.concat(frozen, ignore_index=True).to_csv(out / f"frozen_cells{tag}.tsv.gz", sep="\t", index=False,
                                                float_format="%.5g")
    del Xdv, parts

    # ---- T2b / T4a / T4b / T4d-within: leave-one-person-out inside NEWCo
    ppl = sorted(cn.donor_id.unique())
    elig = set(eligible(cn))
    if test:
        ppl = [p for p in ppl if p in elig][:2]
    tabs, ctrl = [], []
    for p in ppl:
        pool = np.where((cn.donor_id != p).to_numpy())[0]
        if len(pool) > MAX_TRAIN:
            pool = np.sort(rng.choice(pool, MAX_TRAIN, replace=False))
        score = fit_space(Xn[pool], (cn.route.to_numpy()[pool] != "normal").astype(int), nn_, rng)
        te = np.where((cn.donor_id == p).to_numpy())[0]
        lr, knn, Q = score(Xn[te])
        c = cn.iloc[te][["object", "row", "HTAN Specimen ID", "donor_id", "route", "Cell_Type"]].copy()
        c["sup_lr_newco"], c["pca_knn"] = lr, knn
        c["pca_own_healthy"], c["own_role"] = np.nan, ""
        if p in elig:
            h = np.where((c.route == "normal").to_numpy())[0]
            perm_h = np.random.default_rng(zlib.crc32(p.encode())).permutation(h)
            cal, ev = np.sort(perm_h[:len(h) // 2]), np.sort(perm_h[len(h) // 2:])
            evx = np.r_[ev, np.where((c.route != "normal").to_numpy())[0]]
            v = np.full(len(c), np.nan)
            v[evx] = knn_to(Q[cal], Q[evx])
            c["pca_own_healthy"] = v
            role = np.array([""] * len(c), dtype=object)
            role[cal], role[ev] = "cal", "eval"
            c["own_role"] = role
            ctrl += specimen_control(c, Q, p, "NEWCo", "lopo")
        tabs.append(c)
        print("NEWCo lopo", p, "eligible" if p in elig else "", "cells", len(te), flush=True)
    pd.concat(tabs, ignore_index=True).to_csv(out / f"lopo_cells{tag}.tsv.gz", sep="\t", index=False,
                                              float_format="%.5g")
    pd.DataFrame(ctrl).to_csv(out / f"specimen_control{tag}.tsv", sep="\t", index=False)


# ----------------------------------------------------------------------------- T4c
def mode_match(D, out, n_jobs):
    import scanpy as sc
    import anndata as ad
    from sklearn.decomposition import PCA
    from joblib import Parallel, delayed
    import cell_matching as cm
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cm.SEED)
    X, meta, names = newco_cells(D)
    # cell_matching.embed_object, applied to the NEWCo matrix
    L = cm.lognorm(X)
    sub = rng.choice(L.shape[0], min(30000, L.shape[0]), replace=False)
    a = ad.AnnData(L[sub])
    a.var_names = names
    a.var_names_make_unique()
    sc.pp.highly_variable_genes(a, n_top_genes=cm.N_HVG + 300, flavor="seurat")
    bad = names.str.startswith(("MT-", "RPL", "RPS"))
    hv = np.where(a.var.highly_variable.to_numpy() & ~np.asarray(bad))[0][:cm.N_HVG]
    Lh = L[:, hv].toarray()
    mu, sd = Lh[sub].mean(0), Lh[sub].std(0) + 1e-6
    Z = np.clip((Lh - mu) / sd, -10, 10)
    E = PCA(cm.N_PC, random_state=cm.SEED).fit(Z[sub]).transform(Z).astype(np.float64)
    i, j = rng.integers(0, len(E), 20000), rng.integers(0, len(E), 20000)
    scale = np.median(((E[i] - E[j]) ** 2).sum(1))
    states = meta.Cell_Type.to_numpy()
    nb = {d: g.index.to_numpy() for d, g in meta[meta.route == "normal"].groupby("donor_id")}
    nb = {d: ix for d, ix in nb.items() if len(ix) >= cm.MIN_NORMAL}
    jobs, cjobs = [], []
    for route in ROUTES2:
        for d, g in meta[meta.route == route].groupby("donor_id"):
            if d not in nb or len(g) < cm.MIN_POLYP:
                continue
            k = zlib.crc32(f"NEWCo|{route}|{d}".encode()) % 10000
            src, tgt = cm.pick(g.index.to_numpy(), cm.N_SELF, k), cm.pick(nb[d], cm.N_SELF, k + 1)
            jobs.append(delayed(cm.self_task)("NEWCo", route, d, src, tgt, E, states, scale, [cm.MAIN] + cm.GRID))
            srcc = cm.pick(g.index.to_numpy(), cm.N_CROSS, k + 2)
            cjobs.append(delayed(cm.cross_task)("NEWCo", route, d, srcc,
                                                {t: cm.pick(ix, cm.N_CROSS, k + 3) for t, ix in nb.items()},
                                                E, scale, *cm.MAIN))
    print("donor-route tasks", len(jobs), flush=True)
    maps, matched, cross = [], [], []
    for m, mt in Parallel(n_jobs=n_jobs)(jobs):
        maps += m
        matched += mt
    for c in Parallel(n_jobs=n_jobs)(cjobs):
        cross += c
    maps, matched, cross = pd.DataFrame(maps), pd.DataFrame(matched), pd.DataFrame(cross)
    maps.to_csv(out / "cm_mapping.tsv", sep="\t", index=False)
    matched.to_csv(out / "cm_matched.tsv", sep="\t", index=False)
    cross.to_csv(out / "cm_cross.tsv", sep="\t", index=False)
    cm.summarize(maps, matched, cross)


# ----------------------------------------------------------------------------- analyse
def mode_analyse(D, out):
    from extra_specimen_call import summarise, auc_ci, MARKERS
    D, out = Path(D), Path(out)
    pd.set_option("display.width", 250, "display.max_rows", 300, "display.max_columns", 40)
    verdict = []
    cells = pd.read_csv(D / "newco" / "NEWCo_cells.tsv.gz", sep="\t")
    cells = cells[cells.route.isin(ROUTES3)]
    ns = cells.groupby("HTAN Specimen ID").agg(
        donor=("donor_id", "first"), route=("route", "first"), ptype=("Polyp_Type", "first"),
        n_cells=("Cell_Type", "size"), asc=("Cell_Type", lambda x: (x == "ASC").mean()),
        ssc=("Cell_Type", lambda x: (x == "SSC").mean()))
    ns["new_share"] = np.where(ns.route == "conventional", ns.asc, np.where(ns.route == "serrated", ns.ssc, np.nan))

    # ---- T1
    fz = pd.read_csv(D / "core" / "pooled" / "route_compare_POOL_all.tsv", sep="\t", index_col=0)
    nw = pd.read_csv(out / "route_compare_NEWCo_all.tsv", sep="\t", index_col=0)
    T1 = []
    for cat_, col in [("shared", None), ("conventional-specific", "conv"), ("serrated-specific", "serr")]:
        g = fz[fz.category == cat_]
        j = g.join(nw, rsuffix="_new", how="inner")
        for r, c in [("conv", "log2FoldChange_conv"), ("serr", "log2FoldChange_serr")]:
            if cat_ != "shared" and r != col:
                continue
            ok = j[c + "_new"].notna()
            agree = (np.sign(j.loc[ok, c]) == np.sign(j.loc[ok, c + "_new"]))
            sig_new = (j.loc[ok, f"padj_{r}_new"] < 0.05) & agree
            T1.append(dict(set=cat_, route_fit=r, n_frozen=len(g), n_tested=int(ok.sum()),
                           sign_agree=agree.mean(), sig_same_sign=sig_new.mean(),
                           lfc_r=np.corrcoef(j.loc[ok, c], j.loc[ok, c + "_new"])[0, 1]))
        if cat_ != "shared":
            d_f = j.log2FoldChange_conv - j.log2FoldChange_serr
            d_n = j.log2FoldChange_conv_new - j.log2FoldChange_serr_new
            ok = d_n.notna()
            T1.append(dict(set=cat_, route_fit="conv - serr", n_frozen=len(g), n_tested=int(ok.sum()),
                           sign_agree=(np.sign(d_f[ok]) == np.sign(d_n[ok])).mean(),
                           sig_same_sign=((j.loc[ok, "diff_padj_new"] < 0.05) & (np.sign(d_f[ok]) == np.sign(d_n[ok]))).mean(),
                           lfc_r=np.corrcoef(d_f[ok], d_n[ok])[0, 1]))
    allg = fz.join(nw, rsuffix="_new", how="inner")
    for r in ["conv", "serr"]:
        c = f"log2FoldChange_{r}"
        ok = allg[c + "_new"].notna()
        T1.append(dict(set="all genes (chance)", route_fit=r, n_frozen=len(fz), n_tested=int(ok.sum()),
                       sign_agree=(np.sign(allg.loc[ok, c]) == np.sign(allg.loc[ok, c + "_new"])).mean(),
                       sig_same_sign=np.nan, lfc_r=np.corrcoef(allg.loc[ok, c], allg.loc[ok, c + "_new"])[0, 1]))
    T1 = pd.DataFrame(T1)
    T1.to_csv(out / "t1_gene_map.tsv", sep="\t", index=False, float_format="%.4g")
    newcat = nw.category.value_counts()
    print("== T1 gene map: NEWCo category counts\n", newcat.to_string())
    print(T1.round(3).to_string(index=False))
    s = T1[T1.set.isin(["shared", "conventional-specific", "serrated-specific"])]
    ok1 = (s[s.route_fit != "conv - serr"].sign_agree >= 0.80).all() and (s[s.route_fit == "conv - serr"].sign_agree >= 0.75).all()
    verdict.append(dict(test="T1 gene map", criterion="sign agreement >= 80 % per set; route difference >= 75 %",
                        result="; ".join(f"{a} {b} {v:.0%}" for a, b, v in zip(s.set, s.route_fit, s.sign_agree)),
                        replicated=ok1))
    tb = pd.read_csv(D / "core" / "summary" / "c1_textbook_genes.tsv", sep="\t")
    TB = []
    for _, r in tb.iterrows():
        rr = nw[nw.gene == r.gene]
        if len(rr):
            rr = rr.iloc[0]
            TB.append(dict(route=r.route, gene=r.gene, frozen=r.POOL, newco=f"{rr.category} c{rr.log2FoldChange_conv:+.2f} s{rr.log2FoldChange_serr:+.2f}"))
    TB = pd.DataFrame(TB)
    TB.to_csv(out / "t1_textbook.tsv", sep="\t", index=False)
    print(TB.to_string(index=False))

    # ---- T2a frozen and T2b within-NEWCo specimen calls (H1 "other" recipe)
    fr = pd.read_csv(out / "frozen_cells.tsv.gz", sep="\t")
    lo = pd.read_csv(out / "lopo_cells.tsv.gz", sep="\t")
    U = []
    for col in ["pca_knn", "sup_lr"]:
        for k in [0, 1]:
            m = fr[fr.model == k]
            cal_h = m[(m.object != "NEWCo") & (m.route == "normal")]
            cal = cal_h[col].to_numpy()
            for obj_kind, mm in [("DIS/VAL held-out fold", m[m.object != "NEWCo"]), ("NEWCo", m[m.object == "NEWCo"])]:
                for s, g in mm.groupby("HTAN Specimen ID"):
                    r = g.route.iloc[0]
                    if r == "normal" and len(g) < MIN_UNIT:
                        continue
                    # DIS/VAL units: calibrate without the unit's own person (as in H1)
                    c_ = cal if obj_kind == "NEWCo" else cal_h.loc[cal_h.donor_id != g.donor_id.iloc[0], col].to_numpy()
                    summ, _ = summarise(g[col].to_numpy(), c_)
                    U.append(dict(test="T2a frozen", score=col, model=k, cohort=obj_kind, specimen=s,
                                  donor=g.donor_id.iloc[0], route=r, n_cells=len(g), **summ))
    for col in ["pca_knn", "sup_lr_newco"]:
        hv = {p: g.loc[g.route == "normal", col].to_numpy() for p, g in lo.groupby("donor_id")}
        for p, g in lo.groupby("donor_id"):
            cal = np.concatenate([hv[q] for q in hv if q != p])
            for s, gs in g.groupby("HTAN Specimen ID"):
                r = gs.route.iloc[0]
                if r == "normal" and len(gs) < MIN_UNIT:
                    continue
                summ, _ = summarise(gs[col].to_numpy(), cal)
                U.append(dict(test="T2b NEWCo lopo", score=col, model=-1, cohort="NEWCo", specimen=s, donor=p,
                              route=r, n_cells=len(gs), **summ))
    U = pd.DataFrame(U)
    U.to_csv(out / "t2_units.tsv", sep="\t", index=False, float_format="%.5g")
    E = []

    def evaluate(d, thr, label):
        y = (d.route != "normal").to_numpy().astype(int)
        a, lo_, hi = auc_ci(y, d.frac05.to_numpy(), d.donor.to_numpy())
        pol, hea = d.route != "normal", d.route == "normal"
        nsd = d.specimen.map(ns.new_share)
        row = dict(label=label, n_polyp=int(pol.sum()), n_polyp_people=d[pol].donor.nunique(), n_healthy=int(hea.sum()),
                   auroc=a, auroc_lo=lo_, auroc_hi=hi, threshold=thr,
                   polyps_called=int((d.frac05[pol] > thr).sum()), healthy_kept=int((d.frac05[hea] <= thr).sum()),
                   sens=(d.frac05[pol] > thr).mean(), spec=(d.frac05[hea] <= thr).mean(),
                   sens_new_ge5=(d.frac05[pol & (nsd >= 0.05)] > thr).mean(),
                   n_new_lt5=int((pol & (nsd < 0.05)).sum()),
                   sens_new_lt5=(d.frac05[pol & (nsd < 0.05)] > thr).mean() if (pol & (nsd < 0.05)).any() else np.nan)
        for r in ROUTES2:
            dd = d[(d.route == r) | hea]
            row[f"auroc_{r}"] = roc_auc_score((dd.route != "normal").astype(int), dd.frac05)
        return row
    for col in ["pca_knn", "sup_lr"]:
        f = U[(U.test == "T2a frozen") & (U.score == col)]
        thr = {}
        for k in [0, 1]:
            h = f[(f.model == k) & (f.cohort != "NEWCo") & (f.route == "normal")]
            thr[k] = np.quantile(h.frac05, 0.95)
            E.append(evaluate(f[(f.model == k) & (f.cohort != "NEWCo")], thr[k], f"T2a {col} model {k}: DIS/VAL held-out fold (sanity)"))
            E.append(evaluate(f[(f.model == k) & (f.cohort == "NEWCo")], thr[k], f"T2a {col} model {k}: NEWCo"))
        nwk = f[f.cohort == "NEWCo"].pivot_table(index=["specimen", "donor", "route"], columns="model", values="frac05").reset_index()
        nwk["frac05"] = nwk[[0, 1]].mean(1)
        E.append(evaluate(nwk, np.mean(list(thr.values())), f"T2a {col}: NEWCo, mean of two models (primary)"))
    for col in ["pca_knn", "sup_lr_newco"]:
        f = U[(U.test == "T2b NEWCo lopo") & (U.score == col)].copy()
        # threshold per person: 95th pct of other people's healthy-specimen frac05
        f["thr"] = [np.quantile(f[(f.route == "normal") & (f.donor != p)].frac05, 0.95) for p in f.donor]
        y = (f.route != "normal").to_numpy()
        row = evaluate(f, np.nan, f"T2b {col}: NEWCo leave-one-person-out")
        row.update(polyps_called=int((f.frac05[y] > f.thr[y]).sum()), healthy_kept=int((f.frac05[~y] <= f.thr[~y]).sum()),
                   sens=(f.frac05[y] > f.thr[y]).mean(), spec=(f.frac05[~y] <= f.thr[~y]).mean(),
                   threshold=f.thr.median())
        nsd = f.specimen.map(ns.new_share)
        row["sens_new_ge5"] = (f.frac05[y & (nsd >= 0.05)] > f.thr[y & (nsd >= 0.05)]).mean()
        row["sens_new_lt5"] = (f.frac05[y & (nsd < 0.05)] > f.thr[y & (nsd < 0.05)]).mean() if (y & (nsd < 0.05)).any() else np.nan
        E.append(row)
    E = pd.DataFrame(E)
    E.to_csv(out / "t2_specimen_eval.tsv", sep="\t", index=False, float_format="%.4g")
    print("== T2 specimen calls")
    print(E.round(3).to_string(index=False))
    for lab, test in [("T2a pca_knn: NEWCo, mean of two models (primary)", "T2a specimen call, frozen DIS/VAL reference"),
                      ("T2b pca_knn: NEWCo leave-one-person-out", "T2b specimen call, recipe re-run in NEWCo")]:
        r = E[E.label == lab].iloc[0]
        verdict.append(dict(test=test, criterion="AUROC >= 0.80 and >= 85 % healthy kept",
                            result=f"AUROC {r.auroc:.2f} [{r.auroc_lo:.2f}, {r.auroc_hi:.2f}]; polyps {r.polyps_called}/{r.n_polyp}; healthy kept {r.healthy_kept}/{r.n_healthy}",
                            replicated=bool(r.auroc >= 0.80 and r.spec >= 0.85)))

    # ---- T3 route call (H1 rule, full frozen sets, z vs NEWCo healthy specimens of other people)
    pbdir = D / "newco" / "pseudobulk"
    rows = pd.read_csv(pbdir / "NEWCo_pb_specimen_rows.tsv", sep="\t")["specimen"]
    gid = pd.read_csv(pbdir / "NEWCo_genes.tsv", sep="\t")
    PB = pd.DataFrame(sp.load_npz(pbdir / "NEWCo_pb_specimen.npz").toarray(), index=rows, columns=gid.gene_id)
    LG = np.log2(PB.div(PB.sum(1), axis=0) * 1e6 + 1)
    sets = {"conventional": np.sign(fz.loc[fz.category == "conventional-specific", "log2FoldChange_conv"]),
            "serrated": np.sign(fz.loc[fz.category == "serrated-specific", "log2FoldChange_serr"])}
    name2id = gid.drop_duplicates("gene").set_index("gene")["gene_id"]
    marker = {r: pd.Series(1.0, index=name2id.reindex(m).dropna().to_numpy()) for r, m in MARKERS.items()}
    # DIS/VAL healthy reference (alternative): specimen pseudobulks from the project pseudobulk
    dvH = []
    for o in ["DIS", "VAL"]:
        sp_ = pd.read_csv(D / "pseudobulk" / f"{o}_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
        r_ = pd.read_csv(D / "pseudobulk" / f"{o}_pb_specimen_rows.tsv", sep="\t")["specimen"]
        g_ = pd.read_csv(D / "pseudobulk" / f"{o}_genes.tsv", sep="\t")
        P_ = pd.DataFrame(sp.load_npz(D / "pseudobulk" / f"{o}_pb_specimen.npz").toarray(), index=r_, columns=g_.gene_id)
        hs = sp_[(sp_.route == "normal") & (sp_.n_cells >= MIN_UNIT)].index
        dvH.append(np.log2(P_.loc[hs].div(P_.loc[hs].sum(1), axis=0) * 1e6 + 1))
    dvH = pd.concat(dvH).reindex(columns=LG.columns)
    hs_new = ns[(ns.route == "normal") & (ns.n_cells >= MIN_UNIT)]

    def sscore(z, s):
        s = s[s.index.isin(z.index)]
        s = s[z[s.index].notna()]
        return float(np.mean(z[s.index] * s)) if len(s) else np.nan
    R = []
    for s, r in ns[(ns.route != "normal") & (ns.n_cells >= MIN_UNIT)].iterrows():
        H = LG.loc[hs_new[hs_new.donor != r.donor].index]
        row = dict(specimen=s, donor=r.donor, route=r.route, ptype=r.ptype, n_cells=r.n_cells, new_share=r.new_share)
        for ref, Href in [("newco", H), ("disval", dvH)]:
            z = (LG.loc[s] - Href.mean(0)) / (Href.std(0, ddof=1) + 0.1)
            row[f"R_full_{ref}"] = sscore(z, sets["conventional"]) - sscore(z, sets["serrated"])
            row[f"R_marker_{ref}"] = sscore(z, marker["conventional"]) - sscore(z, marker["serrated"])
        R.append(row)
    R = pd.DataFrame(R)
    R.to_csv(out / "t3_route_specimens.tsv", sep="\t", index=False, float_format="%.4g")
    A = []
    y = (R.route == "conventional").astype(int).to_numpy()
    for c in [c for c in R.columns if c.startswith("R_")]:
        ok = (R[c] > 0).astype(int).to_numpy() == y
        for sub, m in [("all", np.ones(len(R), bool)), ("new >= 5 %", (R.new_share >= 0.05).to_numpy()),
                       ("new < 5 %", (R.new_share < 0.05).to_numpy()), ("no TS", (R.ptype != "TS").to_numpy())]:
            if not m.any():
                continue
            A.append(dict(score=c, subset=sub, n=int(m.sum()), n_people=R[m].donor.nunique(), correct=int(ok[m].sum()),
                          acc=ok[m].mean(), acc_conv=ok[m & (y == 1)].mean(), acc_serr=ok[m & (y == 0)].mean(),
                          auroc=roc_auc_score(y[m], R[c][m]) if len(np.unique(y[m])) == 2 else np.nan))
    A = pd.DataFrame(A)
    A.to_csv(out / "t3_route_accuracy.tsv", sep="\t", index=False, float_format="%.4g")
    print("== T3 route call")
    print(A.round(3).to_string(index=False))
    a_all = A[(A.score == "R_full_newco") & (A.subset == "all")].iloc[0]
    a_hi = A[(A.score == "R_full_newco") & (A.subset == "new >= 5 %")].iloc[0]
    verdict.append(dict(test="T3 route call", criterion=">= 75 % overall and >= 90 % with >= 5 % new cells",
                        result=f"{a_all.correct}/{a_all.n} ({a_all.acc:.0%}); >= 5 % new: {a_hi.correct}/{a_hi.n} ({a_hi.acc:.0%}); AUROC {a_all.auroc:.2f}",
                        replicated=bool(a_all.acc >= 0.75 and a_hi.acc >= 0.90)))

    # ---- T4a / T4b / T4d cell level per person
    C = []
    for p, g in lo.groupby("donor_id"):
        for r in ROUTES2:
            pol = g[g.route == r]
            if len(pol) < MIN_POLYP:
                continue
            row = dict(donor=p, route=r, n_polyp=len(pol))
            nm = pol.Cell_Type == NEW[r]
            if 10 <= nm.sum() <= len(pol) - 10:
                row["t4a_new_vs_other"] = roc_auc_score(nm.astype(int), pol.pca_knn)
            ev = g[(g.own_role == "eval")]
            if len(ev) >= 20:
                d = pd.concat([ev, pol])
                yy = (d.route != "normal").astype(int)
                row["t4b_pca_own_healthy"] = roc_auc_score(yy, d.pca_own_healthy)
                row["t4b_pca_knn_other"] = roc_auc_score(yy, d.pca_knn)
                row["t4b_sup_lr_newco"] = roc_auc_score(yy, d.sup_lr_newco)
            C.append(row)
    C = pd.DataFrame(C)
    fz_c = fr[fr.object == "NEWCo"].groupby(["row"]).agg(sup_lr=("sup_lr", "mean"), donor_id=("donor_id", "first"),
                                                         route=("route", "first"))
    t4d = []
    for p, g in fz_c.groupby("donor_id"):
        h = g[g.route == "normal"]
        for r in ROUTES2:
            pol = g[g.route == r]
            if len(pol) >= MIN_POLYP and len(h) >= MIN_NORMAL:
                d = pd.concat([h, pol])
                t4d.append(dict(donor=p, route=r, t4d_frozen_sup_lr=roc_auc_score((d.route != "normal").astype(int), d.sup_lr)))
    C = C.merge(pd.DataFrame(t4d), on=["donor", "route"], how="left")
    C.to_csv(out / "t4_cell_level.tsv", sep="\t", index=False, float_format="%.4g")
    ctrl = pd.read_csv(out / "specimen_control.tsv", sep="\t")
    print("== T4 cell level, per person (medians)")
    print(C.groupby("route")[[c for c in C.columns if c.startswith("t4")]].agg(["median", "count"]).round(3).to_string())
    print("specimen control (two healthy specimens of one person):",
          ctrl.groupby("contrast").auroc.agg(["median", "count"]).round(3).to_string())
    med = C.groupby("route").t4a_new_vs_other.median()
    verdict.append(dict(test="T4a new cells vs other polyp cells", criterion="SSC > ASC and both > 0.65",
                        result=f"ASC {med.get('conventional', np.nan):.2f}, SSC {med.get('serrated', np.nan):.2f} (n {C.groupby('route').t4a_new_vs_other.count().to_dict()})",
                        replicated=bool(med.get("serrated", 0) > med.get("conventional", 1) and med.min() > 0.65)))
    mb = C.groupby("route").t4b_pca_own_healthy.median()
    cm_ = ctrl[ctrl.contrast == "other healthy specimen"].auroc.median() if len(ctrl) else np.nan
    verdict.append(dict(test="T4b cells vs own healthy (pca_own_healthy)", criterion="both routes >= 0.75, next to the control",
                        result=f"conv {mb.get('conventional', np.nan):.2f}, serr {mb.get('serrated', np.nan):.2f}; two-healthy-specimen control {cm_:.2f} (n {int((ctrl.contrast == 'other healthy specimen').sum()) if len(ctrl) else 0})",
                        replicated=bool(mb.min() >= 0.75)))
    md = C.groupby("route").t4d_frozen_sup_lr.median()
    verdict.append(dict(test="T4d frozen supervised classifier", criterion="reported, no criterion",
                        result=f"conv {md.get('conventional', np.nan):.2f}, serr {md.get('serrated', np.nan):.2f}", replicated=np.nan))

    # ---- T4c matching
    f = out / "cm_mapping.tsv"
    if f.exists():
        mp = pd.read_csv(f, sep="\t")
        main = mp[(mp.eps == 0.05) & (mp.rho == 1.0)]
        top = main.loc[main.groupby(["route", "donor", "source_state"]).mass_frac.idxmax()]
        a = top[(top.route == "conventional") & (top.source_state == "ASC")].target_state.value_counts()
        s = top[(top.route == "serrated") & (top.source_state == "SSC")].target_state.value_counts()
        top.to_csv(out / "t4c_top_targets.tsv", sep="\t", index=False)
        print("== T4c top healthy target\n ASC:", a.to_dict(), "\n SSC:", s.to_dict())
        verdict.append(dict(test="T4c origin by same-person matching", criterion="ASC -> STM and SSC -> ABS in a majority",
                            result=f"ASC -> STM {a.get('STM', 0)}/{a.sum()}; SSC -> ABS {s.get('ABS', 0)}/{s.sum()} (all SSC: {s.to_dict()})",
                            replicated=bool(a.get("STM", 0) > a.sum() / 2 and s.get("ABS", 0) > s.sum() / 2)))
    V = pd.DataFrame(verdict)
    V.to_csv(out / "verdict.tsv", sep="\t", index=False)
    print("== VERDICT")
    print(V.to_string(index=False))


if __name__ == "__main__":
    test = "--test" in sys.argv
    a = [x for x in sys.argv[1:] if x != "--test"]
    mode = a[0]
    if mode == "de":
        mode_de(a[1], a[2], int(a[3]))
    elif mode == "cells":
        mode_cells(a[1], a[2], a[3], test)
    elif mode == "match":
        mode_match(a[1], a[2], int(a[3]))
    elif mode == "analyse":
        mode_analyse(a[1], a[2])
    else:
        raise SystemExit(__doc__)
