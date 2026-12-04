"""Extra E1: does a person's HEALTHY lining alone tell which route their polyp took?

Classify route (conventional = 0, serrated = 1) from the person's healthy-specimen data only. The
held-out person's polyp cells are never used. Anatomical site is entangled with route, so every
expression model is compared with site-only baselines and with a null that shuffles route within
site strata.

People: one row per donor with >= MIN_H healthy cells (all `normal` specimens pooled) and >= MIN_P
cells of exactly one polyp route. HTA11_6801 (VAL, TA + SSL, one healthy lining) is dropped from
every fit and only scored afterwards by the models fitted on all pooled people (its label is ambiguous by design).

Genes: Ensembl IDs common to DIS and VAL; MT-/RPL/RPS excluded from selection.

Models (fixed before any run; no tuning; L2 logistic regression, class_weight="balanced"):
  site7       one-hot of the seven `tissue` labels                                   C = 1
  site2       proximal (cecum, ascending, hepatic flexure, transverse) vs distal     C = 1
  sex         sex                                                                    C = 1
  cohort      DIS vs VAL (pooled analyses only)                                      C = 1
  comp        CLR of the 9 healthy state shares (pseudocount 0.5 cells)             C = 1
  pb_pc       5 PCs of healthy log-CPM (top 2,000 genes by training healthy mean)   C = 1
  pb_genes    all 2,000 genes standardised (fit in the exact SVD-rotated basis)     C = 0.01
  pb_sel50    top 50 of the 2,000 by in-fold Welch t on the training labels         C = 0.1
  gs_pooled   healthy scores of the pooled conventional- / serrated-specific UP sets
              (core/pooled/route_compare_POOL_all.tsv). NOT held out: those sets were
              defined on these same people's polyps.                                C = 1
  gs_fold     the same idea redefined inside every fold from TRAINING people only:
              polyp - healthy log-CPM shift, one-sample t per route over 5,000 genes;
              conventional set = top 100 by t_conv - t_serr with t_conv > 2 (and vice versa);
              score = mean z of healthy log-CPM over the set.                        C = 1
  r_<model>   the expression model on features residualised on site (effect-coded seven-level
              tissue) + cohort, fitted on training rows and applied to the test row.
All features are centred per cohort on that cohort's training rows (DIS -> VAL: VAL is centred on
its own rows, inputs only) and standardised on the training rows.

Analyses (leave-one-person-out unless stated): DIS, VAL, POOL, POOL_min100 (healthy >= 100 cells),
PROX and DIST (pooled people within one site group), DIS->VAL (train on DIS, test on VAL).
Metrics: AUROC and balanced accuracy (threshold 0.5) of the out-of-fold P(serrated).
Nulls (N_PERM each, the full fold loop refitted with permuted labels; for DIS->VAL the DIS labels):
  global  route shuffled within cohort;
  site    route shuffled within cohort x tissue strata (keeps the route-site association).
p = (1 + #null >= observed) / (1 + N_PERM). 95 % CI: percentile bootstrap over people (N_BOOT).
Genes (descriptive): per gene OLS healthy log-CPM ~ route + cohort (+ tissue), BH over 2,000 genes.

Leave-one-out caveat: with no signal, out-of-fold predictions anti-correlate with the held-out label
(removing a person shifts the training share of their class / site), so chance AUROC under this
procedure is below 0.5 and differs per model. Read every AUROC against its own null median.
Site association without cross-validation (Fisher / chi-square, Cramer's V) goes to e1_site_assoc.

Writes OUT_DIR/e1_{people,counts,site_assoc,pred,null,summary,genes,6801}{_test}.tsv[.gz]
Usage: python extra_route_from_healthy.py PB_DIR CORE_POOLED_DIR OUT_DIR [--test]
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from joblib import Parallel, delayed
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

STATES = ["ABS", "ASC", "CT", "EE", "GOB", "SSC", "STM", "TAC", "TUF"]
PROXIMAL = {"hepatic cecum", "ascending colon", "hepatic flexure of colon", "transverse colon"}
BOTH_ROUTES = "HTA11_6801"
MIN_H, MIN_P = 50, 50
N_GENES, N_GS_UNIVERSE, N_PC, N_SEL, GS_SIZE, GS_T = 2000, 5000, 5, 50, 100, 2.0
C = dict(site7=1.0, site2=1.0, sex=1.0, cohort=1.0, comp=1.0, pb_pc=1.0, pb_genes=0.01, pb_sel50=0.1,
         gs_pooled=1.0, gs_fold=1.0)
EXPR = ["comp", "pb_pc", "pb_genes", "pb_sel50", "gs_pooled", "gs_fold"]
BASE = ["site7", "site2", "sex", "cohort"]
SEED = 0


def lcpm(c):
    c = np.asarray(c, dtype=np.float64)
    return np.log2(c / max(c.sum(), 1) * 1e6 + 1)


# ----------------------------------------------------------------------------- data
def load(pb_dir):
    pb_dir = Path(pb_dir)
    genes = {o: pd.read_csv(pb_dir / f"{o}_genes.tsv", sep="\t") for o in ["DIS", "VAL"]}
    common = sorted(set(genes["DIS"].gene_id) & set(genes["VAL"].gene_id))
    gname = genes["DIS"].set_index("gene_id").loc[common, "gene"].to_numpy()
    rows, LH, LP, CO = [], [], [], []
    extra = None
    for o in ["DIS", "VAL"]:
        gi = pd.Index(genes[o].gene_id).get_indexer(common)
        spec = pd.read_csv(pb_dir / f"{o}_specimens.tsv", sep="\t")
        comp = pd.read_csv(pb_dir / f"{o}_composition.tsv", sep="\t", index_col=0).reindex(columns=STATES, fill_value=0)
        X = sp.load_npz(pb_dir / f"{o}_pb_specimen.npz").tocsr()
        rix = pd.Series(np.arange(X.shape[0]),
                        index=pd.read_csv(pb_dir / f"{o}_pb_specimen_rows.tsv", sep="\t").specimen.to_numpy())

        def pool(specs):
            return np.asarray(X[rix[list(specs)].to_numpy()].sum(0)).ravel()[gi]

        for d, g in spec.groupby("donor_id"):
            ns = g[g.route == "normal"]
            if ns.n_cells.sum() < MIN_H:
                continue
            routes = [r for r in ["conventional", "serrated"] if g[g.route == r].n_cells.sum() >= MIN_P]
            if not routes:
                continue
            hc = comp.loc[ns["HTAN Specimen ID"]].sum(0).to_numpy(float)
            clr = np.log(hc + 0.5)
            clr -= clr.mean()
            rec = dict(obj=o, donor=d, tissue=g.tissue.iloc[0], sex=g.sex.iloc[0], healthy_cells=int(ns.n_cells.sum()),
                       healthy_specimens=len(ns))
            lh = lcpm(pool(ns["HTAN Specimen ID"]))
            if len(routes) > 1:
                assert d == BOTH_ROUTES, d
                extra = dict(rec, route="both", polyp_types="+".join(sorted(g[g.route != "normal"].Polyp_Type.unique())),
                             lh=lh, clr=clr)
                continue
            r = routes[0]
            ps = g[g.route == r]
            rows.append(dict(rec, route=r, polyp_types=",".join(sorted(ps.Polyp_Type.unique())),
                             polyp_cells=int(ps.n_cells.sum())))
            LH.append(lh)
            LP.append(lcpm(pool(ps["HTAN Specimen ID"])))
            CO.append(clr)
    meta = pd.DataFrame(rows)
    meta["site2"] = np.where(meta.tissue.isin(PROXIMAL), "proximal", "distal")
    meta["y"] = (meta.route == "serrated").astype(int)
    if extra is not None:
        extra["site2"] = "proximal" if extra["tissue"] in PROXIMAL else "distal"
    return meta, np.stack(LH), np.stack(LP), np.stack(CO), np.asarray(common), np.asarray(gname), extra


# ----------------------------------------------------------------------------- folds
def center(V, objs, tr):
    V = V.astype(np.float64).copy()
    for o in np.unique(objs):
        m = objs == o
        ref = m & tr if (m & tr).any() else m        # test-only cohort: centred on its own rows (inputs only)
        V[m] -= V[ref].mean(0)
    return V


def standardise(V, tr):
    return V / (V[tr].std(0) + 1e-9)


def onehot(vals, levels):
    return (np.asarray(vals)[:, None] == np.asarray(levels)[None, :]).astype(float)


def site_design(meta_sub, tr):
    """Effect-coded tissue (levels present in training) + cohort indicator; intercept included."""
    lv = sorted(meta_sub.tissue[tr].unique())
    cols = [np.ones(len(meta_sub))]
    if len(lv) > 1:
        oh = onehot(meta_sub.tissue, lv)
        ref = oh[:, -1:]
        cols += list((oh[:, :-1] - ref).T)           # absent level -> all zero -> grand mean of levels
    objs = meta_sub.obj.to_numpy()
    if len(np.unique(objs[tr])) > 1:
        cols.append((objs == "VAL").astype(float))
    return np.stack(cols, 1)


class Resid:
    def __init__(self, D, tr):
        self.tr = tr
        self.B = np.linalg.pinv(D[tr])
        self.D = D

    def __call__(self, V):
        return V - self.D @ (self.B @ V[self.tr])


def gs_scores(Z, sets):
    return np.stack([Z[:, s].mean(1) if len(s) else np.zeros(len(Z)) for s in sets], 1)


def prep_fold(meta_sub, LH, LP, CO, gname, pooled_sets, tr):
    """Label-free part of one fold. tr: boolean training mask over meta_sub rows."""
    objs = meta_sub.obj.to_numpy()
    bad = pd.Index(gname).str.startswith(("MT-", "RPL", "RPS"))
    f = dict(tr=tr)
    # baselines
    tis_lv = sorted(meta_sub.tissue.unique())
    f["site7"] = onehot(meta_sub.tissue, tis_lv)
    f["site2"] = (meta_sub.site2 == "proximal").to_numpy(float)[:, None]
    f["sex"] = (meta_sub.sex == "female").to_numpy(float)[:, None]
    f["cohort"] = (objs == "VAL").astype(float)[:, None]
    # expression, label-free parts
    m = LH[tr].mean(0)
    m[bad] = -np.inf
    g = np.sort(np.argsort(-m)[:N_GENES])
    Hc = center(LH[:, g], objs, tr)
    Hz = standardise(Hc, tr)
    rs = Resid(site_design(meta_sub, tr), tr)
    Cc = standardise(center(CO, objs, tr), tr)
    # gene-set universe and shift matrix (training people only; the test person's polyp is not read)
    m2 = (LH[tr].mean(0) + LP[tr].mean(0)) / 2
    m2[bad] = -np.inf
    gu = np.sort(np.argsort(-m2)[:N_GS_UNIVERSE])
    Uz = standardise(center(LH[:, gu], objs, tr), tr)
    f["shift"] = (LP[tr][:, gu] - LH[tr][:, gu])
    f["Uz"], f["rUz_resid"] = Uz, rs
    # pooled sets: z over all common genes needed
    allz = {}
    for k, idx in pooled_sets.items():
        allz[k] = standardise(center(LH[:, idx], objs, tr), tr).mean(1)
    gsp = np.c_[allz["conv"], allz["serr"]]

    def pcs(V):
        p = PCA(N_PC, random_state=SEED).fit(V[tr]).transform(V)
        return standardise(p, tr)

    def rot(V):
        U, S, Vt = np.linalg.svd(V[tr], full_matrices=False)
        return V @ Vt.T                              # exact: L2 penalty is rotation-invariant in the row space

    rHz = standardise(rs(Hz), tr)
    f["comp"] = Cc
    f["pb_pc"] = pcs(Hc)
    f["pb_genes"] = rot(Hz)
    f["pb_sel50_X"] = Hz
    f["gs_pooled"] = standardise(gsp, tr)
    f["r_comp"] = standardise(rs(Cc), tr)
    f["r_pb_pc"] = pcs(rs(Hc))
    f["r_pb_genes"] = rot(rHz)
    f["r_pb_sel50_X"] = rHz
    f["r_gs_pooled"] = standardise(rs(gsp), tr)
    f["gene_idx"] = g
    return f


def fold_sets(shift, ytr):
    t = {}
    for lab in (0, 1):
        S = shift[ytr == lab]
        t[lab] = S.mean(0) / (S.std(0, ddof=1) / np.sqrt(len(S)) + 1e-9) if len(S) > 2 else np.zeros(S.shape[1])
    out = []
    for a, b in ((0, 1), (1, 0)):
        d = np.where(t[a] > GS_T, t[a] - t[b], -np.inf)
        k = min(GS_SIZE, int(np.isfinite(d).sum()))
        out.append(np.argsort(-d)[:k])
    return out


def welch_top(X, y, k):
    a, b = X[y == 0], X[y == 1]
    t = (b.mean(0) - a.mean(0)) / np.sqrt(b.var(0, ddof=1) / len(b) + a.var(0, ddof=1) / len(a) + 1e-12)
    return np.argsort(-np.abs(t))[:k]


def fit_predict(Xtr, ytr, Xte, c):
    if len(np.unique(ytr)) < 2:
        return np.full(len(Xte), ytr.mean())
    lr = LogisticRegression(C=c, class_weight="balanced", max_iter=2000)
    return lr.fit(Xtr, ytr).predict_proba(Xte)[:, 1]


def run_fold(f, y, models):
    """Out-of-fold P(serrated) for the test rows of one fold, every model; y = full label vector."""
    tr = f["tr"]
    te = ~tr
    ytr = y[tr]
    out = {}
    for mname in models:
        base = mname[2:] if mname.startswith("r_") else mname
        if base in ("pb_sel50",):
            X = f[mname + "_X"]
            sel = welch_top(X[tr], ytr, N_SEL)
            X = standardise(X[:, sel], tr)
        elif base == "gs_fold":
            sets = fold_sets(f["shift"], ytr)
            X = gs_scores(f["Uz"], sets)
            if mname.startswith("r_"):
                X = f["rUz_resid"](X)
            X = standardise(X, tr)
        else:
            X = f[mname]
        out[mname] = fit_predict(X[tr], ytr, X[te], C[base])
    return out


def predict_all(folds, y, models):
    P = {m: np.full(len(y), np.nan) for m in models}
    for f in folds:
        res = run_fold(f, y, models)
        te = ~f["tr"]
        for m in models:
            P[m][te] = res[m]
    return P


def metrics(y, p, mask=None):
    if mask is not None:
        y, p = y[mask], p[mask]
    if len(np.unique(y)) < 2:
        return np.nan, np.nan
    return roc_auc_score(y, p), balanced_accuracy_score(y, (p > 0.5).astype(int))


def shuffle(y, strata, rng):
    y2 = y.copy()
    for s in np.unique(strata):
        i = np.where(strata == s)[0]
        y2[i] = y[rng.permutation(i)]
    return y2


def perm_chunk(folds, y, models, strata, eval_mask, seeds, kind):
    rows = []
    for s in seeds:
        rng = np.random.default_rng(s)
        yp = y.copy()
        if eval_mask is None:                     # LOPO: permute everyone, evaluate on permuted labels
            yp = shuffle(y, strata, rng)
            P = predict_all(folds, yp, models)
            ev = yp
        else:                                     # transfer: permute training labels only
            tr = ~eval_mask
            yp[tr] = shuffle(y[tr], strata[tr], rng)
            P = predict_all(folds, yp, models)
            ev = y
        for m in models:
            a, b = metrics(ev, P[m], eval_mask)
            rows.append(dict(null=kind, perm=s, model=m, auroc=a, bal_acc=b))
    return rows


def boot_ci(y, p, n_boot, rng):
    n = len(y)
    au, ba = [], []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        if len(np.unique(y[i])) < 2:
            continue
        au.append(roc_auc_score(y[i], p[i]))
        ba.append(balanced_accuracy_score(y[i], (p[i] > 0.5).astype(int)))
    q = lambda v: (np.percentile(v, 2.5), np.percentile(v, 97.5)) if v else (np.nan, np.nan)
    return q(au), q(ba)


# ----------------------------------------------------------------------------- genes
def bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def gene_table(meta, LH, gname, gid):
    bad = pd.Index(gname).str.startswith(("MT-", "RPL", "RPS"))
    m = LH.mean(0)
    m[bad] = -np.inf
    g = np.sort(np.argsort(-m)[:N_GENES])
    Y = LH[:, g]
    y = meta.y.to_numpy(float)
    val = (meta.obj == "VAL").to_numpy(float)
    lv = sorted(meta.tissue.unique())
    tis = onehot(meta.tissue, lv)[:, 1:]
    out = pd.DataFrame(dict(gene_id=gid[g], gene=gname[g]))
    for tag, D in [("unadj", np.c_[np.ones(len(y)), y, val]), ("site_adj", np.c_[np.ones(len(y)), y, val, tis])]:
        B, *_ = np.linalg.lstsq(D, Y, rcond=None)
        R = Y - D @ B
        dof = len(y) - np.linalg.matrix_rank(D)
        s2 = (R ** 2).sum(0) / dof
        se = np.sqrt(s2 * np.linalg.pinv(D.T @ D)[1, 1])
        t = B[1] / se
        p = 2 * stats.t.sf(np.abs(t), dof)
        out[f"diff_serr_minus_conv_{tag}"] = B[1]
        out[f"t_{tag}"] = t
        out[f"p_{tag}"] = p
        out[f"fdr_{tag}"] = bh(p)
    return out.sort_values("p_site_adj")


# ----------------------------------------------------------------------------- main
def main(pb_dir, pooled_dir, out_dir, test=False):
    t0 = time.time()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    n_perm, n_boot = (20, 100) if test else (1000, 2000)
    n_jobs = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    meta, LH, LP, CO, gid, gname, extra = load(pb_dir)
    meta.to_csv(out_dir / f"e1_people{tag}.tsv", sep="\t", index=False)
    cnt = []
    for col in ["tissue", "site2", "sex", "obj", "polyp_types"]:
        ct = pd.crosstab(meta[col], meta.route)
        for k, r in ct.iterrows():
            cnt.append(dict(variable=col, level=k, conventional=int(r.get("conventional", 0)),
                            serrated=int(r.get("serrated", 0))))
    ct2 = pd.crosstab([meta.site2, meta.tissue], meta.route)
    pd.DataFrame(cnt).to_csv(out_dir / f"e1_counts{tag}.tsv", sep="\t", index=False)
    # How much does site (or sex) tell route without any cross-validation? (exact / chi-square tests)
    assoc = []
    for col, sub in [("site2", meta), ("sex", meta), ("obj", meta), ("tissue", meta),
                     ("site2", meta[meta.route == "serrated"].assign(route=lambda d: d.polyp_types))]:
        ct = pd.crosstab(sub[col], sub.route)
        if ct.shape == (2, 2):
            odds, p = stats.fisher_exact(ct.to_numpy())
            test_name = "Fisher exact"
        else:
            chi2, p, *_ = stats.chi2_contingency(ct.to_numpy())
            test_name, odds = "chi-square", np.nan
        chi2v = stats.chi2_contingency(ct.to_numpy(), correction=False)[0]
        assoc.append(dict(variable=col, outcome="route" if sub is meta else "HP vs SSL (serrated only)",
                          table=ct.to_dict(), test=test_name, odds_ratio=odds, p=p,
                          cramers_v=np.sqrt(chi2v / (ct.to_numpy().sum() * (min(ct.shape) - 1)))))
    pd.DataFrame(assoc).to_csv(out_dir / f"e1_site_assoc{tag}.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(assoc).drop(columns="table").round(4).to_string(index=False), flush=True)
    print(f"people {len(meta)} ({meta.route.value_counts().to_dict()}); dropped from fits: "
          f"{extra['donor'] if extra else None}\n{ct2}", flush=True)
    rc = pd.read_csv(Path(pooled_dir) / "route_compare_POOL_all.tsv", sep="\t")
    gpos = pd.Series(np.arange(len(gid)), index=gid)
    pooled_sets = {
        "conv": gpos.reindex(rc.gene_id[(rc.category == "conventional-specific") & (rc.log2FoldChange_conv > 0)]).dropna().astype(int).to_numpy(),
        "serr": gpos.reindex(rc.gene_id[(rc.category == "serrated-specific") & (rc.log2FoldChange_serr > 0)]).dropna().astype(int).to_numpy()}
    print("pooled up sets (genes found):", {k: len(v) for k, v in pooled_sets.items()}, flush=True)

    analyses = {
        "DIS": meta.obj == "DIS", "VAL": meta.obj == "VAL", "POOL": np.ones(len(meta), bool),
        "POOL_min100": meta.healthy_cells >= 100, "PROX": meta.site2 == "proximal", "DIST": meta.site2 == "distal",
        "DIS->VAL": np.ones(len(meta), bool)}
    pred_rows, null_rows, summ = [], [], []
    rng_b = np.random.default_rng(SEED + 1)
    for an, sel in analyses.items():
        sel = np.asarray(sel)
        ms = meta[sel].reset_index(drop=True)
        y = ms.y.to_numpy()
        models = BASE + EXPR + ["r_" + e for e in EXPR]
        if ms.obj.nunique() < 2:
            models = [m for m in models if m != "cohort"]
        if an == "DIS->VAL":
            models = [m for m in models if m != "cohort"]
            trmask = (ms.obj == "DIS").to_numpy()
            folds = [prep_fold(ms, LH[sel], LP[sel], CO[sel], gname, pooled_sets, trmask)]
            eval_mask = ~trmask
        else:
            folds = [prep_fold(ms, LH[sel], LP[sel], CO[sel], gname, pooled_sets, np.arange(len(ms)) != i)
                     for i in range(len(ms))]
            eval_mask = None
        P = predict_all(folds, y, models)
        for m in models:
            for i in (np.where(eval_mask)[0] if eval_mask is not None else range(len(ms))):
                pred_rows.append(dict(analysis=an, model=m, donor=ms.donor[i], obj=ms.obj[i], route=ms.route[i],
                                      tissue=ms.tissue[i], p_serrated=P[m][i]))
        strata = {"global": ms.obj.to_numpy(), "site": (ms.obj + "|" + ms.tissue).to_numpy()}
        nulls = []
        for kind, st in strata.items():
            seeds = np.arange(n_perm) + (0 if kind == "global" else 10 ** 6)
            chunks = np.array_split(seeds, max(1, n_jobs * 4))
            res = Parallel(n_jobs=n_jobs)(delayed(perm_chunk)(folds, y, models, st, eval_mask, c, kind)
                                          for c in chunks if len(c))
            nulls += [r for rr in res for r in rr]
        N = pd.DataFrame(nulls)
        N["analysis"] = an
        null_rows.append(N)
        ye = y[eval_mask] if eval_mask is not None else y
        for m in models:
            pe = P[m][eval_mask] if eval_mask is not None else P[m]
            a, b = metrics(ye, pe)
            (alo, ahi), (blo, bhi) = boot_ci(ye, pe, n_boot, rng_b)
            row = dict(analysis=an, model=m, n=len(ye), n_conv=int((ye == 0).sum()), n_serr=int((ye == 1).sum()),
                       auroc=a, auroc_lo=alo, auroc_hi=ahi, bal_acc=b, bal_acc_lo=blo, bal_acc_hi=bhi)
            for kind in strata:
                nn = N[(N.null == kind) & (N.model == m)]
                row[f"null_{kind}_auroc_q05"] = nn.auroc.quantile(0.05)
                row[f"null_{kind}_auroc_median"] = nn.auroc.median()
                row[f"null_{kind}_auroc_q95"] = nn.auroc.quantile(0.95)
                row[f"p_{kind}_auroc"] = (1 + (nn.auroc >= a).sum()) / (1 + nn.auroc.notna().sum())
                row[f"null_{kind}_bal_acc_median"] = nn.bal_acc.median()
                row[f"p_{kind}_bal_acc"] = (1 + (nn.bal_acc >= b).sum()) / (1 + nn.bal_acc.notna().sum())
            summ.append(row)
        S = pd.DataFrame([r for r in summ if r["analysis"] == an])
        print(f"\n== {an}: n={len(ye)} ({int((ye == 0).sum())} conv / {int((ye == 1).sum())} serr)  "
              f"[{time.time() - t0:.0f}s]", flush=True)
        print(S[["model", "auroc", "auroc_lo", "auroc_hi", "bal_acc", "null_global_auroc_q95", "p_global_auroc",
                 "null_site_auroc_q95", "p_site_auroc"]].round(3).to_string(index=False), flush=True)

    pd.DataFrame(pred_rows).to_csv(out_dir / f"e1_pred{tag}.tsv", sep="\t", index=False)
    pd.concat(null_rows).to_csv(out_dir / f"e1_null{tag}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(summ).to_csv(out_dir / f"e1_summary{tag}.tsv", sep="\t", index=False, float_format="%.4f")

    gt = gene_table(meta, LH, gname, gid)
    gt.to_csv(out_dir / f"e1_genes{tag}.tsv", sep="\t", index=False, float_format="%.4g")
    print("\ngenes, site-adjusted, top 15:\n", gt.head(15)[["gene", "diff_serr_minus_conv_site_adj", "t_site_adj",
                                                          "p_site_adj", "fdr_site_adj", "p_unadj", "fdr_unadj"]].round(4).to_string(index=False))
    print("genes with FDR < 0.1: unadjusted", int((gt.fdr_unadj < 0.1).sum()), "site-adjusted", int((gt.fdr_site_adj < 0.1).sum()))

    # HTA11_6801 (both routes): scored by models trained on all pooled people and on DIS people
    if extra is not None:
        rows = []
        # POOL only: a DIS-only model would have to centre the single VAL person on itself
        for an, sel in [("POOL", np.ones(len(meta), bool))]:
            ms = pd.concat([meta[sel], pd.DataFrame([dict(obj=extra["obj"], donor=extra["donor"], tissue=extra["tissue"],
                                                          sex=extra["sex"], site2=extra["site2"], y=-1)])],
                           ignore_index=True)
            LHx = np.vstack([LH[sel], extra["lh"]])
            LPx = np.vstack([LP[sel], extra["lh"]])      # placeholder row, never read for the test person
            COx = np.vstack([CO[sel], extra["clr"]])
            tr = np.arange(len(ms)) < sel.sum()
            f = prep_fold(ms, LHx, LPx, COx, gname, pooled_sets, tr)
            models = BASE + EXPR + ["r_" + e for e in EXPR]
            yy = ms.y.to_numpy().copy()
            res = run_fold(f, yy, models)
            for m in models:
                rows.append(dict(trained_on=an, model=m, donor=extra["donor"], tissue=extra["tissue"],
                                 polyp_types=extra["polyp_types"], p_serrated=float(res[m][0])))
        pd.DataFrame(rows).to_csv(out_dir / f"e1_6801{tag}.tsv", sep="\t", index=False, float_format="%.4f")
        print("\nHTA11_6801 P(serrated):", pd.DataFrame(rows).pivot(index="model", columns="trained_on",
                                                                    values="p_serrated").round(3).to_string())
    print(f"done in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:3], test="--test" in sys.argv)
