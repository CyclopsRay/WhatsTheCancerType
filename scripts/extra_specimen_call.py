"""Extra H1 — detection recast at the specimen level: "is this biopsy a polyp, and which route?"

Two stages.

  cells    (Slurm, CPU, ~10 min)  python extra_specimen_call.py cells DATA_DIR CELLS_DIR OUT [--test]
    1. Per-cell counts for a gene panel (union of every leave-one-person-out route-specific gene set
       of the pooled DIS + VAL paired fit, plus 10 textbook markers): OUT/h1_panel_{OBJ}.npz,
       OUT/h1_panel_genes.tsv. Rows = the object's cell table restricted to normal / conventional /
       serrated (the `row` index of detect_common).
    2. A one-specimen own reference that the saved runs do not have: per held-out person (same
       eligible people and PCA space as detect_supervised.py: 2,000 HVGs of the training people,
       z-scored, 50 PCs), the largest healthy specimen A is split at random (seed crc32(donor))
       into 50 % reference, 25 % calibration, 25 % held out. Score = mean distance to the 15 nearest
       reference cells. A second healthy specimen B never enters the reference, so B vs polyp is
       the fair own-reference comparison. OUT/h1_own1_cells.tsv.gz.

  analyse  (login node, ~1 min)  python extra_specimen_call.py analyse DERIVED OUT [--test]
    Specimen summaries from per-cell scores (higher = less healthy) with a held-out calibration set:
      frac05  share of the specimen's cells beyond the calibration 95th percentile (conformal p <= 0.05)
      bh10    share flagged at BH 10 % (BH within the specimen)
      glass   (mean score - calibration mean) / calibration SD
    Configurations
      own reference (person's healthy cells): calibration = held-out cells of specimen A only.
        pca_own1     NEW, reference = half of A; B is outside the reference (fair)
        q_err_own    query healthy depth-calibrated error (D2 primary); reference = half of all the
                     person's healthy cells, so B is partly inside the reference (favours B)
        q_dist_own   query all, all-cell distance to own healthy (D1 best); same caveat
        pca_own_all  D3 PCA twin of q_dist_own; same caveat
      other-people reference (one-biopsy setting): calibration = pooled healthy cells of the other
        eligible people of the same object, each scored as held out in its own fold (cross-fitted).
        pca_knn      D3 PCA-kNN to the training people's healthy cells
        recon_err    recon `all` built-in depth-calibrated error
        recon_lat    recon `hvg_all` latent distance
        sup_lr       D3 logistic regression trained on other people's labels (reference ceiling)
    Units: polyp specimens; healthy units = A_ho (held-out cells of the reference specimen, circular)
    and B (second healthy specimen, >= 50 cells) for own reference; every healthy specimen
    (>= 50 cells) for other-people reference.
    Evaluation: pooled specimen AUROC (person bootstrap CI), leave-one-person-out thresholds fixed on
    the other people's healthy units (95th percentile) or Youden on the other people's units.
    Route call per polyp specimen: signed mean z of the conventional-only minus serrated-only gene
    set, z against other people's healthy specimens (same object), sets refit without the person
    (core C2 refits); whole specimen, flagged cells only, and own-healthy delta; marker baseline.
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, wilcoxon
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))

MARKERS = {"conventional": ["LGR5", "ASCL2", "AXIN2", "NKD1", "APCDD1"],
           "serrated": ["MUC5AC", "TFF1", "ANXA10", "CTSE", "AQP5"]}
MIN_UNIT, MIN_FLAG = 50, 20
ROUTES2 = ["conventional", "serrated"]


# ----------------------------------------------------------------------------- gene sets
def lopo_gene_sets(derived):
    """{key: {"conventional": Series gene_id -> sign, "serrated": ...}} for key = FULL or a dropped person."""
    from paired_analysis import route_compare
    L = Path(derived) / "core" / "lopo"
    genes = pd.read_csv(L / "lopo_POOL_genes.tsv", sep="\t")
    T = {r: {c: pd.read_csv(L / f"lopo_POOL_{r}_{c}.tsv.gz", sep="\t", index_col=0)
             for c in ["log2FoldChange", "lfcSE", "padj"]} for r in ROUTES2}

    def frame(t, k):
        return pd.DataFrame({c: t[c][k] for c in t})
    people = sorted((set(T["conventional"]["padj"].columns) | set(T["serrated"]["padj"].columns)) - {"FULL"})
    out = {}
    for k in ["FULL"] + people:
        fc = frame(T["conventional"], k if k in T["conventional"]["padj"].columns else "FULL")
        fs = frame(T["serrated"], k if k in T["serrated"]["padj"].columns else "FULL")
        rc = route_compare(fc, fs, genes)
        out[k] = {"conventional": np.sign(rc.loc[rc.category == "conventional-specific", "log2FoldChange_conv"]),
                  "serrated": np.sign(rc.loc[rc.category == "serrated-specific", "log2FoldChange_serr"])}
    return out, genes


# ----------------------------------------------------------------------------- stage 1 (Slurm)
def stage_cells(data_dir, cells_dir, out, test=False):
    import h5py
    from sklearn.neighbors import NearestNeighbors
    from next_common import OBJECTS, SEED, load_object
    from detect_supervised import fit_space, eligible, MAX_TRAIN, KNN
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    derived = Path(cells_dir).parent
    sets, genes = lopo_gene_sets(derived)
    panel = set()
    for k, s in sets.items():
        panel |= set(s["conventional"].index) | set(s["serrated"].index)
    name2id = genes.drop_duplicates("gene").set_index("gene")["gene_id"]
    for r, ms in MARKERS.items():
        panel |= set(name2id.reindex(ms).dropna())
    print("panel genes", len(panel), "; FULL set sizes",
          {r: len(sets["FULL"][r]) for r in ROUTES2}, flush=True)
    rng = np.random.default_rng(SEED)
    rows, panel_ids = [], None
    for obj in OBJECTS:
        X, obs, names = load_object(data_dir, cells_dir, obj)
        X = X.tocsr()
        with h5py.File(Path(data_dir) / OBJECTS[obj], "r") as h:
            ids = pd.Index(h["raw/var/_index"][:].astype(str))
        assert len(ids) == X.shape[1]
        if panel_ids is None:
            panel_ids = sorted(panel & set(ids))
        cols = ids.get_indexer(panel_ids)
        P = X[:, np.where(cols >= 0, cols, 0)].tocsc()
        if (cols < 0).any():  # gene absent from this object: zero column
            P = sp.csc_matrix(P.multiply((cols >= 0).astype(np.float32)[None, :]))
        sp.save_npz(out / f"h1_panel_{obj}{tag}.npz", P.tocsr())
        print(obj, "panel matrix", P.shape, "missing genes", int((cols < 0).sum()), flush=True)
        people = eligible(obs)[:2] if test else eligible(obs)
        names = pd.Index(names).astype(str)
        for p in people:
            pool = np.where((obs.donor_id != p).to_numpy())[0]
            if len(pool) > MAX_TRAIN:
                pool = np.sort(rng.choice(pool, MAX_TRAIN, replace=False))
            score = fit_space(X[pool], (obs.route.to_numpy()[pool] != "normal").astype(int), names, rng)
            te = np.where((obs.donor_id == p).to_numpy())[0]
            _, _, Q = score(X[te])
            c = obs.iloc[te][["HTAN Specimen ID", "donor_id", "route", "Cell_Type"]].copy()
            c["object"], c["row"] = obj, te
            h = c[c.route == "normal"]["HTAN Specimen ID"].value_counts()
            A = np.where((c["HTAN Specimen ID"] == h.index[0]).to_numpy())[0]
            perm = np.random.default_rng(zlib.crc32(p.encode())).permutation(A)
            n1, n2 = len(A) // 2, len(A) // 2 + len(A) // 4
            role = np.where(c.route.to_numpy() == "normal", "other_healthy", "polyp").astype(object)
            role[perm[:n1]], role[perm[n1:n2]], role[perm[n2:]] = "A_ref", "A_cal", "A_ho"
            nn = NearestNeighbors(n_neighbors=KNN).fit(Q[perm[:n1]])
            d = np.full(len(te), np.nan)
            m = role != "A_ref"
            d[m] = nn.kneighbors(Q[m])[0].mean(1)
            c["role"], c["pca_own1"] = role, d
            rows.append(c)
            print(obj, p, "A", h.index[0], len(A), "healthy specimens", len(h), "cells", len(te), flush=True)
    pd.DataFrame({"gene_id": panel_ids}).merge(genes, on="gene_id", how="left").to_csv(
        out / f"h1_panel_genes{tag}.tsv", sep="\t", index=False)
    pd.concat(rows, ignore_index=True).to_csv(out / f"h1_own1_cells{tag}.tsv.gz", sep="\t", index=False)
    print("done", flush=True)


# ----------------------------------------------------------------------------- stage 2 helpers
def conformal_p(cal, s):
    cal = np.sort(np.asarray(cal))
    return (1 + len(cal) - np.searchsorted(cal, s, side="left")) / (len(cal) + 1)


def bh_share(p, q=0.10):
    m = len(p)
    ps = np.sort(p)
    ok = np.where(ps <= q * np.arange(1, m + 1) / m)[0]
    return (ok.max() + 1) / m if len(ok) else 0.0, (p <= ps[ok.max()]) if len(ok) else np.zeros(m, bool)


def summarise(unit_scores, cal):
    p = conformal_p(cal, unit_scores)
    share, flag = bh_share(p)
    return dict(frac05=float((p <= 0.05).mean()), bh10=share,
                glass=float((unit_scores.mean() - cal.mean()) / cal.std())), flag


def split_rng(idx, donor, frac=0.5):
    perm = np.random.default_rng(zlib.crc32(donor.encode()) + 7).permutation(idx)
    k = int(len(idx) * frac)
    return np.sort(perm[:k]), np.sort(perm[k:])


def own_units(g, col, fixed_roles=False):
    """g: one person's cells with score col (NaN = not scored). Yields (unit, kind, specimen, idx) and cal idx."""
    g = g[g[col].notna()]
    spec, route = g["HTAN Specimen ID"].to_numpy(), g.route.to_numpy()
    if fixed_roles:  # pca_own1: roles from the Slurm stage
        role = g.role.to_numpy()
        A = g.loc[role == "A_cal", "HTAN Specimen ID"].iloc[0]
        cal = np.where(role == "A_cal")[0]
        units = [("A_ho", A, np.where(role == "A_ho")[0])]
    else:
        hc = pd.Series(spec[route == "normal"]).value_counts()
        A = hc.index[0]
        cal, ho = split_rng(np.where(spec == A)[0], g.donor_id.iloc[0])
        units = [("A_ho", A, ho)]
    for s in pd.unique(spec[(route == "normal") & (spec != A)]):
        ix = np.where(spec == s)[0]
        if len(ix) >= MIN_UNIT:
            units.append(("B", s, ix))
    for s in pd.unique(spec[route != "normal"]):
        units.append(("polyp", s, np.where(spec == s)[0]))
    return g, cal, units


def auc_ci(y, s, person, B=1000, seed=0):
    y, s, person = np.asarray(y), np.asarray(s), np.asarray(person)
    a = roc_auc_score(y, s)
    ppl = np.unique(person)
    rng = np.random.default_rng(seed)
    bs = []
    idx = {p: np.where(person == p)[0] for p in ppl}
    for _ in range(B):
        take = np.concatenate([idx[p] for p in rng.choice(ppl, len(ppl), replace=True)])
        if len(np.unique(y[take])) == 2:
            bs.append(roc_auc_score(y[take], s[take]))
    return a, np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def youden(y, s):
    best, thr = -1, np.inf
    for t in np.unique(s):
        j = (s[y == 1] >= t).mean() - (s[y == 0] >= t).mean()
        if j > best:
            best, thr = j, t
    return thr


# ----------------------------------------------------------------------------- stage 2
def stage_analyse(derived, out, test=False):
    import detect_common as dc
    derived, out = Path(derived), Path(out)
    tag = "_test" if test else ""
    obs = {o: dc.cell_table(derived, o) for o in ["DIS", "VAL"]}
    elig = {o: dc.eligible(obs[o]) for o in obs}

    # ---- per-cell score tables, each with object, row, donor_id, route, Cell_Type, specimen
    def with_spec(t):
        t = t.copy()
        t["HTAN Specimen ID"] = pd.concat([pd.Series(obs[o]["HTAN Specimen ID"].to_numpy()[g.row.to_numpy()], index=g.index)
                                           for o, g in t.groupby("object", sort=False)]).reindex(t.index)
        return t

    tabs = {}
    own1 = pd.read_csv(out / f"h1_own1_cells{tag}.tsv.gz", sep="\t")
    tabs["pca_own1"] = (own1, "pca_own1", "own")
    qh, _ = dc.load_query(derived, "healthy", obs)
    qh = qh[qh.setting == "lopo"]
    tabs["q_err_own"] = (qh, "own_recon_cal", "own")
    qa, _ = dc.load_query(derived, "all", obs)
    qa = qa[qa.setting == "lopo"]
    tabs["q_dist_own"] = (qa, "all_dist_own", "own")
    sup = dc.load_supervised(derived, obs)
    sup = with_spec(sup[sup.setting == "lopo"])
    tabs["pca_own_all"] = (sup, "pca_own_all", "own")
    tabs["pca_knn"] = (sup, "pca_knn", "other")
    tabs["sup_lr"] = (sup, "sup_lr", "other")
    rall = dc.load_recon(derived, "all", obs)
    tabs["recon_err"] = (rall, "recon_cal", "other")
    rhv = dc.load_recon(derived, "hvg_all", obs)
    tabs["recon_lat"] = (rhv, "latent", "other")
    if test:
        keep = set(own1.donor_id)
        tabs = {k: (t[t.donor_id.isin(keep)], c, r) for k, (t, c, r) in tabs.items()}

    # ---- specimen units and summaries
    U, FLAGS = [], {}
    for cfg, (t, col, ref) in tabs.items():
        if ref == "own":
            for (o, p), g in t.groupby(["object", "donor_id"], sort=False):
                g = g.reset_index(drop=True)
                g, cal, units = own_units(g, col, fixed_roles=(cfg == "pca_own1"))
                v = g[col].to_numpy()
                for kind, s, ix in units:
                    summ, flag = summarise(v[ix], v[cal])
                    U.append(dict(config=cfg, ref=ref, object=o, donor=p, specimen=s, kind=kind,
                                  route=g.route.to_numpy()[ix[0]], n_cells=len(ix), n_cal=len(cal), **summ))
                    FLAGS[(cfg, s)] = (o, g.row.to_numpy()[ix], flag)
        else:
            for o, to in t.groupby("object", sort=False):
                hv = {p: g.loc[g.route == "normal", col].to_numpy() for p, g in to.groupby("donor_id")}
                for p, g in to.groupby("donor_id", sort=False):
                    cal = np.concatenate([hv[q] for q in hv if q != p])
                    g = g.reset_index(drop=True)
                    v, spec = g[col].to_numpy(), g["HTAN Specimen ID"].to_numpy()
                    for s in pd.unique(spec):
                        ix = np.where(spec == s)[0]
                        r = g.route.to_numpy()[ix[0]]
                        if r == "normal" and len(ix) < MIN_UNIT:
                            continue
                        summ, flag = summarise(v[ix], cal)
                        U.append(dict(config=cfg, ref=ref, object=o, donor=p, specimen=s,
                                      kind="polyp" if r != "normal" else "healthy", route=r,
                                      n_cells=len(ix), n_cal=len(cal), **summ))
                        FLAGS[(cfg, s)] = (o, g.row.to_numpy()[ix], flag)
    U = pd.DataFrame(U)
    # new-cell share per specimen (labels used only for description)
    allc = pd.concat(obs.values(), ignore_index=True)
    ns = allc.groupby("HTAN Specimen ID").agg(n_spec=("Cell_Type", "size"),
                                              asc=("Cell_Type", lambda x: (x == "ASC").mean()),
                                              ssc=("Cell_Type", lambda x: (x == "SSC").mean()))
    U = U.join(ns, on="specimen")
    U["new_share"] = np.where(U.route == "serrated", U.ssc, np.where(U.route == "conventional", U.asc, np.nan))
    # same-unit comparison: other-people scores on exactly the B specimens of the fair own reference
    bset = set(U.loc[(U.config == "pca_own1") & (U.kind == "B"), "specimen"])
    extra = U[(U.ref == "other") & (U.kind == "healthy") & U.specimen.isin(bset)].assign(kind="Bset")
    U = pd.concat([U, extra], ignore_index=True)

    # ---- leave-one-person-out thresholds and effect sizes
    HK = {"own": ["A_ho", "B"], "other": ["healthy"]}
    for hk in ["A_ho", "B", "healthy", "Bset"]:
        for m in ["frac05", "bh10", "glass"]:
            for c in [f"{m}_thr95_{hk}", f"{m}_thrY_{hk}", f"{m}_z_{hk}"]:
                U[c] = np.nan
    for (cfg, hk), _ in U[U.kind != "polyp"].groupby(["config", "kind"]):
        sel_h = (U.config == cfg) & (U.kind == hk)
        sel = (U.config == cfg) & ((U.kind == hk) | (U.kind == "polyp"))
        for m in ["frac05", "bh10", "glass"]:
            for p in U.loc[sel, "donor"].unique():
                tr_h = U.loc[sel_h & (U.donor != p), m].to_numpy()
                tr = U[sel & (U.donor != p)]
                if len(tr_h) < 3:
                    continue
                thr95 = np.quantile(tr_h, 0.95)
                thrY = youden((tr.kind == "polyp").to_numpy().astype(int), tr[m].to_numpy())
                me = sel & (U.donor == p) & ((U.kind == hk) | (U.kind == "polyp"))
                z = (U.loc[me, m] - np.median(tr_h)) / (tr_h.std(ddof=1) + 1e-9)
                for c, val in [(f"{m}_thr95_{hk}", thr95), (f"{m}_thrY_{hk}", thrY)]:
                    U.loc[me, c] = val
                U.loc[me, f"{m}_z_{hk}"] = z
    U.to_csv(out / f"h1_units{tag}.tsv", sep="\t", index=False, float_format="%.5g")

    # ---- evaluation table
    E = []
    for (cfg, hk), _ in U[U.kind != "polyp"].groupby(["config", "kind"], sort=False):
        for route in ["any"] + ROUTES2:
            d = U[(U.config == cfg) & ((U.kind == hk) | ((U.kind == "polyp") & ((U.route == route) | (route == "any"))))]
            ppl_h = d[d.kind == hk].donor.unique()
            for m in ["frac05", "bh10", "glass"]:
                y = (d.kind == "polyp").to_numpy().astype(int)
                if len(np.unique(y)) < 2:
                    continue
                a, lo, hi = auc_ci(y, d[m].to_numpy(), d.donor.to_numpy())
                t95, tY = d[f"{m}_thr95_{hk}"], d[f"{m}_thrY_{hk}"]
                ok = t95.notna()
                pol, hea = (d.kind == "polyp") & ok, (d.kind == hk) & ok
                row = dict(config=cfg, ref=d.ref.iloc[0], healthy_kind=hk, route=route, metric=m,
                           n_polyp=int((d.kind == "polyp").sum()), n_polyp_people=d[d.kind == "polyp"].donor.nunique(),
                           n_healthy=int((d.kind == hk).sum()), n_healthy_people=len(ppl_h),
                           auroc=a, auroc_lo=lo, auroc_hi=hi,
                           sens95=(d.loc[pol, m] > t95[pol]).mean(), spec95=(d.loc[hea, m] <= t95[hea]).mean(),
                           sensY=(d.loc[pol, m] >= tY[pol]).mean(), specY=(d.loc[hea, m] < tY[hea]).mean(),
                           polyp_med=d.loc[d.kind == "polyp", m].median(), healthy_med=d.loc[d.kind == hk, m].median(),
                           healthy_max=d.loc[d.kind == hk, m].max(),
                           z_polyp_med=d.loc[d.kind == "polyp", f"{m}_z_{hk}"].median())
                E.append(row)
    E = pd.DataFrame(E)
    E.to_csv(out / f"h1_eval{tag}.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- paired within person: polyp vs B (own reference)
    P = []
    for cfg in U.config.unique():
        d = U[(U.config == cfg) & (U.ref == "own")]
        for p, g in d.groupby("donor"):
            b = g[g.kind == "B"]
            if not len(b):
                continue
            for _, r in g[g.kind == "polyp"].iterrows():
                P.append(dict(config=cfg, donor=p, specimen=r.specimen, route=r.route, new_share=r.new_share,
                              **{f"{m}_polyp": r[m] for m in ["frac05", "bh10", "glass"]},
                              **{f"{m}_B": b[m].iloc[0] for m in ["frac05", "bh10", "glass"]},
                              **{f"{m}_Aho": g.loc[g.kind == "A_ho", m].iloc[0] for m in ["frac05", "glass"]}))
    P = pd.DataFrame(P)
    if len(P):
        P["glass_diff"] = P.glass_polyp - P.glass_B
        P["frac05_diff"] = P.frac05_polyp - P.frac05_B
        P["frac05_ratio"] = P.frac05_polyp / P.frac05_B.clip(lower=1e-3)
    P.to_csv(out / f"h1_paired_B{tag}.tsv", sep="\t", index=False, float_format="%.4g")
    PS = []
    for cfg, g in P.groupby("config", sort=False):
        for m in ["frac05", "glass", "bh10"]:
            diff = g[f"{m}_polyp"] - g[f"{m}_B"]
            try:
                pw = wilcoxon(diff).pvalue
            except ValueError:
                pw = np.nan
            PS.append(dict(config=cfg, metric=m, n_pairs=len(g), n_people=g.donor.nunique(),
                           polyp_wins=int((diff > 0).sum()), med_polyp=g[f"{m}_polyp"].median(),
                           med_B=g[f"{m}_B"].median(), med_diff=diff.median(), wilcoxon_p=pw))
    PS = pd.DataFrame(PS)
    PS.to_csv(out / f"h1_paired_B_summary{tag}.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- small polyps: score vs new-cell share
    S = []
    for cfg, d in U[U.kind == "polyp"].groupby("config", sort=False):
        for route in ["any"] + ROUTES2:
            g = d if route == "any" else d[d.route == route]
            hk = HK[g.ref.iloc[0]][-1]
            rho, pr = spearmanr(g.new_share, g.frac05)
            rg, prg = spearmanr(g.new_share, g.glass)
            low = g.new_share < 0.05
            c95 = g.frac05 > g[f"frac05_thr95_{hk}"]
            S.append(dict(config=cfg, route=route, healthy_kind=hk, n=len(g), rho_frac05=rho, p_frac05=pr,
                          rho_glass=rg, p_glass=prg, n_low=int(low.sum()),
                          sens95_low=c95[low].mean() if low.any() else np.nan,
                          sens95_high=c95[~low].mean() if (~low).any() else np.nan,
                          frac05_med_low=g.frac05[low].median(), frac05_med_high=g.frac05[~low].median()))
    S = pd.DataFrame(S)
    S.to_csv(out / f"h1_small_polyps{tag}.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- route call
    R = route_calls(derived, out, obs, U, FLAGS, tag)

    pd.set_option("display.width", 250, "display.max_rows", 500, "display.max_columns", 40)
    print("== eval (frac05 / bh10 / glass)")
    print(E.round(3).to_string(index=False))
    print("== paired polyp vs B")
    print(PS.round(4).to_string(index=False))
    print("== small polyps")
    print(S.round(3).to_string(index=False))
    print("== route")
    print(R.round(3).to_string(index=False))


def route_calls(derived, out, obs, U, FLAGS, tag):
    sets, genes = lopo_gene_sets(derived)
    pg = pd.read_csv(out / f"h1_panel_genes{tag}.tsv", sep="\t")
    gid = pg.gene_id.to_numpy()
    pos = pd.Series(np.arange(len(gid)), index=gid)
    name2id = pg.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")["gene_id"]
    marker = {r: pd.Series(1.0, index=name2id.reindex(ms).dropna().to_numpy()) for r, ms in MARKERS.items()}
    print("marker genes found", {r: len(v) for r, v in marker.items()})
    M = {o: sp.load_npz(out / f"h1_panel_{o}{tag}.npz").tocsr() for o in obs}
    tot = {o: obs[o].total_counts.to_numpy() for o in obs}

    def pb(o, rows):
        return np.log2(np.asarray(M[o][rows].sum(0)).ravel() / tot[o][rows].sum() * 1e6 + 1)

    spec_rows = {o: obs[o].groupby("HTAN Specimen ID").indices for o in obs}
    # healthy specimen pseudobulks (>= 50 cells) per object, for the z reference
    H = {}
    for o in obs:
        sp_ = obs[o][obs[o].route == "normal"]["HTAN Specimen ID"].value_counts()
        for s in sp_.index[sp_ >= MIN_UNIT]:
            H[s] = (o, obs[o].loc[obs[o]["HTAN Specimen ID"] == s, "donor_id"].iloc[0], pb(o, spec_rows[o][s]))

    def zref(o, p):
        L = np.array([v for (oo, d, v) in H.values() if oo == o and d != p])
        return L.mean(0), L.std(0, ddof=1) + 0.1

    def sscore(z, s):
        s = s[s.index.isin(pos.index)]
        return float(np.mean(z[pos[s.index].to_numpy()] * s.to_numpy())) if len(s) else np.nan

    polyps = U[(U.kind == "polyp") & (U.config == "pca_own1")][["object", "donor", "specimen", "route", "new_share"]]
    if not len(polyps):
        polyps = U[U.kind == "polyp"].drop_duplicates("specimen")[["object", "donor", "specimen", "route", "new_share"]]
    rows = []
    for _, r in polyps.iterrows():
        o, p, s = r.object, r.donor, r.specimen
        mu, sd = zref(o, p)
        held = p in sets
        gs = {"lopo": sets[p] if held else sets["FULL"], "full": sets["FULL"], "marker": marker}
        own_h = [k for k, (oo, d, v) in H.items() if d == p]
        own_rows = np.concatenate([spec_rows[o][k] for k in own_h]) if own_h else None
        views = {"whole": pb(o, spec_rows[o][s])}
        base = dict(object=o, donor=p, specimen=s, route=r.route, new_share=r.new_share, held_out=held)
        for cfg in ["q_err_own", "pca_own1", "pca_knn", "recon_err"]:
            if (cfg, s) in FLAGS:
                oo, rr, fl = FLAGS[(cfg, s)]
                base[f"n_flag_{cfg}"] = int(fl.sum())
                base[f"new_in_flag_{cfg}"] = float(np.isin(obs[o].Cell_Type.to_numpy()[rr[fl]], ["ASC", "SSC"]).mean()) if fl.any() else np.nan
                if fl.sum() >= MIN_FLAG:
                    views[f"flag_{cfg}"] = pb(o, rr[fl])
                views[f"flagfb_{cfg}"] = pb(o, rr[fl]) if fl.sum() >= MIN_FLAG else pb(o, spec_rows[o][s])
        for vname, x in views.items():
            z = (x - mu) / sd
            for gname, g in gs.items():
                base[f"R_{vname}_{gname}"] = sscore(z, g["conventional"]) - sscore(z, g["serrated"])
        if own_rows is not None:
            z = (views["whole"] - pb(o, own_rows)) / sd
            for gname, g in gs.items():
                base[f"R_delta_{gname}"] = sscore(z, g["conventional"]) - sscore(z, g["serrated"])
        rows.append(base)
    R = pd.DataFrame(rows)
    R.to_csv(out / f"h1_route_specimens{tag}.tsv", sep="\t", index=False, float_format="%.4g")
    # accuracy: sign rule (R > 0 = conventional) and LOPO threshold (Youden on other people's polyps)
    A = []
    y = (R.route == "conventional").to_numpy().astype(int)
    for c in [c for c in R.columns if c.startswith("R_")]:
        ok = R[c].notna().to_numpy()
        if ok.sum() < 4 or len(np.unique(y[ok])) < 2:
            continue
        v = R[c].to_numpy()
        sign_ok = ((v > 0).astype(int) == y)[ok]
        lopo_ok = []
        for i in np.where(ok)[0]:
            tr = ok & (R.donor != R.donor.iloc[i]).to_numpy()
            t = youden(y[tr], v[tr])
            lopo_ok.append(int(v[i] >= t) == y[i])
        yc = y[ok]
        bal = lambda c_: 0.5 * (c_[yc == 1].mean() + c_[yc == 0].mean())
        wc = "R_whole_" + c.split("_")[-1]
        acc_whole_same = (((R[wc].to_numpy() > 0).astype(int) == y)[ok]).mean()
        A.append(dict(score=c, n=int(ok.sum()), n_conv=int(yc.sum()), n_serr=int((1 - yc).sum()),
                      n_people=R.loc[ok, "donor"].nunique(),
                      acc_sign=sign_ok.mean(), balacc_sign=bal(sign_ok),
                      acc_lopo=np.mean(lopo_ok), balacc_lopo=bal(np.array(lopo_ok)),
                      auroc=roc_auc_score(yc, v[ok]), acc_sign_whole_same_rows=acc_whole_same,
                      n_low_new=int((R.new_share[ok] < 0.05).sum()),
                      acc_sign_low_new=sign_ok[(R.new_share[ok] < 0.05).to_numpy()].mean(),
                      acc_sign_high_new=sign_ok[(R.new_share[ok] >= 0.05).to_numpy()].mean(),
                      genes=c.split("_")[-1],
                      genes_held_out={"lopo": bool(R.loc[ok, "held_out"].all()), "full": False,
                                      "marker": True}[c.split("_")[-1]]))
    A = pd.DataFrame(A)
    A.to_csv(out / f"h1_route_accuracy{tag}.tsv", sep="\t", index=False, float_format="%.4g")
    return A


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--test"]
    test = "--test" in sys.argv
    if args[0] == "cells":
        stage_cells(*args[1:4], test=test)
    elif args[0] == "analyse":
        stage_analyse(*args[1:3], test=test)
    else:
        raise SystemExit(__doc__)
