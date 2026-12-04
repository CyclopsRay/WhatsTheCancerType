"""Predict arm P4: direct test without a flow — does a person's healthy pseudobulk / composition
predict their polyp beyond the average polyp of other people?

Units: person x route with >= 100 healthy and >= 50 polyp cells (the 33 of the flow run; DIS and
VAL pooled within route, every quantity centred per object on the training units of that object).
Counts are summed over a person's specimens of the same tissue. Genes: Ensembl IDs common to DIS
and VAL; per fold the 2,000 with highest mean log2(CPM + 1) over the training units (MT-/RPL/RPS out).

Healthy features (fixed in advance): comp = healthy shares of ABS, GOB, TAC, STM, CT (5);
pb = first 3 PCs of healthy log-CPM (PCA on training units); both = comp + pb (8).
Targets per held-out unit:
  new_share      share of the route's new state (ASC / SSC) among the polyp's cells
  polyp_dev      polyp log-CPM (2,000 genes); baseline = training mean polyp (population)
  shift          polyp - healthy log-CPM; baseline = training mean shift
  shift_ABS/GOB/TAC, polyp_dev_ABS/GOB/TAC   the same within a matched state (>= 20 cells on both sides)
Model: RidgeCV (alphas 1e-2..1e3, alpha by efficient leave-one-out on training units only),
leave-one-unit-out within route. Score: absolute error (new_share) or squared error summed over
genes; pooled skill = 1 - sum SSE_ridge / sum SSE_baseline (> 0 = better than baseline).
Null: permute the healthy <-> polyp pairing within route x object (unit u gets person pi(u)'s
healthy: features and, for shift targets, the subtracted healthy); full leave-one-out redone,
N_PERM permutations; p = (1 + #perm skill >= observed) / (1 + N_PERM).
Pseudobulk ladder (no fitting): distance (Euclidean over genes) from the real polyp log-CPM to
population mean, own healthy, own healthy + mean shift (= population + own offset), population +
lambda x own offset (lambda = slope fitted on the training units; added after the first P1 run); swapped null = another person's healthy (same object, any person with >= 100 healthy
cells, incl. healthy-only people) + the mean shift recomputed without either person.
DIS -> VAL: fit on DIS units of a route, predict VAL units (features centred per object on that
object's units — inputs only), against the DIS mean.

Writes OUT_DIR/direct_{units,loo,perm,ladder,transfer}{_test}.tsv.
Usage: python predict_direct.py PB_DIR OUT_DIR [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.linear_model import RidgeCV

ROUTES = ["conventional", "serrated"]
NEW_STATE = {"conventional": "ASC", "serrated": "SSC"}
COMP = ["ABS", "GOB", "TAC", "STM", "CT"]
MATCHED = ["ABS", "GOB", "TAC"]
MIN_NORMAL, MIN_POLYP, MIN_STATE = 100, 50, 20
N_GENES, N_PB_PC = 2000, 3
ALPHAS = np.logspace(-2, 3, 11)
FEATS = ["comp", "pb", "both"]
SEED = 0


def lcpm(c):
    c = np.asarray(c, dtype=np.float64)
    return np.log2(c / max(c.sum(), 1) * 1e6 + 1)


def load(pb_dir):
    pb_dir = Path(pb_dir)
    genes = {o: pd.read_csv(pb_dir / f"{o}_genes.tsv", sep="\t") for o in ["DIS", "VAL"]}
    common = sorted(set(genes["DIS"].gene_id) & set(genes["VAL"].gene_id))
    gname = genes["DIS"].set_index("gene_id").loc[common, "gene"].to_numpy()
    persons, units = [], []
    for o in ["DIS", "VAL"]:
        gi = pd.Index(genes[o].gene_id).get_indexer(common)
        spec = pd.read_csv(pb_dir / f"{o}_specimens.tsv", sep="\t")
        comp = pd.read_csv(pb_dir / f"{o}_composition.tsv", sep="\t", index_col=0)
        X = sp.load_npz(pb_dir / f"{o}_pb_specimen.npz").tocsr()
        rows = pd.read_csv(pb_dir / f"{o}_pb_specimen_rows.tsv", sep="\t").specimen.to_numpy()
        XS = sp.load_npz(pb_dir / f"{o}_pb_specimen_state.npz").tocsr()
        rs = pd.read_csv(pb_dir / f"{o}_pb_specimen_state_rows.tsv", sep="\t").specimen_state.str.split("|", expand=True)
        rix = pd.Series(np.arange(len(rows)), index=rows)

        def pool(specs, state=None):
            if state is None:
                return np.asarray(X[rix[specs].to_numpy()].sum(0)).ravel()[gi]
            m = np.where(rs[0].isin(specs).to_numpy() & (rs[1] == state).to_numpy())[0]
            return np.asarray(XS[m].sum(0)).ravel()[gi] if len(m) else np.zeros(len(common))

        for d, g in spec.groupby("donor_id"):
            ns = g[g.route == "normal"]
            if ns.n_cells.sum() < MIN_NORMAL:
                continue
            hc = comp.loc[ns["HTAN Specimen ID"]].sum(0)
            hrec = dict(obj=o, donor=d, H=pool(ns["HTAN Specimen ID"]), Hn=int(hc.sum()),
                        comp=np.array([hc.get(s, 0) / hc.sum() for s in COMP]),
                        Hs={s: (pool(ns["HTAN Specimen ID"], s), int(hc.get(s, 0))) for s in MATCHED})
            persons.append(hrec)
            for r in ROUTES:
                ps = g[g.route == r]
                if ps.n_cells.sum() < MIN_POLYP:
                    continue
                pc = comp.loc[ps["HTAN Specimen ID"]].sum(0)
                units.append(dict(hrec, route=r, P=pool(ps["HTAN Specimen ID"]), Pn=int(pc.sum()),
                                  new_share=pc.get(NEW_STATE[r], 0) / pc.sum(),
                                  Ps={s: (pool(ps["HTAN Specimen ID"], s), int(pc.get(s, 0))) for s in MATCHED}))
    for rec in persons + units:
        rec["lH"] = lcpm(rec["H"])
        rec["lHs"] = {k: lcpm(v[0]) for k, v in rec["Hs"].items()}
        if "P" in rec:
            rec["lP"] = lcpm(rec["P"])
            rec["lPs"] = {k: lcpm(v[0]) for k, v in rec["Ps"].items()}
    return units, persons, np.asarray(gname)


def gene_pick(units, idx, bad):
    m = np.mean([units[i]["lH"] + units[i]["lP"] for i in idx], 0) / 2
    m[bad] = -np.inf
    return np.sort(np.argsort(-m)[:N_GENES])


def target(u, h, name, g):
    """Target vector for unit u, using person record h as 'its healthy' (h = u unless permuted)."""
    if name == "new_share":
        return np.array([u["new_share"]])
    if name == "polyp_dev":
        return u["lP"][g]
    if name == "shift":
        return u["lP"][g] - h["lH"][g]
    kind, s = name.rsplit("_", 1)
    if u["Ps"][s][1] < MIN_STATE or h["Hs"][s][1] < MIN_STATE:
        return None
    if kind == "polyp_dev":
        return u["lPs"][s][g]
    return u["lPs"][s][g] - h["lHs"][s][g]


TARGETS = ["new_share", "polyp_dev", "shift"] + [f"{k}_{s}" for k in ["shift", "polyp_dev"] for s in MATCHED]


def center_by_obj(V, objs, train_mask):
    V = V.copy()
    mus = {}
    for o in set(objs):
        mo = (objs == o) & train_mask
        mus[o] = V[mo].mean(0)
        V[objs == o] -= mus[o]
    return V, mus


def features(H_l, comp, objs, train_mask):
    """Return dict feat-set -> (n x k) matrix, object-centred on training rows, standardised on them."""
    Hc, _ = center_by_obj(H_l, objs, train_mask)
    pcs = PCA(N_PB_PC, random_state=SEED).fit(Hc[train_mask]).transform(Hc)
    Cc, _ = center_by_obj(comp, objs, train_mask)
    out = {"comp": Cc, "pb": pcs, "both": np.c_[Cc, pcs]}
    for k, F in out.items():
        sd = F[train_mask].std(0) + 1e-9
        out[k] = F / sd
    return out


def loo_route(units, persons_of, r, perm, bad, rows=None):
    """Leave-one-unit-out within route r. perm: dict unit index -> person record used as healthy."""
    idx = [i for i, u in enumerate(units) if u["route"] == r]
    objs = np.array([units[i]["obj"] for i in idx])
    sse = {(f, t): [0.0, 0.0] for f in FEATS for t in TARGETS}
    for a, i in enumerate(idx):
        tr = np.array([b != a for b in range(len(idx))])
        g = gene_pick(units, [idx[b] for b in range(len(idx)) if tr[b]], bad)
        H_l = np.stack([perm[j]["lH"][g] for j in idx])
        comp = np.stack([perm[j]["comp"] for j in idx])
        F = features(H_l, comp, objs, tr)
        for t in TARGETS:
            Y = [target(units[j], perm[j], t, g) for j in idx]
            ok = np.array([y is not None for y in Y])
            if not ok[a] or (ok & tr).sum() < 5:
                continue
            Yo = np.zeros((len(idx), len(Y[a])))
            Yo[ok] = np.stack([y for y in Y if y is not None])
            m = ok & tr
            base = np.zeros(Yo.shape[1])
            Yc = Yo.copy()
            for o in set(objs):
                mo = m & (objs == o)
                if mo.sum() == 0:
                    continue
                mu = Yo[mo].mean(0)
                Yc[objs == o] -= mu
                if o == objs[a]:
                    base = mu
            if (m & (objs == objs[a])).sum() == 0:
                continue
            for f in FEATS:
                rg = RidgeCV(alphas=ALPHAS, fit_intercept=False).fit(F[f][m], Yc[m])
                pred = base + rg.predict(F[f][a:a + 1])[0]
                e_r, e_b = float(((pred - Yo[a]) ** 2).sum()), float(((base - Yo[a]) ** 2).sum())
                sse[(f, t)][0] += e_r
                sse[(f, t)][1] += e_b
                if rows is not None:
                    rows.append(dict(obj=units[i]["obj"], donor=units[i]["donor"], route=r, target=t, feats=f,
                                     real_new_share=units[i]["new_share"], err_ridge=e_r, err_base=e_b,
                                     pred=float(pred[0]) if t == "new_share" else np.nan,
                                     base=float(base[0]) if t == "new_share" else np.nan,
                                     real=float(Yo[a][0]) if t == "new_share" else np.nan,
                                     alpha=float(rg.alpha_)))
    return {k: (1 - v[0] / v[1]) if v[1] > 0 else np.nan for k, v in sse.items()}


def shrink(units, idx, g):
    """Least-squares slope of (polyp - mean polyp) on (healthy - mean healthy) over units idx, all genes pooled."""
    P = np.stack([units[j]["lP"][g] for j in idx])
    H = np.stack([units[j]["lH"][g] for j in idx])
    dP, dH = P - P.mean(0), H - H.mean(0)
    return float((dP * dH).sum() / (dH * dH).sum()), H.mean(0)


def ladder(units, persons, bad):
    rows = []
    for r in ROUTES:
        idx = [i for i, u in enumerate(units) if u["route"] == r]
        for i in idx:
            u = units[i]
            tr = [j for j in idx if j != i]
            g = gene_pick(units, tr, bad)
            same = [j for j in tr if units[j]["obj"] == u["obj"]]
            real = u["lP"][g]
            pop = np.mean([units[j]["lP"][g] for j in same], 0)
            sh = {j: units[j]["lP"][g] - units[j]["lH"][g] for j in same}
            mshift = np.mean(list(sh.values()), 0)
            own = u["lH"][g]
            dist = lambda y: float(np.sqrt(((y - real) ** 2).sum()))
            base = dict(obj=u["obj"], donor=u["donor"], route=r, real_new_share=u["new_share"])
            rows.append(dict(base, start="-", own=np.nan, method="population", dist=dist(pop)))
            rows.append(dict(base, start=u["donor"], own=1, method="identity", dist=dist(own)))
            rows.append(dict(base, start=u["donor"], own=1, method="own + mean shift", dist=dist(own + mshift)))
            lam, hbar = shrink(units, same, g)
            rows.append(dict(base, start=u["donor"], own=1, method="pop + shrunk offset", lam=lam,
                             dist=dist(pop + lam * (own - hbar))))
            for q in persons:
                if q["obj"] != u["obj"] or q["donor"] == u["donor"]:
                    continue
                ms = np.mean([v for j, v in sh.items() if units[j]["donor"] != q["donor"]], 0)
                hq = q["lH"][g]
                rows.append(dict(base, start=q["donor"], own=0, method="identity", dist=dist(hq)))
                rows.append(dict(base, start=q["donor"], own=0, method="own + mean shift", dist=dist(hq + ms)))
                keep = [j for j in same if units[j]["donor"] != q["donor"]]
                lq, hq_bar = shrink(units, keep, g)
                pq = np.mean([units[j]["lP"][g] for j in keep], 0)
                rows.append(dict(base, start=q["donor"], own=0, method="pop + shrunk offset", lam=lq,
                                 dist=dist(pq + lq * (hq - hq_bar))))
    return pd.DataFrame(rows)


def transfer(units, bad):
    rows = []
    for r in ROUTES:
        idx = [i for i, u in enumerate(units) if u["route"] == r]
        objs = np.array([units[i]["obj"] for i in idx])
        tr = objs == "DIS"
        g = gene_pick(units, [i for i, t in zip(idx, tr) if t], bad)
        H_l = np.stack([units[i]["lH"][g] for i in idx])
        comp = np.stack([units[i]["comp"] for i in idx])
        # inputs centred per object on all of that object's units (inputs only, no targets)
        F = features(H_l, comp, objs, np.ones(len(idx), bool))
        # PCA for pb must be fitted on DIS only
        Hc, _ = center_by_obj(H_l, objs, np.ones(len(idx), bool))
        pcs = PCA(N_PB_PC, random_state=SEED).fit(Hc[tr]).transform(Hc)
        pcs = pcs / (pcs[tr].std(0) + 1e-9)
        F["pb"], F["both"] = pcs, np.c_[F["comp"], pcs]
        for t in ["new_share", "shift"]:
            Y = np.stack([target(units[i], units[i], t, g) for i in idx])
            base = Y[tr].mean(0)
            for f in FEATS:
                rg = RidgeCV(alphas=ALPHAS, fit_intercept=False).fit(F[f][tr], Y[tr] - base)
                P = base + rg.predict(F[f][~tr]).reshape((~tr).sum(), -1)
                for a, i in enumerate(np.array(idx)[~tr]):
                    rows.append(dict(donor=units[i]["donor"], route=r, target=t, feats=f,
                                     real_new_share=units[i]["new_share"],
                                     err_ridge=float(((P[a] - Y[~tr][a]) ** 2).sum()),
                                     err_base=float(((base - Y[~tr][a]) ** 2).sum()),
                                     pred=float(P[a][0]) if t == "new_share" else np.nan,
                                     real=float(Y[~tr][a][0]) if t == "new_share" else np.nan, alpha=float(rg.alpha_)))
    return pd.DataFrame(rows)


def main(pb_dir, out_dir, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = "_test" if test else ""
    n_perm = 10 if test else 500
    units, persons, gname = load(pb_dir)
    bad = pd.Index(gname).str.startswith(("MT-", "RPL", "RPS"))
    print("units", len(units), pd.Series([u["route"] for u in units]).value_counts().to_dict(),
          "persons with healthy", len(persons), flush=True)
    pd.DataFrame([dict(obj=u["obj"], donor=u["donor"], route=u["route"], healthy_cells=u["Hn"], polyp_cells=u["Pn"],
                       new_share=round(u["new_share"], 4), **{f"healthy_{s}": round(c, 4) for s, c in zip(COMP, u["comp"])},
                       **{f"cells_{s}_H/P": f"{u['Hs'][s][1]}/{u['Ps'][s][1]}" for s in MATCHED}) for u in units]
                 ).to_csv(out_dir / f"direct_units{tag}.tsv", sep="\t", index=False)

    rows = []
    ident = {i: u for i, u in enumerate(units)}
    obs = {r: loo_route(units, None, r, ident, bad, rows) for r in ROUTES}
    pd.DataFrame(rows).to_csv(out_dir / f"direct_loo{tag}.tsv", sep="\t", index=False)
    print("observed skill", {r: {k: round(v, 3) for k, v in o.items()} for r, o in obs.items()}, flush=True)

    rng = np.random.default_rng(SEED)
    prow = []
    for b in range(n_perm):
        perm = {}
        for r in ROUTES:
            for o in ["DIS", "VAL"]:
                blk = [i for i, u in enumerate(units) if u["route"] == r and u["obj"] == o]
                for i, j in zip(blk, rng.permutation(blk)):
                    perm[i] = units[j]
        for r in ROUTES:
            sk = loo_route(units, None, r, perm, bad)
            prow += [dict(perm=b, route=r, feats=f, target=t, skill=v) for (f, t), v in sk.items()]
        if b % 50 == 0:
            print("perm", b, flush=True)
    P = pd.DataFrame(prow)
    P.to_csv(out_dir / f"direct_perm{tag}.tsv", sep="\t", index=False)
    summ = []
    for r in ROUTES:
        for (f, t), v in obs[r].items():
            null = P[(P.route == r) & (P.feats == f) & (P.target == t)].skill.dropna()
            summ.append(dict(route=r, feats=f, target=t, skill=round(v, 4), null_median=round(null.median(), 4),
                             null_q95=round(null.quantile(0.95), 4),
                             p_perm=round((1 + (null >= v).sum()) / (1 + len(null)), 4), n_perm=len(null)))
    pd.DataFrame(summ).to_csv(out_dir / f"direct_skill{tag}.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False), flush=True)

    ladder(units, persons, bad).to_csv(out_dir / f"direct_ladder{tag}.tsv", sep="\t", index=False)
    transfer(units, bad).to_csv(out_dir / f"direct_transfer{tag}.tsv", sep="\t", index=False)
    print("done", flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:2], test="--test" in sys.argv)
