"""Predict on NEWCo (held-out test of the own-offset guess, fig27c / talk_predict).

Question: in new people, does "other people's polyps of the same route, shifted by part of how THIS
person's healthy lining differs" land closer to the real polyp than the plain average of other
people's polyps, and more often than when another person's lining is used?

Frozen from DIS + VAL (the 33 units of predict_direct.py, nothing refitted on NEWCo):
  genes  per route, the 2,000 with highest mean log2(CPM + 1) over the DIS + VAL units (healthy and
         polyp averaged; MT-/RPL/RPS out), restricted to gene symbols present in DIS, VAL and NEWCo;
  lambda per route, least-squares slope of polyp on healthy deviations, deviations taken from each
         object's own mean (DIS and VAL pooled after centring).
NEWCo units: person x route with >= 100 healthy and >= 50 polyp cells (same rule as predict_direct).
Primary (decided before the run, same form as the DIS/VAL ladder, which used same-cohort others):
  population = mean polyp of the other NEWCo units of the route; hbar = their mean healthy;
  own guess  = population + lambda * (own healthy - hbar);
  swap       = same with another NEWCo person's healthy (any person with >= 100 healthy cells),
               population and hbar recomputed without either person; median over swaps per unit.
  Read-out: own better than population in how many units; swap (median) better in how many.
Secondary (fully frozen, crosses the cohort batch): population and hbar from DIS + VAL.

Writes OUT_DIR/newco_predict_ladder.tsv and newco_predict_summary.tsv. Seconds on the login node.
Usage: python newco_predict.py DERIVED OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

ROUTES = ["conventional", "serrated"]
MIN_NORMAL, MIN_POLYP, N_GENES = 100, 50, 2000


def lcpm(c):
    c = np.asarray(c, dtype=np.float64)
    return np.log2(c / max(c.sum(), 1) * 1e6 + 1)


def read_obj(pb, o):
    genes = pd.read_csv(pb / f"{o}_genes.tsv", sep="\t").gene.astype(str).to_numpy()
    spec = pd.read_csv(pb / f"{o}_specimens.tsv", sep="\t")
    X = sp.load_npz(pb / f"{o}_pb_specimen.npz").tocsr()
    rows = pd.read_csv(pb / f"{o}_pb_specimen_rows.tsv", sep="\t").specimen.to_numpy()
    return genes, spec, X, pd.Series(np.arange(len(rows)), index=rows)


def units_of(o, genes, spec, X, rix, common):
    # sum counts of duplicated symbols, then index the common symbols
    codes = pd.Index(common).get_indexer(genes)
    keep = codes >= 0
    M = sp.csr_matrix((np.ones(keep.sum()), (np.where(keep)[0], codes[keep])), shape=(len(genes), len(common)))
    persons, units = [], []
    for d, g in spec.groupby("donor_id"):
        ns = g[g.route == "normal"]
        if ns.n_cells.sum() < MIN_NORMAL:
            continue
        H = np.asarray((X[rix[ns["HTAN Specimen ID"]].to_numpy()].sum(0) @ M)).ravel()
        h = dict(obj=o, donor=d, lH=lcpm(H))
        persons.append(h)
        for r in ROUTES:
            ps = g[g.route == r]
            if ps.n_cells.sum() < MIN_POLYP:
                continue
            P = np.asarray((X[rix[ps["HTAN Specimen ID"]].to_numpy()].sum(0) @ M)).ravel()
            units.append(dict(h, route=r, lP=lcpm(P)))
    return units, persons


def main(D, out):
    D, out = Path(D), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    src = {"DIS": D / "pseudobulk", "VAL": D / "pseudobulk", "NEWCo": D / "newco" / "pseudobulk"}
    raw = {o: read_obj(p, o) for o, p in src.items()}
    common = sorted(set.intersection(*[set(raw[o][0]) for o in raw]))
    bad = pd.Index(common).str.startswith(("MT-", "RPL", "RPS"))
    U, Pers = {}, {}
    for o in raw:
        U[o], Pers[o] = units_of(o, *raw[o], common)
    train = U["DIS"] + U["VAL"]
    print("common genes", len(common), "| train units", len(train), "| NEWCo units",
          pd.Series([u["route"] for u in U["NEWCo"]]).value_counts().to_dict(),
          "| NEWCo persons with healthy", len(Pers["NEWCo"]), flush=True)

    rows, summ = [], []
    for r in ROUTES:
        tr = [u for u in train if u["route"] == r]
        m = np.mean([(u["lH"] + u["lP"]) / 2 for u in tr], 0)
        m[bad] = -np.inf
        g = np.sort(np.argsort(-m)[:N_GENES])
        dP, dH = [], []
        for o in ["DIS", "VAL"]:
            q = [u for u in tr if u["obj"] == o]
            P = np.stack([u["lP"][g] for u in q]); H = np.stack([u["lH"][g] for u in q])
            dP.append(P - P.mean(0)); dH.append(H - H.mean(0))
        dP, dH = np.vstack(dP), np.vstack(dH)
        lam = float((dP * dH).sum() / (dH * dH).sum())
        fz_pop = np.mean([u["lP"][g] for u in tr], 0)
        fz_hbar = np.mean([u["lH"][g] for u in tr], 0)
        nu = [u for u in U["NEWCo"] if u["route"] == r]
        print(r, "lambda", round(lam, 3), "units", len(nu), flush=True)
        for u in nu:
            real = u["lP"][g]
            dist = lambda y: float(np.sqrt(((y - real) ** 2).sum()))
            oth = [v for v in nu if v["donor"] != u["donor"]]
            pop = np.mean([v["lP"][g] for v in oth], 0)
            hbar = np.mean([v["lH"][g] for v in oth], 0)
            base = dict(donor=u["donor"], route=r, lam=lam)
            rows.append(dict(base, design="primary", start="-", own=np.nan, method="population", dist=dist(pop)))
            rows.append(dict(base, design="primary", start=u["donor"], own=1, method="pop + shrunk offset",
                             dist=dist(pop + lam * (u["lH"][g] - hbar))))
            for q in Pers["NEWCo"]:
                if q["donor"] == u["donor"]:
                    continue
                keep = [v for v in oth if v["donor"] != q["donor"]]
                pq = np.mean([v["lP"][g] for v in keep], 0)
                hq = np.mean([v["lH"][g] for v in keep], 0)
                rows.append(dict(base, design="primary", start=q["donor"], own=0, method="pop + shrunk offset",
                                 dist=dist(pq + lam * (q["lH"][g] - hq))))
            rows.append(dict(base, design="frozen", start="-", own=np.nan, method="population", dist=dist(fz_pop)))
            rows.append(dict(base, design="frozen", start=u["donor"], own=1, method="pop + shrunk offset",
                             dist=dist(fz_pop + lam * (u["lH"][g] - fz_hbar))))
            for q in Pers["NEWCo"]:
                if q["donor"] != u["donor"]:
                    rows.append(dict(base, design="frozen", start=q["donor"], own=0, method="pop + shrunk offset",
                                     dist=dist(fz_pop + lam * (q["lH"][g] - fz_hbar))))
    L = pd.DataFrame(rows)
    L.to_csv(out / "newco_predict_ladder.tsv", sep="\t", index=False)
    for des, d in L.groupby("design"):
        key = ["donor", "route"]
        pop = d[d.method == "population"].set_index(key).dist
        own = d[d.own == 1].set_index(key).dist
        sw = d[d.own == 0].groupby(key).dist.median()
        for r in ROUTES + ["all"]:
            sel = pop.index if r == "all" else pop.index[pop.index.get_level_values(1) == r]
            lo, ls = np.log2(own[sel] / pop[sel]), np.log2(sw[sel] / pop[sel])
            summ.append(dict(design=des, route=r, n=len(sel), own_better=int((lo < 0).sum()),
                             swap_better=int((ls < 0).sum()), own_beats_swap=int((own[sel] < sw[sel]).sum()),
                             median_log2_own=round(float(lo.median()), 4), median_log2_swap=round(float(ls.median()), 4)))
    S = pd.DataFrame(summ)
    S.to_csv(out / "newco_predict_summary.tsv", sep="\t", index=False)
    print(S.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
