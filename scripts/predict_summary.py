"""Predict arm: summary statistics over the per-target tables (seconds, CPU).

Reads OUT_DIR/predict_cells_{space}.tsv (P1-P3) and direct_{loo,ladder,transfer}.tsv (P4); writes
  predict_ladder_summary.tsv   per space x subset x route x method: median distance, wins vs
                               population / identity / plain flow (sign test), new-share error and r
  predict_swap_summary.tsv     per space x subset x route x method: own start vs swapped starts
                               (rank of own among own + fold-mates, Monte Carlo p; own < mean swap, sign test)
  direct_summary.tsv           P4: ridge vs training mean per route x target x features (wins, sign test,
                               pooled skill), Spearman of predicted vs real new share
  direct_ladder_summary.tsv    P4 pseudobulk ladder: wins vs population, own vs swapped rank
  direct_transfer_summary.tsv  P4 DIS -> VAL
Subsets: all, and "new>=5%" (polyps with at least 5 % new cells).
Usage: python predict_summary.py OUT_DIR [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, pearsonr, spearmanr

SPACES = ["pca", "scvi", "scvi_saved"]
START_METHODS = ["identity", "mean shift", "pop + offset", "pop + shrunk offset", "flow", "flow + growth", "cond flow", "cond flow + growth"]
RNG = np.random.default_rng(0)


def sign(a, b):
    """Wins of a over b (a < b), two-sided sign test with ties dropped."""
    d = np.asarray(a) - np.asarray(b)
    w, l = int((d < 0).sum()), int((d > 0).sum())
    return w, (binomtest(w, w + l, 0.5).pvalue if w + l else np.nan)


def rank_test(ranks, sizes, n_mc=100000):
    """ranks: rank of own (1 = best) among sizes[i] candidates; H0 uniform. One-sided p for small mean rank."""
    ranks, sizes = np.asarray(ranks), np.asarray(sizes)
    sim = np.stack([RNG.integers(1, s + 1, n_mc) for s in sizes]).mean(0)
    return float(((sim <= ranks.mean()).sum() + 1) / (n_mc + 1))


def subsets(t, col="real_new_share"):
    return [("all", t), ("new>=5%", t[t[col] >= 0.05])]


def by_route(t):
    return [(r, g) for r, g in t.groupby("route")] + [("both", t)]


def corr(x, y):
    if len(x) < 4 or np.std(x) == 0 or np.std(y) == 0:
        return np.nan, np.nan
    return round(pearsonr(x, y)[0], 3), round(spearmanr(x, y)[0], 3)


def ladder(out, tag):
    lad, swp = [], []
    for space in SPACES:
        f = out / f"predict_cells_{space}{tag}.tsv"
        if not f.exists():
            continue
        t = pd.read_csv(f, sep="\t")
        key = ["object", "target", "route"]
        own = t[(t.own == 1) | (t.method == "population")]
        W = own.pivot_table(index=key + ["real_new_share"], columns="method", values="ed").reset_index()
        S = own.pivot_table(index=key, columns="method", values="new_share").reset_index()
        S = S.merge(W[key + ["real_new_share"]], on=key)
        for sub, w in subsets(W):
            for route, g in by_route(w):
                s = S.merge(g[key], on=key)
                for m in ["population"] + START_METHODS:
                    row = dict(space=space, subset=sub, route=route, method=m, n=len(g), median_ed=round(g[m].median(), 4))
                    if m != "population":
                        row["beats_population"], row["p_vs_population"] = sign(g[m], g["population"])
                    if m != "identity":
                        row["beats_identity"], row["p_vs_identity"] = sign(g[m], g["identity"])
                    if m.startswith("cond"):
                        plain = m.replace("cond ", "")
                        row["beats_plain"], row["p_vs_plain"] = sign(g[m], g[plain])
                    if m == "flow + growth":
                        row["right_route_closer"], row["p_right_route"] = sign(g[m], g["flow + growth, wrong route"])
                    row["mae_new_share"] = round((s[m] - s.real_new_share).abs().mean(), 4)
                    row["r_pearson"], row["r_spearman"] = corr(s[m], s.real_new_share)
                    lad.append(row)
        # swapped-start null
        st = t[t.start != "-"].copy()
        st["abs_err"] = (st.new_share - st.real_new_share).abs()
        for sub, w in subsets(st):
            for route, g in by_route(w):
                for m in START_METHODS:
                    gm = g[g.method == m]
                    rk, sz, own_e, swap_e, own_a, swap_a, rk_a = [], [], [], [], [], [], []
                    for _, h in gm.groupby(key):
                        o = h[h.own == 1]
                        x = h[h.own == 0]
                        if len(o) != 1 or len(x) == 0:
                            continue
                        rk.append(1 + (x.ed.to_numpy() < o.ed.iloc[0]).sum())
                        rk_a.append(1 + (x.abs_err.to_numpy() < o.abs_err.iloc[0]).sum())
                        sz.append(len(x) + 1)
                        own_e.append(o.ed.iloc[0]); swap_e.append(x.ed.mean())
                        own_a.append(o.abs_err.iloc[0]); swap_a.append(x.abs_err.mean())
                    if not rk:
                        continue
                    w_, p_ = sign(own_e, swap_e)
                    wa, pa = sign(own_a, swap_a)
                    swp.append(dict(space=space, subset=sub, route=route, method=m, n=len(rk),
                                    own_best=int((np.array(rk) == 1).sum()), mean_rank=round(np.mean(rk), 3),
                                    expected_rank=round(np.mean((np.array(sz) + 1) / 2), 3),
                                    p_rank=round(rank_test(rk, sz), 5), own_beats_swapmean=w_, p_sign=p_,
                                    median_own_over_swap=round(np.median(np.array(own_e) / np.array(swap_e)), 3),
                                    newshare_own_beats_swapmean=wa, p_sign_newshare=pa,
                                    newshare_mean_rank=round(np.mean(rk_a), 3)))
    L, S = pd.DataFrame(lad), pd.DataFrame(swp)
    for d in [L, S]:
        for c in [c for c in d.columns if c.startswith("p_")]:
            d[c] = d[c].astype(float).round(5)
    L.to_csv(out / f"predict_ladder_summary{tag}.tsv", sep="\t", index=False)
    S.to_csv(out / f"predict_swap_summary{tag}.tsv", sep="\t", index=False)
    return L, S


def direct(out, tag):
    f = out / f"direct_loo{tag}.tsv"
    if not (out / f"direct_transfer{tag}.tsv").exists():
        return
    t = pd.read_csv(f, sep="\t")
    rows = []
    for sub, w in subsets(t):
        for (target, feats), g in w.groupby(["target", "feats"]):
            for route, h in by_route(g):
                wins, p = sign(h.err_ridge, h.err_base)
                r = dict(subset=sub, target=target, feats=feats, route=route, n=len(h), ridge_wins=wins, p_sign=round(p, 5),
                         skill=round(1 - h.err_ridge.sum() / h.err_base.sum(), 4))
                if target == "new_share":
                    r["mae_ridge"], r["mae_base"] = round(np.sqrt(h.err_ridge).mean(), 4), round(np.sqrt(h.err_base).mean(), 4)
                    r["r_pearson"], r["r_spearman"] = corr(h.pred, h.real)
                    r["r_base_pearson"], r["r_base_spearman"] = corr(h.base, h.real)
                rows.append(r)
    pd.DataFrame(rows).to_csv(out / f"direct_summary{tag}.tsv", sep="\t", index=False)
    d = pd.read_csv(out / f"direct_ladder{tag}.tsv", sep="\t")
    key = ["obj", "donor", "route"]
    rows = []
    for sub, w in subsets(d):
        own = w[(w.own == 1) | (w.method == "population")].pivot_table(index=key, columns="method", values="dist")
        for route, g in by_route(own.reset_index()):
            for m in ["identity", "own + mean shift", "pop + shrunk offset"]:
                wins, p = sign(g[m], g["population"])
                x = w[(w.method == m) & (w.route.isin([route] if route != "both" else ["conventional", "serrated"]))]
                rk, sz = [], []
                for _, h in x.groupby(key):
                    o, s = h[h.own == 1].dist.iloc[0], h[h.own == 0].dist.to_numpy()
                    rk.append(1 + (s < o).sum()); sz.append(len(s) + 1)
                rows.append(dict(subset=sub, route=route, method=m, n=len(g), median_dist=round(g[m].median(), 3),
                                 median_dist_population=round(g["population"].median(), 3), beats_population=wins,
                                 p_vs_population=round(p, 5), own_best=int((np.array(rk) == 1).sum()),
                                 mean_rank=round(np.mean(rk), 2), expected_rank=round(np.mean((np.array(sz) + 1) / 2), 2),
                                 mean_candidates=round(np.mean(sz), 1), p_rank=round(rank_test(rk, sz), 5)))
    pd.DataFrame(rows).to_csv(out / f"direct_ladder_summary{tag}.tsv", sep="\t", index=False)
    tr = pd.read_csv(out / f"direct_transfer{tag}.tsv", sep="\t")
    rows = []
    for (target, feats), g in tr.groupby(["target", "feats"]):
        for route, h in by_route(g):
            wins, p = sign(h.err_ridge, h.err_base)
            r = dict(target=target, feats=feats, route=route, n=len(h), ridge_wins=wins, p_sign=round(p, 5),
                     skill=round(1 - h.err_ridge.sum() / h.err_base.sum(), 4))
            if target == "new_share":
                r["r_pearson"], r["r_spearman"] = corr(h.pred, h.real)
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / f"direct_transfer_summary{tag}.tsv", sep="\t", index=False)


def main(out, test=False):
    out, tag = Path(out), "_test" if test else ""
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    L, S = ladder(out, tag)
    if len(L):
        print(L[L.subset == "all"].to_string(index=False))
        print(S[S.subset == "all"].to_string(index=False))
    direct(out, tag)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(a[0], test="--test" in sys.argv)
