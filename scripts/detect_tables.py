"""Detect D1 + D3 — one comparison table over every finished held-out detection run.

Per held-out person x route (a "test"):
  auroc       polyp cells vs the person's own healthy cells (query runs: the scored healthy half)
  lift        AUPRC / base, base = polyp share among the scored cells
  auroc_new   inside the polyp, new cells (ASC conventional, SSC serrated) vs the other polyp
              cells; only tests with >= 5 new and >= 5 other polyp cells
  rho_h       Spearman(score, total counts) over the person's healthy cells (depth check)
Runs: 10-23 anomaly (scVI latent, PCA-kNN), recon {hvg, detected, hvg_all, all} (raw error,
per-person log-log depth adjustment as on 10-24, built-in recon_cal, latent distance), query
{healthy, all} (lopo and DIS -> VAL transfer), and the D3 supervised ceiling / PCA-kNN in a 50-PC
space (detect_supervised.py).

Specimen check: for people with two healthy specimens, folded AUROC between the two (both
healthy), per score -> OUT/d1_specimen.tsv and column spec_auroc_folded_med.
Writes OUT/d1_tests.tsv, OUT/d1_summary.tsv, OUT/d1_paired.tsv, OUT/d1_specimen.tsv.
Usage: python detect_tables.py DERIVED OUT
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

import detect_common as dc


def depth_adjust(t, col, fit_mask=None):
    """Per person: regress log(score) on log(counts) in their healthy cells (or fit_mask), residual."""
    out = pd.Series(np.nan, index=t.index)
    for p, g in t.groupby("donor_id"):
        fm = (g.route == "normal") if fit_mask is None else fit_mask.loc[g.index]
        x, y = np.log(g.total_counts.clip(lower=1)), np.log(g[col].clip(lower=1e-9))
        b = np.polyfit(x[fm], y[fm], 1)
        out.loc[g.index] = y - np.polyval(b, x)
    return out


def load_all(derived, test_sup=False):
    """Long list of (run, setting, score, cells) where cells has donor, route, Cell_Type, counts, s."""
    obs = {o: dc.cell_table(derived, o) for o in ["DIS", "VAL"]}
    runs = []
    keep = ["object", "row", "donor_id", "route", "Cell_Type", "total_counts", "setting"]
    a = dc.load_anomaly(derived, obs)
    runs += [("10-23 anomaly", "scvi", a[keep].assign(s=a.scvi)),
             ("10-23 anomaly", "pca", a[keep].assign(s=a.pca))]
    for kind in ["hvg", "detected", "hvg_all", "all"]:
        r = dc.load_recon(derived, kind, obs)
        r["recon_adj"] = depth_adjust(r, "recon")
        run = f"recon {kind}"
        runs += [(run, "recon", r[keep].assign(s=r.recon)), (run, "recon_adj", r[keep].assign(s=r.recon_adj)),
                 (run, "latent", r[keep].assign(s=r.latent))]
        if "recon_cal" in r:
            runs.append((run, "recon_cal", r[keep].assign(s=r.recon_cal)))
    for mode in ["healthy", "all"]:
        q, _ = dc.load_query(derived, mode, obs)
        for col in [c for c in q.columns if c.startswith(("own_", "all_"))]:
            runs.append((f"query {mode}", col, q[keep].assign(s=q[col])))
    s = dc.load_supervised(derived, obs, test=test_sup)
    if s is not None:
        runs += [("D3 supervised", "sup_lr", s[keep].assign(s=s.sup_lr)),
                 ("D3 supervised", "pca_knn", s[keep].assign(s=s.pca_knn))]
        for mode in ["healthy", "all"]:
            if f"pca_own_{mode}" in s:
                g = s.dropna(subset=[f"pca_own_{mode}"])
                runs.append(("D3 supervised", f"pca_own_{mode}", g[keep].assign(s=g[f"pca_own_{mode}"])))
    return runs, obs


def tests_of(run, score, cells):
    rows = []
    for (setting, obj, p), g in cells.groupby(["setting", "object", "donor_id"]):
        hn = (g.route == "normal").to_numpy()
        rho = spearmanr(g.s[hn], g.total_counts[hn])[0] if hn.sum() > 10 else np.nan
        for route in ["conventional", "serrated"]:
            pm = (g.route == route).to_numpy()
            if pm.sum() < dc.MIN_POLYP or hn.sum() < 20:
                continue
            y = np.r_[np.zeros(hn.sum()), np.ones(pm.sum())]
            v = np.r_[g.s[hn], g.s[pm]]
            isnew = (g.Cell_Type[pm] == dc.NEW_STATE[route]).to_numpy()
            base = pm.sum() / (pm.sum() + hn.sum())
            row = dict(run=run, score=score, setting=setting, object=obj, donor=p, route=route,
                       n_healthy=int(hn.sum()), n_polyp=int(pm.sum()), n_new=int(isnew.sum()), base=base,
                       auroc=roc_auc_score(y, v), auprc=average_precision_score(y, v), rho_h=rho)
            row["lift"] = row["auprc"] / base
            if 5 <= isnew.sum() <= pm.sum() - 5:
                row["auroc_new"] = roc_auc_score(isnew, g.s[pm])
            rows.append(row)
    return rows


def specimen_check(run, score, cells, obs):
    """People with two healthy specimens (>= 100 scored cells each): folded AUROC between them.
    Both are healthy, so anything above ~0.5 is a specimen (processing-batch / biopsy) effect."""
    rows = []
    for (setting, obj, p), g in cells.groupby(["setting", "object", "donor_id"]):
        h = g[g.route == "normal"]
        spec = obs[obj]["HTAN Specimen ID"].to_numpy()[h.row.to_numpy()]
        n = pd.Series(spec).value_counts()
        if len(n) < 2 or n.iloc[1] < 100:
            continue
        a, b = spec == n.index[0], spec == n.index[1]
        auc = roc_auc_score(np.r_[np.zeros(a.sum()), np.ones(b.sum())], np.r_[h.s.to_numpy()[a], h.s.to_numpy()[b]])
        rows.append(dict(run=run, score=score, setting=setting, object=obj, donor=p, n_a=int(a.sum()),
                         n_b=int(b.sum()), auroc_ba=auc, auroc_folded=max(auc, 1 - auc)))
    return rows


def summarize(tests, pooled_rho, spec):
    out = []
    for (run, score, setting, route), g in tests.groupby(["run", "score", "setting", "route"], sort=False):
        gn = g.auroc_new.dropna()
        out.append(dict(run=run, score=score, setting=setting, route=route, n=len(g),
                        auroc_med=g.auroc.median(), auroc_min=g.auroc.min(), n_gt07=int((g.auroc > 0.7).sum()),
                        lift_med=g.lift.median(), n_new_tests=len(gn), auroc_new_med=gn.median(),
                        rho_h_person_med=g.drop_duplicates("donor").rho_h.median(),
                        rho_h_pooled=pooled_rho[(run, score, setting)]))
    out = pd.DataFrame(out)
    sp = spec.groupby(["run", "score", "setting"]).agg(spec_n=("auroc_folded", "size"),
                                                       spec_auroc_folded_med=("auroc_folded", "median"))
    return out.join(sp, on=["run", "score", "setting"])


def paired(tests, ref, others):
    """Per test AUROC difference (other - ref) on matched tests: wins and Wilcoxon p."""
    key = ["setting", "object", "donor", "route"]
    rows = []
    R = tests[(tests.run == ref[0]) & (tests.score == ref[1])].set_index(key)
    for run, score in others:
        O = tests[(tests.run == run) & (tests.score == score)].set_index(key)
        for metric in ["auroc", "auroc_new"]:
            for route in ["conventional", "serrated"]:
                j = R[[metric]].join(O[[metric]], rsuffix="_o", how="inner").dropna()
                j = j[j.index.get_level_values("route") == route]
                j = j[j.index.get_level_values("setting") == "lopo"]
                if len(j) < 3:
                    continue
                d = j[f"{metric}_o"] - j[metric]
                rows.append(dict(ref=" ".join(ref), other=f"{run} {score}", metric=metric, route=route, n=len(d),
                                 ref_med=j[metric].median(), other_med=j[f"{metric}_o"].median(),
                                 diff_med=d.median(), other_wins=int((d > 0).sum()),
                                 wilcoxon_p=wilcoxon(d)[1] if (d != 0).any() else 1.0))
    return pd.DataFrame(rows)


def main(derived, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    runs, obs = load_all(derived)
    rows, pooled, spec = [], {}, []
    for run, score, cells in runs:
        rows += tests_of(run, score, cells)
        spec += specimen_check(run, score, cells, obs)
        for setting, g in cells.groupby("setting"):
            h = g[g.route == "normal"]
            pooled[(run, score, setting)] = spearmanr(h.s, h.total_counts)[0]
    tests = pd.DataFrame(rows)
    # matched lopo subset for the transfer comparison: lopo on VAL people only
    val = tests[(tests.setting == "lopo") & (tests.object == "VAL") &
                tests.run.isin(tests.loc[tests.setting == "transfer", "run"].unique())].copy()
    val["setting"] = "lopo VAL"
    tests = pd.concat([tests, val], ignore_index=True)
    for k, v in list(pooled.items()):
        if k[2] == "lopo":
            pooled[(k[0], k[1], "lopo VAL")] = np.nan
    tests.to_csv(out / "d1_tests.tsv", sep="\t", index=False, float_format="%.4f")
    spec = pd.DataFrame(spec)
    spec.to_csv(out / "d1_specimen.tsv", sep="\t", index=False, float_format="%.4f")
    summ = summarize(tests, pooled, spec)
    summ.to_csv(out / "d1_summary.tsv", sep="\t", index=False, float_format="%.3f")
    pd.set_option("display.width", 250, "display.max_rows", 500)
    print(summ.round(3).to_string(index=False))
    others = [("recon detected", "recon_adj"), ("recon all", "recon_cal"), ("recon all", "recon_adj"),
              ("recon all", "latent"), ("recon hvg_all", "recon_cal"), ("recon hvg_all", "latent"),
              ("query healthy", "own_recon_cal"), ("query healthy", "own_dist_own"),
              ("query healthy", "own_dist_train"), ("query all", "own_dist_own"),
              ("query all", "own_polyp_nbr"), ("query all", "all_polyp_nbr"), ("query all", "all_dist_own"),
              ("D3 supervised", "pca_knn"), ("D3 supervised", "pca_own_healthy"), ("D3 supervised", "pca_own_all"),
              ("D3 supervised", "sup_lr")]
    pr = paired(tests, ("10-23 anomaly", "pca"), others)
    pr.to_csv(out / "d1_paired.tsv", sep="\t", index=False, float_format="%.4f")
    print(pr.round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
