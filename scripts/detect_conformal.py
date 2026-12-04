"""Detect D2 — per-person conformal p-values from the person's own healthy cells, BH-FDR detections.

For each held-out person, their healthy cells are split at random in half (seed = crc32 of the
donor ID): a calibration half and an evaluation half. In the query runs only the scored half of
the healthy cells is saved (the other half fitted the person's query embedding and is the
reference of `own_dist_own`), so that scored half is split again the same way.
Conformal p-value of a test cell for score s: p = (1 + #{calibration cells with score >= s}) /
(n_cal + 1); valid (super-uniform) for an exchangeable healthy cell.
Axes (higher = less healthy):
  err   depth-calibrated reconstruction error: recon_cal where the run has it (hvg_all, all, query
        healthy); for `detected` the per-person log-log adjustment of the raw error (10-24),
        fitted on the calibration half only
  lat   latent distance: recon runs `latent` (to other people's healthy cells); query healthy
        `own_dist_own` (to the person's own query-fit healthy half)
  cauchy  Cauchy combination of the two p-values (equal weights)
Single-axis extras: query `all` all_dist_own; PCA own-reference kNN (pca_own_all, D3 job).
BH at 5 % and 10 % within each person x route test (evaluation healthy half + that route's polyp
cells). Reported per test: FPR = share of evaluation healthy cells flagged, share of polyp / new
(ASC conventional, SSC serrated) / other polyp cells flagged, FDP = healthy share of flagged
cells, and the uncorrected check share of evaluation healthy cells with p <= 0.05.
Uncorrected per-cell view: share of polyp / new / other polyp cells with p <= 0.05 (beyond the
95th percentile of own healthy). Specimen-level call: one-sided binomial test of that polyp share
against 0.05 (spec_p); the evaluation healthy half gets the same test as a null control (healthy_spec_p).

Specimen null (people with two healthy specimens of >= 100 scored cells): calibration = random
half of the larger healthy specimen A, test = the other healthy specimen B. Share of B beyond
A's 95th percentile and the same binomial call. B is healthy, so any call is a specimen effect.
(In query runs B's cells may sit in the person's query reference, which favours B.)

Writes OUT/d2_tests.tsv, OUT/d2_summary.tsv, OUT/d2_specimen_null.tsv.
Usage: python detect_conformal.py DERIVED OUT
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

import detect_common as dc

QS = [0.05, 0.10]


def conformal_p(cal, s):
    cal = np.sort(np.asarray(cal))
    return (1 + len(cal) - np.searchsorted(cal, s, side="left")) / (len(cal) + 1)


def cauchy(*ps):
    ps = [np.clip(p, 1e-15, 1 - 1e-12) for p in ps]
    t = np.mean([np.tan((0.5 - p) * np.pi) for p in ps], axis=0)
    return 0.5 - np.arctan(t) / np.pi


def bh(p, q):
    m = len(p)
    o = np.argsort(p)
    ok = p[o] <= q * np.arange(1, m + 1) / m
    flag = np.zeros(m, bool)
    if ok.any():
        flag[o[:np.max(np.where(ok)[0]) + 1]] = True
    return flag


def split_half(idx, donor):
    r = np.random.default_rng(zlib.crc32(donor.encode()))
    cal = np.sort(r.choice(idx, len(idx) // 2, replace=False))
    return cal, np.setdiff1d(idx, cal)


def log_adjust(g, col, cal):
    x, y = np.log(g.total_counts.clip(lower=1).to_numpy()), np.log(g[col].clip(lower=1e-9).to_numpy())
    b = np.polyfit(x[cal], y[cal], 1)
    return y - np.polyval(b, x)


def evaluate(config, setting, g, axes, rows):
    """g: one person's cells (healthy + polyp); axes: {name: score array over g}."""
    obj, donor = g.object.iloc[0], g.donor_id.iloc[0]
    hidx = np.where((g.route == "normal").to_numpy())[0]
    cal, ev = split_half(hidx, donor)
    for route in ["conventional", "serrated"]:
        pidx = np.where((g.route == route).to_numpy())[0]
        if len(pidx) < dc.MIN_POLYP:
            continue
        test = np.r_[ev, pidx]
        is_h = np.r_[np.ones(len(ev), bool), np.zeros(len(pidx), bool)]
        isnew = np.r_[np.zeros(len(ev), bool), (g.Cell_Type.to_numpy()[pidx] == dc.NEW_STATE[route])]
        pv = {a: conformal_p(v[cal], v[test]) for a, v in axes.items()}
        if len(axes) == 2:
            pv["cauchy"] = cauchy(*pv.values())
        for a, p in pv.items():
            for q in QS:
                f = bh(p, q)
                row = dict(config=config, setting=setting, object=obj, donor=donor, route=route, axis=a, q=q,
                           n_cal=len(cal), n_eval_healthy=len(ev), n_polyp=len(pidx), n_new=int(isnew.sum()),
                           min_p=1 / (len(cal) + 1), raw_healthy_p05=(p[is_h] <= 0.05).mean(),
                           fpr=f[is_h].mean(), polyp_flag=f[~is_h].mean(),
                           fdp=(f & is_h).sum() / f.sum() if f.any() else np.nan, n_flag=int(f.sum()),
                           n_flag_healthy=int((f & is_h).sum()))
                row["new_flag"] = f[isnew].mean() if isnew.sum() >= 5 else np.nan
                row["other_flag"] = f[~is_h & ~isnew].mean() if (~is_h & ~isnew).sum() >= 5 else np.nan
                lo = p <= 0.05
                row["polyp_p05"] = lo[~is_h].mean()
                row["new_p05"] = lo[isnew].mean() if isnew.sum() >= 5 else np.nan
                row["other_p05"] = lo[~is_h & ~isnew].mean() if (~is_h & ~isnew).sum() >= 5 else np.nan
                row["spec_p"] = binomtest(int(lo[~is_h].sum()), int((~is_h).sum()), 0.05, alternative="greater").pvalue
                row["healthy_spec_p"] = binomtest(int(lo[is_h].sum()), int(is_h.sum()), 0.05, alternative="greater").pvalue
                rows.append(row)


NULL_ROWS = []


def specimen_null(config, setting, g, axes):
    h = np.where((g.route == "normal").to_numpy())[0]
    spec = g["HTAN Specimen ID"].to_numpy()[h]
    n = pd.Series(spec).value_counts()
    if len(n) < 2 or n.iloc[1] < 100:
        return
    A, B = h[spec == n.index[0]], h[spec == n.index[1]]
    cal, _ = split_half(A, g.donor_id.iloc[0])
    pv = {a: conformal_p(v[cal], v[B]) for a, v in axes.items()}
    if len(axes) == 2:
        pv["cauchy"] = cauchy(*pv.values())
    for a, pb in pv.items():
        lo = pb <= 0.05
        NULL_ROWS.append(dict(config=config, setting=setting, object=g.object.iloc[0], donor=g.donor_id.iloc[0],
                              axis=a, n_cal=len(cal), n_b=len(B), b_p05=lo.mean(),
                              spec_p=binomtest(int(lo.sum()), len(lo), 0.05, alternative="greater").pvalue,
                              b_bh10=bh(pb, 0.10).mean()))


def main(derived, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    obs = {o: dc.cell_table(derived, o) for o in ["DIS", "VAL"]}
    rows = []
    for kind in ["all", "hvg_all", "detected"]:
        r = dc.load_recon(derived, kind, obs)
        for _, g in r.groupby(["object", "donor_id"], sort=False):
            g = g.reset_index(drop=True)
            if kind == "detected":
                hidx = np.where((g.route == "normal").to_numpy())[0]
                cal, _ = split_half(hidx, g.donor_id.iloc[0])
                err = log_adjust(g, "recon", cal)
            else:
                err = g.recon_cal.to_numpy()
            ax = {"err": err, "lat": g.latent.to_numpy()}
            evaluate(f"recon {kind}", "lopo", g, ax, rows)
            if kind != "detected":
                specimen_null(f"recon {kind}", "lopo", g, ax)
    q, _ = dc.load_query(derived, "healthy", obs)
    for (setting, _o, _d), g in q.groupby(["setting", "object", "donor_id"], sort=False):
        g = g.reset_index(drop=True)
        ax = {"err": g.own_recon_cal.to_numpy(), "lat": g.own_dist_own.to_numpy()}
        evaluate("query healthy", setting, g, ax, rows)
        specimen_null("query healthy", setting, g, ax)
    qa, _ = dc.load_query(derived, "all", obs)
    for (setting, _o, _d), g in qa.groupby(["setting", "object", "donor_id"], sort=False):
        g = g.reset_index(drop=True)
        evaluate("query all", setting, g, {"lat": g.all_dist_own.to_numpy()}, rows)
        specimen_null("query all", setting, g, {"lat": g.all_dist_own.to_numpy()})
    s = dc.load_supervised(derived, obs)
    if s is not None and "pca_own_all" in s:
        s = s.dropna(subset=["pca_own_all"])
        for (setting, _o, _d), g in s.groupby(["setting", "object", "donor_id"], sort=False):
            g = g.reset_index(drop=True)
            evaluate("PCA own-ref", setting, g, {"lat": g.pca_own_all.to_numpy()}, rows)
    t = pd.DataFrame(rows)
    t.to_csv(out / "d2_tests.tsv", sep="\t", index=False, float_format="%.4f")
    summ = []
    for k, g in t.groupby(["config", "setting", "axis", "q", "route"], sort=False):
        summ.append(dict(zip(["config", "setting", "axis", "q", "route"], k), n=len(g),
                         fpr_med=g.fpr.median(), fpr_max=g.fpr.max(),
                         fpr_pooled=g.n_flag_healthy.sum() / g.n_eval_healthy.sum(),
                         raw_p05_pooled=(g.raw_healthy_p05 * g.n_eval_healthy).sum() / g.n_eval_healthy.sum(),
                         fdp_med=g.fdp.median(), polyp_flag_med=g.polyp_flag.median(),
                         n_new=int(g.new_flag.notna().sum()), new_flag_med=g.new_flag.median(),
                         other_flag_med=g.other_flag.median(), n_zero_flag=int((g.n_flag == 0).sum()),
                         polyp_p05_med=g.polyp_p05.median(), new_p05_med=g.new_p05.median(),
                         other_p05_med=g.other_p05.median(), n_spec_called=int((g.spec_p < 0.01).sum()),
                         n_healthy_spec_called=int((g.healthy_spec_p < 0.01).sum()),
                         n_cal_med=g.n_cal.median()))
    summ = pd.DataFrame(summ)
    summ.to_csv(out / "d2_summary.tsv", sep="\t", index=False, float_format="%.3f")
    pd.set_option("display.width", 250, "display.max_rows", 500)
    print(summ.round(3).to_string(index=False))
    nl = pd.DataFrame(NULL_ROWS)
    nl.to_csv(out / "d2_specimen_null.tsv", sep="\t", index=False, float_format="%.4f")
    print(nl.groupby(["config", "setting", "axis"]).agg(n=("b_p05", "size"), b_p05_med=("b_p05", "median"),
                                                        n_called=("spec_p", lambda x: int((x < 0.01).sum())),
                                                        b_bh10_med=("b_bh10", "median")).round(3).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:3])
