"""Detect D3 — supervised ceiling and a PCA-kNN baseline in the same space, per held-out person.

Leave-one-person-out within DIS and VAL (same eligible people as polyp_recon.py / polyp_query.py:
>= 100 healthy and >= 50 polyp cells), plus transfer: one model on DIS, each VAL person scored.
Per fold, on the training people's cells only (healthy + polyp, <= 60,000):
  genes  2,000 Seurat HVGs of all training cells (as hvg_all; MT-/RPL/RPS out)
  space  log-normalised, z-scored (training mean / sd, clipped at +-10), 50 PCs fitted on training cells
Scores for every cell of the held-out person (higher = more polyp-like):
  sup_lr   logistic regression (class-balanced, C = 1) trained on the training cells labelled
           healthy (specimen NL) vs polyp (conventional or serrated). Uses labels: an upper
           reference, not a competitor to the label-free scores.
  pca_knn  mean distance to the 15 nearest training healthy cells in the same 50-PC space
           (label-free apart from knowing which training cells are healthy, like polyp_recon.py)
  pca_own_{healthy,all}  mean distance to the 15 nearest of the person's own calibration-half
           healthy cells, in the same 50-PC space, using exactly the calib / eval split of the
           query run of that mode (reproduced by detect_common.query_split). Scored for eval
           cells only (NaN for calib cells). This is the PCA twin of the query `own_dist_own`.
Specimen control (lopo, people with two healthy specimens of >= 100 cells): the larger healthy
specimen A is split in half at random (seed from the donor ID); one half is the own reference,
and AUROC is computed for the other healthy specimen B vs the held-out half of A (a pure
specimen / processing-batch contrast, both healthy) and for each polyp vs that half of A.
Row `row` is the cell's position in the object's cell table restricted to normal / conventional /
serrated (load_object order), so it joins to every other derived per-cell table.

Writes OUT_DIR/supervised_cells{_test}.tsv.gz and OUT_DIR/specimen_control{_test}.tsv.
Usage: python detect_supervised.py DATA_DIR CELLS_DIR OUT_DIR [--test]
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

from next_common import OBJECTS, SEED, load_object, lognorm, pick_hvg
from detect_common import query_split

KNN, N_PC, MIN_NORMAL, MIN_POLYP, MAX_TRAIN, MAX_HEALTHY = 15, 50, 100, 50, 60000, 30000


def eligible(obs):
    counts = obs.groupby(["donor_id", "route"]).size().unstack(fill_value=0)
    return [d for d, r in counts.iterrows() if r.get("normal", 0) >= MIN_NORMAL
            and max(r.get("conventional", 0), r.get("serrated", 0)) >= MIN_POLYP]


def fit_space(Xtr, ytr, names, rng):
    gi = pick_hvg(Xtr, names, rng=rng)
    L = lognorm(Xtr[:, gi]).toarray()
    mu, sd = L.mean(0), L.std(0) + 1e-6
    pca = PCA(N_PC, random_state=SEED).fit(np.clip((L - mu) / sd, -10, 10))
    P = pca.transform(np.clip((L - mu) / sd, -10, 10))
    clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=3000).fit(P, ytr)
    h = np.where(ytr == 0)[0]
    if len(h) > MAX_HEALTHY:
        h = np.sort(rng.choice(h, MAX_HEALTHY, replace=False))
    nn = NearestNeighbors(n_neighbors=KNN).fit(P[h])

    def score(Xte):
        Q = pca.transform(np.clip((lognorm(Xte[:, gi]).toarray() - mu) / sd, -10, 10))
        return clf.predict_proba(Q)[:, 1], nn.kneighbors(Q)[0].mean(1), Q
    return score


def knn_to(ref, Q):
    return NearestNeighbors(n_neighbors=min(KNN, len(ref))).fit(ref).kneighbors(Q)[0].mean(1)


def specimen_control(c, Q, p, obj, setting):
    """Own-reference kNN: other healthy specimen vs held-out half of the main healthy specimen."""
    h = c[c.route == "normal"]
    n = h["HTAN Specimen ID"].value_counts()
    if len(n) < 2 or n.iloc[1] < 100:
        return []
    A = np.where((c["HTAN Specimen ID"] == n.index[0]).to_numpy())[0]
    B = np.where((c["HTAN Specimen ID"] == n.index[1]).to_numpy())[0]
    r = np.random.default_rng(zlib.crc32(p.encode()))
    ref = np.sort(r.choice(A, len(A) // 2, replace=False))
    ev = np.setdiff1d(A, ref)
    d = knn_to(Q[ref], Q)
    rows = [dict(object=obj, donor=p, setting=setting, contrast="other healthy specimen", n_ref=len(ref),
                 n_eval=len(ev), n_case=len(B), auroc=roc_auc_score(np.r_[np.zeros(len(ev)), np.ones(len(B))],
                                                                  np.r_[d[ev], d[B]]))]
    for route in ["conventional", "serrated"]:
        P = np.where((c.route == route).to_numpy())[0]
        if len(P) >= 50:
            rows.append(dict(object=obj, donor=p, setting=setting, contrast=f"{route} polyp", n_ref=len(ref),
                             n_eval=len(ev), n_case=len(P),
                             auroc=roc_auc_score(np.r_[np.zeros(len(ev)), np.ones(len(P))], np.r_[d[ev], d[P]])))
    print(rows, flush=True)
    return rows


def run(setting, Xtr_all, obs_tr, X_te_all, obs_te_all, people, names, rng, splits, shared=None):
    tabs, ctrl = [], []
    for p in people:
        if shared is None:
            pool = np.where((obs_tr.donor_id != p).to_numpy())[0]
            if len(pool) > MAX_TRAIN:
                pool = np.sort(rng.choice(pool, MAX_TRAIN, replace=False))
            score = fit_space(Xtr_all[pool], (obs_tr.route.to_numpy()[pool] != "normal").astype(int), names, rng)
        else:
            score = shared
        te = np.where((obs_te_all.donor_id == p).to_numpy())[0]
        lr, knn, Q = score(X_te_all[te])
        c = obs_te_all.iloc[te][["HTAN Specimen ID", "donor_id", "route", "Cell_Type", "object"]].copy()
        c["row"], c["setting"], c["sup_lr"], c["pca_knn"] = te, setting, lr, knn
        pos = pd.Series(np.arange(len(te)), index=te)
        for mode, sp in splits.items():
            ev, cal = sp[(setting, p)]
            v = np.full(len(te), np.nan)
            v[pos[ev].to_numpy()] = knn_to(Q[pos[cal].to_numpy()], Q[pos[ev].to_numpy()])
            c[f"pca_own_{mode}"] = v
        if setting == "lopo":
            ctrl += specimen_control(c, Q, p, c.object.iloc[0], setting)
        tabs.append(c.drop(columns="HTAN Specimen ID"))
        h = (c.route == "normal").to_numpy()
        print(setting, c.object.iloc[0], p, "healthy", h.sum(), "polyp", (~h).sum(),
              "median sup_lr healthy / polyp", round(np.median(lr[h]), 3), round(np.median(lr[~h]), 3), flush=True)
    return tabs, ctrl


def main(data_dir, cells_dir, out_dir, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    data = {}
    for obj in OBJECTS:
        X, obs, names = load_object(data_dir, cells_dir, obj)
        obs["object"] = obj
        data[obj] = (X.tocsr(), obs, pd.Index(names).astype(str))
    splits = {m: query_split({o: d[1] for o, d in data.items()}, m) for m in ["healthy", "all"]}
    tabs, ctrl = [], []
    for obj, (X, obs, names) in data.items():
        people = eligible(obs)[:2] if test else eligible(obs)
        print(obj, "lopo people", len(people), flush=True)
        t, k = run("lopo", X, obs, X, obs, people, names, rng, splits)
        tabs += t; ctrl += k
    (Xd, od, nd), (Xv, ov, nv) = data["DIS"], data["VAL"]
    # duplicated feature names: keep the first occurrence of each shared name
    nd_u, nv_u = ~nd.duplicated(), ~nv.duplicated()
    common = nd[nd_u].intersection(nv[nv_u])
    di = np.where(nd_u)[0][nd[nd_u].get_indexer(common)]
    vi = np.where(nv_u)[0][nv[nv_u].get_indexer(common)]
    Xd, Xv = Xd[:, di], Xv[:, vi]
    pool = np.arange(len(od))
    if len(pool) > MAX_TRAIN:
        pool = np.sort(rng.choice(pool, MAX_TRAIN, replace=False))
    shared = fit_space(Xd[pool], (od.route.to_numpy()[pool] != "normal").astype(int), common, rng)
    people = eligible(ov)[:2] if test else eligible(ov)
    print("transfer DIS -> VAL people", len(people), "shared genes", len(common), flush=True)
    t, k = run("transfer", Xd, od, Xv, ov, people, common, rng, splits, shared=shared)
    tabs += t; ctrl += k
    out = pd.concat(tabs, ignore_index=True)
    tag = "_test" if test else ""
    out.to_csv(out_dir / f"supervised_cells{tag}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(ctrl).to_csv(out_dir / f"specimen_control{tag}.tsv", sep="\t", index=False)
    print("wrote", len(out), "cells", flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:3], test="--test" in sys.argv)
