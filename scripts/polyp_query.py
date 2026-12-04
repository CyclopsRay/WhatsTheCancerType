"""Person-corrected models with a new person mapped in by scArches (query training).

Two training sets, one per run (no cell labels in training; donor_id is the batch key):
  healthy  healthy cells of the training people (<= 30,000): anomaly model, polyp never seen
  all      all cells of the training people, healthy + polyp (<= 60,000): polyp states are learned
Genes: 2,000 Seurat HVGs of all training-people cells (hvg_all in polyp_recon.py), MT-/RPL/RPS out.
scVI 2 x 128, 10 latent, NB, scArches settings (encode_covariates, layer norm, no batch norm,
dropout 0.2), KL warm-up 50, <= 200 epochs.

The held-out person is a new batch. Their healthy cells are split at random in half: `calib` is
used to fit the query (learns this person's donor embedding; everything else frozen), `eval` is
scored. In `all` runs a second query is fitted on all of the person's cells except `eval`
healthy (query_all; uses no specimen labels at all). Every score is on eval-healthy + polyp cells.

Scores per cell (higher = less like healthy):
  dist_train  mean distance to the 15 nearest training healthy cells (latent)
  dist_own    mean distance to the 15 nearest calib healthy cells of the same person (latent)
  recon_cal   depth-calibrated NB deviance (polyp_recon.py), `healthy` only
  polyp_nbr   share of training polyp cells among the 30 nearest training cells, `all` only
  cluster     polyp share of the Leiden cluster (training latent, res 1.0) that most of the cell's
              15 nearest training cells belong to, `all` only
Specimen origin (healthy vs polyp) of training cells is used for polyp_nbr / cluster; cell-type
labels (ASC, SSC) are used for evaluation only.

Two evaluations: leave-one-person-out within DIS and VAL; and transfer, one model on DIS
(genes shared with VAL) with each VAL person mapped in as a query.

Writes OUT_DIR/query_people_{mode}.tsv, query_cells_{mode}.tsv.gz.
Usage: python polyp_query.py DATA_DIR CELLS_DIR OUT_DIR {healthy,all} [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import anndata as ad
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.neighbors import NearestNeighbors

from next_common import OBJECTS, NEW_STATE, SEED, load_object, pick_hvg, counts_adata
from polyp_recon import encode_and_deviance

KNN, K_NBR, MIN_NORMAL, MIN_POLYP = 15, 30, 100, 50
MAX_TRAIN = {"healthy": 30000, "all": 60000}
ARCH = dict(n_layers=2, n_latent=10, gene_likelihood="nb", encode_covariates=True, dropout_rate=0.2,
            use_layer_norm="both", use_batch_norm="none")


def train_ref(X, obs, names, test):
    a = counts_adata(X, names, obs[["donor_id"]])
    scvi.model.SCVI.setup_anndata(a, batch_key="donor_id")
    m = scvi.model.SCVI(a, **ARCH)
    m.train(max_epochs=3 if test else 200, batch_size=512, early_stopping=True, check_val_every_n_epoch=5,
            plan_kwargs={"n_epochs_kl_warmup": 1 if test else 50}, enable_progress_bar=False)
    return m, len(m.history["elbo_train"])


def fit_query(ref, X, obs, names, test):
    q_ad = counts_adata(X, names, obs[["donor_id"]])
    q = scvi.model.SCVI.load_query_data(q_ad, ref)
    q.train(max_epochs=3 if test else 200, batch_size=min(512, len(q_ad)), early_stopping=True,
            check_val_every_n_epoch=5, plan_kwargs={"weight_decay": 0.0}, enable_progress_bar=False)
    return q


def knn_mean_dist(ref_z, z):
    return NearestNeighbors(n_neighbors=min(KNN, len(ref_z))).fit(ref_z).kneighbors(z)[0].mean(1)


def score_person(ref, mode, ztr, tr_polyp, tr_cluster, cl_polyp, X_te, obs_te, names, calib, ev, test):
    """Fit the query(s) for one held-out person and score the eval cells."""
    out = {}
    queries = {"own": calib} if mode == "healthy" else {"own": calib, "all": np.setdiff1d(np.arange(len(obs_te)), ev[obs_te.route.to_numpy()[ev] == "normal"])}
    ztr_h = ztr[~tr_polyp]
    for qname, fit_ix in queries.items():
        q = fit_query(ref, X_te[fit_ix], obs_te.iloc[fit_ix], names, test)
        ev_ad = counts_adata(X_te[ev], names, obs_te.iloc[ev][["donor_id"]])
        z = q.get_latent_representation(q._validate_anndata(ev_ad))
        z_cal = q.get_latent_representation(q._validate_anndata(counts_adata(X_te[calib], names, obs_te.iloc[calib][["donor_id"]])))
        out[f"{qname}_dist_train"] = knn_mean_dist(ztr_h, z)
        out[f"{qname}_dist_own"] = knn_mean_dist(z_cal, z)
        if mode == "healthy":
            _, dev, exp, sd = encode_and_deviance(q, ev_ad)
            out[f"{qname}_recon_cal"] = (dev.sum(1) - exp.sum(1)) / np.maximum(sd, 1e-6)
        else:
            nn = NearestNeighbors(n_neighbors=K_NBR).fit(ztr)
            idx = nn.kneighbors(z, return_distance=False)
            out[f"{qname}_polyp_nbr"] = tr_polyp[idx].mean(1)
            maj = pd.DataFrame(tr_cluster[idx[:, :KNN]]).mode(axis=1)[0].to_numpy()
            out[f"{qname}_cluster"] = cl_polyp.reindex(maj).to_numpy()
    return out


def evaluate(scores, c, obj, donor, setting, extra):
    rows = []
    hn = (c.route == "normal").to_numpy()
    for route in ["conventional", "serrated"]:
        pm = (c.route == route).to_numpy()
        if pm.sum() < MIN_POLYP or hn.sum() < 20:
            continue
        isnew = (c.Cell_Type[pm] == NEW_STATE[route]).to_numpy()
        y = np.r_[np.zeros(hn.sum()), np.ones(pm.sum())]
        row = dict(setting=setting, object=obj, donor=donor, route=route, n_eval_healthy=int(hn.sum()),
                   n_polyp=int(pm.sum()), base=round(pm.sum() / (pm.sum() + hn.sum()), 3),
                   new_share=round(isnew.mean(), 3), **extra)
        for s, v in scores.items():
            row[f"auroc_{s}"] = round(roc_auc_score(y, np.r_[v[hn], v[pm]]), 3)
            row[f"auprc_{s}"] = round(average_precision_score(y, np.r_[v[hn], v[pm]]), 3)
            if 5 <= isnew.sum() <= pm.sum() - 5:
                row[f"auroc_new_{s}"] = round(roc_auc_score(isnew, v[pm]), 3)
        rows.append(row)
        print(row, flush=True)
    return rows


def run_people(setting, mode, Xtr, obs_tr, X_all, obs_all, people, names, rng, test, ref=None):
    """Score each held-out person: a model per person trained on the others (lopo), or one shared ref."""
    rows, tabs = [], []
    for p in people:
        if ref is None:
            pool = np.where((obs_tr.donor_id != p).to_numpy())[0]
            tr = pool[obs_tr.route.to_numpy()[pool] == "normal"] if mode == "healthy" else pool
            if len(tr) > MAX_TRAIN[mode]:
                tr = np.sort(rng.choice(tr, MAX_TRAIN[mode], replace=False))
            gi = pick_hvg(Xtr[pool], names, rng=rng)
            m, ep = train_ref(Xtr[tr][:, gi], obs_tr.iloc[tr], names[gi], test)
            ztr, tr_polyp = m.get_latent_representation(), (obs_tr.route.to_numpy()[tr] != "normal")
            tr_cluster, cl_polyp = cluster(ztr, tr_polyp, mode)
        else:
            m, ep, gi, ztr, tr_polyp, tr_cluster, cl_polyp = ref
        te = np.where((obs_all.donor_id == p).to_numpy())[0]
        obs_te = obs_all.iloc[te].reset_index(drop=True)
        hix = np.where(obs_te.route.to_numpy() == "normal")[0]
        calib = np.sort(rng.choice(hix, len(hix) // 2, replace=False))
        ev = np.setdiff1d(np.arange(len(te)), calib)
        scores = score_person(m, mode, ztr, tr_polyp, tr_cluster, cl_polyp, X_all[te][:, gi], obs_te,
                              names[gi], calib, ev, test)
        c = obs_te.iloc[ev][["HTAN Specimen ID", "donor_id", "route", "Cell_Type", "object"]].copy()
        for s, v in scores.items():
            c[s] = v
        c["setting"] = setting
        tabs.append(c)
        rows += evaluate(scores, c, c.object.iloc[0], p, setting,
                         dict(n_train=len(ztr), n_genes=len(gi), epochs=ep))
    return rows, tabs


def cluster(ztr, tr_polyp, mode):
    if mode == "healthy":
        return None, None
    a = ad.AnnData(np.zeros((len(ztr), 1), dtype=np.float32))
    a.obsm["Z"] = ztr
    sc.pp.neighbors(a, use_rep="Z", n_neighbors=15, random_state=SEED)
    sc.tl.leiden(a, resolution=1.0, random_state=SEED, flavor="igraph", n_iterations=2)
    cl = a.obs.leiden.astype(int).to_numpy()
    return cl, pd.Series(tr_polyp).groupby(cl).mean()


def eligible(obs):
    counts = obs.groupby(["donor_id", "route"]).size().unstack(fill_value=0)
    return [d for d, r in counts.iterrows() if r.get("normal", 0) >= MIN_NORMAL
            and max(r.get("conventional", 0), r.get("serrated", 0)) >= MIN_POLYP]


def main(data_dir, cells_dir, out_dir, mode, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    scvi.settings.seed = SEED
    rng = np.random.default_rng(SEED)
    tag = mode + ("_test" if test else "")
    data = {}
    for obj in OBJECTS:
        X, obs, names = load_object(data_dir, cells_dir, obj)
        obs["object"] = obj
        data[obj] = (X, obs, ad.utils.make_index_unique(pd.Index(names).astype(str)))
    rows, tabs = [], []
    for obj, (X, obs, names) in data.items():
        people = eligible(obs)[:2] if test else eligible(obs)
        print(obj, mode, "lopo people", len(people), flush=True)
        r, t = run_people("lopo", mode, X, obs, X, obs, people, names, rng, test)
        rows += r; tabs += t
    # transfer: one DIS model, VAL people as queries; genes shared by both objects
    (Xd, od, nd), (Xv, ov, nv) = data["DIS"], data["VAL"]
    common = nd.intersection(nv)
    Xd, Xv = Xd[:, nd.get_indexer(common)], Xv[:, nv.get_indexer(common)]
    tr = np.arange(len(od)) if mode == "all" else np.where(od.route.to_numpy() == "normal")[0]
    if len(tr) > MAX_TRAIN[mode]:
        tr = np.sort(rng.choice(tr, MAX_TRAIN[mode], replace=False))
    gi = pick_hvg(Xd, common, rng=rng)
    m, ep = train_ref(Xd[tr][:, gi], od.iloc[tr], common[gi], test)
    ztr, tr_polyp = m.get_latent_representation(), (od.route.to_numpy()[tr] != "normal")
    tr_cluster, cl_polyp = cluster(ztr, tr_polyp, mode)
    people = eligible(ov)[:2] if test else eligible(ov)
    print("transfer DIS -> VAL people", len(people), "shared genes", len(common), flush=True)
    r, t = run_people("transfer", mode, Xd, od, Xv, ov, people, common, rng, test,
                      ref=(m, ep, gi, ztr, tr_polyp, tr_cluster, cl_polyp))
    rows += r; tabs += t
    people = pd.DataFrame(rows)
    people.to_csv(out_dir / f"query_people_{tag}.tsv", sep="\t", index=False)
    pd.concat(tabs, ignore_index=True).to_csv(out_dir / f"query_cells_{tag}.tsv.gz", sep="\t", index=False)
    summarize(people)


def summarize(people):
    scores = sorted({c[len("auroc_"):] for c in people.columns if c.startswith("auroc_") and not c.startswith("auroc_new_")})
    for (setting, route), g in people.groupby(["setting", "route"]):
        for s in scores:
            new = g.get(f"auroc_new_{s}", pd.Series(dtype=float)).dropna()
            print(f"{setting:8s} {route:13s} {s:16s} n={len(g):2d} AUROC median {g[f'auroc_{s}'].median():.3f} "
                  f"(>0.7 in {(g[f'auroc_{s}'] > 0.7).sum()}) | AUPRC lift {(g[f'auprc_{s}'] / g.base).median():.2f}x"
                  f" | new-cell AUROC {new.median():.3f} (n={len(new)})")


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:4], test="--test" in sys.argv)
