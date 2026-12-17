"""Direction field on tissue: has a spot already started to move the way its cells are predicted to move?

Step 2 gives every healthy cell a predicted direction of change (cell_direction.py). Here the field
is carried onto the Visium polyp sections that hold pathologist-marked normal mucosa (8270_1, _2, _3,
_5). A direction alone cannot say "this spot will become a polyp" (every spot gets an arrow), so the
score is how far a spot has already moved along its predicted direction:
  space     50 PCs from the DIS + VAL single cells (genes shared with the sections). Cells are centred
            on their person's healthy-cell mean, spots on their section's normal-mucosa mean, which
            removes the person and the platform offset.
  field     MLP v(x, route) trained on 1 - cosine as before, on people who have no Visium section.
  baseline  for spot i, the mean of its 15 nearest normal_mucosa spots of the same section in PC space
            (itself left out): the healthy state it most resembles, b_i.
  scores    field   <z_i - b_i, unit(v(b_i, route))>   moved along the predicted direction
            centre  <z_i - b_i, unit(C_route - b_i)>    moved toward the average polyp of the route
            global  <z_i, unit(C_route)>                no matched baseline
            wrong   field score with the other route's field (control)
            dist    |z_i - b_i|                         moved at all, any direction (control)
Readouts per section (raw and hex-smoothed):
  found   AUROC adenoma vs normal_mucosa spots (does the score find the existing polyp?)
  field   in normal_mucosa spots only: Spearman of the score with distance to the nearest adenoma
          spot, also partial on log depth; mean score within 2 spot spacings vs beyond 5
          (is the lining next to the polyp already moving? only 8270_2 and 8270_5 touch the polyp)
  ahead   normal spots scoring above the median adenoma spot: how many, and how close to the polyp
There is no follow-up of any tissue, so "will become a polyp" cannot be checked; closeness to the
existing polyp is the only stand-in.

Writes OUT_DIR/dirsp_spots.tsv.gz, dirsp_metrics.tsv.

Usage: python direction_spatial.py DATA_DIR CELLS_DIR ST_DIR OUT_DIR [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

from cell_direction import MIN_NORMAL, MIN_POLYP, N_PC, N_SIDE, ROUTE_OF, ROUTES, TYPES, field, load_pooled, match, train_field, unit
from extra_spot_anomaly import LABELLED, VIS_PEOPLE, first_index, load_sections, short
from map_analysis import smooth
from next_common import SEED, lognorm, pick_hvg
from polyp_flow import DEV, pick, seed_of

K_BASE, SPACING = 15, 44.8


def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    res = lambda a: a - np.polyval(np.polyfit(rz, a, 1), rz)
    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def main(data_dir, cells_dir, st_dir, out_dir, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(SEED)
    tag = "_test" if test else ""
    print("device", DEV, flush=True)
    secs = {c: s for c, s in load_sections_polyp(Path(st_dir)).items() if short(c) in LABELLED}
    X, obs, names = load_pooled(data_dir, cells_dir)
    keep = np.ones(len(names), bool)
    for s in secs.values():
        keep &= np.asarray(names.isin(s["genes"]))
    X, names = X[:, np.where(keep)[0]], names[keep]
    print("cells", X.shape, "genes shared with the sections", flush=True)
    hv = pick_hvg(X, names)
    L = lognorm(X[:, hv]).toarray()
    sub = pick(np.arange(len(L)), 40000, SEED)
    mu, sd = L[sub].mean(0), L[sub].std(0) + 1e-6
    pca = PCA(N_PC, random_state=SEED).fit(np.clip((L[sub] - mu) / sd, -10, 10))
    E = pca.transform(np.clip((L - mu) / sd, -10, 10))
    norm = np.sqrt((E ** 2).sum(1).mean())
    E = (E / norm).astype(np.float32)
    Et = torch.tensor(E, device=DEV)
    donor, route, ptype = obs.donor_id.to_numpy(), obs.route.to_numpy(), obs.Polyp_Type.to_numpy()
    i, j = np.random.default_rng(SEED).integers(0, len(E), (2, 20000))
    scale = float(np.median(((E[i] - E[j]) ** 2).sum(1)))

    xs, ds, rids, cen = [], [], [], {0: [], 1: []}
    people = [q for q in sorted(set(donor)) if q not in VIS_PEOPLE]
    for q in people[:8] if test else people:
        nl = np.where((donor == q) & (route == "normal"))[0]
        for t in TYPES:
            po = np.where((donor == q) & (ptype == t))[0]
            if len(nl) < MIN_NORMAL or len(po) < MIN_POLYP:
                continue
            src, tgt = pick(nl, N_SIDE, seed_of(q, t, 0)), pick(po, N_SIDE, seed_of(q, t, 1))
            d, _ = match(Et, src, tgt, scale)
            off = Et[nl].mean(0, keepdim=True)
            r = ROUTES.index(ROUTE_OF[t])
            xs.append(Et[src] - off); ds.append(d)
            rids.append(torch.full((len(src),), r, device=DEV))
            cen[r].append((Et[tgt] - off).mean(0))
    x, d, rid = torch.cat(xs), torch.cat(ds), torch.cat(rids)
    print("training pairs", len(xs), "conventional", len(cen[0]), "serrated", len(cen[1]), flush=True)
    net = train_field(x, d, torch.nn.functional.one_hot(rid, 2).float(), 300 if test else 3000)
    C = torch.stack([torch.stack(cen[r]).mean(0) for r in range(2)])

    rows, mets = [], []
    for cap, s in secs.items():
        Ls = lognorm(s["X"][:, first_index(s["genes"], names[hv])]).toarray()
        Z = (pca.transform(np.clip((Ls - mu) / sd, -10, 10)) / norm).astype(np.float32)
        o = s["obs"].copy()
        ann = o.annotation.to_numpy()
        nm, ad_ = ann == "normal_mucosa", ann == "adenoma"
        Z = Z - Z[nm].mean(0)
        nn = NearestNeighbors(n_neighbors=K_BASE + 1).fit(Z[nm])
        idx = nn.kneighbors(Z, return_distance=False)
        self_ = np.where(nm)[0]
        pos = {g: k for k, g in enumerate(self_)}
        B = np.empty_like(Z)
        for k in range(len(Z)):
            nb = [n for n in idx[k] if n != pos.get(k, -1)][:K_BASE]
            B[k] = Z[nm][nb].mean(0)
        Zt, Bt = torch.tensor(Z, device=DEV), torch.tensor(B, device=DEV)
        r = ROUTES.index(s["route"])
        dz = Zt - Bt
        o["field"] = (dz * unit(field(net, Bt, 2, r))).sum(1).cpu().numpy()
        o["wrong"] = (dz * unit(field(net, Bt, 2, 1 - r))).sum(1).cpu().numpy()
        o["centre"] = (dz * unit(C[r][None] - Bt)).sum(1).cpu().numpy()
        o["global"] = (Zt * unit(C[r][None])).sum(1).cpu().numpy()
        o["dist"] = dz.norm(dim=1).cpu().numpy()
        xy = o[["x", "y"]].to_numpy()
        o["to_adenoma"] = cKDTree(xy[ad_]).query(xy)[0] / SPACING if ad_.any() else np.nan
        o["capture"], o["route"] = cap, s["route"]
        o["log_umi"] = np.log(o.umi.clip(lower=1))
        for sc in ["field", "wrong", "centre", "global", "dist"]:
            o[sc + "_sm"] = smooth(o, o[sc].to_numpy())
            for col in (sc, sc + "_sm"):
                a, n = o.loc[ad_, col], o.loc[nm, col]
                dn, un = o.loc[nm, "to_adenoma"], o.loc[nm, "log_umi"]
                rho, p = spearmanr(dn, n)
                ahead = n > a.median()
                mets.append(dict(capture=cap, route=s["route"], score=col, n_adenoma=int(ad_.sum()), n_normal=int(nm.sum()),
                                 auc_adenoma_vs_normal=roc_auc_score(np.r_[np.ones(len(a)), np.zeros(len(n))], np.r_[a, n]),
                                 rho_depth_all=spearmanr(o.log_umi, o[col])[0],
                                 min_normal_dist=float(dn.min()), rho_normal_dist=rho, p_normal_dist=p,
                                 partial_rho_normal_dist=partial_spearman(dn, n, un),
                                 normal_le2=n[dn <= 2].mean(), n_le2=int((dn <= 2).sum()),
                                 normal_gt5=n[dn > 5].mean(), n_gt5=int((dn > 5).sum()),
                                 adenoma_median=a.median(), n_ahead=int(ahead.sum()),
                                 ahead_median_dist=float(dn[ahead].median()) if ahead.any() else np.nan,
                                 normal_median_dist=float(dn.median())))
        rows.append(o)
    pd.concat(rows).to_csv(out_dir / f"dirsp_spots{tag}.tsv.gz", sep="\t")
    m = pd.DataFrame(mets)
    m.to_csv(out_dir / f"dirsp_metrics{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 200, "display.max_columns", 30)
    print(m.round(3).to_string())


def load_sections_polyp(st_dir):
    """load_sections restricted to the HTA11 polyp captures (ST_master also holds carcinoma captures)."""
    class Only:
        def glob(self, _):
            return [p for p in sorted(st_dir.glob("*_master.h5ad")) if "HTA11" in p.name and p.name[:4] in ("7319", "8270")]
    return load_sections(Only())


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:4], test="--test" in sys.argv)
