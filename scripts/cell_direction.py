"""Direction field: which way does a healthy cell move when its tissue becomes a polyp?

Space: 50 PCs of log-normalised HVGs, DIS and VAL pooled on their shared genes, one PCA for all
cells (unsupervised; the held-out person's labels and pairing never enter it), divided by the
overall SD.
Actual direction: per person and polyp type, entropic optimal transport from the person's healthy
cells to their own polyp cells (every polyp cell reached, healthy side KL-relaxed, as in step 4).
A healthy cell's target is the mass-weighted mean of the polyp cells it is matched to; its actual
direction is target - cell, as a unit vector.
Field: an MLP v(x) -> 50-d vector, trained with loss 1 - cos(v(x), actual direction), i.e. the
right-hand side of a time-free ODE dx/dt = v(x) with the speed thrown away. Three versions:
  blind  v(x)            no polyp information
  route  v(x, route)     conventional / serrated
  type   v(x, type)      TA / TVA / HP / SSL
Leave-one-person-out. Readouts per held-out person and polyp:
  cosine   mean cos(predicted, actual) over that person's healthy cells, against
           constant (training mean displacement), to-centre (training polyp centre - x),
           kNN (mean direction of the 50 nearest training healthy cells) and a split-half
           ceiling (the person's polyp cells split in two, matched separately).
  call     the actual directions are compared with each route's / type's field; the best mean
           cosine names the polyp. Comparators: same rule with to-centre or constant directions,
           and the nearest training centre of the polyp cells alone.
  forecast the blind field's direction (healthy cells only) compared with the two route fields.
Snapshots, not time: "direction" is the direction of the matching, not a watched trajectory.

Writes OUT_DIR/direction_pairs.tsv, direction_by_state.tsv, direction_summary.tsv,
direction_arrows.npz.

Usage: python cell_direction.py DATA_DIR CELLS_DIR OUT_DIR [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from sklearn.decomposition import PCA

from next_common import OBJECTS, SEED, load_object, lognorm, pick_hvg
from polyp_flow import DEV, mlp, pick, seed_of, semi_uot, sqdist

ROUTE_OF = {"TA": "conventional", "TVA": "conventional", "HP": "serrated", "SSL": "serrated"}
TYPES, ROUTES = list(ROUTE_OF), ["conventional", "serrated"]
N_PC, N_SIDE, K_NN = 50, 1500, 50
MIN_NORMAL, MIN_POLYP = 100, 50


def unit(v):
    return v / v.norm(dim=1, keepdim=True).clamp_min(1e-8)


def cos(a, b):
    return (unit(a) * unit(b)).sum(1)


def load_pooled(data_dir, cells_dir):
    parts = [load_object(data_dir, cells_dir, o) for o in OBJECTS]
    shared = parts[0][2].drop_duplicates()
    for _, _, names in parts[1:]:
        shared = shared[shared.isin(names)]
    X = sp.vstack([x[:, pd.Index(names).get_indexer(shared) if names.is_unique
                     else np.array([np.where(names == g)[0][0] for g in shared])] for x, _, names in parts]).tocsr()
    obs = pd.concat([o for _, o, _ in parts], ignore_index=True)
    return X, obs, shared


def embed(X, names):
    hv = pick_hvg(X, names)
    L = lognorm(X[:, hv]).toarray()
    sub = pick(np.arange(len(L)), 40000, SEED)
    mu, sd = L[sub].mean(0), L[sub].std(0) + 1e-6
    pca = PCA(N_PC, random_state=SEED).fit(np.clip((L[sub] - mu) / sd, -10, 10))
    E = pca.transform(np.clip((L - mu) / sd, -10, 10))
    return (E / np.sqrt((E ** 2).sum(1).mean())).astype(np.float32)


def match(Et, src, tgt, scale):
    P = semi_uot(sqdist(Et[src], Et[tgt]) / scale)
    row = P.sum(1, keepdim=True)
    return (P @ Et[tgt]) / row.clamp_min(1e-30) - Et[src], (row.squeeze(1) * len(src))


def train_field(x, d, cond, steps):
    """cond: (n, k) one-hot or None. Loss 1 - cos."""
    k = 0 if cond is None else cond.shape[1]
    net = mlp(N_PC + k, N_PC)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps)
    u = unit(d)
    for _ in range(steps):
        b = torch.randint(0, len(x), (1024,), device=DEV)
        inp = x[b] if cond is None else torch.cat([x[b], cond[b]], 1)
        loss = (1 - (unit(net(inp)) * u[b]).sum(1)).mean()
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
    return net


@torch.no_grad()
def field(net, x, k=0, i=None):
    if k == 0:
        return net(x)
    c = torch.zeros(len(x), k, device=DEV)
    c[:, i] = 1
    return net(torch.cat([x, c], 1))


@torch.no_grad()
def knn_dir(xq, xt, ut):
    idx = torch.cdist(xq, xt).topk(K_NN, largest=False).indices
    return ut[idx].mean(1)


def main(data_dir, cells_dir, out_dir, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(SEED)
    tag = "_test" if test else ""
    steps = 300 if test else 3000
    print("device", DEV, flush=True)
    X, obs, names = load_pooled(data_dir, cells_dir)
    print("pooled cells", X.shape, flush=True)
    E = embed(X, names)
    del X
    Et = torch.tensor(E, device=DEV)
    donor, route, ptype = obs.donor_id.to_numpy(), obs.route.to_numpy(), obs.Polyp_Type.to_numpy()
    state, cohort = obs.Cell_Type.to_numpy(), obs.object.to_numpy()
    i, j = np.random.default_rng(SEED).integers(0, len(E), (2, 20000))
    scale = float(np.median(((E[i] - E[j]) ** 2).sum(1)))

    # one matching per person x polyp type, plus two split-half matchings for the ceiling
    M = []
    for q in sorted(set(donor)):
        nl = np.where((donor == q) & (route == "normal"))[0]
        for t in TYPES:
            po = np.where((donor == q) & (ptype == t))[0]
            if len(nl) < MIN_NORMAL or len(po) < MIN_POLYP:
                continue
            src, tgt = pick(nl, N_SIDE, seed_of(q, t, 0)), pick(po, N_SIDE, seed_of(q, t, 1))
            d, mass = match(Et, src, tgt, scale)
            perm = np.random.default_rng(seed_of(q, t, 2)).permutation(len(tgt))
            da, _ = match(Et, src, np.sort(tgt[perm[: len(tgt) // 2]]), scale)
            db, _ = match(Et, src, np.sort(tgt[perm[len(tgt) // 2:]]), scale)
            M.append(dict(donor=q, type=t, route=ROUTE_OF[t], cohort=cohort[src[0]], src=src, tgt=tgt, d=d,
                          mass=mass, ceil=cos(da, db), n_healthy=len(nl), n_polyp=len(po)))
    people = sorted({m["donor"] for m in M})
    print("person x type pairs", len(M), "people", len(people),
          pd.Series([m["type"] for m in M]).value_counts().to_dict(), flush=True)
    if test:
        people = people[:3]

    rows, srows, arrows = [], [], {}
    for p in people:
        tr = [m for m in M if m["donor"] != p]
        x = torch.cat([Et[m["src"]] for m in tr])
        d = torch.cat([m["d"] for m in tr])
        rid = torch.cat([torch.full((len(m["src"]),), ROUTES.index(m["route"]), device=DEV) for m in tr])
        tid = torch.cat([torch.full((len(m["src"]),), TYPES.index(m["type"]), device=DEV) for m in tr])
        oh = torch.nn.functional.one_hot
        net_b = train_field(x, d, None, steps)
        net_r = train_field(x, d, oh(rid, 2).float(), steps)
        net_t = train_field(x, d, oh(tid, 4).float(), steps)
        u = unit(d)
        const_b = d.mean(0, keepdim=True)
        const_r = [d[rid == k].mean(0, keepdim=True) for k in range(2)]
        const_t = [d[tid == k].mean(0, keepdim=True) if (tid == k).any() else None for k in range(4)]
        tg = lambda key, val: torch.cat([Et[m["tgt"]] for m in tr if m[key] == val] or [Et[:0]])
        cen_b = torch.cat([Et[m["tgt"]] for m in tr]).mean(0, keepdim=True)
        cen_r = [tg("route", r).mean(0, keepdim=True) for r in ROUTES]
        cen_t = [tg("type", t).mean(0, keepdim=True) if len(tg("type", t)) else None for t in TYPES]

        for m in [m for m in M if m["donor"] == p]:
            xh, dh, w = Et[m["src"]], m["d"], m["mass"] / m["mass"].sum()
            r, t = ROUTES.index(m["route"]), TYPES.index(m["type"])
            vb, vr = field(net_b, xh), [field(net_r, xh, 2, k) for k in range(2)]
            vt = [field(net_t, xh, 4, k) for k in range(4)]
            per_cell = {
                "nn_blind": cos(vb, dh), "nn_route": cos(vr[r], dh), "nn_type": cos(vt[t], dh),
                "nn_wrong_route": cos(vr[1 - r], dh),
                "const_blind": cos(const_b.expand_as(dh), dh), "const_route": cos(const_r[r].expand_as(dh), dh),
                "centre_blind": cos(cen_b - xh, dh), "centre_route": cos(cen_r[r] - xh, dh),
                "knn_route": cos(knn_dir(xh, x[rid == r], u[rid == r]), dh), "ceiling": m["ceil"],
            }
            row = dict(donor=p, cohort=m["cohort"], type=m["type"], route=m["route"],
                       n_healthy=m["n_healthy"], n_polyp=m["n_polyp"])
            row.update({f"cos_{k}": round(float(v.mean()), 4) for k, v in per_cell.items()})
            row["cosw_nn_route"] = round(float((per_cell["nn_route"] * w).sum()), 4)
            row["cosw_centre_route"] = round(float((per_cell["centre_route"] * w).sum()), 4)
            # naming the polyp from the actual directions
            sc_r = {"nn": [float(cos(v, dh).mean()) for v in vr],
                    "centre": [float(cos(c - xh, dh).mean()) for c in cen_r],
                    "const": [float(cos(c.expand_as(dh), dh).mean()) for c in const_r]}
            sc_t = {"nn": [float(cos(v, dh).mean()) if const_t[k] is not None else -9 for k, v in enumerate(vt)],
                    "centre": [float(cos(c - xh, dh).mean()) if c is not None else -9 for c in cen_t],
                    "const": [float(cos(c.expand_as(dh), dh).mean()) if c is not None else -9 for c in const_t]}
            for k in sc_r:
                row[f"route_call_{k}"] = ROUTES[int(np.argmax(sc_r[k]))]
                row[f"type_call_{k}"] = TYPES[int(np.argmax(sc_t[k]))]
            row["score_conventional"], row["score_serrated"] = (round(s, 4) for s in sc_r["nn"])
            for k, tname in enumerate(TYPES):
                row[f"score_{tname}"] = round(sc_t["nn"][k], 4)
            pm = Et[m["tgt"]].mean(0, keepdim=True)
            row["route_call_polyp_only"] = ROUTES[int(np.argmin([float((pm - c).norm()) for c in cen_r]))]
            row["type_call_polyp_only"] = TYPES[int(np.argmin([float((pm - c).norm()) if c is not None else 9e9
                                                                for c in cen_t]))]
            # forecast from the healthy cells alone
            fc = [float(cos(vb, v).mean()) for v in vr]
            row["forecast_margin_conventional"] = round(fc[0] - fc[1], 4)
            row["route_call_forecast"] = ROUTES[int(np.argmax(fc))]
            rows.append(row)
            print(row, flush=True)
            st = state[m["src"]]
            for s in np.unique(st):
                k = torch.tensor(st == s, device=DEV)
                srows.append(dict(donor=p, type=m["type"], route=m["route"], state=s, n=int(k.sum()),
                                  mass_share=round(float(w[k].sum()), 4),
                                  **{f"cos_{n}": round(float(v[k].mean()), 4) for n, v in per_cell.items()}))
            key = f"{p}|{m['type']}"
            arrows[key + "|x"] = xh[:, :2].cpu().numpy()
            arrows[key + "|actual"] = unit(dh)[:, :2].cpu().numpy()
            arrows[key + "|pred"] = unit(vr[r])[:, :2].cpu().numpy()
            arrows[key + "|cos"] = per_cell["nn_route"].cpu().numpy()

    t = pd.DataFrame(rows)
    t.to_csv(out_dir / f"direction_pairs{tag}.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(out_dir / f"direction_by_state{tag}.tsv", sep="\t", index=False)
    np.savez_compressed(out_dir / f"direction_arrows{tag}.npz", **arrows)
    summary(t, out_dir, tag)


def summary(t, out_dir, tag=""):
    cols = [c for c in t.columns if c.startswith("cos_")]
    rows = []
    for name, g in [("all", t)] + list(t.groupby("route")) + list(t.groupby("cohort")) + list(t.groupby("type")):
        r = dict(group=name, n=len(g))
        r.update({f"median_{c}": round(g[c].median(), 3) for c in cols})
        for base in ["const_route", "centre_route", "knn_route", "nn_wrong_route", "nn_blind"]:
            r[f"nn_route_beats_{base}"] = int((g.cos_nn_route > g[f"cos_{base}"]).sum())
        for k in ["nn", "centre", "const", "polyp_only", "forecast"]:
            r[f"route_right_{k}"] = int((g[f"route_call_{k}"] == g.route).sum())
            if k != "forecast":
                r[f"type_right_{k}"] = int((g[f"type_call_{k}"] == g.type).sum())
        rows.append(r)
    s = pd.DataFrame(rows)
    s.to_csv(out_dir / f"direction_summary{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 200)
    print(s.set_index("group").T.to_string())
    print(pd.crosstab(t.type, t.type_call_nn))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    if a[0] == "summary":
        summary(pd.read_csv(Path(a[1]) / "direction_pairs.tsv", sep="\t"), Path(a[1]))
    else:
        main(*a[:3], test="--test" in sys.argv)
