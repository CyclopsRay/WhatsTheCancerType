"""Direction field, round 2: can the per-cell direction be predicted better, and what limits it?

Same actual directions as cell_direction.py (same-person entropic OT, healthy -> own polyp, unit
vectors in 50 PCs). Changes and additions:
  genes    symbols shared by DIS, VAL and the held-out cohort NEWCo; HVGs and PCA from DIS + VAL
           only; NEWCo cells are projected, never fitted.
  spaces   raw      the PCs as they are
           centred  each person's cells minus the mean of that person's own healthy cells (needs
                    only healthy cells; removes the person and cohort offset; directions unchanged)
  fields   plain    MLP v(x, route), as before
           resid    unit(route centre - x) + MLP(x, route): starts as "point at the average polyp"
                    and learns a correction
           size     resid with the polyp's size (log cm) as an extra input (DIS / VAL only)
           all three stop early on an inner hold-out of every 5th training person
  ladder   what would the cosine be if we knew more about the person's polyp?
           route centre (nothing known) -> comp (its real cell-state mix, training state centres)
           -> own (its real centre) -> ceiling (split-half matching)
  detail   cosine for cells that move far vs little (above / below the person's median length)
  calls    route from actual directions (resid field vs the centre rule)
  newco    fields trained on all DIS + VAL people, frozen, applied to the NEWCo people

Writes OUT_DIR/dir2_pairs.tsv (one row per space x cohort x person x polyp), dir2_by_state.tsv,
dir2_summary.tsv.

Usage: python cell_direction2.py DATA_DIR CELLS_DIR NEWCO_DIR SIZE_TSV OUT_DIR [--test]
"""
import copy
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from sklearn.decomposition import PCA

from cell_direction import MIN_NORMAL, MIN_POLYP, N_PC, N_SIDE, ROUTE_OF, ROUTES, TYPES, cos, match, unit
from next_common import OBJECTS, SEED, load_object, lognorm, pick_hvg
from polyp_flow import DEV, mlp, pick, seed_of

STATES = ["ABS", "GOB", "TAC", "STM", "ASC", "SSC", "CT", "TUF", "EE"]


def load_all(data_dir, cells_dir, newco_dir):
    parts = [load_object(data_dir, cells_dir, o) for o in OBJECTS]
    newco_dir = Path(newco_dir)
    cn = pd.read_csv(newco_dir / "NEWCo_cells.tsv.gz", sep="\t")
    Xn = sp.load_npz(newco_dir / "newco_counts.npz").tocsr().astype(np.float32)
    gn = pd.Index(pd.read_csv(newco_dir / "newco_genes.tsv", sep="\t").gene.astype(str))
    use = np.where(cn.route.isin(["normal", "conventional", "serrated"]).to_numpy())[0]
    parts.append((Xn[use], cn.iloc[use].reset_index(drop=True), gn))
    shared = parts[0][2].drop_duplicates()
    for _, _, names in parts[1:]:
        shared = shared[shared.isin(names)]
    first = lambda names: pd.Series(np.arange(len(names)), index=names).groupby(level=0).first().reindex(shared).to_numpy()
    X = sp.vstack([x[:, first(names)] for x, _, names in parts]).tocsr()
    obs = pd.concat([o for _, o, _ in parts], ignore_index=True)
    return X, obs, shared


def embed(X, names, fit):
    """HVGs, scaling and PCA from the `fit` cells only; everything is projected."""
    hv = pick_hvg(X[fit], names)
    L = lognorm(X[:, hv]).toarray()
    sub = pick(fit, 40000, SEED)
    mu, sd = L[sub].mean(0), L[sub].std(0) + 1e-6
    pca = PCA(N_PC, random_state=SEED).fit(np.clip((L[sub] - mu) / sd, -10, 10))
    E = pca.transform(np.clip((L - mu) / sd, -10, 10))
    return (E / np.sqrt((E[fit] ** 2).sum(1).mean())).astype(np.float32)


class Field(torch.nn.Module):
    def __init__(self, centres=None, extra=0):
        super().__init__()
        self.net = mlp(N_PC + 2 + extra, N_PC)
        self.centres = centres
        if centres is not None:
            torch.nn.init.zeros_(self.net[-1].weight)
            torch.nn.init.zeros_(self.net[-1].bias)

    def forward(self, x, rid, extra=None):
        inp = [x, torch.nn.functional.one_hot(rid, 2).float()] + ([] if extra is None else [extra])
        out = self.net(torch.cat(inp, 1))
        return out if self.centres is None else out + unit(self.centres[rid] - x)


def train(model, tr, va, steps, use_size=False):
    """tr / va: lists of pair dicts with x, u (unit directions), rid, size. Early stop on va pairs."""
    x = torch.cat([m["x"] for m in tr]); u = torch.cat([m["u"] for m in tr])
    rid = torch.cat([torch.full((len(m["x"]),), m["rid"], device=DEV) for m in tr])
    sz = torch.cat([torch.full((len(m["x"]), 1), m["size"], device=DEV) for m in tr])
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps)
    best, best_state, best_step = -9, copy.deepcopy(model.state_dict()), 0
    for step in range(steps + 1):
        if step % 150 == 0:
            with torch.no_grad():
                s = float(np.mean([float(cos(predict(model, m["x"], m["rid"], m["size"], use_size), m["u"]).mean())
                                   for m in va]))
            if s > best:
                best, best_state, best_step = s, copy.deepcopy(model.state_dict()), step
        if step == steps:
            break
        b = torch.randint(0, len(x), (1024,), device=DEV)
        loss = (1 - (unit(model(x[b], rid[b], sz[b] if use_size else None)) * u[b]).sum(1)).mean()
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
    model.load_state_dict(best_state)
    return model, best_step


@torch.no_grad()
def predict(model, x, r, size, use_size=False):
    rid = torch.full((len(x),), r, device=DEV)
    return model(x, rid, torch.full((len(x), 1), size, device=DEV) if use_size else None)


def fit_fields(tr, steps):
    val_people = set(sorted({m["donor"] for m in tr})[::5])
    a, b = [m for m in tr if m["donor"] not in val_people], [m for m in tr if m["donor"] in val_people]
    cen = torch.cat([torch.cat([m["xt"] for m in tr if m["rid"] == r]).mean(0, keepdim=True) for r in range(2)])
    out = {"centres": cen}
    out["plain"], s1 = train(Field().to(DEV), a, b, steps)
    out["resid"], s2 = train(Field(cen).to(DEV), a, b, steps)
    out["size"], s3 = train(Field(cen, 1).to(DEV), a, b, steps, use_size=True)
    out["steps"] = (s1, s2, s3)
    # training centres of each polyp cell state, per route (for the composition rung)
    sc = {}
    for r in range(2):
        xt = torch.cat([m["xt"] for m in tr if m["rid"] == r])
        st = np.concatenate([m["st_t"] for m in tr if m["rid"] == r])
        sc[r] = {s: xt[torch.tensor(st == s, device=DEV)].mean(0) for s in STATES if (st == s).sum() >= 20}
    out["state_centres"] = sc
    return out


def evaluate(m, F, space, with_size=True):
    x, u, r = m["x"], m["u"], m["rid"]
    cen = F["centres"]
    sc = F["state_centres"][r]
    share = pd.Series(m["st_t"]).value_counts(normalize=True)
    keep = [s for s in sc if s in share.index]
    comp = sum(share[s] * sc[s] for s in keep) / sum(share[s] for s in keep)
    per = {"centre": cos(cen[r] - x, u), "plain": cos(predict(F["plain"], x, r, 0), u),
           "resid": cos(predict(F["resid"], x, r, 0), u),
           "resid_wrong": cos(predict(F["resid"], x, 1 - r, 0), u), "centre_wrong": cos(cen[1 - r] - x, u),
           "comp": cos(comp[None] - x, u), "own": cos(m["xt"].mean(0, keepdim=True) - x, u), "ceiling": m["ceil"]}
    if with_size:
        per["size"] = cos(predict(F["size"], x, r, m["size"], True), u)
    row = dict(space=space, cohort=m["cohort"], donor=m["donor"], type=m["type"], route=m["route"],
               size_cm=m["size_cm"], new_share=round(float(np.isin(m["st_t"], ["ASC", "SSC"]).mean()), 3))
    row.update({f"cos_{k}": round(float(v.mean()), 4) for k, v in per.items()})
    far = m["len"] > m["len"].median()
    for k in ["centre", "resid", "ceiling"]:
        row[f"far_{k}"] = round(float(per[k][far].mean()), 4)
        row[f"near_{k}"] = round(float(per[k][~far].mean()), 4)
    row["route_call_resid"] = ROUTES[r if row["cos_resid"] > row["cos_resid_wrong"] else 1 - r]
    row["route_call_centre"] = ROUTES[r if row["cos_centre"] > row["cos_centre_wrong"] else 1 - r]
    row["route_margin_resid"] = round(row["cos_resid"] - row["cos_resid_wrong"], 4)
    srows = []
    for s in np.unique(m["st"]):
        k = torch.tensor(m["st"] == s, device=DEV)
        srows.append(dict(space=space, cohort=m["cohort"], donor=m["donor"], type=m["type"], route=m["route"],
                          state=s, n=int(k.sum()), **{f"cos_{n}": round(float(v[k].mean()), 4) for n, v in per.items()}))
    return row, srows


def main(data_dir, cells_dir, newco_dir, size_tsv, out_dir, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(SEED)
    tag, steps = ("_test", 450) if test else ("", 3000)
    print("device", DEV, flush=True)
    X, obs, names = load_all(data_dir, cells_dir, newco_dir)
    cohort = obs.object.to_numpy()
    fit = np.where(cohort != "NEWCo")[0]
    print("cells", X.shape, "fit on", len(fit), flush=True)
    E = embed(X, names, fit)
    del X
    Et = torch.tensor(E, device=DEV)
    donor, route, ptype, state = (obs[c].to_numpy() for c in ["donor_id", "route", "Polyp_Type", "Cell_Type"])
    i, j = np.random.default_rng(SEED).integers(0, len(fit), (2, 20000))
    scale = float(np.median(((E[fit[i]] - E[fit[j]]) ** 2).sum(1)))
    S = pd.read_csv(size_tsv, sep="\t").groupby(["person", "subtype"]).size_cm.max()
    med = float(np.log(S.dropna()).median()); sd = float(np.log(S.dropna()).std())

    M = []
    for q in sorted(set(donor)):
        nl = np.where((donor == q) & (route == "normal"))[0]
        for t in TYPES:
            po = np.where((donor == q) & (ptype == t))[0]
            if len(nl) < MIN_NORMAL or len(po) < MIN_POLYP:
                continue
            src, tgt = pick(nl, N_SIDE, seed_of(q, t, 0)), pick(po, N_SIDE, seed_of(q, t, 1))
            d, _ = match(Et, src, tgt, scale)
            perm = np.random.default_rng(seed_of(q, t, 2)).permutation(len(tgt))
            da, _ = match(Et, src, np.sort(tgt[perm[: len(tgt) // 2]]), scale)
            db, _ = match(Et, src, np.sort(tgt[perm[len(tgt) // 2:]]), scale)
            size_cm = S.get((q, t), np.nan)
            M.append(dict(donor=q, type=t, route=ROUTE_OF[t], rid=ROUTES.index(ROUTE_OF[t]), cohort=cohort[src[0]],
                          src=src, tgt=tgt, u=unit(d), len=d.norm(dim=1), ceil=cos(da, db), st=state[src],
                          st_t=state[tgt], size_cm=size_cm,
                          size=0.0 if not np.isfinite(size_cm) else float((np.log(size_cm) - med) / sd),
                          shift=Et[nl].mean(0, keepdim=True)))
    print("pairs", pd.DataFrame(M).groupby(["cohort", "type"]).size().to_dict(), flush=True)

    rows, srows = [], []
    for space in ["raw", "centred"]:
        for m in M:
            off = m["shift"] if space == "centred" else 0
            m["x"], m["xt"] = Et[m["src"]] - off, Et[m["tgt"]] - off
        old, new = [m for m in M if m["cohort"] != "NEWCo"], [m for m in M if m["cohort"] == "NEWCo"]
        people = sorted({m["donor"] for m in old})
        for p in people[:3] if test else people:
            F = fit_fields([m for m in old if m["donor"] != p], steps)
            for m in [m for m in old if m["donor"] == p]:
                r, s = evaluate(m, F, space)
                rows.append(r); srows += s
                print(F["steps"], r, flush=True)
        F = fit_fields(old, steps)
        for m in new:
            r, s = evaluate(m, F, space, with_size=False)
            rows.append(r); srows += s
            print("frozen", F["steps"], r, flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(out_dir / f"dir2_pairs{tag}.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(out_dir / f"dir2_by_state{tag}.tsv", sep="\t", index=False)
    summary(t, out_dir, tag)


def summary(t, out_dir, tag=""):
    t = t.assign(set=np.where(t.cohort == "NEWCo", "NEWCo (frozen)", "DIS+VAL (leave one out)"))
    cols = [c for c in t.columns if c.startswith(("cos_", "far_", "near_"))]
    rows = []
    for (space, st), g in t.groupby(["space", "set"]):
        r = dict(space=space, set=st, n=len(g))
        r.update({f"median_{c}": round(g[c].median(), 3) for c in cols})
        for a, b in [("resid", "centre"), ("plain", "centre"), ("resid", "plain"), ("size", "resid"), ("comp", "centre"),
                     ("own", "comp")]:
            if g[f"cos_{a}"].notna().any():
                r[f"{a}_beats_{b}"] = int((g[f"cos_{a}"] > g[f"cos_{b}"]).sum())
                r[f"{a}_minus_{b}_mean"] = round((g[f"cos_{a}"] - g[f"cos_{b}"]).mean(), 4)
        r["route_right_resid"] = int((g.route_call_resid == g.route).sum())
        r["route_right_centre"] = int((g.route_call_centre == g.route).sum())
        d = g.dropna(subset=["size_cm"])
        if len(d) > 5:
            r["rho_size_vs_cos_resid"] = round(d.size_cm.corr(d.cos_resid, method="spearman"), 3)
        r["rho_newshare_vs_cos_resid"] = round(g.new_share.corr(g.cos_resid, method="spearman"), 3)
        r["rho_newshare_vs_margin"] = round(g.new_share.corr(g.route_margin_resid, method="spearman"), 3)
        rows.append(r)
    s = pd.DataFrame(rows)
    s.to_csv(out_dir / f"dir2_summary{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 200)
    print(s.set_index(["space", "set"]).T.to_string())


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    if a[0] == "summary":
        summary(pd.read_csv(Path(a[1]) / "dir2_pairs.tsv", sep="\t"), Path(a[1]))
    else:
        main(*a[:5], test="--test" in sys.argv)
