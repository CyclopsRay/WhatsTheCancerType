"""Predict arm P1-P3: does a person's own healthy lining add information about their polyp?

One evaluation space per held-out fold; every predictor of a held-out person's polyp is scored in
that same space against the person's real polyp cells.

Folds: grouped, 4 paired people per fold, assigned per object (DIS, VAL) by a seeded shuffle
stratified by route. Everything that is fitted (genes, PCA or scVI, OT pairs, flows, kNN labeller,
population cells, mean shift) uses the training people only. The 3 fold-mates of a held-out person
are also held out, so their healthy cells are clean "swapped" starting points (pairing null).

Spaces (argument SPACE, comma list allowed):
  pca         2,000 HVG chosen on training cells, log-normalised, scaled; 30 PCs fitted on training
              cells (as polyp_flow.py, but per fold).
  scvi        scVI, donor_id as batch key (person-corrected), 2 layers, 10 latent, NB, refitted per
              fold on the training people's cells plus the held-out people's HEALTHY cells only.
              Held-out polyp cells are embedded afterwards with the encoder. No polyp cell of a
              held-out person is seen during fitting (no leakage beyond the person's healthy cells).
  scvi_saved  the saved latent derived/person_free/{obj}_latent_scvi_person.npy. LEAKY: that model
              was trained on every cell incl. the held-out polyps; kept only as a sensitivity row.
Each space is centred on the training cells and divided by their root-mean-square norm.

Predictors of person p's polyp of route r, starting from start person s's healthy cells H_s
(s = p: own; s = a fold-mate: swapped):
  identity         H_s unchanged
  mean shift       H_s + mean over training people of (mean polyp - mean healthy), route r
  pop + offset     training people's polyp cells of route r, each moved by
                   (mean H_s - mean healthy of the cell's own person)
  flow             flow matching on one-sided OT pairs (as polyp_flow.py), Euler 20 steps
  flow + growth    the same cells weighted by the growth MLP
  cond flow        flow and growth also given c_s: the start person's healthy shares of STM, TAC,
  cond flow + growth  GOB and the first 2 PCs of the person's mean healthy cell (standardised on
                   training people; Gaussian noise sd 0.5 added to c during training)
  pop + shrunk offset  the same with the offset times lambda, lambda = least-squares slope of training
                   people's (polyp mean - average) on (healthy mean - average), per route (added after
                   the first pca run showed own offset > swapped offset but offset < no offset)
  population       training people's polyp cells of route r (no start; no person information)
Scores: unbiased (U-statistic) weighted energy distance to the real polyp, lower is better; share
of predicted cells a kNN (k=15, training cells, published labels) calls the route's new state
(ASC / SSC), against the real share.

Writes OUT_DIR/predict_cells_{space}{_test}.tsv (one row per target x start x method).
Usage: python predict_ladder.py DATA_DIR CELLS_DIR LATENT_DIR OUT_DIR SPACE[,SPACE] [--test]
"""
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.decomposition import PCA
from sklearn.neighbors import KNeighborsClassifier

from next_common import OBJECTS, NEW_STATE, SEED, load_object, lognorm, pick_hvg, counts_adata

ROUTES = ["conventional", "serrated"]
N_PC, N_SIDE, N_PAIRS = 30, 1500, 20000
MIN_NORMAL, MIN_POLYP = 100, 50
EPS, RHO, SIGMA = 0.05, 1.0, 0.05
FOLD_SIZE = 4
COND_STATES, N_COND_PC, COND_NOISE = ["STM", "TAC", "GOB"], 2, 0.5
DEV = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def pick(ix, n, seed):
    return ix if len(ix) <= n else np.sort(np.random.default_rng(seed).choice(ix, n, replace=False))


def seed_of(*parts):
    return zlib.crc32("|".join(map(str, parts)).encode()) % 100000


def sqdist(A, B):
    return torch.clamp((A ** 2).sum(1)[:, None] + (B ** 2).sum(1)[None, :] - 2 * A @ B.T, min=0)


def semi_uot(C, eps=EPS, rho=RHO, n_iter=3000, tol=1e-6):
    """Log-domain Sinkhorn; source marginal KL-relaxed (rho), target marginal exact (as polyp_flow.py)."""
    n, m = C.shape
    loga, logb = -np.log(n), -np.log(m)
    f, g = torch.zeros(n, device=DEV), torch.zeros(m, device=DEV)
    tau = rho / (rho + eps)
    for it in range(n_iter):
        f = -tau * eps * torch.logsumexp((g[None, :] - C) / eps + logb, dim=1)
        g_new = -eps * torch.logsumexp((f[:, None] - C) / eps + loga, dim=0)
        if it % 20 == 0 and (g_new - g).abs().max() < tol:
            g = g_new
            break
        g = g_new
    return torch.exp((f[:, None] + g[None, :] - C) / eps + loga + logb)


def mlp(d_in, d_out, h=256):
    return torch.nn.Sequential(torch.nn.Linear(d_in, h), torch.nn.SiLU(), torch.nn.Linear(h, h), torch.nn.SiLU(),
                               torch.nn.Linear(h, h), torch.nn.SiLU(), torch.nn.Linear(h, d_out)).to(DEV)


def train_flow(x0, x1, rid, C, steps, dim):
    """C: per-pair conditioning (n, dc) or None."""
    dc = 0 if C is None else C.shape[1]
    net = mlp(dim + 3 + dc, dim)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps)
    R = torch.nn.functional.one_hot(rid, 2).float()
    for _ in range(steps):
        b = torch.randint(0, len(x0), (1024,), device=DEV)
        t = torch.rand(1024, 1, device=DEV)
        xt = (1 - t) * x0[b] + t * x1[b] + SIGMA * torch.randn_like(x0[b])
        inp = [xt, t, R[b]]
        if C is not None:
            inp.append(C[b] + COND_NOISE * torch.randn_like(C[b]))
        loss = ((net(torch.cat(inp, 1)) - (x1[b] - x0[b])) ** 2).mean()
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
    return net, float(loss)


def train_growth(xg, rg, yg, C, steps, dim):
    dc = 0 if C is None else C.shape[1]
    net = mlp(dim + 2 + dc, 1, h=128)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    R = torch.nn.functional.one_hot(rg, 2).float()
    for _ in range(steps):
        b = torch.randint(0, len(xg), (1024,), device=DEV)
        inp = [xg[b], R[b]]
        if C is not None:
            inp.append(C[b] + COND_NOISE * torch.randn_like(C[b]))
        loss = ((net(torch.cat(inp, 1)).squeeze(1) - yg[b]) ** 2).mean()
        opt.zero_grad(); loss.backward(); opt.step()
    return net


def onehot(route, n):
    r = torch.zeros(n, 2, device=DEV)
    r[:, ROUTES.index(route)] = 1
    return r


def extra(c, n):
    return [] if c is None else [c[None, :].expand(n, -1)]


@torch.no_grad()
def push(net, x0, route, c=None, n_steps=20):
    x, R = x0.clone(), onehot(route, len(x0))
    for k in range(n_steps):
        t = torch.full((len(x), 1), k / n_steps, device=DEV)
        x = x + net(torch.cat([x, t, R] + extra(c, len(x)), 1)) / n_steps
    return x


@torch.no_grad()
def grow(net, x0, route, c=None):
    return torch.exp(net(torch.cat([x0, onehot(route, len(x0))] + extra(c, len(x0)), 1)).squeeze(1).clamp(-5, 5))


def energy(X, Y, wx=None, wy=None):
    """Unbiased (U-statistic) weighted energy distance; diagonal self-pairs excluded."""
    wx = torch.full((len(X),), 1 / len(X), device=DEV) if wx is None else wx / wx.sum()
    wy = torch.full((len(Y),), 1 / len(Y), device=DEV) if wy is None else wy / wy.sum()

    def d(A, B):
        return torch.sqrt(sqdist(A, B) + 1e-12)

    def self_term(A, w):
        D = d(A, A)
        D.fill_diagonal_(0)
        return (w @ D @ w) / (1 - (w ** 2).sum())
    return float(2 * wx @ d(X, Y) @ wy - self_term(X, wx) - self_term(Y, wy))


def make_folds(pairs):
    people = sorted({d for d, _ in pairs})
    routes = {p: sorted({r for d, r in pairs if d == p}) for p in people}
    rng = np.random.default_rng(SEED)
    order = []
    for grp in [["conventional"], ["serrated"], ["conventional", "serrated"]]:
        g = [p for p in people if routes[p] == grp]
        order += list(rng.permutation(g))
    n_folds = int(np.ceil(len(people) / FOLD_SIZE))
    return [sorted(order[k::n_folds]) for k in range(n_folds)]


def scvi_space(X, names, obs, hv, fit_mask, epochs):
    import scvi
    scvi.settings.seed = SEED
    a = counts_adata(X[:, hv], names[hv], obs[["donor_id"]].astype(str))
    at = a[fit_mask].copy()
    scvi.model.SCVI.setup_anndata(at, batch_key="donor_id")
    m = scvi.model.SCVI(at, n_layers=2, n_latent=10, gene_likelihood="nb")
    m.train(max_epochs=epochs, batch_size=512, early_stopping=True, check_val_every_n_epoch=5,
            enable_progress_bar=False)
    print("  scvi epochs", len(m.history["elbo_train"]), flush=True)
    return m.get_latent_representation(a)


def embed(space, X, names, obs, train, held_healthy, saved, test, fold_seed):
    if space == "scvi_saved":
        return saved
    hv = pick_hvg(X[train], names, rng=np.random.default_rng(fold_seed))
    if space == "pca":
        L = lognorm(X[:, hv]).toarray()
        sub = pick(train, 30000, fold_seed)
        mu, sd = L[sub].mean(0), L[sub].std(0) + 1e-6
        pca = PCA(N_PC, random_state=SEED).fit(np.clip((L[sub] - mu) / sd, -10, 10))
        return pca.transform(np.clip((L - mu) / sd, -10, 10))
    fit = np.zeros(len(obs), bool)
    fit[train] = True
    fit[held_healthy] = True
    return scvi_space(X, names, obs, hv, fit, 5 if test else 300)


def run_fold(space, obj, k, fold, X, names, obs, pairs, saved, test):
    t0 = time.time()
    donor, route_arr, state = obs.donor_id.to_numpy(), obs.route.to_numpy(), obs.Cell_Type.to_numpy()
    held = np.isin(donor, fold)
    train = np.where(~held)[0]
    held_healthy = np.where(held & (route_arr == "normal"))[0]
    fseed = seed_of(obj, k, "fold")
    torch.manual_seed(fseed)
    E = embed(space, X, names, obs, train, held_healthy, saved, test, fseed)
    E = E - E[train].mean(0)
    E = E / np.sqrt((E[train] ** 2).sum(1).mean())
    dim = E.shape[1]
    Et = torch.tensor(E, dtype=torch.float32, device=DEV)
    i, j = np.random.default_rng(fseed).integers(0, len(train), (2, 20000))
    scale = float(np.median(((E[train[i]] - E[train[j]]) ** 2).sum(1)))

    def healthy_ix(q, tag):
        return pick(np.where((donor == q) & (route_arr == "normal"))[0], N_SIDE, seed_of(q, tag, "h"))

    # person-level healthy summary for conditioning (all healthy cells of the person)
    paired_people = sorted({q for q, _ in pairs})
    hmean = {q: E[(donor == q) & (route_arr == "normal")].mean(0) for q in paired_people}
    hshare = {q: [(state[(donor == q) & (route_arr == "normal")] == s).mean() for s in COND_STATES]
              for q in paired_people}
    tr_people = [q for q in paired_people if q not in fold]
    M = np.stack([hmean[q] for q in tr_people])
    cpca = PCA(N_COND_PC, random_state=SEED).fit(M)
    raw_c = {q: np.r_[hshare[q], cpca.transform(hmean[q][None])[0]] for q in paired_people}
    Ctr = np.stack([raw_c[q] for q in tr_people])
    cmu, csd = Ctr.mean(0), Ctr.std(0) + 1e-6
    cvec = {q: torch.tensor((raw_c[q] - cmu) / csd, dtype=torch.float32, device=DEV) for q in paired_people}

    x0s, x1s, rids, cs, xg, rg, yg, cg = [], [], [], [], [], [], [], []
    shift_parts = {r: [] for r in ROUTES}
    pm_parts = {r: [] for r in ROUTES}
    for q, route in pairs:
        if q in fold:
            continue
        src = pick(np.where((donor == q) & (route_arr == "normal"))[0], N_SIDE, seed_of(q, route, 0))
        tgt = pick(np.where((donor == q) & (route_arr == route))[0], N_SIDE, seed_of(q, route, 1))
        P = semi_uot(sqdist(Et[src], Et[tgt]) / scale)
        mass = P.sum(1) * len(src)
        flat = torch.multinomial(P.flatten() / P.sum(), N_PAIRS // 4 if test else N_PAIRS, replacement=True)
        x0s.append(Et[src][flat // len(tgt)]); x1s.append(Et[tgt][flat % len(tgt)])
        rids.append(torch.full((len(flat),), ROUTES.index(route), device=DEV))
        cs.append(cvec[q][None, :].expand(len(flat), -1))
        xg.append(Et[src]); rg.append(torch.full((len(src),), ROUTES.index(route), device=DEV))
        yg.append(torch.log(mass.clamp(1e-3, 1e3))); cg.append(cvec[q][None, :].expand(len(src), -1))
        allp = (donor == q) & (route_arr == route)
        shift_parts[route].append(E[allp].mean(0) - hmean[q])
        pm_parts[route].append((E[allp].mean(0), hmean[q]))
    x0, x1, rid, C = torch.cat(x0s), torch.cat(x1s), torch.cat(rids), torch.cat(cs)
    xg, rg, yg, cg = torch.cat(xg), torch.cat(rg), torch.cat(yg), torch.cat(cg)
    fsteps, gsteps = (300, 200) if test else (4000, 2000)
    flow, loss = train_flow(x0, x1, rid, None, fsteps, dim)
    growth = train_growth(xg, rg, yg, None, gsteps, dim)
    cflow, closs = train_flow(x0, x1, rid, C, fsteps, dim)
    cgrowth = train_growth(xg, rg, yg, cg, gsteps, dim)
    shift = {r: torch.tensor(np.mean(shift_parts[r], 0), dtype=torch.float32, device=DEV) for r in ROUTES}
    lam = {}
    for r in ROUTES:  # how much of a person's healthy offset carries into their polyp (training people only)
        Pm, Hm = map(np.stack, zip(*pm_parts[r]))
        dP, dH = Pm - Pm.mean(0), Hm - Hm.mean(0)
        lam[r] = float((dP * dH).sum() / (dH * dH).sum())
    kix = pick(train, 40000, seed_of(obj, k, "knn"))
    knn = KNeighborsClassifier(15).fit(E[kix], state[kix])

    pop = {}
    for r in ROUTES:
        pix = pick(np.where(~held & (route_arr == r) & np.isin(donor, tr_people))[0], N_SIDE, seed_of(obj, k, r, "pop"))
        off = np.stack([hmean[q] for q in donor[pix]])
        pop[r] = (Et[pix], torch.tensor(off, dtype=torch.float32, device=DEV))

    def predictions(s, r):
        h = healthy_ix(s, "start")
        xh = Et[h]
        ms = torch.tensor(hmean[s], dtype=torch.float32, device=DEV)
        xf = push(flow, xh, r)
        xc = push(cflow, xh, r, cvec[s])
        return len(h), {"identity": (xh, None), "mean shift": (xh + shift[r], None),
                        "pop + offset": (pop[r][0] + ms[None, :] - pop[r][1], None),
                        "pop + shrunk offset": (pop[r][0] + lam[r] * (ms[None, :] - pop[r][1]), None),
                        "flow": (xf, None), "flow + growth": (xf, grow(growth, xh, r)),
                        "cond flow": (xc, None), "cond flow + growth": (xc, grow(cgrowth, xh, r, cvec[s]))}

    def score(Y, w, xr):
        lab = knn.predict(Y.cpu().numpy())
        ww = np.ones(len(lab)) if w is None else w.cpu().numpy()
        return energy(Y, xr, w, None), ww, lab

    rows = []
    for p, r in [(p, r) for p, r in pairs if p in fold]:
        real = np.where((donor == p) & (route_arr == r))[0]
        xr = Et[pick(real, N_SIDE, seed_of(p, r, "real"))]
        new = NEW_STATE[r]
        base = dict(space=space, object=obj, fold=k, target=p, route=r, n_polyp=len(real),
                    real_new_share=float((state[real] == new).mean()), flow_loss=round(loss, 4),
                    cond_flow_loss=round(closs, 4), offset_lambda=round(lam[r], 4))
        Y = pop[r][0]
        ed, ww, lab = score(Y, None, xr)
        rows.append(dict(base, start="-", own=np.nan, n_start=0, method="population", ed=ed,
                         new_share=float(ww[lab == new].sum() / ww.sum())))
        for s in fold:
            n_h, preds = predictions(s, r)
            for name, (Y, w) in preds.items():
                ed, ww, lab = score(Y, w, xr)
                rows.append(dict(base, start=s, own=int(s == p), n_start=n_h, method=name, ed=ed,
                                 new_share=float(ww[lab == new].sum() / ww.sum())))
            if s == p:
                other = ROUTES[1 - ROUTES.index(r)]
                _, wrong = predictions(s, other)
                Y, w = wrong["flow + growth"]
                rows.append(dict(base, start=s, own=1, n_start=n_h, method="flow + growth, wrong route",
                                 ed=energy(Y, xr, w, None), new_share=np.nan))
    print(f"  {space} {obj} fold {k} {fold} done in {time.time() - t0:.0f}s, flow loss {loss:.4f} cond {closs:.4f}",
          flush=True)
    return rows


def main(data_dir, cells_dir, latent_dir, out_dir, spaces, test=False):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print("device", DEV, flush=True)
    tag = "_test" if test else ""
    rows = {s: [] for s in spaces}
    for obj in OBJECTS:
        X, obs, names = load_object(data_dir, cells_dir, obj)
        counts = obs.groupby(["donor_id", "route"]).size().unstack(fill_value=0)
        pairs = [(d, r) for d, c in counts.iterrows() for r in ROUTES
                 if c.get("normal", 0) >= MIN_NORMAL and c.get(r, 0) >= MIN_POLYP]
        folds = make_folds(pairs)
        print(obj, "pairs", len(pairs), "folds", folds, flush=True)
        saved = None
        if "scvi_saved" in spaces:
            saved = np.load(Path(latent_dir) / f"{obj}_latent_scvi_person.npy")
            assert len(saved) == len(obs), (saved.shape, len(obs))
        for space in spaces:
            for k, fold in enumerate(folds[:1] if test else folds):
                rows[space] += [dict(r) for r in run_fold(space, obj, k, fold, X, names, obs, pairs, saved, test)]
            pd.DataFrame(rows[space]).to_csv(out_dir / f"predict_cells_{space}{tag}.tsv", sep="\t", index=False)
    for space in spaces:
        t = pd.DataFrame(rows[space])
        own = t[(t.own == 1) | (t.method == "population")]
        print(space, "\n", own.pivot_table(index=["target", "route"], columns="method", values="ed").round(3).to_string(),
              flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--test"]
    main(*a[:4], a[4].split(","), test="--test" in sys.argv)
