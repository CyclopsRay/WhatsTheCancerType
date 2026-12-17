"""P3: which side information closes the gap between a route-only direction field and the oracle?

The Predict step learns v(x, route): a direction of change for every healthy cell. Leave-one-person-
out it reaches cosine ~0.68 against the real direction; knowing where the person's own polyp sits
raises it to ~0.85 and repeating the matching itself to ~0.95. This script asks which *observable*
side information recovers part of the 0.68 -> 0.85 step, by giving the field an extra conditioning
vector c(person) and measuring the same per-cell cosine.

Conditions (each is route one-hot plus the named block; `route` alone is the baseline):
  route   nothing extra                                       (baseline)
  size    log polyp size in cm, standardised                  (1)
  hist    polyp subtype one-hot TA / TVA / HP / SSL / TS       (5)
  dna     driver bits from the exome VCFs: APC truncating, CTNNB1 hotspot, BRAF V600E, KRAS
          hotspot, any other driver, and whether DNA exists at all                            (6)
  normal  the person's own healthy lining: its cell-state shares and its mean position        (9 + 8)
  all     size + hist + dna + normal
Oracle rungs (not learned, computed per polyp): comp (its real cell-state mix), own (its real
centre), ceiling (split-half matching) — identical to cell_direction2.py.

Reported per condition: median cosine over polyps, and gap_closed = (cos - cos_route) /
(cos_own - cos_route). Two controls, because 35 polyps and a handful of conditioning dimensions
make an apparent gain cheap: (1) `--perm` shuffles the condition across training people inside each
route, so the block carries no person-specific information while keeping its distribution; (2) a
paired signed-rank test of the per-polyp difference against the baseline.

Everything is leave-one-person-out over the DIS+VAL people. NEWCo has no polyp size and no DNA, so
it is only used for the conditions it has (route, hist, normal), with the fields frozen on DIS+VAL.

Usage: python icme_p3_condition.py DATA_DIR CELLS_DIR NEWCO_DIR SIZE_TSV DNA_TSV OUT_DIR [--test]
       [--perm] [--conditions route,size,hist,dna,normal,all]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import wilcoxon

from cell_direction import MIN_NORMAL, MIN_POLYP, N_SIDE, ROUTE_OF, ROUTES, TYPES, cos, match, unit
from cell_direction2 import STATES, Field, embed, load_all, train
from next_common import SEED
from polyp_flow import DEV, pick, seed_of

SUBTYPES = ["TA", "TVA", "HP", "SSL", "TS"]
DRIVERS = ["APC_trunc", "CTNNB1_hot", "BRAF_V600E", "KRAS_hot"]
BLOCKS = {"route": [], "size": ["size"], "hist": ["hist"], "dna": ["dna"], "normal": ["normal"],
          "all": ["size", "hist", "dna", "normal"]}


def condition_blocks(m, n_pc_keep=8):
    """The named blocks for one polyp, as plain float lists."""
    sub = [1.0 if m["type"] == s else 0.0 for s in SUBTYPES]
    dna = [float(m["dna"].get(d, 0.0)) for d in DRIVERS] + \
          [float(m["dna"].get("other", 0.0)), float(m["dna"].get("present", 0.0))]
    nl = [float(m["nl_share"].get(s, 0.0)) for s in STATES] + list(m["nl_mean"][:n_pc_keep])
    return {"size": [m["size"]], "hist": sub, "dna": dna, "normal": nl}


def vector(m, cond):
    v = []
    for b in BLOCKS[cond]:
        v += condition_blocks(m)[b]
    return v


def attach(M, cond, perm_rng=None, train_people=None):
    """Write m['c'] for every polyp. With perm_rng, shuffle the vector across training people
    inside each route, so the block keeps its distribution but points at the wrong person."""
    for m in M:
        m["c"] = vector(m, cond)
    if perm_rng is None or not BLOCKS[cond]:
        return
    idx = [i for i, m in enumerate(M) if m["donor"] in train_people]
    for r in range(2):
        sel = [i for i in idx if M[i]["rid"] == r]
        src = list(sel)
        perm_rng.shuffle(src)
        for dst, s in zip(sel, src):
            M[dst]["c"] = list(M[s]["c"])


def as_tensor(m, n):
    return torch.tensor([m["c"]] * n, dtype=torch.float32, device=DEV) if m["c"] else None


def train_cond(tr, steps, extra):
    """Residual field with the condition appended to the input."""
    val_people = set(sorted({m["donor"] for m in tr})[::5])
    a = [m for m in tr if m["donor"] not in val_people]
    b = [m for m in tr if m["donor"] in val_people]
    cen = torch.cat([torch.cat([m["xt"] for m in tr if m["rid"] == r]).mean(0, keepdim=True)
                     for r in range(2)])
    for m in tr:
        m["cvec"] = as_tensor(m, len(m["x"]))
    model = Field(cen, extra).to(DEV)
    model, step = train_with_cond(model, a, b, steps)
    sc = {}
    for r in range(2):
        xt = torch.cat([m["xt"] for m in tr if m["rid"] == r])
        st = np.concatenate([m["st_t"] for m in tr if m["rid"] == r])
        sc[r] = {s: xt[torch.tensor(st == s, device=DEV)].mean(0) for s in STATES if (st == s).sum() >= 20}
    return {"model": model, "centres": cen, "state_centres": sc, "step": step}


def train_with_cond(model, tr, va, steps):
    import copy
    x = torch.cat([m["x"] for m in tr])
    u = torch.cat([m["u"] for m in tr])
    rid = torch.cat([torch.full((len(m["x"]),), m["rid"], device=DEV) for m in tr])
    c = torch.cat([m["cvec"] for m in tr]) if tr[0]["cvec"] is not None else None
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps)
    best, best_state, best_step = -9, copy.deepcopy(model.state_dict()), 0
    for step in range(steps + 1):
        if step % 150 == 0:
            with torch.no_grad():
                s = float(np.mean([float(cos(apply(model, m), m["u"]).mean()) for m in va]))
            if s > best:
                best, best_state, best_step = s, copy.deepcopy(model.state_dict()), step
        if step == steps:
            break
        b = torch.randint(0, len(x), (1024,), device=DEV)
        out = model(x[b], rid[b], None if c is None else c[b])
        loss = (1 - (unit(out) * u[b]).sum(1)).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        sched.step()
    model.load_state_dict(best_state)
    return model, best_step


@torch.no_grad()
def apply(model, m):
    rid = torch.full((len(m["x"]),), m["rid"], device=DEV)
    return model(m["x"], rid, as_tensor(m, len(m["x"])))


@torch.no_grad()
def evaluate(m, F, cond):
    sc = F["state_centres"][m["rid"]]
    share = pd.Series(m["st_t"]).value_counts(normalize=True)
    keep = [s for s in sc if s in share.index]
    comp = sum(share[s] * sc[s] for s in keep) / sum(share[s] for s in keep)
    row = dict(condition=cond, cohort=m["cohort"], donor=m["donor"], type=m["type"], route=m["route"],
               n_cells=len(m["x"]), size_cm=m["size_cm"], dna=bool(m["dna"].get("present", 0)),
               new_share=round(float(np.isin(m["st_t"], ["ASC", "SSC"]).mean()), 3),
               cos_field=round(float(cos(apply(F["model"], m), m["u"]).mean()), 4),
               cos_centre=round(float(cos(F["centres"][m["rid"]] - m["x"], m["u"]).mean()), 4),
               cos_comp=round(float(cos(comp[None] - m["x"], m["u"]).mean()), 4),
               cos_own=round(float(cos(m["xt"].mean(0, keepdim=True) - m["x"], m["u"]).mean()), 4),
               cos_ceiling=round(float(m["ceil"].mean()), 4))
    return row


def build_pairs(Et, obs, cohort, size_tsv, dna_tsv):
    donor, route, ptype, state = (obs[c].to_numpy() for c in ["donor_id", "route", "Polyp_Type", "Cell_Type"])
    rng = np.random.default_rng(SEED)
    i, j = rng.integers(0, len(Et), (2, 20000))
    scale = float(np.median(((Et[i] - Et[j]) ** 2).sum(1).cpu().numpy()))
    S = pd.read_csv(size_tsv, sep="\t").groupby(["person", "subtype"]).size_cm.max()
    med, sd = float(np.log(S.dropna()).median()), float(np.log(S.dropna()).std())
    G = pd.read_csv(dna_tsv, sep="\t").set_index("participant")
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
            dna = {}
            if q in G.index:
                g = G.loc[q]
                dna = {d_: float(bool(g.get(d_, False))) for d_ in DRIVERS}
                dna["other"] = float(any(bool(g.get(k, False)) for k in
                                         ["RNF43_trunc", "ZNRF3_trunc", "AMER1_trunc", "TP53_any",
                                          "SMAD4_trunc", "PIK3CA_hot", "FBXW7_any", "NRAS_hot"]))
                dna["present"] = 1.0
            nl_share = pd.Series(state[nl]).value_counts(normalize=True).to_dict()
            M.append(dict(donor=q, type=t, route=ROUTE_OF[t], rid=ROUTES.index(ROUTE_OF[t]),
                          cohort=cohort[src[0]], src=src, tgt=tgt, u=unit(d), len=d.norm(dim=1),
                          ceil=cos(da, db), st=state[src], st_t=state[tgt], size_cm=size_cm,
                          size=0.0 if not np.isfinite(size_cm) else float((np.log(size_cm) - med) / sd),
                          dna=dna, nl_share=nl_share,
                          nl_mean=Et[nl].mean(0).cpu().numpy().astype(float)))
    return M


def main(data_dir, cells_dir, newco_dir, size_tsv, dna_tsv, out_dir, test=False, perm=False,
         conditions=("route", "size", "hist", "dna", "normal", "all")):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(SEED)
    tag = ("_test" if test else "") + ("_perm" if perm else "")
    steps = 450 if test else 3000
    print("device", DEV, "conditions", conditions, "perm", perm, flush=True)
    X, obs, names = load_all(data_dir, cells_dir, newco_dir)
    cohort = obs.object.to_numpy()
    fit = np.where(cohort != "NEWCo")[0]
    E = embed(X, names, fit)
    del X
    Et = torch.tensor(E, device=DEV)
    M = build_pairs(Et, obs, cohort, size_tsv, dna_tsv)
    for m in M:                                    # raw space, as in cell_direction2's `raw`
        m["x"], m["xt"] = Et[m["src"]], Et[m["tgt"]]
    print("pairs", pd.DataFrame(M).groupby(["cohort", "route"]).size().to_dict(),
          "| with DNA", sum(bool(m["dna"]) for m in M), flush=True)

    old = [m for m in M if m["cohort"] != "NEWCo"]
    new = [m for m in M if m["cohort"] == "NEWCo"]
    people = sorted({m["donor"] for m in old})
    rows = []
    for cond in conditions:
        extra = len(vector(old[0], cond))
        rng = np.random.default_rng(SEED + 7) if perm else None
        for p in (people[:3] if test else people):
            tr = [m for m in old if m["donor"] != p]
            attach(M, cond, rng, {m["donor"] for m in tr})
            F = train_cond(tr, steps, extra)
            for m in [m for m in old if m["donor"] == p]:
                rows.append(evaluate(m, F, cond))
                print(cond, "step", F["step"], rows[-1], flush=True)
        if not test and set(BLOCKS[cond]) <= {"hist", "normal"}:
            attach(M, cond, rng, {m["donor"] for m in old})
            F = train_cond(old, steps, extra)
            for m in new:
                rows.append({**evaluate(m, F, cond), "frozen": True})
                print("frozen", cond, rows[-1], flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(out_dir / f"p3_pairs{tag}.tsv", sep="\t", index=False)
    summary(t, out_dir, tag)


def summary(t, out_dir, tag=""):
    t = t.assign(set=np.where(t.cohort == "NEWCo", "NEWCo (frozen)", "DIS+VAL (leave one out)"))
    base = t[t.condition == "route"].set_index(["set", "donor", "type"]).cos_field
    rows = []
    for (st, cond), g in t.groupby(["set", "condition"]):
        k = g.set_index(["set", "donor", "type"])
        b = base.reindex(k.index)
        own, field = g.cos_own.median(), g.cos_field.median()
        r = dict(set=st, condition=cond, n=len(g), median_cos=round(field, 4),
                 median_cos_centre=round(g.cos_centre.median(), 4),
                 median_cos_comp=round(g.cos_comp.median(), 4),
                 median_cos_own=round(own, 4), median_cos_ceiling=round(g.cos_ceiling.median(), 4))
        if cond != "route" and b.notna().all():
            d = (k.cos_field - b).dropna()
            r["vs_route_mean"] = round(float(d.mean()), 4)
            r["vs_route_better"] = int((d > 0).sum())
            r["vs_route_p"] = round(float(wilcoxon(d).pvalue), 4) if len(d) > 5 and d.abs().sum() else np.nan
            # share of the route-field -> own-centre oracle gap that this condition recovers
            route_cos = t[(t.condition == "route") & (t["set"] == st)].cos_field.median()
            gap = own - route_cos
            r["gap_closed"] = round(float((field - route_cos) / gap), 3) if gap else np.nan
            r["fallback_to_centre"] = int((g.cos_field.round(4) == g.cos_centre.round(4)).sum())
        rows.append(r)
    s = pd.DataFrame(rows).sort_values(["set", "condition"])
    s.to_csv(out_dir / f"p3_summary{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_rows", 200)
    print(s.to_string(index=False))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    conds = [x.split("=", 1)[1].split(",") for x in sys.argv[1:] if x.startswith("--conditions=")]
    if a[0] == "summary":
        summary(pd.read_csv(Path(a[1]) / "p3_pairs.tsv", sep="\t"), Path(a[1]))
    else:
        main(*a[:6], test="--test" in sys.argv, perm="--perm" in sys.argv,
             conditions=conds[0] if conds else ("route", "size", "hist", "dna", "normal", "all"))
