"""C4: nulls and stability for the same-person cell matching (scripts/cell_matching.py).

Rebuilds the exact embedding and cell picks of cell_matching.py (same seed, same order: DIS then
VAL; functions imported), recomputes the main-setting coupling (eps 0.05, rho 1) per person x route
and asks where the lesion state's mass lands (ASC in conventional polyps, SSC in serrated):
best healthy match = highest enrichment (mass share / target share) among the person's normal
states with >= 20 cells, normal-labelled ASC/SSC excluded (as in the 10-20 run).

  observed     best match per person; must reproduce ASC -> STM 11/14, SSC -> ABS 9/10
  null A       target-label shuffle: permute Cell_Type among the person's healthy cells (coupling
               fixed, labels moved), N_PERM times. Destroys the label-expression link on the
               healthy side. Question: is landing on STM / ABS more than label noise?
  null B       source-label shuffle: a random group of the person's polyp cells, same size as
               the lesion group, N_PERM times. Question: do lesion cells land somewhere different
               from the person's polyp cells in general?
  bootstrap    resample the person's polyp and healthy cells with replacement (same caps), refit
               the coupling, N_BOOT times per person.
A coupling is resemblance in expression space, not lineage.

Usage: python core_matching_null.py DATA_DIR CELLS_DIR OUT_DIR N_JOBS [--test]
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cell_matching import (embed_object, uot, sqdist, pick, OBJECTS, ROUTES, N_SELF,  # noqa: E402
                           MIN_POLYP, MIN_NORMAL, MIN_STATE, MAIN, SEED)

LESION = {"conventional": "ASC", "serrated": "SSC"}
KEY = {"ASC": "STM", "SSC": "ABS"}
N_PERM, N_BOOT = 1000, 50


def enrich(w, t_lab, eligible):
    """Enrichment of each eligible normal state for target-cell mass vector w."""
    tot = w.sum()
    return {t: (w[t_lab == t].sum() / tot) / (t_lab == t).mean() for t in eligible}


def eligible_states(t_lab):
    st, n = np.unique(t_lab, return_counts=True)
    return [s for s, k in zip(st, n) if k >= MIN_STATE and s not in ("ASC", "SSC")]


def best(e):
    return max(e, key=e.get)


def task(obj, route, donor, src, tgt, pol_all, nor_all, E, states, scale, k, n_perm, n_boot):
    les, key = LESION[route], KEY[LESION[route]]
    rng = np.random.default_rng(k)
    s_lab, t_lab = states[src], states[tgt]
    m = s_lab == les
    elig = eligible_states(t_lab)
    P = uot(sqdist(E[src], E[tgt], scale), *MAIN)
    w = P[m].sum(0)
    e_obs = enrich(w, t_lab, elig)
    row = dict(object=obj, route=route, donor=donor, lesion=les, key=key, n_lesion=int(m.sum()),
               n_src=len(src), n_tgt=len(tgt), eligible=",".join(elig), obs_best=best(e_obs),
               obs_key_enrich=e_obs.get(key, np.nan),
               obs_enrich=";".join(f"{t}:{v:.3f}" for t, v in sorted(e_obs.items())))
    hitA, hitB, eA, eB = [], [], [], []
    for _ in range(n_perm):
        e = enrich(w, rng.permutation(t_lab), elig)
        hitA.append(best(e) == key)
        eA.append(e.get(key, np.nan))
        sel = rng.choice(len(src), m.sum(), replace=False)
        e = enrich(P[sel].sum(0), t_lab, elig)
        hitB.append(best(e) == key)
        eB.append(e.get(key, np.nan))
    eA, eB = np.array(eA), np.array(eB)
    ok = key in elig
    o = row["obs_key_enrich"]
    rest = ~m
    e_rest = enrich(P[rest].sum(0), t_lab, elig) if rest.sum() >= MIN_STATE else {}
    row.update(nullA_hit_frac=np.mean(hitA), nullA_p_enrich=(1 + (eA >= o).sum()) / (1 + n_perm) if ok else np.nan,
               nullA_key_enrich_med=np.median(eA) if ok else np.nan,
               nullB_hit_frac=np.mean(hitB), nullB_p_enrich=(1 + (eB >= o).sum()) / (1 + n_perm) if ok else np.nan,
               nullB_key_enrich_med=np.median(eB) if ok else np.nan,
               n_rest=int(rest.sum()), rest_best=best(e_rest) if e_rest else None,
               rest_key_enrich=e_rest.get(key, np.nan))
    boots = []
    for b in range(n_boot):
        sb = rng.choice(pol_all, min(len(pol_all), N_SELF), replace=True)
        tb = rng.choice(nor_all, min(len(nor_all), N_SELF), replace=True)
        sl, tl = states[sb], states[tb]
        mb = sl == les
        el = eligible_states(tl)
        if mb.sum() < MIN_STATE or key not in el:
            boots.append(dict(object=obj, route=route, donor=donor, b=b, n_lesion=int(mb.sum()),
                              best=None, key_enrich=np.nan))
            continue
        Pb = uot(sqdist(E[sb], E[tb], scale), *MAIN)
        e = enrich(Pb[mb].sum(0), tl, el)
        boots.append(dict(object=obj, route=route, donor=donor, b=b, n_lesion=int(mb.sum()),
                          best=best(e), key_enrich=e[key]))
    return row, np.array(hitA), np.array(hitB), boots


def main(data_dir, cells_dir, out_dir, n_jobs, test=False):
    data_dir, cells_dir, out_dir = Path(data_dir), Path(cells_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    n_perm, n_boot = (50, 3) if test else (N_PERM, N_BOOT)
    rows, hitsA, hitsB, boots = [], {}, {}, []
    for obj in OBJECTS:
        meta, E, scale = embed_object(data_dir, cells_dir, obj, rng)
        states = meta.Cell_Type.to_numpy()
        nbd = {d: g.index.to_numpy() for d, g in meta[meta.route == "normal"].groupby("donor_id")}
        nbd = {d: ix for d, ix in nbd.items() if len(ix) >= MIN_NORMAL}
        jobs = []
        for route in ROUTES:
            for d, g in meta[meta.route == route].groupby("donor_id"):
                if d not in nbd or len(g) < MIN_POLYP:
                    continue
                k = zlib.crc32(f"{obj}|{route}|{d}".encode()) % 10000
                src = pick(g.index.to_numpy(), N_SELF, k)
                tgt = pick(nbd[d], N_SELF, k + 1)
                if (states[src] == LESION[route]).sum() < MIN_STATE:
                    continue
                jobs.append(delayed(task)(obj, route, d, src, tgt, g.index.to_numpy(), nbd[d], E,
                                          states, scale, k + 7, n_perm, n_boot))
        if test:
            jobs = jobs[:2]
        print(obj, "person-route tasks with a lesion state", len(jobs), flush=True)
        for row, hA, hB, bt in Parallel(n_jobs=n_jobs)(jobs):
            rows.append(row)
            hitsA[f"{row['object']}|{row['route']}|{row['donor']}"] = hA
            hitsB[f"{row['object']}|{row['route']}|{row['donor']}"] = hB
            boots += bt
        print(obj, "done", flush=True)
    tag = "_test" if test else ""
    rows = pd.DataFrame(rows)
    rows.to_csv(out_dir / f"null_observed{tag}.tsv", sep="\t", index=False)
    pd.DataFrame(hitsA).astype(int).to_csv(out_dir / f"null_hitsA{tag}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(hitsB).astype(int).to_csv(out_dir / f"null_hitsB{tag}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(boots).to_csv(out_dir / f"boot{tag}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(rows.drop(columns=["obs_enrich", "eligible"]).round(3).to_string(), flush=True)
    for les, g in rows.groupby("lesion"):
        print(les, "observed best:", g.obs_best.value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--test"]
    main(*args[:3], int(args[3]), test="--test" in sys.argv)
