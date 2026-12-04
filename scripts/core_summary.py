"""Core robustness arm: summary tables from the derived core outputs (seconds, login node OK).

Reads derived/paired (first run, read only), derived/core/{pooled,lopo,mito,matching},
derived/cell_matching/cm_mapping.tsv and derived/pseudobulk compositions; writes
derived/core/summary/*.tsv and prints every number quoted in report/final_parts/core.report.md.

Usage: python core_summary.py DERIVED [c1 c2 c3 c4 mito]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, binomtest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paired_analysis import route_compare, PADJ, LFC  # noqa: E402

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
ROUTES = ["conventional", "serrated"]
CATS = ["shared", "conventional-specific", "serrated-specific"]
TEXTBOOK = {"conventional": ["APCDD1", "NKD1", "AXIN2", "LGR5", "ASCL2", "SOX9", "MYC", "OLFM4"],
            "serrated": ["TFF1", "MUC5AC", "CTSE", "ANXA10", "TFF2", "AQP5", "MUC17", "REG4"]}
HALLMARK = ["Wnt-beta Catenin Signaling", "TNF-alpha Signaling via NF-kB", "Inflammatory Response",
            "Oxidative Phosphorylation", "Myc Targets V1", "E2F Targets", "Interferon Gamma Response",
            "Epithelial Mesenchymal Transition"]


def hits(res):
    return set(res.index[(res.padj < PADJ) & (res.log2FoldChange.abs() > LFC)])


def jac(a, b):
    return len(a & b) / max(len(a | b), 1)


def rd(p):
    return pd.read_csv(p, sep="\t", index_col=0)


def compare_sets(name, a_res, b_res, a_lab, b_lab):
    a, b = hits(a_res), hits(b_res)
    both = sorted(a & b)
    same = (np.sign(a_res.loc[both, "log2FoldChange"]) == np.sign(b_res.loc[both, "log2FoldChange"])).mean()
    common = a_res.index.intersection(b_res.index)
    rho = spearmanr(a_res.loc[common, "log2FoldChange"], b_res.loc[common, "log2FoldChange"], nan_policy="omit")[0]
    # a-hits not hit in b: same sign in b?
    a_only = sorted((a - b) & set(b_res.index))
    same_a_only = (np.sign(a_res.loc[a_only, "log2FoldChange"]) == np.sign(b_res.loc[a_only, "log2FoldChange"])).mean()
    b_pad = b_res.reindex(a_only).padj
    return dict(comparison=name, **{f"{a_lab}_hits": len(a), f"{b_lab}_hits": len(b)}, both=len(both),
                jaccard=jac(a, b), frac_a_kept_in_b=len(both) / max(len(a), 1),
                sign_agree_both=same, a_only_same_sign_in_b=same_a_only,
                a_only_padj05_in_b=float((b_pad < PADJ).mean()), spearman_lfc_all=rho, genes_common=len(common))


def cat_sets(rc):
    return {c: set(rc.index[rc.category == c]) for c in CATS}


def biased_sets(rc):
    """Looser route bias: hit in route r, route-difference BH < 0.05, larger |LFC| in r
    (the other route may also be a hit)."""
    hc = (rc.padj_conv < PADJ) & (rc.log2FoldChange_conv.abs() > LFC)
    hs = (rc.padj_serr < PADJ) & (rc.log2FoldChange_serr.abs() > LFC)
    d = rc.diff_padj < PADJ
    big_c = rc.log2FoldChange_conv.abs() > rc.log2FoldChange_serr.abs()
    return {"conventional-biased": set(rc.index[hc & d & big_c]), "serrated-biased": set(rc.index[hs & d & ~big_c])}


def textbook_rows(tables, name_col="gene"):
    rows = []
    for route, gl in TEXTBOOK.items():
        for g in gl:
            r = dict(route=route, gene=g)
            for lab, t in tables.items():
                m = t[t[name_col] == g]
                if len(m) == 0:
                    r[lab] = "absent"
                    continue
                m = m.iloc[0]
                r[lab] = f"{m.category} c{m.log2FoldChange_conv:+.2f} s{m.log2FoldChange_serr:+.2f}"
            rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- C1
def c1(D, out):
    P, Q = D / "paired", D / "core" / "pooled"
    print("\n==== C1 pooled fit")
    summ = pd.read_csv(Q / "de_summary_POOL.tsv", sep="\t")
    print(summ.to_string(index=False))
    rows = []
    for route in ROUTES:
        pool = rd(Q / f"de_POOL_{route}_all.tsv")
        for obj in ["DIS", "VAL"]:
            rows.append(compare_sets(f"{route}: {obj}-only vs pooled", rd(P / f"de_{obj}_{route}_all.tsv"),
                                     pool, "single", "pooled"))
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(out / "c1_hits_vs_single.tsv", sep="\t", index=False)
    print(cmp_.round(3).to_string(index=False))
    rcP = rd(Q / "route_compare_POOL_all.tsv")
    rcD, rcV = rd(P / "route_compare_DIS_all.tsv"), rd(P / "route_compare_VAL_all.tsv")
    cnt = pd.DataFrame({"DIS": rcD.category.value_counts(), "VAL": rcV.category.value_counts(),
                        "POOL": rcP.category.value_counts()}).fillna(0).astype(int)
    cnt.to_csv(out / "c1_category_counts.tsv", sep="\t")
    print(cnt.to_string())
    lfc_rho = spearmanr(rcP.log2FoldChange_conv, rcP.log2FoldChange_serr, nan_policy="omit")[0]
    print("pooled route LFC Spearman (all genes):", round(lfc_rho, 3))
    # category overlap DIS -> POOL
    sD, sP = cat_sets(rcD), cat_sets(rcP)
    ov = []
    for c in CATS:
        a, b = sD[c], sP[c]
        dest = rcP.reindex(sorted(a)).category.fillna("not tested").value_counts().to_dict()
        lfc_col = {"shared": None, "conventional-specific": "conv", "serrated-specific": "serr"}[c]
        if lfc_col:
            x = rcD.loc[sorted(a)]
            y = rcP.reindex(sorted(a))
            same = (np.sign(x[f"log2FoldChange_{lfc_col}"]) == np.sign(y[f"log2FoldChange_{lfc_col}"])).mean()
            larger = (y.log2FoldChange_conv.abs() > y.log2FoldChange_serr.abs()).mean()
            larger = larger if lfc_col == "conv" else 1 - larger
        else:
            x, y = rcD.loc[sorted(a)], rcP.reindex(sorted(a))
            same = ((np.sign(x.log2FoldChange_conv) == np.sign(y.log2FoldChange_conv)) &
                    (np.sign(x.log2FoldChange_serr) == np.sign(y.log2FoldChange_serr))).mean()
            larger = np.nan
        ov.append(dict(category=c, DIS=len(a), POOL=len(b), both=len(a & b), jaccard=jac(a, b),
                       DIS_kept=len(a & b) / max(len(a), 1), DIS_same_sign_in_POOL=same,
                       DIS_larger_in_own_route_POOL=larger, DIS_genes_now=str(dest)))
    ov = pd.DataFrame(ov)
    ov.to_csv(out / "c1_category_overlap.tsv", sep="\t", index=False)
    print(ov.round(3).to_string(index=False))
    # examples pooled
    for c in CATS:
        g = rcP[rcP.category == c]
        col = "log2FoldChange_serr" if c == "serrated-specific" else "log2FoldChange_conv"
        up = g.sort_values(col, ascending=False).gene.head(12).tolist()
        dn = g.sort_values(col).gene.head(8).tolist()
        print(f"POOL {c}: n={len(g)} up(n={int((g[col] > 0).sum())}) {up} | down(n={int((g[col] < 0).sum())}) {dn}")
    tb = textbook_rows({"DIS": rcD, "VAL": rcV, "POOL": rcP})
    tb.to_csv(out / "c1_textbook_genes.tsv", sep="\t", index=False)
    print(tb.to_string(index=False))
    # donor consistency
    for route in ROUTES:
        dc = rd(Q / f"donor_consistency_POOL_{route}.tsv")
        f = dc.donors_agree / dc.n_donors
        print(f"donor consistency POOL {route}: n_people {dc.n_donors.iloc[0]}, median agree {f.median():.3f}, "
              f">=80% {(f >= 0.8).mean():.3f}, all {(f == 1).mean():.3f}")
    # GSEA
    g = []
    for lab, path in [("DIS conv", P / "gsea_DIS_conventional_all.tsv"), ("DIS serr", P / "gsea_DIS_serrated_all.tsv"),
                      ("VAL conv", P / "gsea_VAL_conventional_all.tsv"), ("VAL serr", P / "gsea_VAL_serrated_all.tsv"),
                      ("POOL conv", Q / "gsea_POOL_conventional.tsv"), ("POOL serr", Q / "gsea_POOL_serrated.tsv"),
                      ("POOL SSL", Q / "gsea_POOL_serrated-SSL.tsv"), ("POOL HP", Q / "gsea_POOL_serrated-HP.tsv")]:
        if not path.exists():
            continue
        t = pd.read_csv(path, sep="\t")
        t["Term"] = t.Term.astype(str)
        t = t.set_index("Term")
        nsig = int((t["FDR q-val"].astype(float) < 0.05).sum())
        for h in HALLMARK:
            row = t.loc[h] if h in t.index else None
            g.append(dict(fit=lab, set=h, n_fdr05=nsig,
                          NES=float(row.NES) if row is not None else np.nan,
                          FDR=float(row["FDR q-val"]) if row is not None else np.nan))
    g = pd.DataFrame(g)
    g.to_csv(out / "c1_gsea_selected.tsv", sep="\t", index=False)
    piv = g.assign(v=g.NES.round(2).astype(str) + " / " + g.FDR.round(3).astype(str)).pivot(index="set", columns="fit", values="v")
    print(piv.to_string())
    print(g.groupby("fit").n_fdr05.first().to_string())
    # GSEA concordance pooled vs DIS over all sets
    for r, a, b in [("conv", "gsea_DIS_conventional_all.tsv", "gsea_POOL_conventional.tsv"),
                    ("serr", "gsea_DIS_serrated_all.tsv", "gsea_POOL_serrated.tsv")]:
        if (Q / b).exists():
            x = pd.read_csv(P / a, sep="\t").set_index("Term")
            y = pd.read_csv(Q / b, sep="\t").set_index("Term")
            j = x[["NES", "FDR q-val"]].astype(float).join(y[["NES", "FDR q-val"]].astype(float), lsuffix="_d", rsuffix="_p")
            sd = set(j.index[j["FDR q-val_d"] < 0.05])
            sp_ = set(j.index[j["FDR q-val_p"] < 0.05])
            print(f"GSEA {r}: NES Pearson DIS vs POOL {pearsonr(j.NES_d, j.NES_p)[0]:.3f}; FDR<.05 DIS {len(sd)} POOL {len(sp_)} both {len(sd & sp_)}; "
                  f"same sign among both {(np.sign(j.loc[list(sd & sp_), 'NES_d']) == np.sign(j.loc[list(sd & sp_), 'NES_p'])).mean():.2f}")


# ---------------------------------------------------------------- C2
def lopo_tables(L, scope, route, tag=""):
    t = {c: pd.read_csv(L / f"lopo_{scope}_{route}_{c}{tag}.tsv.gz", sep="\t", index_col=0)
         for c in ["log2FoldChange", "lfcSE", "padj"]}
    return t


def frame(t, key):
    return pd.DataFrame({c: t[c][key] for c in t})


def c2(D, out, scopes=("POOL", "DIS")):
    L = D / "core" / "lopo"
    print("\n==== C2 leave-one-person-out")
    for scope in scopes:
        if not (L / f"lopo_{scope}_serrated_padj.tsv.gz").exists():
            print("missing", scope)
            continue
        genes = pd.read_csv(L / f"lopo_{scope}_genes.tsv", sep="\t")
        gname = genes.set_index("gene_id")["gene"]
        T = {r: lopo_tables(L, scope, r) for r in ROUTES}
        fits = pd.read_csv(L / f"lopo_{scope}_fits.tsv", sep="\t")
        print(f"-- {scope}: fits", len(fits))
        # per-route hit stability
        stab = {}
        for r in ROUTES:
            lf, pa = T[r]["log2FoldChange"], T[r]["padj"]
            drops = [c for c in lf.columns if c != "FULL"]
            H = (pa[drops] < PADJ) & (lf[drops].abs() > LFC)
            S = np.sign(lf[drops]).eq(np.sign(lf["FULL"]), axis=0)
            full = (pa["FULL"] < PADJ) & (lf["FULL"].abs() > LFC)
            n_hit = H.sum(1)
            stab[r] = pd.DataFrame({"full_hit": full, "n_refits_hit": n_hit, "n_refits": len(drops),
                                    "n_refits_same_sign": S.sum(1), "lfc_full": lf["FULL"]}).join(gname)
            stab[r].to_csv(out / f"c2_{scope}_{r}_gene_stability.tsv", sep="\t")
            fh = stab[r][stab[r].full_hit]
            sizes = H.sum(0)
            jj = [jac(set(H.index[H[c]]), set(full.index[full])) for c in drops]
            print(f"{scope} {r}: full hits {int(full.sum())}; refit hits median {int(sizes.median())} "
                  f"[{sizes.min()}–{sizes.max()}]; Jaccard to full median {np.median(jj):.3f} [{min(jj):.3f}–{max(jj):.3f}]; "
                  f"full hits kept in all {len(drops)} refits {int((fh.n_refits_hit == len(drops)).sum())} "
                  f"({(fh.n_refits_hit == len(drops)).mean():.3f}); in >=90% {(fh.n_refits_hit >= 0.9 * len(drops)).mean():.3f}; "
                  f"full hits sign-flipped in any refit {int((fh.n_refits_same_sign < len(drops)).sum())}; "
                  f"non-full genes hit in >=1 refit {int(((~stab[r].full_hit) & (stab[r].n_refits_hit > 0)).sum())}")
            worst = sorted(zip(jj, drops))[:3]
            print(f"   lowest Jaccard drops: {[(d, round(j, 3), int(sizes[d])) for j, d in worst]}")
        # categories per person drop
        full_rc = route_compare(frame(T["conventional"], "FULL"), frame(T["serrated"], "FULL"), genes)
        full_sets = cat_sets(full_rc)
        people = sorted(set(T["conventional"]["padj"].columns) | set(T["serrated"]["padj"].columns) - {"FULL"})
        people = [p for p in people if p != "FULL"]
        full_b = biased_sets(full_rc)
        BCATS = list(full_b)
        rows, member = [], {c: pd.Series(0, index=full_rc.index) for c in CATS + BCATS}
        for p in people:
            fc = frame(T["conventional"], p if p in T["conventional"]["padj"].columns else "FULL")
            fs = frame(T["serrated"], p if p in T["serrated"]["padj"].columns else "FULL")
            rc = route_compare(fc, fs, genes)
            sets = cat_sets(rc)
            row = dict(scope=scope, dropped=p,
                       in_conv=p in T["conventional"]["padj"].columns, in_serr=p in T["serrated"]["padj"].columns)
            sets.update(biased_sets(rc))
            for c in CATS + BCATS:
                ref = full_sets[c] if c in CATS else full_b[c]
                row[f"n_{c}"] = len(sets[c])
                row[f"jac_{c}"] = jac(sets[c], ref)
                member[c] = member[c].add(pd.Series(1, index=sorted(sets[c])), fill_value=0)
            rows.append(row)
        rows = pd.DataFrame(rows)
        rows.to_csv(out / f"c2_{scope}_category_by_drop.tsv", sep="\t", index=False)
        full_sets.update(full_b)
        print(f"{scope} full categories: " + ", ".join(f"{c} {len(full_sets[c])}" for c in CATS + BCATS) + f"; person drops {len(people)}")
        for c in CATS + BCATS:
            print(f"  {c}: size median {rows[f'n_{c}'].median():.0f} [{rows[f'n_{c}'].min()}–{rows[f'n_{c}'].max()}], "
                  f"Jaccard median {rows[f'jac_{c}'].median():.3f} [{rows[f'jac_{c}'].min():.3f}–{rows[f'jac_{c}'].max():.3f}]")
            w = rows.nsmallest(3, f"jac_{c}")
            print(f"     lowest: " + "; ".join(f"{d} J={j:.2f} n={n}" for d, j, n in zip(w.dropped, w[f'jac_{c}'], w[f'n_{c}'])))
        mem = pd.DataFrame(member).fillna(0).astype(int).join(full_rc[["category", "gene"]])
        mem["n_drops"] = len(people)
        mem.to_csv(out / f"c2_{scope}_category_membership.tsv", sep="\t")
        for c in CATS + BCATS:
            core = mem[mem[c] == len(people)]
            col = "log2FoldChange_serr" if c.startswith("serrated") else "log2FoldChange_conv"
            lf = full_rc.loc[core.index, col]
            print(f"  core {c} (in category in all {len(people)} drops): {len(core)} genes "
                  f"(full-set {len(full_sets[c])}; {len(core) / max(len(full_sets[c]), 1):.3f}); up {int((lf > 0).sum())} down {int((lf < 0).sum())}; "
                  f"in >=90% of drops {int((mem[c] >= 0.9 * len(people)).sum())}")
            top = full_rc.loc[core.index].sort_values(col, ascending=False)
            print(f"     up: {top[top[col] > 0].gene.head(20).tolist()}")
            print(f"     down: {top[top[col] < 0].gene.tail(10).tolist()[::-1]}")
            with open(out / f"c2_{scope}_core_{c}.txt", "w") as fh:
                fh.write("\n".join(full_rc.loc[core.index].sort_values(col, ascending=False).gene.astype(str)) + "\n")
        # textbook genes
        tb = []
        for route, gl in TEXTBOOK.items():
            for g in gl:
                ix = full_rc.index[full_rc.gene == g]
                if len(ix) == 0:
                    tb.append(dict(scope=scope, route=route, gene=g, full_category="absent"))
                    continue
                i = ix[0]
                st = stab[route].loc[i] if i in stab[route].index else None
                tb.append(dict(scope=scope, route=route, gene=g, full_category=full_rc.loc[i, "category"],
                               lfc_conv=round(full_rc.loc[i, "log2FoldChange_conv"], 2),
                               lfc_serr=round(full_rc.loc[i, "log2FoldChange_serr"], 2),
                               route_hit_refits=f"{int(st.n_refits_hit)}/{int(st.n_refits)}" if st is not None else "na",
                               route_same_sign=f"{int(st.n_refits_same_sign)}/{int(st.n_refits)}" if st is not None else "na",
                               **{f"in_{c}": f"{int(mem.loc[i, c])}/{len(people)}" for c in CATS + BCATS}))
        tb = pd.DataFrame(tb)
        tb.to_csv(out / f"c2_{scope}_textbook.tsv", sep="\t", index=False)
        print(tb.to_string(index=False))


# ---------------------------------------------------------------- C3
def c3(D, out):
    Q = D / "core" / "pooled"
    print("\n==== C3 HP vs SSL")
    summ = pd.read_csv(Q / "de_summary_POOL.tsv", sep="\t")
    print(summ.to_string(index=False))
    sp_ = pd.read_csv(Q / "pooled_specimens.tsv", sep="\t", index_col=0)
    for sub in ["SSL", "HP", "conventional-TA"]:
        tag = sub if sub.startswith("conv") else f"serrated-{sub}"
        meta = rd(Q / f"meta_POOL_{tag}.tsv")
        units = sorted(meta.donor.unique())
        tis = sp_[sp_.unit.isin(units) & (sp_.route != "normal")].groupby("unit").tissue.first().value_counts()
        print(f"{tag}: people {len(units)} ({sum(u.startswith('DIS') for u in units)} DIS / {sum(u.startswith('VAL') for u in units)} VAL); "
              f"sites {tis.to_dict()}")
    S, H, A = rd(Q / "de_POOL_serrated-SSL_all.tsv"), rd(Q / "de_POOL_serrated-HP_all.tsv"), rd(Q / "de_POOL_serrated_all.tsv")
    C = rd(Q / "de_POOL_conventional_all.tsv")
    rows = []
    for name, x, y in [("SSL vs HP", S, H), ("SSL vs pooled serrated", S, A), ("HP vs pooled serrated", H, A),
                       ("SSL vs pooled conventional", S, C), ("HP vs pooled conventional", H, C)]:
        com = x.index.intersection(y.index)
        ah = sorted(hits(A) & set(com))
        rows.append(dict(pair=name, genes=len(com),
                         spearman_all=spearmanr(x.loc[com, "log2FoldChange"], y.loc[com, "log2FoldChange"], nan_policy="omit")[0],
                         pearson_on_pooled_serr_hits=pearsonr(x.loc[ah, "log2FoldChange"], y.loc[ah, "log2FoldChange"])[0],
                         n_pooled_serr_hits=len(ah)))
    rows = pd.DataFrame(rows)
    rows.to_csv(out / "c3_lfc_correlation.tsv", sep="\t", index=False)
    print(rows.round(3).to_string(index=False))
    d = route_compare(S, H, pd.read_csv(D / "pseudobulk" / "DIS_genes.tsv", sep="\t"))
    d.to_csv(out / "c3_ssl_vs_hp_compare.tsv", sep="\t")
    nd = d[d.diff_padj < PADJ]
    print(f"SSL vs HP direct difference (z-test BH<0.05): {len(nd)} genes of {len(d)} "
          f"(SSL-only hit with difference: {int((d.category == 'conventional-specific').sum())}, "
          f"HP-only hit with difference: {int((d.category == 'serrated-specific').sum())}); examples {nd.sort_values('diff_z').gene.head(6).tolist()} / {nd.sort_values('diff_z').gene.tail(6).tolist()}")
    print("hits: SSL", len(hits(S)), "HP", len(hits(H)), "both", len(hits(S) & hits(H)), "Jaccard", round(jac(hits(S), hits(H)), 3))
    rcP = rd(Q / "route_compare_POOL_all.tsv")
    surv = []
    for c in CATS:
        g = rcP.index[rcP.category == c]
        for sub, X in [("SSL", S), ("HP", H)]:
            rc_sub = rd(Q / f"route_compare_POOL_conv_vs_{sub}.tsv")
            col = "log2FoldChange_serr" if c != "conventional-specific" else "log2FoldChange_conv"
            ref_sign = np.sign(rcP.loc[g, "log2FoldChange_serr" if c != "conventional-specific" else "log2FoldChange_conv"])
            xs = X.reindex(g)
            same = (np.sign(xs.log2FoldChange) == ref_sign)
            if c == "conventional-specific":
                # does the conventional-specific gene stay weaker in this subtype than in conventional?
                weaker = (xs.log2FoldChange.abs() < rcP.loc[g, "log2FoldChange_conv"].abs())
            else:
                weaker = (xs.log2FoldChange.abs() > rcP.loc[g, "log2FoldChange_conv"].abs())
            surv.append(dict(pooled_category=c, n=len(g), subtype=sub,
                             same_sign_in_subtype=same.mean(),
                             subtype_hit=(((xs.padj < PADJ) & (xs.log2FoldChange.abs() > LFC)) & same).mean(),
                             route_pattern_kept=weaker.mean(),
                             same_category_vs_conv=(rc_sub.reindex(g).category == c).mean()))
    surv = pd.DataFrame(surv)
    surv.to_csv(out / "c3_category_survival.tsv", sep="\t", index=False)
    print("route_pattern_kept: serrated-specific/shared -> subtype |LFC| > conventional |LFC|; conventional-specific -> subtype |LFC| < conventional |LFC|")
    print(surv.round(3).to_string(index=False))
    cnt = pd.DataFrame({sub: rd(Q / f"route_compare_POOL_conv_vs_{sub}.tsv").category.value_counts() for sub in ["SSL", "HP"]})
    cnt["POOL serrated"] = rcP.category.value_counts()
    print(cnt.fillna(0).astype(int).to_string())
    # textbook serrated genes per subtype
    tb = []
    for g in TEXTBOOK["serrated"] + TEXTBOOK["conventional"]:
        r = dict(gene=g)
        for lab, X in [("SSL", S), ("HP", H), ("serr", A), ("conv", C)]:
            m = X[X.gene == g]
            r[lab] = f"{m.log2FoldChange.iloc[0]:+.2f} ({m.padj.iloc[0]:.1e})" if len(m) else "absent"
        tb.append(r)
    tb = pd.DataFrame(tb)
    tb.to_csv(out / "c3_textbook.tsv", sep="\t", index=False)
    print(tb.to_string(index=False))
    # SSC / ASC share by subtype, paired deltas
    comp = []
    for obj in ["DIS", "VAL"]:
        sp1 = pd.read_csv(D / "pseudobulk" / f"{obj}_specimens.tsv", sep="\t").set_index("HTAN Specimen ID")
        c = pd.read_csv(D / "pseudobulk" / f"{obj}_composition.tsv", sep="\t", index_col=0)
        frac = c.div(c.sum(1), axis=0)
        for d, g in sp1.groupby("donor_id"):
            if "normal" not in set(g.route):
                continue
            nrm = frac.loc[g.index[g.route == "normal"]].mean()
            for pt in ["SSL", "HP", "TA", "TVA"]:
                ix = g.index[g.Polyp_Type == pt]
                if len(ix) == 0:
                    continue
                pol = frac.loc[ix].mean()
                comp.append(dict(object=obj, person=d, subtype=pt, SSC_polyp=100 * pol.SSC, SSC_delta=100 * (pol.SSC - nrm.SSC),
                                 ASC_polyp=100 * pol.ASC, ASC_delta=100 * (pol.ASC - nrm.ASC)))
    comp = pd.DataFrame(comp)
    comp.to_csv(out / "c3_newcell_share_by_subtype.tsv", sep="\t", index=False)
    agg = comp.groupby("subtype").agg(people=("person", "size"), SSC_polyp_median=("SSC_polyp", "median"),
                                      SSC_delta_median=("SSC_delta", "median"), SSC_up=("SSC_delta", lambda x: int((x > 0).sum())),
                                      ASC_polyp_median=("ASC_polyp", "median"), ASC_delta_median=("ASC_delta", "median"),
                                      ASC_up=("ASC_delta", lambda x: int((x > 0).sum())))
    print(agg.round(1).to_string())
    from scipy.stats import mannwhitneyu
    a, b = comp[comp.subtype == "SSL"].SSC_delta, comp[comp.subtype == "HP"].SSC_delta
    print(f"SSC delta SSL vs HP Mann-Whitney p = {mannwhitneyu(a, b).pvalue:.3f} (people {len(a)} / {len(b)})")


# ---------------------------------------------------------------- C4
def poibin_tail(p, k):
    """P(sum of independent Bernoulli(p_i) >= k)."""
    dist = np.array([1.0])
    for pi in p:
        dist = np.convolve(dist, [1 - pi, pi])
    return dist[k:].sum()


def c4(D, out):
    M = D / "core" / "matching"
    print("\n==== C4 cell-matching nulls")
    obs = pd.read_csv(M / "null_observed.tsv", sep="\t")
    hA = pd.read_csv(M / "null_hitsA.tsv.gz", sep="\t")
    hB = pd.read_csv(M / "null_hitsB.tsv.gz", sep="\t")
    boot = pd.read_csv(M / "boot.tsv", sep="\t")
    obs["id"] = obs.object + "|" + obs.route + "|" + obs.donor
    rows = []
    for les, g in obs.groupby("lesion"):
        key = g.key.iloc[0]
        k = int((g.obs_best == key).sum())
        ci = binomtest(k, len(g)).proportion_ci(method="exact")
        cntA = hA[g.id].sum(1)
        cntB = hB[g.id].sum(1)
        r = dict(lesion=les, key=key, people=len(g), observed=k, obs_ci_low=ci.low, obs_ci_high=ci.high,
                 nullA_mean=cntA.mean(), nullA_q95=cntA.quantile(0.95), nullA_p_emp=(1 + (cntA >= k).sum()) / (1 + len(cntA)),
                 nullA_p_exact=poibin_tail(g.nullA_hit_frac.to_numpy(), k),
                 nullB_mean=cntB.mean(), nullB_q95=cntB.quantile(0.95), nullB_p_emp=(1 + (cntB >= k).sum()) / (1 + len(cntB)),
                 nullB_p_exact=poibin_tail(g.nullB_hit_frac.to_numpy(), k),
                 people_enrich_pA_lt05=int((g.nullA_p_enrich < 0.05).sum()),
                 people_enrich_pB_lt05=int((g.nullB_p_enrich < 0.05).sum()),
                 median_obs_key_enrich=g.obs_key_enrich.median(),
                 median_nullB_key_enrich=g.nullB_key_enrich_med.median())
        rows.append(r)
    rows = pd.DataFrame(rows)
    rows.to_csv(out / "c4_null_summary.tsv", sep="\t", index=False)
    print(rows.round(4).T.to_string())
    per = obs[["object", "route", "donor", "lesion", "n_lesion", "obs_best", "obs_key_enrich", "nullA_hit_frac",
               "nullA_p_enrich", "nullB_hit_frac", "nullB_p_enrich", "nullB_key_enrich_med",
               "n_rest", "rest_best", "rest_key_enrich"]]
    # settings stability from the first run
    m = pd.read_csv(D / "cell_matching" / "cm_mapping.tsv", sep="\t")
    m = m[(m.n_target >= 20) & ~m.target_state.isin(["ASC", "SSC"])]
    les = m[((m.route == "conventional") & (m.source_state == "ASC")) | ((m.route == "serrated") & (m.source_state == "SSC"))]
    t = les.loc[les.groupby(["object", "route", "donor", "eps", "rho"]).enrichment.idxmax()]
    t["hit"] = t.target_state == t.source_state.map({"ASC": "STM", "SSC": "ABS"})
    st = t.groupby(["object", "route", "donor"]).hit.sum().rename("settings_hit").reset_index()
    per = per.merge(st, on=["object", "route", "donor"], how="left")
    # bootstrap
    bv = boot.dropna(subset=["best"]).copy()
    bv["hit"] = bv.best == bv.route.map({"conventional": "STM", "serrated": "ABS"})
    pb = bv.groupby(["object", "route", "donor"]).agg(boot_valid=("hit", "size"), boot_hit_frac=("hit", "mean"),
                                                       boot_key_enrich_lo=("key_enrich", lambda x: x.quantile(0.025)),
                                                       boot_key_enrich_hi=("key_enrich", lambda x: x.quantile(0.975))).reset_index()
    per = per.merge(pb, on=["object", "route", "donor"], how="left")
    per.to_csv(out / "c4_per_person.tsv", sep="\t", index=False)
    print(per.round(3).to_string(index=False))
    print("settings: people with key target in all 5 settings:",
          per.groupby("lesion").apply(lambda g: f"{int((g.settings_hit == 5).sum())}/{len(g)}").to_dict())
    # per-replicate count across people (people with a valid replicate b)
    bb = []
    for les, route in [("ASC", "conventional"), ("SSC", "serrated")]:
        x = bv[bv.route == route]
        frac = x.groupby("b").hit.mean()
        n = x.groupby("b").hit.size()
        bb.append(dict(lesion=les, replicates=len(frac), people_per_rep_median=n.median(),
                       hit_frac_median=frac.median(), hit_frac_lo=frac.quantile(0.025), hit_frac_hi=frac.quantile(0.975),
                       people_hit_ge80=int((per[per.lesion == les].boot_hit_frac >= 0.8).sum()),
                       people=int((per.lesion == les).sum())))
    bb = pd.DataFrame(bb)
    bb.to_csv(out / "c4_boot_summary.tsv", sep="\t", index=False)
    print(bb.round(3).to_string(index=False))
    # person-level bootstrap of the observed proportion
    rng = np.random.default_rng(0)
    for les, g in obs.groupby("lesion"):
        h = (g.obs_best == g.key).to_numpy()
        bs = np.array([rng.choice(h, len(h)).mean() for _ in range(5000)])
        print(f"{les}: person bootstrap of share hitting key: {h.mean():.3f} [{np.quantile(bs, .025):.3f}, {np.quantile(bs, .975):.3f}]")


# ---------------------------------------------------------------- mito
def mito(D, out):
    P, Mi = D / "paired", D / "core" / "mito"
    print("\n==== mito sensitivity (DIS, cells with pct_mito <= 50 %)")
    print(pd.read_csv(Mi / "de_summary_DISmito.tsv", sep="\t").to_string(index=False))
    rows = [compare_sets(f"{r}: DIS vs DIS mito<=50", rd(P / f"de_DIS_{r}_all.tsv"), rd(Mi / f"de_DISmito_{r}_all.tsv"),
                         "orig", "mito") for r in ROUTES]
    rows = pd.DataFrame(rows)
    rows.to_csv(out / "mito_hits_vs_orig.tsv", sep="\t", index=False)
    print(rows.round(3).to_string(index=False))
    rcD, rcM = rd(P / "route_compare_DIS_all.tsv"), rd(Mi / "route_compare_DISmito_all.tsv")
    sD, sM = cat_sets(rcD), cat_sets(rcM)
    ov = pd.DataFrame([dict(category=c, orig=len(sD[c]), mito=len(sM[c]), both=len(sD[c] & sM[c]), jaccard=jac(sD[c], sM[c]))
                       for c in CATS])
    ov.to_csv(out / "mito_category_overlap.tsv", sep="\t", index=False)
    print(ov.round(3).to_string(index=False))
    print(textbook_rows({"DIS": rcD, "DIS_mito50": rcM}).to_string(index=False))


if __name__ == "__main__":
    D = Path(sys.argv[1])
    out = D / "core" / "summary"
    out.mkdir(parents=True, exist_ok=True)
    parts = sys.argv[2:] or ["c1", "c2", "c3", "c4", "mito"]
    for p in parts:
        {"c1": c1, "c2": c2, "c3": c3, "c4": c4, "mito": mito}[p](D, out)
