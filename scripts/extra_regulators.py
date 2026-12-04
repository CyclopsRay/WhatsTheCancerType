"""Extra G3: regulators and pathways behind the pooled shared / route-specific gene sets.

Inputs (pooled DIS + VAL paired PyDESeq2 fit, from core_de.py / core_summary.py):
  derived/core/pooled/route_compare_POOL_all.tsv   category per gene (shared / conv- / serr-specific)
  derived/core/pooled/de_POOL_{conventional,serrated}_all.tsv   full per-route results (stat ranking)
  derived/core/summary/c2_POOL_core_{shared,conventional-specific,serrated-specific}.txt   LOPO core sets
Gene-set libraries: data/genesets/*.gmt and CollecTRI / DoRothEA OmniPath tables (see SOURCES.tsv there).

Modes (OUT = derived/extra_g3):
  ora      login node, ~1 min: over-representation for the 6 directional sets and the 6 directional
           LOPO-core sets; TF own-change table; CollecTRI signed TF activity (ULM-style t) per ranking.
  gsea     Slurm: preranked GSEA (1,000 permutations) of conventional stat, serrated stat and the
           route-difference z over every library. --test: 100 permutations, Hallmark + TRRUST only.
  summary  login node, seconds: TF evidence table (targets enriched x TF itself changed), robustness
           table, and prints the headline numbers.

Usage: python extra_regulators.py MODE DERIVED_DIR [--test]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, t as tdist
from statsmodels.stats.multitest import multipletests

GS = Path("/nfs-stor/yuqi.lei/HTA11/data/genesets")
PATHWAY_LIBS = ["MSigDB_Hallmark_2020", "KEGG_2021_Human", "Reactome_Pathways_2024", "GO_Biological_Process_2025"]
TF_LIBS = ["TRRUST_Transcription_Factors_2019", "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X", "ChEA_2022",
           "CollecTRI", "DoRothEA_ABC"]
SETS = ["shared", "conventional-specific", "serrated-specific"]
SHORT = {"shared": "shared", "conventional-specific": "conv", "serrated-specific": "serr"}
ORA_MIN, ORA_MAX = 5, 2000
PADJ = 0.05
# regulators the textbook names for each route (Chen et al. 2021 and standard CRC biology)
EXPECT = {"CTNNB1": "conv: Wnt", "TCF7L2": "conv: Wnt", "LEF1": "conv: Wnt", "TCF7": "conv: Wnt",
          "ASCL2": "conv: stem", "MYC": "conv: Wnt target", "SOX9": "conv: stem",
          "SOX2": "serr: gastric", "FOXA1": "serr: foregut", "FOXA2": "serr: foregut", "FOXA3": "serr: foregut",
          "GATA4": "serr: gastric", "GATA6": "serr: gastric", "PDX1": "serr: pyloric", "ONECUT2": "serr: gastric",
          "CDX2": "serr: loss", "CDX1": "serr: loss", "HNF4A": "serr: loss?", "HNF4G": "serr: loss?",
          "SATB2": "serr: loss?", "KLF4": "differentiation", "KLF5": "", "ATOH1": "secretory", "SPDEF": "goblet",
          "ELF3": "", "STAT1": "serr: interferon", "IRF1": "serr: interferon", "IRF8": "serr: interferon",
          "STAT3": "inflammation", "RELA": "serr: NF-kB", "NFKB1": "serr: NF-kB", "JUN": "serr: MAPK/AP-1",
          "FOSL1": "serr: MAPK/AP-1", "ETS1": "serr: MAPK", "ETS2": "serr: MAPK", "SREBF1": "", "SREBF2": "",
          "PPARG": "", "E2F4": "", "EZH2": "Polycomb", "SUZ12": "Polycomb", "HNF1A": "", "NR1H4": ""}
TEXTBOOK = list(EXPECT)


# ---------------------------------------------------------------- libraries
def read_gmt(name):
    sets = {}
    for line in open(GS / f"{name}.gmt"):
        f = line.rstrip("\n").split("\t")
        genes = {g.split(",")[0].strip().upper() for g in f[2:] if g.strip()}
        if genes:
            sets[f[0]] = genes
    return sets


def read_omnipath(name):
    """CollecTRI / DoRothEA OmniPath table -> ({tf: target set}, signed edge table)."""
    fn = {"CollecTRI": "CollecTRI_omnipath.tsv", "DoRothEA_ABC": "DoRothEA_ABC_omnipath.tsv"}[name]
    d = pd.read_csv(GS / fn, sep="\t", dtype=str)
    d = d[["source_genesymbol", "target_genesymbol", "consensus_stimulation", "consensus_inhibition"]].dropna()
    d.columns = ["tf", "target", "stim", "inhib"]
    d["target"] = d.target.str.upper()
    # sign: -1 only when the consensus is inhibition without stimulation (decoupler convention)
    d["w"] = np.where((d.inhib == "True") & (d.stim != "True"), -1.0, 1.0)
    d = d.drop_duplicates(["tf", "target"])
    return {tf: set(g.target) for tf, g in d.groupby("tf")}, d


def load_lib(name):
    if name in ("CollecTRI", "DoRothEA_ABC"):
        return read_omnipath(name)[0]
    sets = read_gmt(name)
    if name == "TRRUST_Transcription_Factors_2019":   # human entries only
        sets = {k: v for k, v in sets.items() if k.endswith(" human")}
    return sets


def tf_of(lib, term):
    """Transcription factor symbol behind a TF-library term (complexes keep their '_' name)."""
    if lib in ("CollecTRI", "DoRothEA_ABC"):
        return term
    return term.split(" ")[0].upper()


# ---------------------------------------------------------------- inputs
def load_inputs(derived):
    core = Path(derived) / "core"
    rc = pd.read_csv(core / "pooled/route_compare_POOL_all.tsv", sep="\t")
    rc = rc[~rc.gene.str.startswith("ENSG")].drop_duplicates("gene").set_index("gene")
    de = {}
    for r in ["conventional", "serrated"]:
        x = pd.read_csv(core / f"pooled/de_POOL_{r}_all.tsv", sep="\t").dropna(subset=["gene", "stat"])
        x = x[~x.gene.str.startswith("ENSG")]
        de[r] = x.groupby("gene").agg(log2FoldChange=("log2FoldChange", "mean"), padj=("padj", "min"),
                                     stat=("stat", "mean"))
    return core, rc, de


def query_sets(core, rc):
    """Directional gene sets: all-people pooled categories and the LOPO core lists."""
    q = {}
    # direction = sign of the all-people pooled log2FC in the set's own route (shared: same sign in both)
    sign = {s: np.sign(rc.log2FoldChange_serr if s == "serrated-specific" else rc.log2FoldChange_conv)
            for s in SETS}
    for s in SETS:
        for d, lab in [(1, "up"), (-1, "down")]:
            q[f"{SHORT[s]}_{lab}"] = set(rc.index[(rc.category == s) & (sign[s] == d)])
    for s in SETS:
        genes = {g.strip() for g in open(core / f"summary/c2_POOL_core_{s}.txt") if g.strip()}
        genes = {g for g in genes if g in rc.index}
        for d, lab in [(1, "up"), (-1, "down")]:
            q[f"core_{SHORT[s]}_{lab}"] = {g for g in genes if sign[s][g] == d}
    return q


# ---------------------------------------------------------------- ORA
def ora(queries, libs, background):
    rows = []
    for lib in libs:
        sets = load_lib(lib)
        annotated = set().union(*sets.values()) & background     # universe = background genes in library
        N = len(annotated)
        sets = {k: v & annotated for k, v in sets.items()}
        sets = {k: v for k, v in sets.items() if ORA_MIN <= len(v) <= ORA_MAX}
        for qn, qg in queries.items():
            qg = qg & annotated
            n = len(qg)
            if n == 0:
                continue
            part = []
            for term, sg in sets.items():
                ov = qg & sg
                k, K = len(ov), len(sg)
                p = hypergeom.sf(k - 1, N, K, n) if k else 1.0
                part.append(dict(query=qn, library=lib, term=term, tf=tf_of(lib, term) if lib in TF_LIBS else "",
                                 universe=N, query_in_universe=n, set_size=K, overlap=k,
                                 fold=(k / n) / (K / N), pvalue=p, genes=";".join(sorted(ov))))
            part = pd.DataFrame(part)
            part["fdr"] = multipletests(part.pvalue, method="fdr_bh")[1]
            rows.append(part)
    out = pd.concat(rows, ignore_index=True)
    return out.sort_values(["query", "library", "pvalue"])


# ---------------------------------------------------------------- signed TF activity
def ulm(rank, edges, min_n=5):
    """Per TF: t of the slope in rank ~ w (w = +1/-1 for targets, 0 otherwise), over all ranked genes."""
    y = rank.values.astype(float)
    genes = pd.Index(rank.index)
    rows = []
    for tf, g in edges.groupby("tf"):
        g = g[g.target.isin(genes)]
        if len(g) < min_n:
            continue
        w = np.zeros(len(y))
        w[genes.get_indexer(g.target)] = g.w.values
        X = np.column_stack([np.ones_like(w), w])
        beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
        dof = len(y) - 2
        s2 = res[0] / dof
        se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])
        t = beta[1] / se
        rows.append(dict(tf=tf, n_targets=len(g), n_repressed=int((g.w < 0).sum()), t=t,
                         pvalue=2 * tdist.sf(abs(t), dof)))
    d = pd.DataFrame(rows)
    d["fdr"] = multipletests(d.pvalue, method="fdr_bh")[1]
    return d.sort_values("pvalue")


def rankings(de, rc):
    return {"conventional": de["conventional"]["stat"],
            "serrated": de["serrated"]["stat"],
            "difference": rc["diff_z"].dropna()}       # + = larger change in conventional


# ---------------------------------------------------------------- modes
def mode_ora(derived, out):
    core, rc, de = load_inputs(derived)
    background = set(rc.index)
    q = query_sets(core, rc)
    rows = []
    for name, genes in q.items():
        for g in sorted(genes):
            r = rc.loc[g]
            rows.append(dict(query=name, gene=g, log2FC_conv=r.log2FoldChange_conv, padj_conv=r.padj_conv,
                             log2FC_serr=r.log2FoldChange_serr, padj_serr=r.padj_serr, category=r.category))
    pd.DataFrame(rows).to_csv(out / "query_sets.tsv", sep="\t", index=False)
    print("query set sizes:", {k: len(v) for k, v in q.items()}, "background:", len(background), flush=True)

    res = ora(q, PATHWAY_LIBS + TF_LIBS, background)
    res.to_csv(out / "ora_all.tsv.gz", sep="\t", index=False)
    res[res.fdr < PADJ].to_csv(out / "ora_fdr05.tsv", sep="\t", index=False)
    print("ORA terms at FDR < 0.05 per query x library:")
    print(res[res.fdr < PADJ].groupby(["query", "library"]).size().unstack(fill_value=0).to_string(), flush=True)

    # TF own change in the pooled fit, for every TF that any library names
    tfs = set(res.loc[res.tf != "", "tf"])
    own = pd.DataFrame(index=sorted(tfs))
    for r in ["conventional", "serrated"]:
        own[f"log2FC_{r[:4]}"] = de[r].log2FoldChange.reindex(own.index)
        own[f"padj_{r[:4]}"] = de[r].padj.reindex(own.index)
    own["category"] = rc.category.reindex(own.index)
    own.index.name = "tf"
    own.to_csv(out / "tf_own_change.tsv", sep="\t")

    # CollecTRI signed activity per ranking
    _, edges = read_omnipath("CollecTRI")
    acts = []
    for rn, rank in rankings(de, rc).items():
        a = ulm(rank, edges)
        a.insert(0, "ranking", rn)
        acts.append(a)
    acts = pd.concat(acts, ignore_index=True)
    acts.to_csv(out / "tf_activity_collectri.tsv", sep="\t", index=False)
    print("CollecTRI activity FDR < 0.05 per ranking:", acts[acts.fdr < PADJ].groupby("ranking").size().to_dict())


def mode_gsea(derived, out, test):
    import gseapy
    core, rc, de = load_inputs(derived)
    libs = ["MSigDB_Hallmark_2020", "TRRUST_Transcription_Factors_2019"] if test else PATHWAY_LIBS + TF_LIBS
    nperm = 100 if test else 1000
    rows = []
    for rn, rank in rankings(de, rc).items():
        rank = rank.sort_values(ascending=False)
        rank.index = rank.index.str.upper()
        for lib in libs:
            sets = {k: sorted(v) for k, v in load_lib(lib).items()}
            mn, mx = (15, 500) if lib in PATHWAY_LIBS else (10, 1000)
            pre = gseapy.prerank(rnk=rank, gene_sets=sets, permutation_num=nperm, min_size=mn, max_size=mx,
                                 seed=0, threads=8, outdir=None, verbose=False)
            d = pre.res2d.copy()
            d.insert(0, "library", lib)
            d.insert(0, "ranking", rn)
            rows.append(d)
            print(rn, lib, len(d), "sets;", int((d["FDR q-val"].astype(float) < PADJ).sum()), "at FDR < 0.05",
                  flush=True)
    res = pd.concat(rows, ignore_index=True)
    res["NES"] = res.NES.astype(float)
    res["FDR q-val"] = res["FDR q-val"].astype(float)
    res["tf"] = [tf_of(l, t) if l in TF_LIBS else "" for l, t in zip(res.library, res.Term)]
    res.to_csv(out / ("gsea_all_test.tsv.gz" if test else "gsea_all.tsv.gz"), sep="\t", index=False)


def mode_summary(derived, out):
    res = pd.read_csv(out / "ora_all.tsv.gz", sep="\t")
    own = pd.read_csv(out / "tf_own_change.tsv", sep="\t", index_col=0)
    act = pd.read_csv(out / "tf_activity_collectri.tsv", sep="\t")
    gsea_f = out / "gsea_all.tsv.gz"
    gsea = pd.read_csv(gsea_f, sep="\t") if gsea_f.exists() else None

    # ---- robustness: main-set terms at FDR < 0.05, re-tested on the LOPO core sets
    main = res[~res["query"].str.startswith("core_") & (res.fdr < PADJ)]
    corei = res[res["query"].str.startswith("core_")].set_index(["query", "library", "term"])
    rob = main[["query", "library", "term", "overlap", "fold", "fdr"]].copy()
    keys = list(zip("core_" + rob["query"], rob.library, rob.term))
    rob["core_overlap"] = [corei.overlap.get(k, np.nan) for k in keys]
    rob["core_fdr"] = [corei.fdr.get(k, np.nan) for k in keys]
    rob["survives"] = rob.core_fdr < PADJ
    rob.to_csv(out / "ora_robustness.tsv", sep="\t", index=False)
    print("\nRobustness: main-set terms at FDR < 0.05 that stay < 0.05 on the core sets")
    print(rob.groupby(["query", "library"]).survives.agg(["sum", "size"]).to_string())

    # ---- TF evidence per directional set: best FDR over the TF libraries, own change in the route(s)
    tfres = res[res.library.isin(TF_LIBS) & ~res["query"].str.startswith("core_")]
    best = (tfres.sort_values("fdr").groupby(["query", "tf"])
            .agg(best_fdr=("fdr", "first"), best_library=("library", "first"), best_term=("term", "first"),
                 best_overlap=("overlap", "first"), best_fold=("fold", "first"),
                 n_libs_fdr05=("fdr", lambda s: 0), genes=("genes", "first")).reset_index())
    nl = tfres[tfres.fdr < PADJ].groupby(["query", "tf"]).library.nunique()
    best["n_libs_fdr05"] = [int(nl.get((q, t), 0)) for q, t in zip(best["query"], best.tf)]
    core_best = res[res.library.isin(TF_LIBS) & res["query"].str.startswith("core_")].groupby(["query", "tf"]).fdr.min()
    best["core_best_fdr"] = [core_best.get(("core_" + q, t), np.nan) for q, t in zip(best["query"], best.tf)]
    best = best.join(own, on="tf")
    route_of = {"conv": "conv", "serr": "serr", "shared": "both"}
    keep_cols = []
    for i, r in best.iterrows():
        s, d = r["query"].split("_")
        dsign = 1 if d == "up" else -1
        cols = ["conv", "serr"] if route_of[s] == "both" else [route_of[s]]
        ch = [(r[f"padj_{c}"] < PADJ) and np.sign(r[f"log2FC_{c}"]) != 0 for c in cols]
        same = [np.sign(r[f"log2FC_{c}"]) == dsign for c in cols]
        best.loc[i, "tf_changed"] = all(ch) if all(pd.notna(r[f"padj_{c}"]) for c in cols) else np.nan
        best.loc[i, "tf_same_direction"] = all(same) if all(pd.notna(r[f"log2FC_{c}"]) for c in cols) else np.nan
    if gsea is not None:
        g = gsea[gsea.library == "CollecTRI"].set_index(["ranking", "Term"])
        for rn in ["conventional", "serrated", "difference"]:
            best[f"gsea_collectri_NES_{rn}"] = [g.NES.get((rn, t), np.nan) for t in best.tf]
            best[f"gsea_collectri_FDR_{rn}"] = [g["FDR q-val"].get((rn, t), np.nan) for t in best.tf]
    a = act.set_index(["ranking", "tf"])
    for rn in ["conventional", "serrated", "difference"]:
        best[f"ulm_t_{rn}"] = [a.t.get((rn, t), np.nan) for t in best.tf]
        best[f"ulm_fdr_{rn}"] = [a.fdr.get((rn, t), np.nan) for t in best.tf]
    best = best.sort_values(["query", "best_fdr"])
    best.to_csv(out / "tf_evidence.tsv", sep="\t", index=False)

    strong = best[(best.best_fdr < PADJ) & (best.tf_changed == True) & (best.tf_same_direction == True)]  # noqa: E712
    strong.to_csv(out / "tf_evidence_strong.tsv", sep="\t", index=False)

    # ---- textbook regulators: one row each, every line of evidence side by side
    _, rc, de = load_inputs(derived)
    tb = pd.DataFrame(index=pd.Index(TEXTBOOK, name="tf"))
    tb["expected"] = [EXPECT.get(t, "") for t in TEXTBOOK]
    for r in ["conventional", "serrated"]:
        tb[f"log2FC_{r[:4]}"] = de[r].log2FoldChange.reindex(tb.index)
        tb[f"padj_{r[:4]}"] = de[r].padj.reindex(tb.index)
    tb["category"] = rc.category.reindex(tb.index)
    for rn in ["conventional", "serrated", "difference"]:
        tb[f"collectri_t_{rn}"] = [a.t.get((rn, t), np.nan) for t in tb.index]
        tb[f"collectri_fdr_{rn}"] = [a.fdr.get((rn, t), np.nan) for t in tb.index]
    bq = best.set_index(["query", "tf"])
    for q in ["shared_up", "shared_down", "conv_up", "conv_down", "serr_up", "serr_down"]:
        tb[f"ora_{q}"] = [bq.best_fdr.get((q, t), np.nan) for t in tb.index]
    if gsea is not None:
        for lib, short in [("CollecTRI", "collectri"), ("TRRUST_Transcription_Factors_2019", "trrust")]:
            g = gsea[gsea.library == lib].copy()
            g = g.sort_values("FDR q-val").drop_duplicates(["ranking", "tf"]).set_index(["ranking", "tf"])
            for rn in ["conventional", "serrated", "difference"]:
                tb[f"gsea_{short}_NES_{rn}"] = [g.NES.get((rn, t), np.nan) for t in tb.index]
                tb[f"gsea_{short}_FDR_{rn}"] = [g["FDR q-val"].get((rn, t), np.nan) for t in tb.index]
    tb.to_csv(out / "tf_textbook.tsv", sep="\t")
    print("\nTextbook regulators (own change; CollecTRI signed activity t / FDR):")
    print(tb[["expected", "log2FC_conv", "padj_conv", "log2FC_serr", "padj_serr", "collectri_t_conventional",
              "collectri_fdr_conventional", "collectri_t_serrated", "collectri_fdr_serrated",
              "collectri_t_difference", "collectri_fdr_difference"]].round(4).to_string())
    print(tb[[c for c in tb.columns if c.startswith("ora_")]].round(4).to_string())
    if gsea is not None:
        print(tb[[c for c in tb.columns if c.startswith("gsea_")]].round(4).to_string())

    # ---- compact pathway table: top 5 per main query x library at FDR < 0.05
    top = res[~res["query"].str.startswith("core_") & (res.fdr < PADJ)]
    top = top.groupby(["query", "library"], group_keys=False).head(5)
    top = top.merge(rob[["query", "library", "term", "core_fdr", "survives"]], on=["query", "library", "term"],
                    how="left")
    top.to_csv(out / "ora_top.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    for q in ["shared_up", "shared_down", "conv_up", "conv_down", "serr_up", "serr_down"]:
        b = best[best["query"] == q]
        print(f"\n== {q}: TFs with targets at FDR < 0.05: {int((b.best_fdr < PADJ).sum())}; "
              f"+ TF itself changed same direction: {int(((b.best_fdr < PADJ) & (b.tf_changed == True) & (b.tf_same_direction == True)).sum())}")  # noqa: E712
        print(b.head(12)[["tf", "best_fdr", "best_library", "best_overlap", "n_libs_fdr05", "core_best_fdr",
                          "log2FC_conv", "padj_conv", "log2FC_serr", "padj_serr", "category"]].to_string(index=False))

    print("\nTop pathway terms per query (FDR < 0.05):")
    pw = res[res.library.isin(PATHWAY_LIBS) & ~res["query"].str.startswith("core_") & (res.fdr < PADJ)]
    for (q, lib), g in pw.groupby(["query", "library"]):
        print(f"  {q} | {lib}: " + "; ".join(f"{t} ({f:.2g}, {o})" for t, f, o in
                                               zip(g.term.head(5), g.fdr.head(5), g.overlap.head(5))))

    print("\nCollecTRI signed activity, top 10 per ranking:")
    for rn, g in act.groupby("ranking"):
        g = g.sort_values("pvalue").head(10)
        print(f"  {rn}: " + "; ".join(f"{t} t={x:+.1f} fdr={f:.2g}" for t, x, f in zip(g.tf, g.t, g.fdr)))

    if gsea is not None:
        print("\nPreranked GSEA, top 6 by |NES| at FDR < 0.05 per ranking x library:")
        for (rn, lib), g in gsea.groupby(["ranking", "library"]):
            g = g[g["FDR q-val"] < PADJ]
            g = g.reindex(g.NES.abs().sort_values(ascending=False).index).head(6)
            print(f"  {rn} | {lib} ({len(g)}): " + "; ".join(f"{t} {n:+.2f}/{f:.3g}" for t, n, f in
                                                             zip(g.Term, g.NES, g["FDR q-val"])))


def main():
    mode, derived = sys.argv[1], Path(sys.argv[2])
    test = "--test" in sys.argv
    out = derived / "extra_g3"
    out.mkdir(parents=True, exist_ok=True)
    {"ora": lambda: mode_ora(derived, out), "gsea": lambda: mode_gsea(derived, out, test),
     "summary": lambda: mode_summary(derived, out)}[mode]()


if __name__ == "__main__":
    main()
