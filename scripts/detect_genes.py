"""Detect D4 — genes the healthy-only model cannot rebuild, and how many are paired-DE hits.

Input: recon_genes_{all,detected,hvg_all}.tsv (per held-out person x route, the 30 genes whose mean
excess deviance rises most from own healthy to polyp; polyp_recon.py) and the paired DE tables
de_{DIS,VAL}_{route}_all.tsv. DE hit = padj < 0.05 and |log2FC| > 1.
Per run and route:
  people      number of person x route tests with the gene in their top 30
  same        share of a person's top-30 genes that are DE hits of the same object and route
              (that DE fit includes the person, so it is not independent)
  cross       ... DE hits of the other object, same route (different people: independent)
Expectations for a random gene:
  naive       DE hits / model gene count (`all`, `detected`: all hits over n_genes; `hvg_all`: hits
              among the object's pooled top-2,000 HVGs from hvg_check_all_{obj}.tsv, over 2,000)
  matched     restricted to genes tested in the DE table, the hit rate of genes in the same
              baseMean decile, averaged over the person's top genes (expression-matched)
Baselines without any model, same tests, from the per-specimen pseudobulk sums
(derived/pseudobulk/{obj}_pb_specimen.npz; MT-/RPL/RPS out): pb_lfc = top 30 by |log2((CPM polyp
+ 1) / (CPM own healthy + 1))|; pb_diff = top 30 by |CPM polyp - CPM own healthy|.
Noise genes flagged: immunoglobulin / J chain, haemoglobin, common housekeeping, unnamed (ENSG).

Writes OUT/d4_tests.tsv, OUT/d4_summary.tsv, OUT/d4_top_genes.tsv.
Usage: python detect_genes.py DERIVED OUT
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

RUNS = ["all", "detected", "hvg_all"]
NOISE_FIXED = {"HBB", "HBA1", "HBA2", "JCHAIN", "ACTB", "ACTG1", "EEF1A1", "GAPDH", "TMSB4X", "TMSB10",
               "FTL", "FTH1", "MALAT1", "B2M", "TPT1", "UBA52", "NEAT1", "MT2A", "UBC", "MGP"}


def noise_kind(g):
    if re.match(r"^IG[HKL][VCJDGAEM]", g) or g == "JCHAIN":
        return "immunoglobulin"
    if g in {"HBB", "HBA1", "HBA2"}:
        return "haemoglobin"
    if g.startswith("ENSG"):
        return "unnamed"
    if g in NOISE_FIXED:
        return "housekeeping"
    return ""


def de_table(derived, obj, route):
    d = pd.read_csv(Path(derived) / "paired" / f"de_{obj}_{route}_all.tsv", sep="\t").dropna(subset=["gene"])
    d = d.drop_duplicates("gene").set_index("gene")
    d["hit"] = (d.padj < 0.05) & (d.log2FoldChange.abs() > 1)
    d["up"] = d.hit & (d.log2FoldChange > 0)
    d["bin"] = pd.qcut(np.log1p(d.baseMean), 10, labels=False, duplicates="drop")
    d["bin_rate"] = d.groupby("bin").hit.transform("mean")
    return d


def hvg_hits(derived, obj, route):
    t = pd.read_csv(Path(derived) / "anomaly" / f"hvg_check_all_{obj}.tsv", sep="\t")
    t = t[(t.route == route) & (t.selection == "all_seurat")]
    return float((t.n_genes * t.in_top2000).sum())


def pseudobulk_tops(derived, tests, n=30):
    """Per (object, donor, route): top-n genes by the two simple per-person contrasts."""
    rows = []
    for obj in ["DIS", "VAL"]:
        z = np.load(Path(derived) / "pseudobulk" / f"{obj}_pb_specimen.npz", allow_pickle=True)
        M = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).toarray()
        spec = pd.read_csv(Path(derived) / "pseudobulk" / f"{obj}_pb_specimen_rows.tsv", sep="\t").specimen
        names = pd.read_csv(Path(derived) / "pseudobulk" / f"{obj}_genes.tsv", sep="\t").gene.astype(str)
        ok = ~names.str.startswith(("MT-", "RPL", "RPS")).to_numpy()
        cells = pd.read_csv(Path(derived) / "pseudobulk" / f"{obj}_cells.tsv.gz", sep="\t",
                            usecols=["HTAN Specimen ID", "donor_id", "route"]).drop_duplicates()
        sroute = cells.set_index("HTAN Specimen ID").route
        sdonor = cells.set_index("HTAN Specimen ID").donor_id
        for (o, donor, route) in tests:
            if o != obj:
                continue
            pol = [i for i, s in enumerate(spec) if sdonor.get(s) == donor and sroute.get(s) == route]
            hea = [i for i, s in enumerate(spec) if sdonor.get(s) == donor and sroute.get(s) == "normal"]
            cp = M[pol].sum(0); ch = M[hea].sum(0)
            cp, ch = cp / cp.sum() * 1e6, ch / ch.sum() * 1e6
            for kind, v in [("pb_lfc", np.abs(np.log2((cp + 1) / (ch + 1)))), ("pb_diff", np.abs(cp - ch))]:
                v = np.where(ok, v, -np.inf)
                top = np.argsort(v)[::-1][:n]
                rows += [dict(object=obj, donor=donor, route=route, rank=k + 1, gene=names[j], kind=kind)
                         for k, j in enumerate(top)]
    return pd.DataFrame(rows)


def main(derived, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    de = {(o, r): de_table(derived, o, r) for o in ["DIS", "VAL"] for r in ["conventional", "serrated"]}
    other = {"DIS": "VAL", "VAL": "DIS"}
    rows, tops = [], []
    ppl_all = pd.read_csv(Path(derived) / "anomaly" / "recon_people_all.tsv", sep="\t")
    pb = pseudobulk_tops(derived, list(ppl_all[["object", "donor", "route"]].itertuples(index=False, name=None)))
    for kind in RUNS + ["pb_lfc", "pb_diff"]:
        if kind in RUNS:
            genes = pd.read_csv(Path(derived) / "anomaly" / f"recon_genes_{kind}.tsv", sep="\t")
            ppl = pd.read_csv(Path(derived) / "anomaly" / f"recon_people_{kind}.tsv", sep="\t")
        else:
            genes, ppl = pb[pb.kind == kind], ppl_all
        ng = ppl.set_index(["object", "donor", "route"]).n_genes
        for (obj, donor, route), g in genes.groupby(["object", "donor", "route"], sort=False):
            top = g.sort_values("rank").gene.tolist()
            row = dict(run=kind, object=obj, donor=donor, route=route, n_top=len(top),
                       noise=np.mean([noise_kind(x) != "" for x in top]))
            for tag, d in [("same", de[(obj, route)]), ("cross", de[(other[obj], route)])]:
                n_hits = hvg_hits(derived, obj if tag == "same" else other[obj], route) if kind == "hvg_all" else d.hit.sum()
                denom = 2000 if kind == "hvg_all" else ng[(obj, donor, route)]
                row[f"{tag}_obs"] = np.mean([x in d.index and d.hit[x] for x in top])
                row[f"{tag}_up_obs"] = np.mean([x in d.index and d.up[x] for x in top])
                row[f"{tag}_naive_exp"] = n_hits / denom
                intab = [x for x in top if x in d.index]
                row[f"{tag}_n_tested"] = len(intab)
                row[f"{tag}_obs_tested"] = d.hit[intab].mean() if intab else np.nan
                row[f"{tag}_matched_exp"] = d.bin_rate[intab].mean() if intab else np.nan
            rows.append(row)
        for route, g in genes.groupby("route"):
            n_tests = g.groupby(["object", "donor"]).ngroups
            cnt = g.groupby("gene").size().sort_values(ascending=False)
            for gene, c in cnt.items():
                r = dict(run=kind, route=route, gene=gene, people=int(c), n_tests=n_tests,
                         noise=noise_kind(gene))
                for o in ["DIS", "VAL"]:
                    d = de[(o, route)]
                    r[f"de_{o}"] = ("up" if d.up[gene] else "down") if gene in d.index and d.hit[gene] else ""
                    r[f"lfc_{o}"] = d.log2FoldChange.get(gene, np.nan)
                    oth = de[(o, "serrated" if route == "conventional" else "conventional")]
                    r[f"de_{o}_other_route"] = ("up" if oth.up[gene] else "down") if gene in oth.index and oth.hit[gene] else ""
                tops.append(r)
    t, top = pd.DataFrame(rows), pd.DataFrame(tops)
    t.to_csv(out / "d4_tests.tsv", sep="\t", index=False, float_format="%.4f")
    top.to_csv(out / "d4_top_genes.tsv", sep="\t", index=False, float_format="%.3f")
    summ = []
    for (kind, route), g in t.groupby(["run", "route"], sort=False):
        s = dict(run=kind, route=route, n=len(g), noise_med=g.noise.median())
        for tag in ["same", "cross"]:
            s.update({f"{tag}_obs_med": g[f"{tag}_obs"].median(), f"{tag}_up_obs_med": g[f"{tag}_up_obs"].median(),
                      f"{tag}_naive_exp_med": g[f"{tag}_naive_exp"].median(),
                      f"{tag}_obs_tested_med": g[f"{tag}_obs_tested"].median(),
                      f"{tag}_matched_exp_med": g[f"{tag}_matched_exp"].median(),
                      f"{tag}_n_above_matched": int((g[f"{tag}_obs_tested"] > g[f"{tag}_matched_exp"]).sum())})
        tp = top[(top.run == kind) & (top.route == route)]
        cons = tp[tp.people >= 3]
        hit_any = (cons.de_DIS != "") | (cons.de_VAL != "")
        s.update(consensus_n=len(cons), consensus_hit_share=hit_any.mean(),
                 consensus_hit_both=((cons.de_DIS != "") & (cons.de_VAL != "")).mean(),
                 consensus_noise_share=(cons.noise != "").mean(),
                 consensus_other_route_only=((cons.de_DIS == "") & (cons.de_VAL == "") &
                                             ((cons.de_DIS_other_route != "") | (cons.de_VAL_other_route != ""))).mean())
        summ.append(s)
    summ = pd.DataFrame(summ)
    summ.to_csv(out / "d4_summary.tsv", sep="\t", index=False, float_format="%.3f")
    pd.set_option("display.width", 250, "display.max_columns", 50)
    print(summ.round(3).T.to_string())
    for (kind, route), g in top.groupby(["run", "route"], sort=False):
        g = g.head(25)
        print(kind, route, "; ".join(f"{r.gene} {r.people}{'*' if (r.de_DIS or r.de_VAL) else ''}"
                                     f"{'~' if r.noise else ''}" for r in g.itertuples()))


if __name__ == "__main__":
    main(*sys.argv[1:3])
