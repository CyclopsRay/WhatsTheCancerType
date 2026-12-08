"""Held-out cohort (NEWCo, Synapse syn51069188): counts, cell table and pseudobulk in project format.

The object is an old-layout H5AD: `obs/__categories`, donor in `STUDYID.htan`, specimen in
`SPECID.htan`, and `X` is a dense float32 matrix of integer UMI counts (71,612 x 35,465, ~10 GB),
with no `raw`. X is read in row blocks and stored sparse. Gene symbols are mapped to the Ensembl
ids of the DIS/VAL objects through their `feature_name`, so core_de / paired_analysis helpers and
the frozen gene sets can be applied unchanged (unmapped symbols keep the symbol as id).

Writes OUT/ (derived/newco):
  newco_counts.npz           CSR float32, cells x genes, all cells in file order
  newco_genes.tsv            gene (symbol), gene_id (mapped), mapped (bool)
  NEWCo_cells.tsv.gz         per-cell table in build_pseudobulk format (+ barcode)
  pseudobulk/NEWCo_*         same files as build_pseudobulk.py writes for DIS / VAL
  newco_qc.tsv               cell QC by object, NEWCo next to DIS and VAL

Usage (Slurm): python newco_prep.py NEWCO_H5AD PSEUDOBULK_DIR OUT_DIR
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROUTE = {"NL": "normal", "AD": "conventional", "SER": "serrated"}
BLOCK = 4000


def cat(o, k):
    C = o["__categories"]
    return np.asarray(C[k].asstr()[:])[o[k][:]]


def main(h5, pb_dir, out):
    pb_dir, out = Path(pb_dir), Path(out)
    (out / "pseudobulk").mkdir(parents=True, exist_ok=True)
    with h5py.File(h5, "r") as f:
        o = f["obs"]
        obs = pd.DataFrame({"HTAN Specimen ID": cat(o, "SPECID.htan"), "donor_id": cat(o, "STUDYID.htan"),
                            "Sample_Classification": cat(o, "Sample_Classification"),
                            "Polyp_Type": cat(o, "Tumor_Type"), "Cell_Type": cat(o, "Cell Type"),
                            "barcode": o["Cells"].asstr()[:]})
        v = f["var"]
        genes = np.asarray(v["Genes"].asstr()[:]) if "__categories" not in v or "Genes" not in v["__categories"] \
            else cat(v, "Genes")
        X = f["X"]
        n, g = X.shape
        assert g == len(genes) and n == len(obs)
        blocks = []
        for i in range(0, n, BLOCK):
            b = X[i:i + BLOCK]
            assert np.allclose(b, np.round(b)), "non-integer counts"
            blocks.append(sp.csr_matrix(b, dtype=np.float32))
            print("rows", min(i + BLOCK, n), "/", n, flush=True)
    M = sp.vstack(blocks).tocsr()
    sp.save_npz(out / "newco_counts.npz", M)

    # gene ids from the DIS/VAL tables (feature_name -> gene_id), first occurrence wins
    ref = pd.concat([pd.read_csv(pb_dir / f"{x}_genes.tsv", sep="\t") for x in ["DIS", "VAL"]])
    ref = ref.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")["gene_id"]
    G = pd.DataFrame({"gene": genes})
    G["gene_id"] = G.gene.map(ref)
    G["mapped"] = G.gene_id.notna()
    G.loc[~G.mapped, "gene_id"] = G.gene[~G.mapped]
    dup = G.gene_id.duplicated()
    G.loc[dup, "gene_id"] = G.gene_id[dup] + "_dup" + np.arange(dup.sum()).astype(str)
    G.to_csv(out / "newco_genes.tsv", sep="\t", index=False)
    print("genes", len(G), "mapped to DIS/VAL ids", int(G.mapped.sum()), flush=True)

    obs["route"] = obs.Sample_Classification.map(ROUTE)
    obs["object"] = "NEWCo"
    mito = G.gene.str.startswith("MT-").to_numpy()
    obs["total_counts"] = np.asarray(M.sum(1)).ravel()
    obs["n_genes"] = np.diff(M.indptr)
    obs["pct_mito"] = 100 * np.asarray(M[:, mito].sum(1)).ravel() / np.maximum(obs.total_counts, 1)
    obs["tissue"], obs["sex"], obs["disease"] = "unknown", "unknown", "unknown"
    obs.to_csv(out / "NEWCo_cells.tsv.gz", sep="\t", index=False)

    # pseudobulk in build_pseudobulk format
    pbo = out / "pseudobulk"
    meta = (obs.groupby("HTAN Specimen ID")
            .agg(donor_id=("donor_id", "first"), route=("route", "first"), Polyp_Type=("Polyp_Type", "first"),
                 tissue=("tissue", "first"), sex=("sex", "first"), n_cells=("donor_id", "size"),
                 median_counts=("total_counts", "median"), median_genes=("n_genes", "median"),
                 median_pct_mito=("pct_mito", "median")).reset_index())
    meta.to_csv(pbo / "NEWCo_specimens.tsv", sep="\t", index=False)
    pd.crosstab(obs["HTAN Specimen ID"], obs["Cell_Type"]).to_csv(pbo / "NEWCo_composition.tsv", sep="\t")

    def group_sum(labels):
        codes, uniq = pd.factorize(labels)
        A = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
        return (A @ M).tocsr(), np.asarray(uniq)
    pb, keys = group_sum(obs["HTAN Specimen ID"].to_numpy())
    sp.save_npz(pbo / "NEWCo_pb_specimen.npz", pb)
    pd.Series(keys, name="specimen").to_csv(pbo / "NEWCo_pb_specimen_rows.tsv", sep="\t", index=False)
    ss = obs["HTAN Specimen ID"].str.cat(obs.Cell_Type, sep="|").to_numpy()
    pbs, keys_s = group_sum(ss)
    sp.save_npz(pbo / "NEWCo_pb_specimen_state.npz", pbs)
    pd.Series(keys_s, name="specimen_state").to_csv(pbo / "NEWCo_pb_specimen_state_rows.tsv", sep="\t", index=False)
    G[["gene_id", "gene"]].to_csv(pbo / "NEWCo_genes.tsv", sep="\t", index=False)

    # QC next to DIS / VAL
    rows = []
    for name, c in [("NEWCo", obs)] + [(x, pd.read_csv(pb_dir / f"{x}_cells.tsv.gz", sep="\t",
                                                        usecols=["total_counts", "n_genes", "pct_mito", "route"]))
                                       for x in ["DIS", "VAL"]]:
        for r, g_ in c.groupby(c.route.fillna("other")):
            rows.append(dict(object=name, route=r, n_cells=len(g_),
                             **{f"{k}_{q}": g_[k].quantile(q / 100) for k in ["total_counts", "n_genes", "pct_mito"]
                                for q in [5, 50, 95]}))
    qc = pd.DataFrame(rows)
    qc.to_csv(out / "newco_qc.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(qc.to_string(), flush=True)
    print("cells", M.shape[0], "specimens", len(keys), "specimen-states", len(keys_s), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
