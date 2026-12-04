"""Do polyp DE genes reach the HVG cut when genes are picked on all cells (healthy + polyp, no labels)?

Usage: python hvg_check_all.py DATA_DIR CELLS_DIR PAIRED_DIR OUT_TSV [--obj DIS] [--max-cells 60000]
Compares two label-free selections (seurat on log counts, analytic Pearson
residuals) against the healthy-only seurat pick used by polyp_recon.py `hvg`.
"""
import argparse
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from next_common import load_object, lognorm, SEED

p = argparse.ArgumentParser()
p.add_argument("data_dir"); p.add_argument("cells_dir"); p.add_argument("paired_dir"); p.add_argument("out")
p.add_argument("--obj", default="DIS"); p.add_argument("--max-cells", type=int, default=60000)
a = p.parse_args()

X, obs, names = load_object(a.data_dir, a.cells_dir, a.obj)
names = ad.utils.make_index_unique(pd.Index(names).astype(str))
keep = ~names.str.startswith(("MT-", "RPL", "RPS"))
rng = np.random.default_rng(SEED)
print("cells", X.shape[0], "| genes total", X.shape[1], "| after MT/RP removal", int(keep.sum()))
print(obs.route.value_counts().to_string())


def ranks(Xs, flavor):
    """Rank of every gene (0 = most variable) under one HVG flavour; genes never seen get the last rank."""
    sub = rng.choice(Xs.shape[0], min(a.max_cells, Xs.shape[0]), replace=False)
    Xc = Xs[sub][:, np.where(keep)[0]]
    seen = np.asarray((Xc > 0).sum(0)).ravel() > 0
    d = ad.AnnData(Xc[:, seen].astype(np.float32)); d.var_names = names[keep][seen]
    if flavor == "pearson":
        sc.experimental.pp.highly_variable_genes(d, flavor="pearson_residuals", n_top_genes=2000, chunksize=500)
        score = d.var["residual_variances"]
    elif flavor == "seurat_v3":
        sc.pp.highly_variable_genes(d, flavor="seurat_v3", n_top_genes=2000)
        score = d.var["variances_norm"]
    else:
        d.X = lognorm(d.X)
        sc.pp.highly_variable_genes(d, flavor="seurat", n_top_genes=2000)
        score = d.var["dispersions_norm"]
    r = pd.Series(len(names), index=names[keep], dtype=float)
    r[d.var_names] = score.fillna(-np.inf).rank(ascending=False, method="first").to_numpy() - 1
    return r


healthy = np.where(obs.route.to_numpy() == "normal")[0]
sets = {"healthy_seurat": ranks(X[healthy], "seurat")}
for fl in ["seurat", "pearson"]:  # seurat_v3 needs scikit-misc, not in the env
    sets[f"all_{fl}"] = ranks(X, fl)

frac_h = pd.Series(np.asarray((X[healthy] > 0).mean(0)).ravel(), index=names)
rows = []
for route in ["conventional", "serrated"]:
    de = pd.read_csv(f"{a.paired_dir}/de_{a.obj}_{route}_all.tsv", sep="\t", index_col="gene")
    sig = de[(de.padj < 0.05) & (de.log2FoldChange.abs() > 1)]
    for lab, genes in [("up", sig.index[sig.log2FoldChange > 0]), ("down", sig.index[sig.log2FoldChange < 0])]:
        genes = [g for g in genes if g in sets["all_seurat"].index]
        silent = [g for g in genes if frac_h.get(g, 0) < 0.01]
        for name, r in sets.items():
            rg = r.reindex(genes)
            rows.append(dict(route=route, direction=lab, n_genes=len(genes), selection=name,
                             in_top2000=(rg < 2000).mean(), in_top5000=(rg < 5000).mean(),
                             median_rank=rg.median(),
                             silent_in_healthy_n=len(silent),
                             silent_in_top2000=(r.reindex(silent) < 2000).mean() if silent else np.nan))
out = pd.DataFrame(rows)
out.to_csv(a.out, sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 200)
print(out.to_string(index=False, float_format=lambda v: f"{v:.2f}"))

genes = ["LGR5", "ASCL2", "APCDD1", "NKD1", "MMP7", "AXIN2", "TFF1", "TFF2", "MUC5AC", "ANXA1", "REG4",
         "CLDN2", "S100P", "AQP8", "CA1", "OLFM4"]
tab = pd.DataFrame({k: v.reindex(genes) for k, v in sets.items()})
tab["healthy_detect_frac"] = frac_h.reindex(genes)
print(tab.to_string(float_format=lambda v: f"{v:.3f}" if v < 1 else f"{v:.0f}"))
