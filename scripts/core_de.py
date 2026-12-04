"""Core robustness arm, paired pseudobulk DESeq2 refits (C1 pooled, C2 leave-one-person-out,
C3 HP vs SSL, mito sensitivity).

Same model, filters and thresholds as scripts/paired_analysis.py (imported, not copied):
design ~donor + condition, specimens with >=30 cells, genes with >=10 counts in >=3 specimens,
hit = padj < 0.05 and |log2FC| > 1 (unshrunk Wald LFC), route-specific = hit in one route only
and route-difference z-test BH < 0.05.

Pooling DIS + VAL: the pairing unit is object|donor, so a person's polyp is only ever compared
with a normal from the same object. Every unit lies in one object, so the unit fixed effect
absorbs the object (cohort) offset completely; what the pooled fit adds is a shared dispersion
and a common polyp-vs-normal effect across 19 / 15 people. The one person present in both
objects (HTA11_866) has its normal only in VAL, so its DIS TVA stays out. Genes = DIS∩VAL ids.

Modes (OUT_DIR = derived/core):
  pooled  OUT N_CPUS          C1 pooled fits + GSEA, C3 SSL-only / HP-only serrated fits
  lopo    OUT N_CPUS SCOPE    C2: refit dropping each paired person (SCOPE = POOL or DIS)
  mito    OUT N_CPUS MITO_PB  DIS route fits on pseudobulk rebuilt without high-mito cells
Add --test to fit one route on 2 drops only (lopo) or skip GSEA (pooled).
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paired_analysis import (load, run_deseq, route_compare, sig, gsea, donor_consistency,  # noqa: E402
                             MIN_CELLS, PADJ, LFC)

warnings.filterwarnings("ignore")
PB = Path("/nfs-stor/yuqi.lei/HTA11/derived/pseudobulk")
GMT = Path("/nfs-stor/yuqi.lei/HTA11/data/genesets/MSigDB_Hallmark_2020.gmt")
ROUTES = ["conventional", "serrated"]


def load_specimen_level(objs):
    """Specimen table (unit = object|donor) and counts over the genes shared by all objs."""
    specs, counts, genes = [], [], None
    for o in objs:
        spec, g, _, cnt, _ = load(PB, o)
        spec = spec.copy()
        spec["object"] = o
        spec["person"] = spec.donor_id
        spec["unit"] = o + "|" + spec.donor_id
        specs.append(spec)
        counts.append(cnt)
        genes = g if genes is None else genes[genes.gene_id.isin(g.gene_id)]
    keep = genes.gene_id.to_numpy()
    counts = pd.concat([c[keep] for c in counts])
    return pd.concat(specs), genes, counts


def paired_units(spec, route, subtypes=None):
    pol = spec[(spec.route == route) & (spec.n_cells >= MIN_CELLS)]
    if subtypes is not None:
        pol = pol[pol.Polyp_Type.isin(subtypes)]
    nor = spec[(spec.route == "normal") & (spec.n_cells >= MIN_CELLS)]
    return sorted(set(pol.unit) & set(nor.unit))


def fit(spec, counts, route, n_cpus, subtypes=None, drop_person=None):
    units = paired_units(spec, route, subtypes)
    s = spec[spec.unit.isin(units) & (spec.n_cells >= MIN_CELLS)]
    pol_ok = s.route == route
    if subtypes is not None:
        pol_ok &= s.Polyp_Type.isin(subtypes)
    s = s[(s.route == "normal") | pol_ok]
    if drop_person is not None:
        s = s[s.person != drop_person]
    meta = pd.DataFrame({"donor": s.unit.values,
                         "condition": np.where(s.route == "normal", "normal", "polyp")}, index=s.index)
    res = run_deseq(counts.loc[s.index], meta, n_cpus)
    return res, meta, counts.loc[s.index]


def summary_row(tag, route, res, meta):
    s = sig(res)
    return dict(fit=tag, route=route, n_people=meta.donor.nunique(), n_specimens=len(meta),
                genes_tested=int(res.padj.notna().sum()),
                sig_up=int((res.loc[s].log2FoldChange > 0).sum()),
                sig_down=int((res.loc[s].log2FoldChange < 0).sum()))


def mode_pooled(out, n_cpus, test):
    out = out / "pooled"
    out.mkdir(parents=True, exist_ok=True)
    spec, genes, counts = load_specimen_level(["DIS", "VAL"])
    gname = genes.set_index("gene_id")["gene"]
    spec[["unit", "object", "route", "Polyp_Type", "tissue", "n_cells"]].to_csv(
        out / "pooled_specimens.tsv", sep="\t")
    fits = {"conventional": ("conventional", None), "serrated": ("serrated", None),
            "serrated-SSL": ("serrated", ["SSL"]), "serrated-HP": ("serrated", ["HP"]),
            "conventional-TA": ("conventional", ["TA"])}
    summary, res_all = [], {}
    for tag, (route, sub) in fits.items():
        res, meta, X = fit(spec, counts, route, n_cpus, sub)
        res = res.join(gname)
        res.to_csv(out / f"de_POOL_{tag}_all.tsv", sep="\t")
        meta.to_csv(out / f"meta_POOL_{tag}.tsv", sep="\t")
        res_all[tag] = res
        summary.append(summary_row(tag, route, res, meta))
        print(summary[-1], flush=True)
        if tag in ROUTES:
            donor_consistency(res, meta, X, sig(res)).to_csv(
                out / f"donor_consistency_POOL_{tag}.tsv", sep="\t")
        if not test and tag in ROUTES + ["serrated-SSL", "serrated-HP"]:
            gsea(res, genes, GMT, out / f"gsea_POOL_{tag}.tsv")
    pd.DataFrame(summary).to_csv(out / "de_summary_POOL.tsv", sep="\t", index=False)
    route_compare(res_all["conventional"], res_all["serrated"], genes).to_csv(
        out / "route_compare_POOL_all.tsv", sep="\t")
    for sub in ["SSL", "HP"]:
        route_compare(res_all["conventional"], res_all[f"serrated-{sub}"], genes).to_csv(
            out / f"route_compare_POOL_conv_vs_{sub}.tsv", sep="\t")


def mode_lopo(out, n_cpus, scope, test):
    out = out / "lopo"
    out.mkdir(parents=True, exist_ok=True)
    objs = ["DIS", "VAL"] if scope == "POOL" else [scope]
    spec, genes, counts = load_specimen_level(objs)
    routes = ROUTES[:1] if test else ROUTES
    log = []
    for route in routes:
        units = paired_units(spec, route)
        people = sorted(spec[spec.unit.isin(units)].person.unique())
        if test:
            people = people[:2]
        cols = {"log2FoldChange": {}, "lfcSE": {}, "padj": {}}
        for p in [None] + people:
            res, meta, _ = fit(spec, counts, route, n_cpus, drop_person=p)
            key = "FULL" if p is None else p
            for c in cols:
                cols[c][key] = res[c]
            log.append(dict(scope=scope, route=route, dropped=key, n_people=meta.donor.nunique(),
                            n_specimens=len(meta), n_sig=len(sig(res))))
            print(log[-1], flush=True)
        tag = "_test" if test else ""
        for c, d in cols.items():
            pd.DataFrame(d).to_csv(out / f"lopo_{scope}_{route}_{c}{tag}.tsv.gz", sep="\t")
    pd.DataFrame(log).to_csv(out / f"lopo_{scope}_fits{'_test' if test else ''}.tsv", sep="\t", index=False)
    genes.to_csv(out / f"lopo_{scope}_genes.tsv", sep="\t", index=False)


def mode_mito(out, n_cpus, mito_pb):
    """mito_pb holds DIS_pb_specimen.npz / _rows.tsv / _specimens.tsv rebuilt after the cell cut."""
    import scipy.sparse as sp
    out = out / "mito"
    out.mkdir(parents=True, exist_ok=True)
    mito_pb = Path(mito_pb)
    spec, genes, _ = load_specimen_level(["DIS"])
    rows = pd.read_csv(mito_pb / "DIS_pb_specimen_rows.tsv", sep="\t")["specimen"]
    counts = pd.DataFrame(sp.load_npz(mito_pb / "DIS_pb_specimen.npz").toarray(), index=rows,
                          columns=genes.gene_id)
    ncell = pd.read_csv(mito_pb / "DIS_specimen_ncells.tsv", sep="\t", index_col=0)["n_cells_kept"]
    spec["n_cells"] = ncell.reindex(spec.index).fillna(0).astype(int)
    res_all, summary = {}, []
    for route in ROUTES:
        res, meta, _ = fit(spec, counts.reindex(spec.index).fillna(0), route, n_cpus)
        res = res.join(genes.set_index("gene_id")["gene"])
        res.to_csv(out / f"de_DISmito_{route}_all.tsv", sep="\t")
        res_all[route] = res
        summary.append(summary_row("DIS_mito50", route, res, meta))
        print(summary[-1], flush=True)
    pd.DataFrame(summary).to_csv(out / "de_summary_DISmito.tsv", sep="\t", index=False)
    route_compare(res_all["conventional"], res_all["serrated"], genes).to_csv(
        out / "route_compare_DISmito_all.tsv", sep="\t")


if __name__ == "__main__":
    test = "--test" in sys.argv
    a = [x for x in sys.argv[1:] if x != "--test"]
    mode, out, n = a[0], Path(a[1]), int(a[2])
    out.mkdir(parents=True, exist_ok=True)
    if mode == "pooled":
        mode_pooled(out, n, test)
    elif mode == "lopo":
        mode_lopo(out, n, a[3], test)
    elif mode == "mito":
        mode_mito(out, n, a[3])
    else:
        raise SystemExit(f"unknown mode {mode}")
