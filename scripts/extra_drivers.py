"""Extra F1: do the polyps' driver mutations line up with the route and the single-cell picture?

Inputs (all small; runs in about a minute on the login node):
  WES_DIR     OSF hftq2 WES folder: master_depth15_maftools.maf, master_depth15_clinicalData.txt
  DERIVED     /nfs-stor/$USER/HTA11/derived (pseudobulk/, core/pooled/, map/)
  GMT         MSigDB_Hallmark_2020.gmt (for Hallmark Wnt-beta Catenin Signaling)
  OUT_DIR     derived/extra_f1

Outputs (OUT_DIR):
  f1_inventory.tsv        every WES sample: type, person, in scRNA? paired? Visium?
  f1_calls_qc.tsv         per sample: n calls, depth, VAF quantiles, burden (VAF >= 0.05, >= 4 alt reads)
  f1_drivers_all.tsv      every driver call (definition below) in every WES sample
  f1_polyp_drivers.tsv    WES polyps x driver genes (one row per polyp sample)
  f1_route_fisher.tsv     person-level mutation x route counts and Fisher tests (polyps)
  f1_carcinoma_check.tsv  person-level BRAF V600E / KRAS hotspot / APC truncation x MSI/MSS (sanity)
  f1_scrna_people.tsv     every paired scRNA person: new-cell shares, gene-set deltas (+ genotype if WES)
  f1_visium.tsv           the 7 Visium polyps: drivers, route call, purity
  f1_purity.tsv           driver VAF x 2 vs scRNA new-cell share and Visium purity

Driver definition (fixed before looking at the scRNA side):
  truncating (Nonsense, Frame_Shift_Del/Ins, Splice_Site) in APC, RNF43, ZNRF3, SMAD4, FBXW7, TP53, AMER1;
  hotspot missense: BRAF V600; KRAS/NRAS G12, G13, Q61, K117, A146; CTNNB1 codons 32-45 (exon 3);
  PIK3CA E542, E545, Q546, H1047; FBXW7 R465, R479, R505; TP53 R175, G245, R248, R249, R273, R282.
  A call counts if >= 4 alt reads and VAF >= 0.05; weaker calls are kept as "sub-threshold".

Usage: python extra_drivers.py WES_DIR DERIVED GMT OUT_DIR
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact

TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
TRUNC_GENES = ["APC", "RNF43", "ZNRF3", "SMAD4", "FBXW7", "TP53", "AMER1"]
HOTSPOTS = {"BRAF": {600}, "KRAS": {12, 13, 61, 117, 146}, "NRAS": {12, 13, 61, 117, 146},
            "CTNNB1": set(range(32, 46)), "PIK3CA": {542, 545, 546, 1047},
            "FBXW7": {465, 479, 505}, "TP53": {175, 245, 248, 249, 273, 282}}
GENES = ["APC", "CTNNB1", "RNF43", "ZNRF3", "AMER1", "KRAS", "NRAS", "BRAF", "PIK3CA", "TP53", "SMAD4", "FBXW7"]
WNT_GENES = {"APC", "CTNNB1", "RNF43", "ZNRF3", "AMER1"}
MIN_ALT, MIN_VAF = 4, 0.05


def strip(donor):
    """HTA11_07862 -> HTA11_7862 (WES/Visium IDs are zero-padded, scRNA IDs are not)."""
    m = re.match(r"(HTA11)_0*(\d+)", donor)
    return f"{m.group(1)}_{m.group(2)}" if m else donor


def codons(r):
    """Codon numbers over every RefSeq transcript in AAChange.refGene (the MAF's aaChange column uses
    the first-listed transcript, which for TP53 is a short isoform: R273C shows up as p.R141C)."""
    out = {int(x) for x in re.findall(r"p\.[A-Z*](\d+)", str(r["AAChange.refGene"]))}
    m = re.match(r"p\.[A-Z*](\d+)", str(r.aaChange))
    return out | ({int(m.group(1))} if m else set())


def driver_kind(r):
    g, vc = r.Hugo_Symbol, r.Variant_Classification
    if g in TRUNC_GENES and vc in TRUNC:
        return "truncating"
    if g in HOTSPOTS and vc == "Missense_Mutation" and codons(r) & HOTSPOTS[g]:
        return "hotspot"
    return None


def load_maf(wes):
    m = pd.read_csv(wes / "master_depth15_maftools.maf", sep="\t", low_memory=False)
    m = m[m.Tumor_Sample_Barcode != "Tumor_Sample_Barcode"].copy()
    for c in ["t_depth", "t_ref_count", "t_alt_count"]:
        m[c] = pd.to_numeric(m[c], errors="coerce")
    m["vaf"] = m.t_alt_count / m.t_depth
    m["matched_normal"] = m.INFO.astype(str).str.contains("NALOD")
    return m


def load_clin(wes):
    c = pd.read_csv(wes / "master_depth15_clinicalData.txt", sep="\t", dtype=str)
    c["kind"] = np.where(c.Subtype.isin(["TA/TVA", "SSL/HP"]), "polyp", "carcinoma")
    c["route"] = c.Subtype.map({"TA/TVA": "conventional", "SSL/HP": "serrated"})
    c["person"] = c.Patient_ID_Bulk.where(c.Patient_ID_Bulk.notna() & (c.Patient_ID_Bulk != ""), c.Patient_ID)
    c["person"] = c.person.map(strip)
    c["level"] = np.where(c.Tumor_ID == "B", "bulk", "ROI")
    return c.set_index("Tumor_Sample_Barcode")


def scrna_specimens(pb):
    s = pd.concat([pd.read_csv(pb / f"{o}_specimens.tsv", sep="\t").assign(object=o) for o in ["DIS", "VAL"]])
    return s


def visium_captures(derived):
    rc = pd.read_csv(derived / "map" / "map_route_calls.tsv", sep="\t")
    rc["person"] = rc.capture.str.extract(r"(HTA11_\d+)")[0].map(strip)
    rc["wes_sample"] = rc.capture.map({
        "7319_2_HTA11_08622_A": "MAP.08622_polyp_1", "7319_3_HTA11_08622_B": "MAP.08622_polyp_2",
        "7319_4_HTA11_01938": "MAP.01938_polyp", "8270_1_HTA11_07862": "MAP.07862_polyp",
        "8270_2_HTA11_10711": "MAP.10711_polyp", "8270_3_HTA11_07663": "MAP.07663_polyp",
        "8270_5_HTA11_06134": "MAP.06134_polyp"})
    spots = pd.read_csv(derived / "map" / "map_spots.tsv.gz", sep="\t", low_memory=False)
    ad = spots[spots.annotation == "adenoma"]
    pur = ad.groupby("capture").agg(purity_own=("new_same", "mean"), purity_other=("new_other", "mean"),
                                   n_adenoma_spots=("new_same", "size"))
    return rc.join(pur, on="capture")


def gene_set_scores(pb, derived, gmt):
    """Per specimen: mean per-gene z of log2(CPM+1) over the set, within object."""
    rcmp = pd.read_csv(derived / "core" / "pooled" / "route_compare_POOL_all.tsv", sep="\t")
    sets = {"conv_only": set(rcmp.gene_id[(rcmp.category == "conventional-specific") & (rcmp.log2FoldChange_conv > 0)]),
            "serr_only": set(rcmp.gene_id[(rcmp.category == "serrated-specific") & (rcmp.log2FoldChange_serr > 0)])}
    wnt = None
    for line in open(gmt):
        f = line.rstrip("\n").split("\t")
        if f[0] == "Wnt-beta Catenin Signaling":
            wnt = {g for g in f[2:] if g}
    out = []
    for o in ["DIS", "VAL"]:
        z = np.load(pb / f"{o}_pb_specimen.npz")
        X = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).toarray()
        rows = pd.read_csv(pb / f"{o}_pb_specimen_rows.tsv", sep="\t").specimen.tolist()
        genes = pd.read_csv(pb / f"{o}_genes.tsv", sep="\t")
        lc = np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1)
        keep = (X > 0).mean(0) >= 0.5
        zz = (lc - lc.mean(0)) / (lc.std(0) + 1e-9)
        df = pd.DataFrame(index=rows)
        for name, ids in [("conv_only", sets["conv_only"]), ("serr_only", sets["serr_only"])]:
            mask = genes.gene_id.isin(ids).values & keep
            df[name] = zz[:, mask].mean(1)
            df[name + "_n_genes"] = int(mask.sum())
        mask = genes.gene.isin(wnt).values & keep
        df["wnt"] = zz[:, mask].mean(1)
        df["wnt_n_genes"] = int(mask.sum())
        out.append(df)
    return pd.concat(out), {k: len(v) for k, v in sets.items()} | {"wnt": len(wnt)}


def main(wes, derived, gmt, out):
    wes, derived, out = Path(wes), Path(derived), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pb = derived / "pseudobulk"
    maf, clin = load_maf(wes), load_clin(wes)
    spec = scrna_specimens(pb)
    comp = pd.concat([pd.read_csv(pb / f"{o}_composition.tsv", sep="\t", index_col=0) for o in ["DIS", "VAL"]]).fillna(0)
    frac = comp.div(comp.sum(1), axis=0)
    vis = visium_captures(derived)

    # ---- 1. inventory
    people_sc = spec.groupby("donor_id").agg(objects=("object", lambda x: ",".join(sorted(set(x)))),
                                             routes=("route", lambda x: ",".join(sorted(set(x)))))
    people_sc["paired"] = people_sc.routes.str.contains("normal") & (people_sc.routes != "normal")
    inv = clin[["Subtype", "kind", "route", "person", "level"]].copy()
    inv["n_calls"] = maf.Tumor_Sample_Barcode.value_counts().reindex(inv.index).fillna(0).astype(int)
    inv["in_scRNA"] = inv.person.isin(people_sc.index)
    inv["scRNA_object"] = inv.person.map(people_sc.objects)
    inv["scRNA_specimen_routes"] = inv.person.map(people_sc.routes)
    inv["scRNA_paired"] = inv.person.map(people_sc.paired).fillna(False).astype(bool)
    inv["visium_capture"] = inv.index.map(vis.set_index("wes_sample").capture)
    inv.to_csv(out / "f1_inventory.tsv", sep="\t")
    print("WES samples:", len(inv), inv.kind.value_counts().to_dict(),
          "| people:", inv.groupby("kind").person.nunique().to_dict())
    print("WES polyp samples:\n", inv[inv.kind == "polyp"].to_string())
    print("scRNA people:", len(people_sc), "paired:", int(people_sc.paired.sum()),
          "| WES polyp people in scRNA:", inv[(inv.kind == "polyp") & inv.in_scRNA].person.nunique(),
          "paired:", inv[(inv.kind == "polyp") & inv.scRNA_paired].person.nunique())

    # ---- 2. call QC + drivers
    q = maf.groupby("Tumor_Sample_Barcode").agg(
        n_calls=("vaf", "size"), matched_normal=("matched_normal", "mean"),
        filter_pass=("FILTER", lambda x: (x == "PASS").mean()),
        depth_median=("t_depth", "median"), vaf_median=("vaf", "median"),
        vaf_q90=("vaf", lambda x: x.quantile(0.9)), vaf_max=("vaf", "max"))
    nonsil = maf[~maf.Variant_Classification.isin(["Silent", "RNA", "Unknown"])]
    good = nonsil[(nonsil.t_alt_count >= MIN_ALT) & (nonsil.vaf >= MIN_VAF)]
    q["burden_nonsilent"] = nonsil.Tumor_Sample_Barcode.value_counts().reindex(q.index).fillna(0).astype(int)
    q["burden_vaf05"] = good.Tumor_Sample_Barcode.value_counts().reindex(q.index).fillna(0).astype(int)
    q["frac_vaf_below_0.05"] = maf.assign(lo=maf.vaf < 0.05).groupby("Tumor_Sample_Barcode").lo.mean()
    q = q.join(clin[["Subtype", "kind", "person", "level"]])
    q.to_csv(out / "f1_calls_qc.tsv", sep="\t")

    maf["driver"] = maf.apply(driver_kind, axis=1)
    drv = maf[maf.driver.notna()].copy()
    drv["passes"] = (drv.t_alt_count >= MIN_ALT) & (drv.vaf >= MIN_VAF)
    drv = drv.join(clin[["Subtype", "kind", "person", "level"]], on="Tumor_Sample_Barcode")
    keep_cols = ["Tumor_Sample_Barcode", "Subtype", "kind", "person", "level", "Hugo_Symbol",
                 "Variant_Classification", "aaChange", "driver", "t_depth", "t_alt_count", "vaf", "passes", "cosmic70"]
    drv[keep_cols].sort_values(["kind", "Tumor_Sample_Barcode", "Hugo_Symbol"]).to_csv(out / "f1_drivers_all.tsv", sep="\t", index=False)

    # ---- 3. polyps: mutation x route
    pol = clin[clin.kind == "polyp"]
    dp = drv[drv.Tumor_Sample_Barcode.isin(pol.index)]
    rows = []
    for s, r in pol.iterrows():
        d = dp[dp.Tumor_Sample_Barcode == s]
        row = dict(sample=s, person=r.person, route=r.route, level=r.level, Subtype=r.Subtype)
        for g in GENES:
            dg = d[d.Hugo_Symbol == g]
            pas = dg[dg.passes]
            row[g] = "; ".join(f"{a} ({v:.2f})" for a, v in zip(pas.aaChange, pas.vaf)) if len(pas) else ""
            sub = dg[~dg.passes]
            if len(sub):
                row[g + "_subthreshold"] = "; ".join(f"{a} ({v:.3f}, {int(k)} reads)" for a, v, k in zip(sub.aaChange, sub.vaf, sub.t_alt_count))
        pas = d[d.passes]
        row["wnt_hit"] = bool(pas.Hugo_Symbol.isin(WNT_GENES).any())
        row["braf_v600e"] = bool(((pas.Hugo_Symbol == "BRAF") & pas.aaChange.str.contains("V600")).any())
        row["kras_hotspot"] = bool((pas.Hugo_Symbol == "KRAS").any())
        row["any_driver"] = len(pas) > 0
        row["driver_vaf_max"] = pas.vaf.max() if len(pas) else np.nan
        row["n_calls"] = int(q.loc[s, "n_calls"]); row["burden_vaf05"] = int(q.loc[s, "burden_vaf05"])
        row["depth_median"] = q.loc[s, "depth_median"]; row["vaf_median"] = q.loc[s, "vaf_median"]
        rows.append(row)
    pdv = pd.DataFrame(rows)
    pdv.to_csv(out / "f1_polyp_drivers.tsv", sep="\t", index=False)
    print("\nPolyp drivers:\n", pdv[["sample", "route", "level"] + GENES[:8] + ["driver_vaf_max", "burden_vaf05", "depth_median"]].to_string())

    # person-level (any sample of the person; bulk and ROIs pooled)
    per = pdv.groupby("person").agg(route=("route", "first"), wnt_hit=("wnt_hit", "any"),
                                    braf_v600e=("braf_v600e", "any"), kras_hotspot=("kras_hotspot", "any"),
                                    any_driver=("any_driver", "any"))
    fis = []
    for feat in ["wnt_hit", "braf_v600e", "kras_hotspot", "any_driver"]:
        a = int(per[(per.route == "conventional")][feat].sum()); b = int((per.route == "conventional").sum()) - a
        c = int(per[(per.route == "serrated")][feat].sum()); d_ = int((per.route == "serrated").sum()) - c
        odds, p = fisher_exact([[a, b], [c, d_]])
        fis.append(dict(feature=feat, conventional_yes=a, conventional_n=a + b, serrated_yes=c, serrated_n=c + d_,
                        fisher_p_two_sided=p))
    fis = pd.DataFrame(fis)
    fis.to_csv(out / "f1_route_fisher.tsv", sep="\t", index=False)
    per.to_csv(out / "f1_polyp_people.tsv", sep="\t")
    print("\nPerson-level polyps:\n", per.to_string(), "\n", fis.to_string())

    # carcinoma sanity: MSI vs MSS by person
    car = clin[clin.kind == "carcinoma"]
    dc = drv[drv.Tumor_Sample_Barcode.isin(car.index) & drv.passes]
    cp = car.groupby("person").Subtype.first().to_frame("msi_status")
    cp["n_samples"] = car.groupby("person").size()
    cp["braf_v600e"] = cp.index.isin(dc.person[(dc.Hugo_Symbol == "BRAF") & dc.aaChange.str.contains("V600")])
    cp["kras_hotspot"] = cp.index.isin(dc.person[dc.Hugo_Symbol == "KRAS"])
    cp["apc_trunc"] = cp.index.isin(dc.person[(dc.Hugo_Symbol == "APC") & (dc.driver == "truncating")])
    cp["burden_median"] = car.index.to_series().map(q.burden_vaf05).groupby(car.person).median()
    carf = []
    for feat in ["braf_v600e", "kras_hotspot", "apc_trunc"]:
        a = int(cp[cp.msi_status == "MSI"][feat].sum()); na = int((cp.msi_status == "MSI").sum())
        c = int(cp[cp.msi_status == "MSS"][feat].sum()); nc = int((cp.msi_status == "MSS").sum())
        carf.append(dict(feature=feat, MSI_yes=a, MSI_n=na, MSS_yes=c, MSS_n=nc,
                         fisher_p_two_sided=fisher_exact([[a, na - a], [c, nc - c]])[1]))
    carf = pd.DataFrame(carf)
    cp.to_csv(out / "f1_carcinoma_people.tsv", sep="\t")
    carf.to_csv(out / "f1_carcinoma_check.tsv", sep="\t", index=False)
    print("\nCarcinoma people:\n", cp.to_string(), "\n", carf.to_string())

    # ---- 4. scRNA side: every paired person, genotype where available
    sc, set_sizes = gene_set_scores(pb, derived, gmt)
    print("\nGene sets (genes defined / used per object):", set_sizes,
          sc.filter(like="_n_genes").drop_duplicates().to_dict("records"))
    s2 = spec.set_index("HTAN Specimen ID").join(sc).join(frac[["ASC", "SSC"]])
    geno = pdv[pdv.person.str.startswith("HTA11")].groupby("person").agg(
        wes_samples=("sample", ",".join), wnt_hit=("wnt_hit", "any"), braf_v600e=("braf_v600e", "any"),
        kras_hotspot=("kras_hotspot", "any"), any_driver=("any_driver", "any"), driver_vaf_max=("driver_vaf_max", "max"),
        burden_vaf05=("burden_vaf05", "max"),
        drivers=("sample", lambda x: " | ".join(sorted({f"{g} {v}" for s in x for g in GENES
                                                          for v in [pdv.set_index('sample').loc[s, g]] if v}))))
    prow = []
    for (donor, route), g in s2[s2.route.isin(["conventional", "serrated"])].groupby(["donor_id", "route"]):
        n = s2[(s2.donor_id == donor) & (s2.route == "normal")]
        r = dict(person=donor, route=route, object=g.object.iloc[0], polyp_types=",".join(sorted(set(g.Polyp_Type))),
                 n_polyp_specimens=len(g), n_normal_specimens=len(n), polyp_cells=int(g.n_cells.sum()),
                 ASC_polyp=100 * g.ASC.mean(), SSC_polyp=100 * g.SSC.mean())
        if len(n):
            r.update(ASC_normal=100 * n.ASC.mean(), SSC_normal=100 * n.SSC.mean())
            for k in ["conv_only", "serr_only", "wnt"]:
                r[f"d_{k}"] = g[k].mean() - n[k].mean()
        prow.append(r)
    pp = pd.DataFrame(prow)
    pp.index = pp.person + "|" + pp.route  # HTA11_6801 carries both routes
    pp["route_cell_polyp"] = np.where(pp.route == "conventional", pp.ASC_polyp, pp.SSC_polyp)
    pp["route_cell_gain"] = np.where(pp.route == "conventional", pp.ASC_polyp - pp.ASC_normal, pp.SSC_polyp - pp.SSC_normal)
    pp["expr_route_call"] = np.where(pp.d_conv_only - pp.d_serr_only > 0, "conventional", "serrated")
    pp.loc[pp.d_conv_only.isna(), "expr_route_call"] = ""
    pp = pp.join(geno, on="person", how="left")
    pp["has_wes"] = pp.wes_samples.notna()
    pp.to_csv(out / "f1_scrna_people.tsv", sep="\t")
    cols = ["route", "object", "polyp_types", "n_normal_specimens", "ASC_polyp", "SSC_polyp", "route_cell_gain",
            "d_conv_only", "d_serr_only", "d_wnt", "expr_route_call", "drivers", "burden_vaf05"]
    print("\nscRNA people with WES:\n", pp[pp.has_wes][cols].round(2).to_string())
    for route in ["conventional", "serrated"]:
        a = pp[(pp.route == route) & pp.d_conv_only.notna()]
        print(f"{route}: paired people {len(a)}; expression call agrees with route in "
              f"{int((a.expr_route_call == route).sum())}; median d_conv {a.d_conv_only.median():.2f}, "
              f"d_serr {a.d_serr_only.median():.2f}, d_wnt {a.d_wnt.median():.2f}, route-cell gain {a.route_cell_gain.median():.1f}")
    disc = pp[(pp.expr_route_call != "") & (pp.expr_route_call != pp.route)]
    print("Expression disagrees with pathology route:\n",
          disc[["route", "polyp_types", "d_conv_only", "d_serr_only", "has_wes"]].round(2).to_string())

    # ---- Visium polyps
    v = vis.set_index("wes_sample").join(pdv.set_index("sample")[["wnt_hit", "braf_v600e", "kras_hotspot", "any_driver",
                                                                      "driver_vaf_max", "burden_vaf05", "depth_median"] + GENES])
    v["drivers"] = v[GENES].apply(lambda r: "; ".join(f"{g} {x}" for g, x in r.items() if x), axis=1)
    v["driver_tumour_fraction"] = (2 * v.driver_vaf_max).clip(upper=1)
    vcols = ["capture", "person", "truth", "marker", "marker_share", "destvi_same_all", "purity_own", "purity_other",
             "n_adenoma_spots", "drivers", "driver_vaf_max", "driver_tumour_fraction", "burden_vaf05", "depth_median"]
    v[vcols].to_csv(out / "f1_visium.tsv", sep="\t")
    print("\nVisium polyps:\n", v[vcols].round(3).to_string())

    # ---- 5. purity proxy
    pr = v[["capture", "person", "truth", "driver_vaf_max", "driver_tumour_fraction", "purity_own", "marker_share"]].copy()
    key = pr.person + "|" + pr.truth
    pr["scRNA_route_cell_polyp_pct"] = key.map(pp.route_cell_polyp)
    pr["scRNA_new_cell_polyp_pct"] = key.map(pp.ASC_polyp + pp.SSC_polyp)
    pr.to_csv(out / "f1_purity.tsv", sep="\t")
    print("\nPurity proxy:\n", pr.round(3).to_string())
    # person level (HTA11_8622 has two WES polyps but one scRNA value): max driver VAF per person
    per_p = pr.groupby("person").agg(driver_vaf_max=("driver_vaf_max", "max"), purity_own=("purity_own", "mean"),
                                     marker_share=("marker_share", "mean"),
                                     scRNA_route_cell_polyp_pct=("scRNA_route_cell_polyp_pct", "first"))
    per_p.to_csv(out / "f1_purity_people.tsv", sep="\t")
    ok = per_p.dropna(subset=["driver_vaf_max"])
    from itertools import permutations
    from scipy.stats import spearmanr
    for c in ["scRNA_route_cell_polyp_pct", "purity_own", "marker_share"]:
        o2 = ok.dropna(subset=[c])
        rho = spearmanr(o2.driver_vaf_max, o2[c])[0]
        null = [spearmanr(o2.driver_vaf_max.values, np.array(pm))[0] for pm in permutations(o2[c].values)]
        p_exact = np.mean([abs(x) >= abs(rho) - 1e-12 for x in null])
        print(f"Spearman (person level) driver VAF vs {c}: rho={rho:.2f}, exact two-sided p={p_exact:.3f}, n={len(o2)} people")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
