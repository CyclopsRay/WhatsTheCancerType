"""Extra G1: driver genotype against route, on more people than F1.

Plan (a): the 253 open Level-3 HTA11 exome VCFs on Synapse (MAP.*_polyp...vcf, 153 people).
Plan (b), the fallback if (a) cannot be downloaded without a credential: the 22 OSF carcinoma
people with driver calls (F1) linked to carcinoma expression from F2 (Visium per person, OSF
abnormal-epithelium scRNA per specimen) plus a Wnt-programme score computed here.

Modes
  access   anonymous-only probes of the Synapse VCF entities and of the CRDC mirrors.
           No account, no token, no personal data is sent; User-Agent is a generic string.
           Writes g1_synapse_vcf_inventory.tsv (one row per VCF: participant, histology, scRNA
           route, Synapse version / size / md5, anonymous permissions and ACL) and
           g1_access_attempts.tsv (one row per probe: route, URL, HTTP status, response excerpt).
           Network-bound, single core, about 5 minutes: fine on the login node.
  visium   (Slurm) Wnt / MAPK programme scores on every carcinoma Visium capture of the OSF
           ST_master set, per capture and per LCM ROI, carcinoma spots only.
           Writes g1_visium_programmes_capture.tsv, g1_visium_programmes_roi.tsv.
  analyze  person-level genotype (carcinoma) x expression; seconds, login node.
           Writes g1_carcinoma_genotype.tsv, g1_genotype_by_msi.tsv, g1_person_table.tsv,
           g1_tests.tsv, g1_abnormal_specimens.tsv, g1_roi_table.tsv, g1_overlap.tsv.

Usage
  python extra_drivers_expanded.py access  --manifest JSON --derived DERIVED --out OUT
  python extra_drivers_expanded.py visium  --data DATA --derived DERIVED --out OUT [--test]
  python extra_drivers_expanded.py analyze --data DATA --derived DERIVED --out OUT

Driver calls come from F1 (derived/extra_f1/f1_drivers_all.tsv, `passes` = >= 4 alt reads and
VAF >= 0.05, tumour vs matched-normal Mutect2 calls). Gene groups used here, fixed before
looking at expression:
  Wnt-on (conventional genotype): APC truncating or CTNNB1 exon-3 hotspot
  serrated genotype:              BRAF V600E or RNF43 truncating
  also reported: BRAF V600E alone, RNF43 alone, KRAS hotspot, any Wnt-regulator truncation
  (RNF43 / ZNRF3 / AMER1), TP53.
"""
import argparse
import itertools
import json
import os
import re
import ssl
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

UA = {"User-Agent": "generic-client"}
SYN = "https://repo-prod.prod.sagebase.org"
CRDC = "https://nci-crdc.datacommons.io"
PUBLIC, REGISTERED = "273949", "273948"   # Synapse PUBLIC group, AUTHENTICATED_USERS group
HIST_ROUTE = {"M82110": "conventional", "M82630": "conventional", "M82130": "serrated"}

WNT_TARGETS = ["AXIN2", "NKD1", "LGR5", "ASCL2", "APCDD1", "NOTUM", "SP5", "RNF43", "ZNRF3",
               "LEF1", "NKD2", "DKK1", "DKK4", "TCF7"]
# MAPK Pathway Activity Score genes (Wagle et al. 2018, npj Precis Oncol): BRAF / KRAS output.
MPAS = ["PHLDA1", "SPRY2", "SPRY4", "DUSP4", "DUSP6", "CCND1", "EPHA2", "EPHA4", "ETV4", "ETV5"]
SINGLE = ["AXIN2", "NKD1", "LGR5", "ASCL2", "RNF43", "ZNRF3", "NOTUM", "MLH1", "ANXA10", "TFF1",
          "MUC5AC", "CDX2", "DUSP6", "ETV5"]
NMF = ["CRC1_VUMCrefNMF30", "CRC2_VUMCrefNMF30", "SSC_VUMCrefNMF30", "STM_VUMCrefNMF30",
       "ABS_VUMCrefNMF30", "GOB_VUMCrefNMF30"]


# ================================================================ access
def ssl_ctx():
    # The hta11 venv's OpenSSL looks for its CA bundle under the old /l/users prefix and fails
    # every HTTPS verification; point it at the system bundle instead.
    for f in ("/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt"):
        if os.path.exists(f):
            return ssl.create_default_context(cafile=f)
    return ssl.create_default_context()


CTX = None


def get(url, method="GET", body=None, timeout=40):
    """Anonymous request. Returns (status, text). Never sends credentials or personal data."""
    data = json.dumps(body).encode() if body is not None else None
    h = dict(UA)
    if data is not None:
        h["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, method=method, headers=h)
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            return r.status, r.read(4000).decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(2000).decode("utf-8", "replace")
    except Exception as e:  # timeouts, DNS, TLS
        return 0, f"{type(e).__name__}: {e}"


def access(args):
    global CTX
    CTX = ssl_ctx()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    d = json.load(open(args.manifest))
    files = [f for f in d["files"] if f.get("atlasid") == "HTA11" and f.get("Component") == "BulkDNALevel3"]
    bios = d["biospecimenByBiospecimenID"]
    del d
    pb = pd.concat([pd.read_csv(Path(args.derived) / f"pseudobulk/{o}_specimens.tsv", sep="\t")
                    for o in ("DIS", "VAL")])
    sc_route = (pb[pb.route.isin(["conventional", "serrated", "crc"])].groupby("donor_id").route
                .agg(lambda x: "/".join(sorted(set(x)))))
    rows = []
    for f in files:
        b = f["biospecimenIds"][0]
        bb = bios.get(b, {})
        part = f["diagnosisIds"][0]
        rows.append(dict(synapseId=f["synapseId"], filename=f["Filename"].split("/")[-1], participant=part,
                         biospecimen=b, morphology=bb.get("HistologicMorphologyCode"),
                         tissue_type=bb.get("TumorTissueType"),
                         histology_route=HIST_ROUTE.get(str(bb.get("HistologicMorphologyCode")), ""),
                         scrna_route=sc_route.get(part, ""), workflow=f.get("SomaticVariantsWorkflowType"),
                         n_primary_parents=len(f.get("primaryParents", [])), crdc_viewer=bool(f.get("viewers")),
                         release=f.get("releaseVersion"), download_source=f.get("downloadSource")))
    inv = pd.DataFrame(rows)
    print(f"{len(inv)} HTA11 Level-3 VCF records, {inv.participant.nunique()} participants", flush=True)

    log = []

    def probe(route, url, method="GET", body=None):
        s, t = get(url, method, body)
        log.append(dict(route=route, method=method, url=url, status=s, excerpt=t[:300].replace("\n", " ")))
        return s, t

    # 1. every entity: metadata, version, anonymous permissions, ACL (all anonymous READ endpoints)
    meta = []
    for i, sid in enumerate(inv.synapseId):
        r = dict(synapseId=sid)
        s, t = get(f"{SYN}/repo/v1/entity/{sid}/version")
        if s == 200:
            v = json.loads(t)["results"][0]
            r.update(version=v.get("versionNumber"), version_comment=v.get("versionComment") or "",
                     size_bytes=int(v.get("contentSize") or 0), md5=v.get("contentMd5"))
        s, t = get(f"{SYN}/repo/v1/entity/{sid}/permissions")
        if s == 200:
            p = json.loads(t)
            r.update(anon_canView=p.get("canView"), anon_canDownload=p.get("canDownload"),
                     isEntityOpenData=p.get("isEntityOpenData"),
                     isCertificationRequired=p.get("isCertificationRequired"))
        s, t = get(f"{SYN}/repo/v1/entity/{sid}/acl")
        if s == 200:
            m = {str(x["principalId"]): ",".join(sorted(x["accessType"])) for x in json.loads(t)["resourceAccess"]}
            r.update(acl_public=m.get(PUBLIC, ""), acl_registered_users=m.get(REGISTERED, ""))
        else:
            r.update(acl_public=f"HTTP{s}", acl_registered_users=f"HTTP{s}")
        meta.append(r)
        if i % 50 == 0:
            print(f"  entity {i + 1}/{len(inv)}", flush=True)
        time.sleep(0.1)
    inv = inv.merge(pd.DataFrame(meta), on="synapseId", how="left")
    inv.to_csv(out / "g1_synapse_vcf_inventory.tsv", sep="\t", index=False)

    # 2. download routes, on two example entities (one re-uploaded v2, one v1)
    ex = [inv.loc[inv.version == 2, "synapseId"].iloc[0]]
    if (inv.version == 1).any():
        ex.append(inv.loc[inv.version == 1, "synapseId"].iloc[0])
    for sid in ex:
        r = inv.set_index("synapseId").loc[sid]
        probe("synapse entity metadata", f"{SYN}/repo/v1/entity/{sid}")
        probe("synapse access requirements", f"{SYN}/repo/v1/entity/{sid}/accessRequirement")
        probe("synapse file download (latest)", f"{SYN}/repo/v1/entity/{sid}/file?redirect=false")
        probe("synapse file download (versioned)",
              f"{SYN}/repo/v1/entity/{sid}/version/{int(r.version)}/file?redirect=false")
        s, t = get(f"{SYN}/repo/v1/entity/{sid}")
        fh = json.loads(t).get("dataFileHandleId") if s == 200 else None
        probe("synapse fileHandle batch presign", f"{SYN}/file/v1/fileHandle/batch", "POST",
              {"requestedFiles": [{"fileHandleId": str(fh), "associateObjectId": sid,
                                   "associateObjectType": "FileEntity"}],
               "includePreSignedURLs": True, "includeFileHandles": False})
        parent = json.loads(t).get("parentId") if s == 200 else None
        if parent:
            probe("synapse parent folder", f"{SYN}/repo/v1/entity/{parent}")
        m = re.search(r"from (syn\d+)", str(r.version_comment))
        if m:
            probe("synapse source entity named in version comment", f"{SYN}/repo/v1/entity/{m.group(1)}")
        if isinstance(r.md5, str):
            probe("CRDC indexd lookup by md5", f"{CRDC}/index/index?hash=md5:{r.md5}")
    probe("CRDC indexd lookup by file name", f"{CRDC}/index/index?file_name={inv.filename.iloc[0]}&limit=5")
    probe("HTAN DCC S3 bucket listing (anonymous)", "https://htan-dcc-vanderbilt.s3.amazonaws.com/?list-type=2&max-keys=3")
    probe("HTAN DCC GCS bucket listing (anonymous)",
          "https://storage.googleapis.com/storage/v1/b/htan-dcc-vanderbilt/o?maxResults=3")
    probe("CDS phs002371 S3 bucket listing (anonymous)",
          "https://cds-243-phs002371.s3.amazonaws.com/?list-type=2&max-keys=3&prefix=v22.12.1.seq/htan-dcc-vanderbilt/")
    probe("CRDC fence anonymous signed URL (HTAN example DRS object)",
          f"{CRDC}/user/data/download/dg.4DFC/9c6f52d6-c9b2-11ed-b0f4-130f4a9208be")
    pd.DataFrame(log).to_csv(out / "g1_access_attempts.tsv", sep="\t", index=False)

    print("\nanonymous canDownload:", inv.anon_canDownload.value_counts(dropna=False).to_dict())
    print("isEntityOpenData:", inv.isEntityOpenData.value_counts(dropna=False).to_dict())
    print("registered-users ACL:", inv.acl_registered_users.value_counts(dropna=False).to_dict())
    print("version:", inv.version.value_counts(dropna=False).to_dict())
    print(f"total size {inv.size_bytes.sum() / 1e9:.2f} GB")
    for _, r in pd.DataFrame(log).iterrows():
        print(f"  [{r.status}] {r.route}: {r.excerpt[:120]}")
    if inv.anon_canDownload.eq(True).any():
        print("SOME ENTITIES ARE ANONYMOUSLY DOWNLOADABLE - extend this script with a download step")


# ================================================================ visium
def visium(args):
    import anndata as ad
    import scanpy as sc
    import scipy.sparse as sp
    data, out = Path(args.data), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    gmt = {}
    for line in open(data / "genesets/MSigDB_Hallmark_2020.gmt"):
        p = line.rstrip("\n").split("\t")
        gmt[p[0]] = [g for g in p[2:] if g]
    conv = set(pd.read_csv(Path(args.derived) / "extra_f2/gene_sets.tsv", sep="\t").set_index("set")
               .loc["conv_up", "genes"].split(","))
    sets = {"hallmark_wnt": gmt["Wnt-beta Catenin Signaling"], "wnt_targets": WNT_TARGETS,
            "wnt_targets_not_conv": [g for g in WNT_TARGETS if g not in conv], "mpas": MPAS,
            "hallmark_kras_up": gmt["KRAS Signaling Up"]}
    print({k: len(v) for k, v in sets.items()}, "| wnt targets also in conv_up:",
          sorted(set(WNT_TARGETS) & conv), flush=True)
    files = sorted((data / "osf_hftq2/ST_master").glob("*_master.h5ad"))
    if args.test:
        files = [f for f in files if f.name.startswith(("7003_3", "8899_1"))]
    caps, rois = [], []
    for f in files:
        a = ad.read_h5ad(f)
        o = a.obs
        ann = o.pathology_annotation.astype(str)
        if not ann.eq("carcinoma").any():
            continue
        cap = f.name.replace("_master.h5ad", "")
        m = re.search(r"(WD\d+|SG\d+|SR\d+)", cap)
        block = m.group(1) if m else ""
        b = ad.AnnData(X=sp.csr_matrix(a.X, dtype=np.float32))
        b.var_names = pd.Index(a.var_names).astype(str)
        b.var_names_make_unique()
        sc.pp.normalize_total(b, target_sum=1e4)
        sc.pp.log1p(b)
        # some captures carry no LCM_ROI column (no laser-capture ROI drawn on them)
        roi_col = o["LCM_ROI"].astype(str).to_numpy() if "LCM_ROI" in o else np.full(len(o), "nan")
        df = pd.DataFrame({"annotation": ann.to_numpy(), "roi": roi_col})
        for k, genes in sets.items():
            present = [g for g in genes if g in b.var_names]
            sc.tl.score_genes(b, present, score_name=k, random_state=0)
            df[k] = b.obs[k].to_numpy()
        for g in SINGLE:
            df[f"g_{g}"] = (np.asarray(b[:, g].X.todense()).ravel() if g in b.var_names else np.nan)
        for c in NMF:
            df[c] = o[c].to_numpy() if c in o else np.nan
        car = df[df.annotation.eq("carcinoma")]
        cols = list(sets) + [f"g_{g}" for g in SINGLE] + NMF
        r = dict(capture=cap, block=block, patient=str(o["Patient"].iloc[0]), tumor_type=str(o["Tumor Type"].iloc[0]),
                 n_carcinoma=len(car))
        r.update(car[cols].mean().to_dict())
        caps.append(r)
        for roi, g in car.groupby("roi"):
            if roi in ("nan", "None", ""):
                continue
            rr = dict(capture=cap, block=block, patient=r["patient"], roi=roi, wes_sample=roi if roi.startswith(block) else f"{block}_{roi}",
                      n_carcinoma=len(g))
            rr.update(g[cols].mean().to_dict())
            rois.append(rr)
        print(cap, r["patient"], r["tumor_type"], len(car), "wnt_targets", round(r["wnt_targets"], 3),
              "mpas", round(r["mpas"], 3), flush=True)
    sfx = "_test" if args.test else ""
    pd.DataFrame(caps).to_csv(out / f"g1_visium_programmes_capture{sfx}.tsv", sep="\t", index=False)
    pd.DataFrame(rois).to_csv(out / f"g1_visium_programmes_roi{sfx}.tsv", sep="\t", index=False)


# ================================================================ analyze
def auroc(pos, neg):
    """P(pos > neg) + 0.5 P(tie)."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    d = pos[:, None] - neg[None, :]
    return float(((d > 0) + 0.5 * (d == 0)).mean())


def exact_perm(y, g, strata=None, max_enum=200000, n_mc=200000, seed=0):
    """Two-sided permutation p for a difference in means between g==1 and g==0, with labels
    permuted within strata (exact enumeration when small). Statistic: sum over strata of
    n1*n0/n * (mean1 - mean0) (a van Elteren-like weighting). Returns (stat, p, n_perms)."""
    y, g = np.asarray(y, float), np.asarray(g, int)
    strata = np.zeros(len(y), int) if strata is None else pd.factorize(np.asarray(strata))[0]

    def stat(gg):
        s = 0.0
        for k in np.unique(strata):
            m = strata == k
            n1, n0 = gg[m].sum(), (1 - gg[m]).sum()
            if n1 and n0:
                s += n1 * n0 / (n1 + n0) * (y[m][gg[m] == 1].mean() - y[m][gg[m] == 0].mean())
        return s

    obs = stat(g)
    blocks = [np.where(strata == k)[0] for k in np.unique(strata)]
    sizes = [int(g[b].sum()) for b in blocks]
    from math import comb
    total = int(np.prod([comb(len(b), s) for b, s in zip(blocks, sizes)], dtype=float))
    vals = []
    if total <= max_enum:
        # exact: per-stratum contribution for every subset, then all sums over the cartesian product
        acc = np.zeros(1)
        for b, n1 in zip(blocks, sizes):
            n = len(b); n0 = n - n1
            if n1 == 0 or n0 == 0:
                continue
            idx = np.array(list(itertools.combinations(range(n), n1)))
            yb = y[b]
            s1 = yb[idx].sum(1)
            contrib = n1 * n0 / n * (s1 / n1 - (yb.sum() - s1) / n0)
            acc = np.add.outer(acc, contrib).ravel()
        vals = acc
    else:
        rng = np.random.default_rng(seed)
        for _ in range(n_mc):
            gg = np.zeros(len(y), int)
            for b in blocks:
                gg[rng.choice(b, int(g[b].sum()), replace=False)] = 1
            vals.append(stat(gg))
    vals = np.asarray(vals)
    p = float((np.abs(vals) >= abs(obs) - 1e-12).mean())
    return obs, p, len(vals)


def genotype(derived):
    f1 = Path(derived) / "extra_f1"
    calls = pd.read_csv(f1 / "f1_drivers_all.tsv", sep="\t")
    inv = pd.read_csv(f1 / "f1_inventory.tsv", sep="\t")
    car = inv[inv.kind.eq("carcinoma")]
    c = calls[calls.kind.eq("carcinoma") & calls.passes]
    people = car.groupby("person").agg(msi=("Subtype", "first"), n_samples=("Tumor_Sample_Barcode", "size"))

    def has(df, gene, kind=None, aa=None):
        m = df.Hugo_Symbol.eq(gene)
        if kind:
            m &= df.driver.eq(kind)
        if aa:
            m &= df.aaChange.eq(aa)
        return df[m].groupby("person").Tumor_Sample_Barcode.nunique()

    feats = {"APC_trunc": has(c, "APC", "truncating"), "CTNNB1_hot": has(c, "CTNNB1", "hotspot"),
             "BRAF_V600E": has(c, "BRAF", "hotspot", "p.V600E"), "RNF43_trunc": has(c, "RNF43", "truncating"),
             "ZNRF3_trunc": has(c, "ZNRF3", "truncating"), "AMER1_trunc": has(c, "AMER1", "truncating"),
             "KRAS_hot": has(c, "KRAS", "hotspot"), "NRAS_hot": has(c, "NRAS", "hotspot"),
             "TP53_any": has(c, "TP53"), "PIK3CA_hot": has(c, "PIK3CA", "hotspot"), "SMAD4_trunc": has(c, "SMAD4", "truncating")}
    for k, v in feats.items():
        people[f"{k}_nsamples"] = v.reindex(people.index).fillna(0).astype(int)
        people[k] = people[f"{k}_nsamples"] > 0
    people["wnt_on"] = people.APC_trunc | people.CTNNB1_hot          # conventional genotype
    people["serrated_geno"] = people.BRAF_V600E | people.RNF43_trunc  # serrated genotype
    people["wnt_regulator_trunc"] = people.RNF43_trunc | people.ZNRF3_trunc | people.AMER1_trunc
    # clonality across a person's samples: in every sample vs some
    for k in ("APC_trunc", "BRAF_V600E", "RNF43_trunc", "KRAS_hot"):
        people[f"{k}_in_all_samples"] = people[f"{k}_nsamples"].eq(people.n_samples) & people[k]
    # per-sample genotype (for the ROI analysis)
    samp = car[["Tumor_Sample_Barcode", "person", "Subtype"]].copy()
    cs = c.groupby("Tumor_Sample_Barcode")
    for k, (gene, kind, aa) in {"APC_trunc": ("APC", "truncating", None), "BRAF_V600E": ("BRAF", "hotspot", "p.V600E"),
                                "RNF43_trunc": ("RNF43", "truncating", None), "KRAS_hot": ("KRAS", "hotspot", None),
                                "CTNNB1_hot": ("CTNNB1", "hotspot", None)}.items():
        hit = set(c[c.Hugo_Symbol.eq(gene) & c.driver.eq(kind) & (c.aaChange.eq(aa) if aa else True)]
                  .Tumor_Sample_Barcode)
        samp[k] = samp.Tumor_Sample_Barcode.isin(hit)
    return people.reset_index(), samp, calls


def analyze(args):
    from scipy.stats import fisher_exact, spearmanr
    derived, out = Path(args.derived), Path(args.out)
    f2 = derived / "extra_f2"
    people, samp, calls = genotype(derived)
    people.to_csv(out / "g1_carcinoma_genotype.tsv", sep="\t", index=False)

    # ---- genotype x MSI (people)
    rows = []
    for k in ["wnt_on", "APC_trunc", "CTNNB1_hot", "serrated_geno", "BRAF_V600E", "RNF43_trunc", "ZNRF3_trunc",
              "AMER1_trunc", "wnt_regulator_trunc", "KRAS_hot", "TP53_any", "PIK3CA_hot", "SMAD4_trunc"]:
        a = int(people.loc[people.msi.eq("MSS"), k].sum()); n1 = int(people.msi.eq("MSS").sum())
        b = int(people.loc[people.msi.eq("MSI"), k].sum()); n2 = int(people.msi.eq("MSI").sum())
        p = fisher_exact([[a, n1 - a], [b, n2 - b]])[1]
        rows.append(dict(feature=k, MSS=f"{a}/{n1}", MSI=f"{b}/{n2}", fisher_p=p,
                         people_MSS=",".join(people.loc[people.msi.eq("MSS") & people[k], "person"]),
                         people_MSI=",".join(people.loc[people.msi.eq("MSI") & people[k], "person"])))
    gx = pd.DataFrame(rows)
    gx.to_csv(out / "g1_genotype_by_msi.tsv", sep="\t", index=False)
    print(gx.drop(columns=["people_MSS", "people_MSI"]).to_string(index=False))

    # ---- expression per person: Visium (F2 scores + G1 programmes) and MLH1
    vp = pd.read_csv(f2 / "visium_person_scores.tsv", sep="\t")
    vp = vp[["patient", "route_label", "n_captures", "proximal", "cin", "conv_up_lesion", "serr_up_lesion",
             "shared_up_lesion", "axis_lesion", "axis_thin_lesion"]].rename(columns={"patient": "person"})
    prog_f = out / "g1_visium_programmes_capture.tsv"
    if prog_f.exists():
        pc = pd.read_csv(prog_f, sep="\t")
        # person mean over captures (same rule as F2: capture means, then person mean)
        cols = [c for c in pc.columns if c not in ("capture", "block", "patient", "tumor_type", "n_carcinoma")]
        pp = pc.groupby("patient")[cols].mean().reset_index().rename(columns={"patient": "person"})
        vp = vp.merge(pp, on="person", how="left")
    ml = pd.read_csv(f2 / "mlh1_proxy.tsv", sep="\t")
    mlv = ml[ml.source.str.contains("Visium", case=False) & ml.gene.eq("MLH1")]
    if len(mlv):
        vp = vp.merge(mlv.groupby("donor").value.mean().rename("MLH1_f2").reset_index()
                      .rename(columns={"donor": "person"}), on="person", how="left")
    pt = people.merge(vp, on="person", how="outer", indicator=True)
    pt["in_visium"] = pt._merge.ne("left_only")
    pt["in_wes"] = pt._merge.ne("right_only")
    pt = pt.drop(columns="_merge")
    # F2 polyp-route cut on the Visium route score (visium_calls.tsv)
    vc = pd.read_csv(f2 / "visium_calls.tsv", sep="\t")
    cut = float(vc.loc[vc.metric.eq("axis_lesion"), "threshold"].iloc[0])
    pt["visium_call"] = np.where(pt.axis_lesion.isna(), "", np.where(pt.axis_lesion > cut, "conventional-like",
                                                                     "serrated-like"))
    pt.to_csv(out / "g1_person_table.tsv", sep="\t", index=False)

    # ---- tests on the WES x Visium people
    both = pt[pt.in_wes & pt.in_visium].copy()
    both["msi_bin"] = both.msi.eq("MSI").astype(int)
    print(f"\nWES carcinoma people {int(pt.in_wes.sum())}; Visium carcinoma people {int(pt.in_visium.sum())}; "
          f"both {len(both)} (MSS {int((both.msi == 'MSS').sum())}, MSI {int((both.msi == 'MSI').sum())})")
    scores = [s for s in ["conv_up_lesion", "serr_up_lesion", "axis_lesion", "shared_up_lesion", "wnt_targets",
                          "wnt_targets_not_conv", "hallmark_wnt", "mpas", "hallmark_kras_up", "g_AXIN2", "g_NKD1",
                          "g_LGR5", "g_ASCL2", "g_ANXA10", "g_TFF1", "g_MLH1", "CRC2_VUMCrefNMF30",
                          "SSC_VUMCrefNMF30", "STM_VUMCrefNMF30"] if s in both]
    pairs = [("wnt_on", "primary"), ("serrated_geno", "primary"), ("BRAF_V600E", "secondary"),
             ("RNF43_trunc", "secondary"), ("KRAS_hot", "secondary")]
    tests = []
    for geno, tier in pairs:
        for s in scores:
            y, g = both[s].to_numpy(float), both[geno].astype(int).to_numpy()
            ok = ~np.isnan(y)
            y, g, st = y[ok], g[ok], both.msi.to_numpy()[ok]
            r = dict(genotype=geno, tier=tier, score=s, n=int(ok.sum()), n_mut=int(g.sum()),
                     auroc_all=auroc(y[g == 1], y[g == 0]))
            _, r["p_unstratified"], _ = exact_perm(y, g)
            for lab in ("MSS", "MSI"):
                m = st == lab
                r[f"n_mut_{lab}"] = f"{int(g[m].sum())}/{int(m.sum())}"
                r[f"auroc_{lab}"] = auroc(y[m & (g == 1)], y[m & (g == 0)])
                if 0 < g[m].sum() < m.sum():
                    _, r[f"p_{lab}"], _ = exact_perm(y[m], g[m])
                else:
                    r[f"p_{lab}"] = np.nan
            r["stat_stratified"], r["p_stratified_by_msi"], r["n_perm"] = exact_perm(y, g, st)
            # OLS: score ~ MSI + genotype (descriptive coefficients)
            X = np.column_stack([np.ones(len(y)), (st == "MSI").astype(float), g.astype(float)])
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            r["ols_beta_msi"], r["ols_beta_geno"] = beta[1], beta[2]
            # how much MSI alone explains vs MSI + genotype
            res0 = y - X[:, :2] @ np.linalg.lstsq(X[:, :2], y, rcond=None)[0]
            res1 = y - X @ beta
            tss = ((y - y.mean()) ** 2).sum()
            r["r2_msi"], r["r2_msi_geno"] = 1 - (res0 ** 2).sum() / tss, 1 - (res1 ** 2).sum() / tss
            tests.append(r)
    T = pd.DataFrame(tests)
    T.to_csv(out / "g1_tests.tsv", sep="\t", index=False)
    show = T[T.score.isin(["conv_up_lesion", "serr_up_lesion", "axis_lesion", "wnt_targets", "wnt_targets_not_conv", "mpas"])]
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(show[["genotype", "score", "n", "n_mut", "auroc_all", "p_unstratified", "n_mut_MSS", "auroc_MSS",
                    "p_MSS", "n_mut_MSI", "auroc_MSI", "p_MSI", "p_stratified_by_msi", "r2_msi",
                    "r2_msi_geno"]].round(3).to_string(index=False))

    # ---- MSI people: genotype next to the route call (the 3 conventional-leaning MSI people)
    msi = both[both.msi.eq("MSI")].sort_values("axis_lesion", ascending=False)
    print("\nMSI people by route score (high = conventional):")
    print(msi[["person", "axis_lesion", "visium_call", "APC_trunc", "BRAF_V600E", "RNF43_trunc", "ZNRF3_trunc",
               "AMER1_trunc", "KRAS_hot"] + (["MLH1_f2"] if "MLH1_f2" in msi else [])].round(3).to_string(index=False))
    mss = both[both.msi.eq("MSS")].sort_values("axis_lesion", ascending=False)
    print("\nMSS people by route score:")
    print(mss[["person", "axis_lesion", "visium_call", "APC_trunc", "CTNNB1_hot", "KRAS_hot", "BRAF_V600E",
               "RNF43_trunc"]].round(3).to_string(index=False))
    # Fisher: conventional-leaning call x APC within MSI
    t = pd.crosstab(msi.visium_call, msi.APC_trunc)
    print("\nMSI: Visium call x APC truncation\n", t)

    # ---- spearman of Wnt programme with conv_up (does the programme track the route set?)
    if "wnt_targets" in both:
        rho = spearmanr(both.wnt_targets, both.conv_up_lesion, nan_policy="omit")
        rho2 = spearmanr(both.wnt_targets_not_conv, both.conv_up_lesion, nan_policy="omit")
        print(f"\nSpearman wnt_targets vs conv_up {rho.statistic:.2f} (p {rho.pvalue:.2g}); "
              f"wnt_targets_not_conv vs conv_up {rho2.statistic:.2f} (p {rho2.pvalue:.2g})")

    # ---- abnormal object specimens (OSF scRNA): ASC / SSC share by genotype
    ab = pd.read_csv(f2 / "abnormal_specimen_scores.tsv", sep="\t")
    ab = ab[ab.Tumor_Type.isin(["MSS", "MSI"])].rename(columns={"Patient": "person"})
    ab = ab.merge(people, on="person", how="left")
    ab[["HTAN Specimen ID", "person", "Tumor_Type", "type_source", "n_cells", "axis", "conv_up", "serr_up", "pct_ASC",
        "pct_SSC", "wnt_on", "APC_trunc", "BRAF_V600E", "RNF43_trunc", "KRAS_hot"]].to_csv(
        out / "g1_abnormal_specimens.tsv", sep="\t", index=False)
    print("\nAbnormal-object carcinoma specimens:")
    print(ab[["HTAN Specimen ID", "person", "Tumor_Type", "n_cells", "axis", "pct_ASC", "pct_SSC", "wnt_on",
              "BRAF_V600E", "RNF43_trunc"]].round(3).to_string(index=False))

    # ---- ROI level: per-ROI genotype vs per-ROI expression (subclonal drivers only are informative)
    roi_f = out / "g1_visium_programmes_roi.tsv"
    if roi_f.exists():
        roi = pd.read_csv(roi_f, sep="\t")
        # some captures already prefix the ROI label with the block (WD33476_ROI1)
        roi["wes_sample"] = [r if str(r).startswith(b) else f"{b}_{r}" for r, b in zip(roi.roi, roi.block)]
        roi = roi.merge(samp, left_on="wes_sample", right_on="Tumor_Sample_Barcode", how="left")
        roi = roi.merge(pd.read_csv(f2 / "visium_spot_scores.tsv.gz", sep="\t", usecols=["capture", "annotation",
                        "conv_up", "serr_up", "axis"]).query("annotation == 'carcinoma'").groupby("capture")
                        [["conv_up", "serr_up", "axis"]].mean().add_suffix("_capture").reset_index(), on="capture", how="left")
        roi.to_csv(out / "g1_roi_table.tsv", sep="\t", index=False)
        het = (roi.dropna(subset=["Tumor_Sample_Barcode"]).groupby("person")
               [["APC_trunc", "BRAF_V600E", "RNF43_trunc", "KRAS_hot"]].agg(lambda x: x.nunique() > 1))
        print(f"\nROI table: {len(roi)} ROI x capture rows; matched to a WES sample: "
              f"{int(roi.Tumor_Sample_Barcode.notna().sum())}; people with a driver that differs between "
              f"matched ROIs: {het[het.any(axis=1)].to_dict('index')}")

    # ---- overlap summary
    sc = pd.read_csv(f2 / "scrna_specimen_scores.tsv", sep="\t")
    crc = sorted(sc.loc[sc.route.eq("crc"), "donor"].unique())
    ov = [dict(set="WES carcinoma people (OSF, F1)", n=int(pt.in_wes.sum())),
          dict(set="Visium carcinoma people with carcinoma spots (F2)", n=int(pt.in_visium.sum())),
          dict(set="WES x Visium", n=len(both)),
          dict(set="WES x Visium, MSS", n=int(both.msi.eq("MSS").sum())),
          dict(set="WES x Visium, MSI", n=int(both.msi.eq("MSI").sum())),
          dict(set="WES x abnormal-object scRNA (typed carcinoma specimens)", n=int(ab.wnt_on.notna().sum())),
          dict(set="WES x DIS/VAL scRNA carcinoma people", n=len(set(crc) & set(people.person))),
          dict(set="WES people without Visium", n=int((pt.in_wes & ~pt.in_visium).sum()),
               people=",".join(pt.loc[pt.in_wes & ~pt.in_visium, "person"]))]
    pd.DataFrame(ov).to_csv(out / "g1_overlap.tsv", sep="\t", index=False)
    print("\n" + pd.DataFrame(ov).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["access", "visium", "analyze"])
    ap.add_argument("--manifest", default="/nfs-stor/yuqi.lei/HTA11/data/htan_portal/processed_syn_data.json")
    ap.add_argument("--data", default="/nfs-stor/yuqi.lei/HTA11/data")
    ap.add_argument("--derived", default="/nfs-stor/yuqi.lei/HTA11/derived")
    ap.add_argument("--out", default="/nfs-stor/yuqi.lei/HTA11/derived/extra_g1")
    ap.add_argument("--test", action="store_true")
    args = ap.parse_args()
    Path(args.out).mkdir(parents=True, exist_ok=True)
    {"access": access, "visium": visium, "analyze": analyze}[args.mode](args)


if __name__ == "__main__":
    main()
