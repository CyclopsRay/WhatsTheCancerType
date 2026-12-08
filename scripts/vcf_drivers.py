"""G1a: driver genotypes from the HTA11 exome VCFs (Synapse Level 3) against histology, scRNA route
and the route score on the gene map.

The VCFs are Mutect2 tumour vs matched blood, FilterMutectCalls, normal column removed, no
annotation. Build differs by batch: MAP / SG / WD files are hg19, MPP / S files are hg38 (read from
each file's chr1 contig length). Annotation is done here, offline: hg19 -> hg38 by the UCSC chain, each lifted REF allele
checked against GRCh38, consequence on the GENCODE v44 Ensembl-canonical transcript of a fixed
driver-gene list. No variant leaves the cluster. Plan and expectations: report/12_11_record.md
("G1a, written before any genotype is seen").

Modes
  annotate  VCF_DIR INVENTORY PROBE OUT     -> OUT/g1a_calls.tsv (driver-gene variants, all filters
            kept with flags), g1a_sanity.tsv (per file: records, PASS, liftover, REF match),
            g1a_specimens.tsv (per VCF: genotype flags under the F1 rule)
  analyse   OUT DERIVED                     -> g1a_histology.tsv, g1a_route.tsv, g1a_genemap.tsv,
            g1a_tests.tsv, printed summary

Usage (Slurm, scripts/vcf_drivers.sh) or, for analyse, the login node:
  python vcf_drivers.py annotate VCF_DIR INVENTORY PROBE OUT
  python vcf_drivers.py analyse OUT DERIVED
"""
import bisect
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REF = Path("/nfs-stor/yuqi.lei/promoterVI_data/ref_data")
FASTA, GTF = REF / "GRCh38.primary_assembly.genome.fa", REF / "gencode.v44.annotation.gtf.gz"
CHAIN = Path("/nfs-stor/yuqi.lei/HTA11/data/ref/hg19ToHg38.over.chain.gz")
GENES = ["APC", "CTNNB1", "BRAF", "RNF43", "ZNRF3", "AMER1", "KRAS", "NRAS", "TP53", "FBXW7", "SMAD4",
         "PIK3CA", "ERBB2", "TCF7L2", "SOX9", "ARID1A", "ATM", "MLH1"]
TRUNC_GENES = {"APC", "RNF43", "ZNRF3", "AMER1", "TP53", "FBXW7", "SMAD4", "ARID1A", "SOX9", "ATM", "MLH1",
               "TCF7L2"}
HOT = {"BRAF": {600}, "KRAS": {12, 13, 61, 146}, "NRAS": {12, 13, 61}, "PIK3CA": {542, 545, 1047},
       "CTNNB1": set(range(32, 46))}
MIN_ALT, MIN_VAF = 4, 0.05
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
AA3 = dict(zip("ACDEFGHIKLMNPQRSTVWY*", ["Ala", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "Lys", "Leu",
                                          "Met", "Asn", "Pro", "Gln", "Arg", "Ser", "Thr", "Val", "Trp", "Tyr", "*"]))
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------- reference access
class Fasta:
    def __init__(self, path):
        self.f = open(path, "rb")
        self.idx = {}
        for line in open(str(path) + ".fai"):
            n, ln, off, lb, lw = line.split("\t")[:5]
            self.idx[n] = (int(ln), int(off), int(lb), int(lw))

    def seq(self, chrom, start, end):
        """1-based inclusive."""
        ln, off, lb, lw = self.idx[chrom]
        s0, e0 = start - 1, min(end, ln)
        a = off + (s0 // lb) * lw + s0 % lb
        b = off + ((e0 - 1) // lb) * lw + (e0 - 1) % lb
        self.f.seek(a)
        return self.f.read(b - a + 1).replace(b"\n", b"").decode().upper()


class Chain:
    """Point liftover hg19 -> hg38 from a UCSC chain (ungapped blocks)."""

    def __init__(self, path, chroms):
        blocks = defaultdict(list)
        with gzip.open(path, "rt") as f:
            cur = None
            for line in f:
                if line.startswith("chain"):
                    p = line.split()
                    tname, tstart, qname, qstrand, qsize, qstart = p[2], int(p[5]), p[7], p[9], int(p[8]), int(p[10])
                    cur = [tname, tstart, qname, qstrand, qsize, qstart] if tname in chroms else None
                    continue
                if cur is None or not line.strip():
                    continue
                p = list(map(int, line.split()))
                tname, t, qname, qs, qsize, q = cur
                blocks[tname].append((t, t + p[0], q, qname, qs, qsize))
                if len(p) == 3:
                    cur[1], cur[5] = t + p[0] + p[1], q + p[0] + p[2]
        self.b = {k: sorted(v) for k, v in blocks.items()}
        self.starts = {k: [x[0] for x in v] for k, v in self.b.items()}

    def lift(self, chrom, pos):
        """pos 1-based; returns (chrom, pos, strand) or None."""
        if chrom not in self.b:
            return None
        z = pos - 1
        i = bisect.bisect_right(self.starts[chrom], z) - 1
        # several chains may overlap (alt / fix contigs); keep primary-assembly targets only and
        # prefer the same chromosome
        hits = []
        for j in range(i, max(i - 50, -1), -1):
            t0, t1, q0, qn, qs, qsize = self.b[chrom][j]
            if t0 <= z < t1 and "_" not in qn:
                qz = q0 + (z - t0)
                if qs == "-":
                    qz = qsize - 1 - qz
                hits.append((qn != chrom, qn, qz + 1, qs))
        return min(hits)[1:] if hits else None


def load_transcripts():
    tx = {}
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] not in ("CDS", "exon") or 'tag "Ensembl_canonical"' not in p[8]:
                continue
            g = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
            if g not in GENES:
                continue
            t = tx.setdefault(g, dict(chrom=p[0], strand=p[6], cds=[], exons=[],
                                      tid=re.search(r'transcript_id "([^"]+)"', p[8]).group(1)))
            (t["cds"] if p[2] == "CDS" else t["exons"]).append((int(p[3]), int(p[4])))
    for g, t in tx.items():
        t["cds"].sort()
        t["exons"].sort()
    missing = set(GENES) - set(tx)
    assert not missing, f"no canonical transcript for {missing}"
    return tx


def cds_index(t, fa):
    """Genomic position -> CDS offset (0-based, in transcript direction); full CDS sequence."""
    pos = [x for a, b in t["cds"] for x in range(a, b + 1)]
    if t["strand"] == "-":
        pos = pos[::-1]
    seq = "".join(fa.seq(t["chrom"], a, b) for a, b in t["cds"])
    if t["strand"] == "-":
        seq = rc(seq)
    return {p: i for i, p in enumerate(pos)}, seq


def consequence(g, t, idx, cds, pos, ref, alt):
    """pos/ref/alt in hg38 plus strand (VCF style). Returns (class, protein change, codon)."""
    if len(ref) == len(alt) == 1:
        if pos not in idx:
            return splice_or_none(t, pos, pos)
        i = idx[pos]
        b = alt if t["strand"] == "+" else rc(alt)
        c0 = i // 3 * 3
        codon = cds[c0:c0 + 3]
        mut = codon[:i - c0] + b + codon[i - c0 + 1:]
        a0, a1 = CODON.get(codon, "X"), CODON.get(mut, "X")
        n = i // 3 + 1
        if a0 == a1:
            cls = "synonymous"
        elif a1 == "*":
            cls = "nonsense"
        elif a0 == "*":
            cls = "stop_lost"
        else:
            cls = "missense"
        return cls, f"p.{a0}{n}{a1}", n
    # indel: VCF anchor base at pos; affected bases pos+1 .. pos+len(ref)-1 (deletion) or after pos
    span = range(pos + 1, pos + max(len(ref), 2))
    hit = [idx[x] for x in span if x in idx]
    if not hit:
        return splice_or_none(t, pos + 1, pos + max(len(ref) - 1, 1))
    n = min(hit) // 3 + 1
    d = len(alt) - len(ref)
    if d % 3:
        return "frameshift", f"p.{CODON.get(cds[(min(hit) // 3) * 3:(min(hit) // 3) * 3 + 3], 'X')}{n}fs", n
    return ("inframe_del" if d < 0 else "inframe_ins"), f"p.{n}{'del' if d < 0 else 'ins'}{abs(d) // 3}", n


def splice_or_none(t, a, b):
    """Intronic +-1/2 of an internal exon boundary of a coding exon."""
    ex = t["exons"]
    c0, c1 = t["cds"][0][0], t["cds"][-1][1]
    for k, (x0, x1) in enumerate(ex):
        if x1 < c0 or x0 > c1:
            continue
        for x in range(a, b + 1):
            if (k > 0 and x0 - 2 <= x < x0) or (k < len(ex) - 1 and x1 < x <= x1 + 2):
                return "splice", "splice", None
    return None, None, None


def driver_kind(g, cls, n, prot):
    if cls is None or cls in ("synonymous",):
        return None
    if g in TRUNC_GENES and cls in ("nonsense", "frameshift", "splice"):
        return "truncating"
    if g in HOT and n is not None and n in HOT[g]:
        if g == "BRAF":
            return "hotspot" if prot.endswith("600E") or prot == "p.V600E" else "other"
        if cls in ("missense", "inframe_del", "inframe_ins"):
            return "hotspot"
    if g == "TP53" and cls in ("missense", "inframe_del", "inframe_ins"):
        return "missense"
    return "other"


# ---------------------------------------------------------------- annotate
def annotate(vcf_dir, inventory, probe, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    fa = Fasta(FASTA)
    tx = load_transcripts()
    idxs = {g: cds_index(t, fa) for g, t in tx.items()}
    for g in ("BRAF", "KRAS", "APC"):
        print(g, tx[g]["tid"], "CDS", len(idxs[g][1]), "starts", idxs[g][1][:3], "ends", idxs[g][1][-3:],
              "codon600" if g == "BRAF" else "", CODON[idxs[g][1][1797:1800]] if g == "BRAF" else "", flush=True)
    chroms = {"chr" + str(c) for c in list(range(1, 23)) + ["X"]}
    chain = Chain(CHAIN, chroms)
    # hg38 gene windows (with 10 kb margin) to keep only driver-gene variants after liftover
    win = defaultdict(list)
    for g, t in tx.items():
        win[t["chrom"]].append((t["exons"][0][0] - 10000, t["exons"][-1][1] + 10000, g))

    inv = pd.read_csv(inventory, sep="\t")
    pr = pd.read_csv(probe, sep="\t")
    inv = inv.merge(pr[["synapseId", "auth_file_status"]], on="synapseId", how="left")
    rng = np.random.default_rng(0)
    calls, sanity = [], []
    for _, r in inv.iterrows():
        f = Path(vcf_dir) / r.filename
        if not f.exists():
            sanity.append(dict(synapseId=r.synapseId, filename=r.filename, present=False))
            continue
        n = n_pass = n_lift = n_chk = n_match = 0
        sample = None
        build = None
        for line in open(f):
            if line.startswith("##"):
                if line.startswith("##contig=<ID=") and build is None and re.match(r"##contig=<ID=(chr)?1,", line):
                    ln = int(re.search(r"length=(\d+)", line).group(1))
                    build = {249250621: "hg19", 248956422: "hg38"}.get(ln)
                continue
            if line.startswith("#CHROM"):
                sample = line.rstrip("\n").split("\t")[9:]
                continue
            p = line.rstrip("\n").split("\t")
            n += 1
            chrom = p[0] if p[0].startswith("chr") else "chr" + p[0]
            pos, ref, alts, filt = int(p[1]), p[3], p[4].split(","), p[6]
            if filt == "PASS":
                n_pass += 1
            assert build in ("hg19", "hg38"), f"unknown build in {f.name}"
            L = chain.lift(chrom, pos) if build == "hg19" else (chrom, pos, "+")
            if L is None:
                continue
            n_lift += 1
            c38, p38, strand = L
            in_gene = [g for a, b, g in win.get(c38, []) if a <= p38 <= b]
            check = in_gene or rng.random() < 0.05
            if check and strand == "+":
                n_chk += 1
                n_match += fa.seq(c38, p38, p38 + len(ref) - 1) == ref
            if not in_gene or strand != "+":
                continue
            fmt = dict(zip(p[8].split(":"), p[9].split(":")))
            ad = [int(x) for x in fmt.get("AD", "0,0").split(",") if x != "."]
            dp = sum(ad)
            for k, alt in enumerate(alts):
                alt_n = ad[k + 1] if k + 1 < len(ad) else 0
                vaf = alt_n / dp if dp else np.nan
                for g in in_gene:
                    cls, prot, cod = consequence(g, tx[g], idxs[g][0], idxs[g][1], p38, ref, alt)
                    calls.append(dict(synapseId=r.synapseId, participant=r.participant, biospecimen=r.biospecimen,
                                      gene=g, chrom19=p[0], pos19=pos, chrom38=c38, pos38=p38, ref=ref, alt=alt,
                                      filter=filt, t_depth=dp, t_alt_count=alt_n, vaf=vaf, consequence=cls,
                                      protein=prot, codon=cod, kind=driver_kind(g, cls, cod, prot or ""),
                                      ref_match=fa.seq(c38, p38, p38 + len(ref) - 1) == ref))
        sanity.append(dict(synapseId=r.synapseId, filename=r.filename, present=True, sample=",".join(sample or []),
                           build=build, records=n, pass_=n_pass, lifted=n_lift, ref_checked=n_chk, ref_match=n_match))
    C = pd.DataFrame(calls)
    C["passes"] = C["filter"].eq("PASS") & (C.t_alt_count >= MIN_ALT) & (C.vaf >= MIN_VAF)
    C.to_csv(out / "g1a_calls.tsv", sep="\t", index=False)
    S = pd.DataFrame(sanity).rename(columns={"pass_": "pass"})
    S.to_csv(out / "g1a_sanity.tsv", sep="\t", index=False)

    # per VCF genotype
    D = C[C.passes & C.kind.notna() & C.consequence.notna()]
    G = inv[inv.filename.isin(S.loc[S.present, "filename"])][
        ["synapseId", "participant", "biospecimen", "morphology", "tissue_type", "histology_route",
         "scrna_route"]].copy()

    def has(gene, kind=None, prot=None):
        m = D.gene.eq(gene)
        if kind:
            m &= D.kind.eq(kind)
        if prot:
            m &= D.protein.eq(prot)
        return G.synapseId.isin(D.loc[m, "synapseId"])
    G["APC_trunc"] = has("APC", "truncating")
    G["CTNNB1_hot"] = has("CTNNB1", "hotspot")
    G["BRAF_V600E"] = has("BRAF", "hotspot")
    G["RNF43_trunc"] = has("RNF43", "truncating")
    G["ZNRF3_trunc"] = has("ZNRF3", "truncating")
    G["AMER1_trunc"] = has("AMER1", "truncating")
    G["KRAS_hot"] = has("KRAS", "hotspot")
    G["NRAS_hot"] = has("NRAS", "hotspot")
    G["TP53_any"] = has("TP53", "truncating") | has("TP53", "missense")
    G["FBXW7_any"] = G.synapseId.isin(D.loc[D.gene.eq("FBXW7") & D.consequence.ne("synonymous"), "synapseId"])
    G["SMAD4_trunc"] = has("SMAD4", "truncating")
    G["PIK3CA_hot"] = has("PIK3CA", "hotspot")
    G["wnt_on"] = G.APC_trunc | G.CTNNB1_hot
    G["serrated_geno"] = G.BRAF_V600E | G.RNF43_trunc
    nmut = C[C.passes].groupby("synapseId").size()
    G["n_driver_gene_calls"] = G.synapseId.map(nmut).fillna(0).astype(int)
    G = G.merge(S[["synapseId", "records", "pass"]], on="synapseId", how="left")
    G.to_csv(out / "g1a_specimens.tsv", sep="\t", index=False)
    print("files", int(S.present.sum()), "/", len(S), "| REF match",
          f"{S.ref_match.sum()}/{S.ref_checked.sum()} = {S.ref_match.sum() / max(S.ref_checked.sum(), 1):.4f}",
          "| lifted", f"{S.lifted.sum() / max(S.records.sum(), 1):.4f}", flush=True)
    print("driver-gene calls", len(C), "passing", int(C.passes.sum()), flush=True)
    print(D.groupby(["gene", "kind"]).synapseId.nunique().to_string(), flush=True)
    print(D[D.gene.isin(["BRAF", "KRAS", "CTNNB1"])].groupby(["gene", "protein"]).size().to_string(), flush=True)


# ---------------------------------------------------------------- analyse
def fisher(a, b, c, d):
    from scipy.stats import fisher_exact
    return fisher_exact([[a, b], [c, d]], alternative="greater")


def analyse(out, derived):
    out, derived = Path(out), Path(derived)
    G = pd.read_csv(out / "g1a_specimens.tsv", sep="\t")
    HIST = {"M82110": "tubular adenoma", "M82630": "tubulovillous adenoma", "M82130": "serrated adenoma/lesion"}
    G["histology"] = G.morphology.astype(str).map(HIST).fillna("other / unknown")
    flags = ["wnt_on", "APC_trunc", "CTNNB1_hot", "serrated_geno", "BRAF_V600E", "RNF43_trunc", "KRAS_hot",
             "TP53_any", "ZNRF3_trunc", "AMER1_trunc", "SMAD4_trunc", "PIK3CA_hot", "FBXW7_any"]
    H = G.groupby(["histology"])[flags].agg(["sum"]).droplevel(1, axis=1)
    H.insert(0, "n", G.groupby("histology").size())
    H.to_csv(out / "g1a_histology.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print("== per VCF, by histology\n", H.to_string(), flush=True)

    tests = []

    def two(df, col, label):
        conv, serr = df[df[col] == "conventional"], df[df[col] == "serrated"]
        for flag, pos in [("wnt_on", "conventional"), ("serrated_geno", "serrated"), ("BRAF_V600E", "serrated")]:
            a_in, a = (conv if pos == "conventional" else serr), (serr if pos == "conventional" else conv)
            x1, n1, x2, n2 = int(a_in[flag].sum()), len(a_in), int(a[flag].sum()), len(a)
            res = fisher(x1, n1 - x1, x2, n2 - x2) if n1 and n2 else (np.nan, np.nan)
            tests.append(dict(unit=label, flag=flag, enriched_in=pos, hits_in=f"{x1}/{n1}", hits_other=f"{x2}/{n2}",
                              odds=res[0], p_one_sided=res[1]))

    two(G.assign(hr=G.histology_route), "hr", "VCF, histology route")
    # person level, scRNA route
    P = G[G.scrna_route.isin(["conventional", "serrated"])].groupby(["participant", "scrna_route"])[flags].any().reset_index()
    two(P, "scrna_route", "person, scRNA route")
    P.to_csv(out / "g1a_route.tsv", sep="\t", index=False)
    print("== person level, scRNA route\n",
          P.groupby("scrna_route")[flags].sum().assign(n=P.groupby("scrna_route").size()).to_string(), flush=True)

    # place on the gene map: H1 route score of the scRNA specimen
    R = pd.read_csv(derived / "extra_h1" / "h1_route_specimens.tsv", sep="\t")
    R = R[["object", "specimen", "donor", "route", "new_share", "R_whole_lopo", "R_whole_full"]]
    M = G.merge(R, left_on="biospecimen", right_on="specimen", how="inner")
    M["link"] = "same specimen"
    rest = R[~R.specimen.isin(M.specimen) & R.donor.isin(G.participant)]
    if len(rest):
        Pp = G.groupby("participant")[flags].any().reset_index()
        M2 = rest.merge(Pp, left_on="donor", right_on="participant")
        M2["link"] = "same person, other specimen"
        M = pd.concat([M, M2], ignore_index=True)
    M["geno"] = np.select([M.wnt_on & ~M.serrated_geno, M.serrated_geno & ~M.wnt_on, M.wnt_on & M.serrated_geno],
                          ["Wnt-on", "serrated genotype", "both"], "neither")
    M.to_csv(out / "g1a_genemap.tsv", sep="\t", index=False)
    print("== gene map: route score R by genotype (H1 lopo sets)\n",
          M.groupby(["geno", "route"]).agg(n=("R_whole_lopo", "size"), R_median=("R_whole_lopo", "median"),
                                           R_pos=("R_whole_lopo", lambda s: int((s > 0).sum()))).to_string(), flush=True)
    print(M.groupby("link").size().to_string(), flush=True)
    T = pd.DataFrame(tests)
    T.to_csv(out / "g1a_tests.tsv", sep="\t", index=False, float_format="%.4g")
    print("== tests\n", T.to_string(), flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    {"annotate": annotate, "analyse": analyse}[mode](*sys.argv[2:])
