# HTA11 — Weekly Report, week ending Friday 2026-12-04

Reporting interval: [2026-11-27T18:00:00+04:00, 2026-12-04T18:00:00+04:00) — Asia/Dubai.

Measured results only, with provenance; include positive and negative findings.

# Core arm (C1–C4) — results

Results only; design decisions in [core.record.md](12_04_record.md). All tables under
`/nfs-stor/yuqi.lei/HTA11/derived/core/` (not in git). Every number below is printed by
`python scripts/core_summary.py /nfs-stor/yuqi.lei/HTA11/derived` (seconds, login node), which
also writes `derived/core/summary/*.tsv`. Figures: `scripts/make_core_figures.py
/nfs-stor/yuqi.lei/HTA11/derived figures` → `figures/fig30_core_pooled.png`,
`fig31_core_stability.png`, `fig32_matching_null.png`.
Hit = padj < 0.05 and |log2FC| > 1; route-specific = hit in one route only and route-difference
z-test BH < 0.05; shared = hit in both routes, same sign (identical to the 10-19 run).

Slurm jobs (`cscc-cpu-p`, logs `/nfs-stor/yuqi.lei/HTA11/logs/core_de_*.out`, `core_otnull_*.out`):
455546 pooled `--test`, 455547 lopo DIS `--test`, 455549 matching null `--test`,
455553 `sbatch scripts/core_de.sh pooled`, 455554 `... lopo POOL`, 455555 `... lopo DIS`,
455556 `... mito`, 455559 `sbatch scripts/core_matching_null.sh`. All stderr logs empty.

## 2026-12-04 — Core C1: pooled DIS + VAL paired fit (19 conventional / 15 serrated people)

Figure: `figures/fig30_core_pooled.png`.

Design `~ unit + condition`, unit = object|person, so each person's polyp is compared with a
healthy specimen from the same object and the object offset is absorbed by the pairing. Genes =
DIS ∩ VAL ids. Source: `derived/core/pooled/de_summary_POOL.tsv`, `route_compare_POOL_all.tsv`.

| Fit | People | Specimens | Genes tested | Up | Down | Hits |
|---|---|---|---|---|---|---|
| DIS conventional (10-19) | 11 | 27 | 18,865 | 507 | 220 | 727 |
| VAL conventional (10-19) | 8 | 22 | 17,397 | 786 | 621 | 1,407 |
| **Pooled conventional** | 19 | 49 | 19,432 | 750 | 372 | 1,122 |
| DIS serrated (10-19) | 9 | 23 | 17,943 | 483 | 163 | 646 |
| VAL serrated (10-19) | 6 | 17 | 16,806 | 504 | 153 | 657 |
| **Pooled serrated** | 15 | 40 | 18,627 | 664 | 182 | 846 |

### Shared vs route-specific (`summary/c1_category_counts.tsv`)

| Category | DIS | VAL | Pooled |
|---|---|---|---|
| shared (both routes, same sign) | 224 | 244 | **358** (264 up / 94 down) |
| conventional-specific | 53 | 226 | **211** (132 / 79) |
| serrated-specific | 68 | 76 | **155** (140 / 15) |
| one route, difference n.s. | 691 | 1,077 | 674 |
| opposite direction | 3 | 3 | 6 |

Route log2FC Spearman over all genes: pooled 0.50 (DIS 0.37).
Pooled examples — shared up CLDN2, PITX1, MSX1/2, DUOX2, TGFBI, MUC5AC, KLK10; shared down CLCA4,
AQP8, SLC51A, OTOP2, ZG16; conventional-specific up APCDD1, NKD1, DPEP1, MMP7, ASCL2, AXIN2, LGR5;
conventional-specific down INSL5, CA7, CHGA, SPIB, BEST4 (BEST4/CA7 = healthy CT-cell genes);
serrated-specific up TM4SF4, TFF1, TFF2, ANXA1, CTSE, ANXA10, MUC17.

### Pooled sets vs single-object sets (`summary/c1_hits_vs_single.tsv`, `c1_category_overlap.tsv`)

| Route | Single-object hits | Pooled hits | Both | Jaccard | Single hits kept | Same sign (both) | Single-only hits: same sign / padj<0.05 in pooled | Spearman log2FC, all genes |
|---|---|---|---|---|---|---|---|---|
| conventional, DIS | 727 | 1,122 | 619 | 0.50 | 85 % | 100 % | 100 % / 88 % | 0.89 |
| conventional, VAL | 1,407 | 1,122 | 768 | 0.44 | 55 % | 100 % | 100 % / 88 % | 0.93 |
| serrated, DIS | 646 | 846 | 543 | 0.57 | 84 % | 100 % | 100 % / 76 % | 0.88 |
| serrated, VAL | 657 | 846 | 486 | 0.48 | 74 % | 100 % | 99 % / 67 % | 0.88 |

| DIS category | DIS genes | Pooled genes | Same category in pooled | Same sign in pooled | Larger in own route (pooled) | Where the rest went |
|---|---|---|---|---|---|---|
| shared | 224 | 358 | 191 (85 %) | 100 % | — | 30 one-route-n.s., 2 n.s., 1 serrated-specific |
| conventional-specific | 53 | 211 | 44 (83 %) | 100 % | 98 % | 5 n.s., 2 opposite, 2 one-route-n.s. |
| serrated-specific | 68 | 155 | 56 (82 %) | 100 % | 99 % | 5 n.s., 3 one-route-n.s., 3 shared, 1 opposite |

Named genes (`summary/c1_textbook_genes.tsv`; c = conventional, s = serrated log2FC):

| Gene | DIS | VAL | Pooled |
|---|---|---|---|
| APCDD1 | conv-specific (c +4.73) | not testable in VAL serrated* | conv-specific (c +4.67, s 0.00) |
| NKD1 | conv-specific (c +4.45) | not testable* | conv-specific (c +4.67, s +0.40) |
| AXIN2 | conv-specific (c +1.59) | conv-specific | conv-specific (c +1.59, s −0.38) |
| LGR5 | one route, diff n.s. (c +1.78) | conv-specific | **conv-specific** (c +1.95, s +0.24) |
| ASCL2 | conv-specific | conv-specific | conv-specific (c +2.30) |
| OLFM4, SOX9, MYC | n.s. | n.s. | n.s. (OLFM4 c +0.90) |
| TFF1 / TFF2 / ANXA10 | serr-specific | serr-specific | serr-specific (s +4.87 / +4.87 / +2.58) |
| CTSE | one route, diff n.s. | serr-specific | **serr-specific** (s +3.05) |
| MUC17 | one route, diff n.s. | serr-specific | **serr-specific** (s +2.50) |
| MUC5AC, REG4 | shared | shared | shared (s +8.16 / +6.22, c +3.86 / +2.15) |
| AQP5 | — | — | serrated s +7.23 but too low in conventional polyps/normals to be tested, so no category |

\* APCDD1 / NKD1 are VAL conventional hits (+4.6 / +5.0) but fail the expression filter in the
VAL serrated fit, so they have no VAL route category.

### Person-level agreement (`pooled/donor_consistency_POOL_*.tsv`)

Pooled hits agree in sign with the fit in a median 79 % of the 19 conventional people (45 % of
hits in ≥ 80 % of people, 2 % in all 19) and 80 % of the 15 serrated people (69 % ≥ 80 %, 4 % all).

### Hallmark GSEA, pooled (`pooled/gsea_POOL_*.tsv`, `summary/c1_gsea_selected.tsv`; NES / FDR)

| Set | DIS conv | Pooled conv | DIS serr | Pooled serr |
|---|---|---|---|---|
| Wnt/β-catenin | +1.96 / 0.002 | **+1.96 / <0.001** | −1.22 / 0.17 | −1.35 / 0.050 |
| TNF-α via NF-κB | +1.11 / 0.45 | −1.27 / 0.088 | +2.06 / <0.001 | **+1.98 / <0.001** |
| Inflammatory response | +1.49 / 0.035 | +1.28 / 0.19 | +1.84 / 0.001 | **+1.97 / <0.001** |
| EMT | +1.65 / 0.020 | +1.44 / 0.051 | +2.02 / <0.001 | +1.98 / <0.001 |
| Oxidative phosphorylation | −3.52 / <0.001 | −3.75 / <0.001 | −2.32 / <0.001 | −2.63 / <0.001 |
| Myc targets V1 | −2.44 / <0.001 | −2.36 / <0.001 | +0.89 / 0.76 | −0.95 / 0.64 |
| E2F targets | −1.92 / <0.001 | −2.26 / <0.001 | −1.22 / 0.15 | −2.26 / <0.001 |
| Interferon-γ response | −1.16 / 0.19 | −1.63 / 0.005 | +1.11 / 0.36 | +1.24 / 0.15 |

Sets at FDR < 0.05: pooled conventional 30 (DIS 25; 21 in both, all same sign; NES Pearson DIS vs
pooled 0.90); pooled serrated 33 (DIS 29; all 29 kept, same sign; NES Pearson 0.97).
FDR "<0.001" = no permutation (of 1,000) reached the observed score.

Conclusions
- Pooling keeps everything the DIS-only run found: 85 % / 84 % of DIS hits stay hits, every
  shared gene keeps its sign, and 82–85 % of each DIS category stays in the same category.
- The pooled split is larger (358 / 211 / 155 vs 224 / 53 / 68), mostly because VAL adds power;
  the conventional-specific set grows four-fold.
- LGR5, CTSE and MUC17 move from "one route, difference not significant" in DIS to route-specific
  in the pooled fit; the textbook genes now all sit in their expected category.
- Hallmark: Wnt up only in conventional, TNF-α / inflammatory up only in serrated, oxidative
  phosphorylation down in both, all at pooled FDR < 0.001. The DIS-only conventional
  inflammatory-response call (FDR 0.035) does not hold in the pooled fit (0.19), and VAL
  conventional TNF-α was negative (−1.48): that program is serrated-only.
- Proliferation sets (E2F) are down in pooled serrated polyps vs healthy lining (−2.26), while
  they were n.s. in DIS serrated. See C3: this is driven by SSL (E2F −3.41) not HP (+0.52).

## 2026-12-04 — Core C2: leave-one-person-out stability

Figure: `figures/fig31_core_stability.png` a–b.

Each paired person dropped in turn and both route fits refit; categories recomputed. Pooled: 33
people (19 + 15 refits; HTA11_6801 dropped from both routes at once). DIS-only: 20 people (11 + 9
refits; the DIS all-people refit reproduces 727 / 646 hits exactly). Sources:
`derived/core/lopo/lopo_{POOL,DIS}_{route}_{log2FoldChange,lfcSE,padj}.tsv.gz`, summaries
`summary/c2_{POOL,DIS}_*.tsv`, core gene lists `summary/c2_{POOL,DIS}_core_*.txt`.

### Hits per route

| Fit | All-people hits | Hits per refit, median [range] | Jaccard to all-people, median [min] | All-people hits kept in every refit | Kept in ≥ 90 % of refits | Sign ever flips |
|---|---|---|---|---|---|---|
| pooled conventional | 1,122 | 1,102 [941–1,293] | 0.87 [0.77] | 745 (66 %) | 75 % | 56 |
| pooled serrated | 846 | 846 [606–961] | 0.85 [0.69] | 541 (64 %) | 75 % | 42 |
| DIS conventional | 727 | 649 [532–860] | 0.77 [0.65] | 393 (54 %) | 63 % | 34 |
| DIS serrated | 646 | 579 [460–838] | 0.75 [0.62] | 339 (52 %) | 53 % | 33 |

"Sign ever flips" counts hits whose log2FC changes sign in at least one refit (at most 3 refits
for any gene). These are not small effects: their all-people |log2FC| median is 1.4–2.2, larger than
that of the hits that never flip (1.3–1.5), i.e. big changes carried by one to three people
(e.g. GAL, DLX5, GRPR, SLC10A2 conventional; ALDOC, OTX1, TNNC1 serrated). None of the named genes
flips (`summary/c2_*_gene_stability.tsv`).

### Gene sets (shared / route-specific)

| Fit | Set | All people | Size per drop, median [range] | Jaccard, median [min] | Core (in set in every drop) | In set in ≥ 90 % of drops |
|---|---|---|---|---|---|---|
| pooled | shared | 358 | 353 [276–390] | 0.93 [0.76] | **214** (168 up / 46 down) | 285 |
| pooled | conventional-specific | 211 | 199 [136–283] | 0.81 [0.61] | **105** (76 / 29) | 138 |
| pooled | serrated-specific | 155 | 154 [93–205] | 0.88 [0.59] | **80** (73 / 7) | 115 |
| DIS | shared | 224 | 210 [169–253] | 0.85 [0.71] | 94 (73 / 21) | 142 |
| DIS | conventional-specific | 53 | 44 [23–105] | 0.65 [0.38] | 14 (13 / 1) | 26 |
| DIS | serrated-specific | 68 | 50 [21–147] | 0.62 [0.27] | 12 (12 / 0) | 26 |

A looser route-bias definition (hit in the route, difference BH < 0.05, larger |log2FC| there;
the other route may also be a hit) is no more stable: pooled core 109 / 221 conventional, 98 / 181
serrated; DIS core 18 / 57 and 17 / 72 (`c2_*_category_by_drop.tsv`, columns `*-biased`).

People whose removal moves a set most (lowest Jaccard):

| Fit | Set | Person (object, polyps) | Jaccard | Set size after drop |
|---|---|---|---|---|
| pooled | serrated-specific | HTA11_8622 (VAL, two SSLs) | 0.59 | 93 (from 155) |
| pooled | shared | HTA11_8622 | 0.76 | 276 (from 358) |
| pooled | conventional-specific | HTA11_6818 (VAL, TA + TVA) | 0.61 | 136 (from 211) |
| pooled | serrated hits | HTA11_8622 | 0.69 | 606 (from 846) |
| DIS | serrated-specific | HTA11_411 (DIS, HP, rectum) | 0.27 | 21 (from 68) |
| DIS | conventional-specific | HTA11_411 | 0.38 | 23 (from 53) |
| DIS | shared | HTA11_411 | 0.71 | 169 (from 224) |
| DIS | conventional hits | HTA11_696 | 0.65 | 532 (from 727) |

The two most influential pooled people are the two who contribute two polyps each.
HTA11_411 is a serrated person, yet dropping it also shrinks the DIS conventional-specific set,
because its removal raises the serrated standard errors and fewer route-difference tests pass.

### Named genes across drops (`summary/c2_POOL_textbook.tsv`, `c2_DIS_textbook.tsv`)

| Gene | Pooled: hit in own route | Pooled: in its category | DIS: hit in own route | DIS: in its category |
|---|---|---|---|---|
| APCDD1 | 19 / 19 | conv-specific 33 / 33 | 11 / 11 | 13 / 20 |
| NKD1 | 19 / 19 | conv-specific 33 / 33 | 11 / 11 | 19 / 20 |
| AXIN2 | 19 / 19 | conv-specific 33 / 33 | 11 / 11 | 20 / 20 |
| LGR5 | 19 / 19 | conv-specific 33 / 33 | 11 / 11 | 2 / 20 |
| ASCL2 | 19 / 19 | conv-specific 33 / 33 | 11 / 11 | 20 / 20 |
| TFF1 | 15 / 15 | serr-specific 33 / 33 | 9 / 9 | 20 / 20 |
| TFF2 | 15 / 15 | serr-specific 33 / 33 | 9 / 9 | 20 / 20 |
| CTSE | 15 / 15 | serr-specific 33 / 33 | 9 / 9 | 6 / 20 |
| ANXA10 | 15 / 15 | serr-specific 33 / 33 | 7 / 9 | 12 / 20 |
| MUC17 | 15 / 15 | serr-specific 33 / 33 | 9 / 9 | 0 / 20 |
| MUC5AC, REG4 | 15 / 15 | shared 33 / 33 | 9 / 9 | shared 20 / 20 |
| OLFM4, SOX9, MYC | 0 / 19 | — | ≤ 1 / 11 | — |

Pooled core lists (top by log2FC in their route): shared up CLDN2, PITX1, MSX2, TCN1, MSX1, DUOX2,
TGFBI, IRX3, MUC5AC, KLK10, FOXQ1; shared down PPP1R14A, CLCA4, AQP8, SLC51A, OTOP2, ZG16, CA1,
GUCA2B; conventional-specific up APCDD1, NKD1, DPEP1, MMP7, ASCL2, KLF7, PTP4A3 (+ AXIN2, LGR5,
RNF43 lower in the list); conventional-specific down CDKN2B, EMP1, DUSP5, KRT20, AKR1B10;
serrated-specific up TM4SF4, TFF1, TFF2, ANXA1, CTSE, IRS1, ANXA10, MUC17; down NPTX2, ID4, LRP4.

Conclusions
- Hits per route are robust: no single person removes more than a third of a pooled route's
  hits (worst Jaccard 0.69), and every named textbook gene stays a hit in every refit, pooled and DIS.
- **The pooled shared / route-specific split is stable** (median Jaccard 0.81–0.93); 214 / 105 /
  80 genes are in their set whatever person is dropped, and these include every named
  Wnt-target and gastric gene.
- **The DIS-only route-specific sets of the first run are not stable** (median Jaccard 0.62–0.65,
  core 14 of 53 and 12 of 68; one person, HTA11_411, cuts them to 23 and 21 genes). The 10-19
  numbers 53 / 68 should be quoted as fragile; the pooled sets replace them.
- What is fragile is the route-difference test, not the hit: APCDD1 and LGR5 are DIS conventional
  hits in 11 / 11 refits but pass the route test in only 13 and 2 of 20 drops.
- People with two polyps (HTA11_8622, HTA11_6818) carry double weight in the fit and are the most
  influential; the sets survive their removal at Jaccard ≥ 0.59.

## 2026-12-04 — Core C3: HP vs SSL, unpooled

Figure: `figures/fig31_core_stability.png` c–e.

Pooled DIS + VAL, same design as C1. Sources: `pooled/de_POOL_serrated-{SSL,HP}_all.tsv`,
`pooled/route_compare_POOL_conv_vs_{SSL,HP}.tsv`, `summary/c3_*.tsv`.

| Fit | People (DIS / VAL) | Specimens | Genes tested | Up | Down | Polyp sites |
|---|---|---|---|---|---|---|
| SSL only | 6 (2 / 4) | 16 | 16,775 | 403 | 167 | ascending 3, sigmoid 2, cecum 1 |
| HP only | 9 (7 / 2) | 24 | 17,557 | 569 | 194 | sigmoid 4, descending 2, rectum, cecum, transverse |
| serrated pooled | 15 | 40 | 18,627 | 664 | 182 | |
| TA only (extra) | 17 (10 / 7) | 44 | 19,217 | 720 | 300 | |

### log2FC agreement (`summary/c3_lfc_correlation.tsv`)

| Pair | Genes | Spearman, all genes | Pearson on the pooled serrated hits |
|---|---|---|---|
| SSL vs HP | 16,728 | 0.52 | **0.88** (716 genes) |
| SSL vs pooled serrated | 17,107 | 0.84 | 0.95 |
| HP vs pooled serrated | 17,557 | 0.87 | 0.98 |
| SSL vs pooled conventional | 17,022 | 0.45 | 0.72 |
| HP vs pooled conventional | 17,482 | 0.45 | 0.78 |

Hits: SSL 570, HP 763, both 300 (Jaccard 0.29). Direct SSL-vs-HP z-test (BH < 0.05): **0 of
16,728 genes** differ (`summary/c3_ssl_vs_hp_compare.tsv`).

### Do the pooled route sets survive in each subtype? (`summary/c3_category_survival.tsv`)

| Pooled set (n) | Subtype | Same sign in subtype | Hit in subtype, same sign | Keeps its route pattern* | Same category when the subtype replaces pooled serrated |
|---|---|---|---|---|---|
| serrated-specific (155) | SSL | 99 % | 72 % | 97 % | 39 % |
| serrated-specific (155) | HP | 98 % | 85 % | 98 % | 65 % |
| shared (358) | SSL | 91 % | 49 % | — | 49 % |
| shared (358) | HP | 94 % | 80 % | — | 80 % |
| conventional-specific (211) | SSL | — | — | 93 % | 52 % |
| conventional-specific (211) | HP | — | — | 96 % | 54 % |

\* serrated-specific: larger |log2FC| in the subtype than in conventional polyps;
conventional-specific: smaller |log2FC| in the subtype than in conventional polyps.
Category counts with SSL / HP in place of pooled serrated: shared 198 / 328, conventional-specific
126 / 137, serrated-specific 92 / 130 (pooled: 358 / 211 / 155).

Named gastric genes, log2FC (padj): TFF1 SSL +4.56 (4e-8) / HP +5.08 (3e-11); TFF2 +6.07 / +4.23;
CTSE +2.72 (4e-4) / +3.25 (4e-8); ANXA10 +3.69 (3e-4) / +2.01 (9e-4); MUC5AC +8.23 / +8.12;
MUC17 +2.74 / +2.35; AQP5 +7.25 / +7.25. Wnt targets in neither subtype: AXIN2 −0.61 / −0.21,
LGR5 −0.15 / +0.52, ASCL2 −0.38 / +0.53 (all n.s.).

Hallmark difference between subtypes (`pooled/gsea_POOL_serrated-{SSL,HP}.tsv`): E2F targets SSL
−3.41 (FDR < 0.001) vs HP +0.52 (n.s.); Myc targets V1 SSL −2.02 (< 0.001) vs HP +1.17 (0.26);
oxidative phosphorylation SSL −1.81 vs HP −2.67; TNF-α SSL +2.14 vs HP +1.71; Wnt SSL −1.46
(0.035) vs HP −1.13 (0.30).

TA-only conventional fit (17 people, TVA people removed): 1,020 hits, 933 shared with the pooled
conventional fit (Jaccard 0.77, 100 % same sign, log2FC Spearman 0.98); 87 % of the pooled
conventional-specific genes are TA-only hits, 99.5 % same sign.

### New-cell share by subtype (`summary/c3_newcell_share_by_subtype.tsv`; per person, polyp − own healthy)

| Subtype | People | SSC % in polyp, median | Δ SSC (pp), median | People with SSC up | ASC % in polyp, median | Δ ASC (pp), median |
|---|---|---|---|---|---|---|
| SSL | 6 | 15.2 | +15.1 | 6 / 6 | 2.2 | +1.1 |
| HP | 9 | 21.9 | +21.5 | 7 / 9 | 4.1 | +3.6 |
| TA | 17 | 0.5 | +0.3 | 10 / 17 | 24.7 | +23.9 |
| TVA | 3 | 0.7 | +0.7 | 3 / 3 | 76.7 | +72.3 |

SSL vs HP Δ SSC: Mann–Whitney p = 0.78 (6 vs 9 people).

Conclusions
- With 6 SSL and 9 HP people, the serrated program is the same in both subtypes: no gene differs
  significantly between them, log2FC on the serrated hits correlates at r = 0.88, and the gastric
  genes (TFF1/2, CTSE, ANXA10, MUC5AC, MUC17, AQP5) are up in each subtype alone.
- 97–98 % of the pooled serrated-specific genes keep a larger change in each subtype than in
  conventional polyps; the strict category is kept by 39 % (SSL) / 65 % (HP), which tracks the
  power of 6 / 9 people more than biology.
- One difference worth stating: proliferation (E2F, Myc) is down in SSL vs own healthy lining but
  not in HP. With 6 / 9 people and site confounded (SSL proximal, HP distal), this is a lead,
  not a finding.
- HP carries as many new serrated cells as SSL (median +21 vs +15 pp), confirming the 10-19
  composition note with paired deltas. Pooling HP with SSL as "serrated" stays supported.

## 2026-12-04 — Core: mito-fraction sensitivity (DIS)

Cells with > 50 % mitochondrial counts removed before pseudobulk (9,367 of 65,088 DIS cells, 14 %;
median per specimen 8 % of healthy, 9 % of conventional, 20 % of serrated cells), then the DIS
route fits redone. Sources: `derived/core/mito/pb/DIS_specimen_ncells.tsv`,
`mito/de_summary_DISmito.tsv`, `mito/route_compare_DISmito_all.tsv`, `summary/mito_*.tsv`.

| Route | People / specimens | Hits, original → mito-filtered | Both | Jaccard | Original hits kept | Same sign | Spearman log2FC |
|---|---|---|---|---|---|---|---|
| conventional | 11 / 27 | 727 → 806 | 666 | 0.77 | 92 % | 100 % | 0.98 |
| serrated | 9 / 22 (one healthy specimen fell below 30 cells) | 646 → 639 | 569 | 0.80 | 88 % | 100 % | 0.96 |

| Set | Original | Mito-filtered | Both | Jaccard |
|---|---|---|---|---|
| shared | 224 | 232 | 201 | 0.79 |
| conventional-specific | 53 | 70 | 45 | 0.58 |
| serrated-specific | 68 | 68 | 52 | 0.62 |

Every named gene keeps its category (APCDD1, NKD1, AXIN2, ASCL2 conventional-specific; TFF1, TFF2,
ANXA10 serrated-specific; MUC5AC, REG4 shared; LGR5, CTSE, MUC17 stay "one route, difference n.s."
as in DIS).

Conclusions
- Removing high-mito cells changes the DIS hits about as much as dropping one person (Jaccard
  0.77–0.80 vs a leave-one-out median of 0.75–0.77), with no sign changes. The high mito fraction
  in DIS is not what drives the route contrasts.
- The route-specific sets move more (Jaccard 0.58–0.62), in line with their fragility in C2.
- Only DIS and only one cut (50 %) were tested; VAL has almost no cells above 50 %.

## 2026-12-04 — Core C4: cell-matching nulls and stability

Figure: `figures/fig32_matching_null.png`.

Embedding, cell picks and main coupling (eps 0.05, rho 1) rebuilt exactly as on 10-20 (cost scales
319.99 / 312.04); outcome = best healthy match by enrichment among the person's healthy states with
≥ 20 cells, healthy-labelled ASC/SSC excluded. Observed reproduces **ASC → STM 11 / 14** and
**SSC → ABS 9 / 10**. Sources: `derived/core/matching/null_observed.tsv`, `null_hits{A,B}.tsv.gz`,
`boot.tsv`; summaries `summary/c4_null_summary.tsv`, `c4_per_person.tsv`, `c4_boot_summary.tsv`.
Couplings are resemblance in expression space, not lineage.

### Nulls, 1,000 shuffles per person (`summary/c4_null_summary.tsv`)

| Lesion → healthy state | Observed | 95 % CI (exact binomial) | Null A: healthy labels shuffled, mean [95th pct] | p | Null B: random polyp cells, mean [95th pct, max] | p |
|---|---|---|---|---|---|---|
| ASC → STM (14 people) | 11 | 0.49–0.95 | 2.4 [5] | 3 × 10⁻⁸ | 6.2 [8, 9] | 1 × 10⁻⁶ |
| SSC → ABS (10 people) | 9 | 0.56–1.00 | 1.4 [3] | 8 × 10⁻⁹ | 1.9 [3, 5] | 4 × 10⁻¹⁰ |

p = exact Poisson-binomial tail from the per-person hit rates (shuffles are independent per
person); the empirical p is < 0.001 for both nulls (no joint shuffle reached the observed count).
Per person, the observed enrichment on the key state beats all 1,000 shuffles (p = 0.001, the
minimum) in **11 / 11** ASC people where STM is testable for null A and B, and in 10 / 10 (null A)
and 9 / 10 (null B; HTA11_8920 p = 0.073) SSC people.

Median enrichment on the key state: ASC → STM observed 2.75 vs random polyp cells 1.20; SSC → ABS
observed 1.30 vs random polyp cells 1.03. The rest of each polyp (non-lesion cells together) lands
on STM with enrichment 0.30–0.84 (best match mostly GOB or TAC) and on ABS with 0.7–1.05.

The three ASC "misses" are not counter-examples: in HTA11_1938, HTA11_3410 and HTA11_6025 the
healthy specimen has < 20 STM cells (202 / 2,000 / 549 healthy cells sampled), so STM could not be
the answer. Among the 11 people where STM is testable, ASC → STM in **11 / 11**. The one SSC
miss, HTA11_8920 (34 SSC cells), lands on STM (1.61) with ABS second (1.27).

### Stability (`summary/c4_per_person.tsv`, `c4_boot_summary.tsv`)

| Lesion | OT settings (5): people with the key state in all 5 | Cell bootstrap (50 per person): people with key state in ≥ 80 % of resamples | Share of people hitting key per resample, median [2.5–97.5 %] | Person bootstrap of the share |
|---|---|---|---|---|
| ASC → STM | 11 / 14 (the same 11) | 11 / 14 (11 at 100 %; the other 3 never testable) | 1.00 [1.00–1.00] of 11 testable | 0.79 [0.57–1.00] |
| SSC → ABS | 8 / 10 (HTA11_4255 4 / 5, HTA11_8920 0 / 5) | 9 / 10 (8 at 100 %, HTA11_6147 98 %, HTA11_6310 94 %; HTA11_8920 10 %) | 0.90 [0.80–1.00] | 0.90 [0.70–1.00] |

Bootstrap 95 % range of the key enrichment per person stays above the random-polyp-cell median in
every ASC person (narrowest margin HTA11_6818: 1.69–1.80 vs 1.31) and in every SSC person, for
HTA11_8920 only barely (1.08–1.44 vs 1.07).

Conclusions
- **Both matches beat both nulls.** Shuffling healthy labels gives 2.4 / 14 and 1.4 / 10 people on
  average; random groups of the same person's polyp cells give 6.2 / 14 and 1.9 / 10. Observed is
  11 / 14 and 9 / 10.
- Null B shows that part of the ASC → STM count is generic (random conventional-polyp cells
  already pick STM in 6 / 14 people on average, because ASC is a large share of those polyps), but
  ASC's own enrichment is higher than its random-cell baseline in every testable person.
- **ASC → STM is the strong result** (enrichment 1.7–9.4, 11 / 11 testable people, stable over
  settings and cell resampling). **SSC → ABS is consistent but weak in size**: enrichment only
  1.1–1.4, i.e. SSC mass lands on healthy absorptive cells 10–40 % more than their share. It
  beats the nulls because the nulls sit at ~1.0, not because the resemblance is strong.
- Read as resemblance in expression space: ASC look most like the person's own healthy stem
  cells; SSC look most like the person's own healthy absorptive (mature) cells, modestly.

## 2026-12-04 — Detect: provenance for D1–D4

All numbers below come from tables in `/nfs-stor/yuqi.lei/HTA11/derived/detect/` (`DET` below).
They were computed from saved per-cell score tables of finished runs, with no retraining. One CPU
Slurm job loaded the count matrices for D3: test 455552, full **455557**, log
`/nfs-stor/yuqi.lei/HTA11/logs/detect_supervised_455557.{out,err}`, no errors. An earlier test,
455544, passed. Full job 455548 was cancelled after 1.5 min to add two scores. No GPU was used.

```bash
sbatch scripts/detect_supervised.sh [--test]          # D3 ceiling, PCA-kNN, PCA own-ref, specimen control
P=/nfs-stor/yuqi.lei/venvs/hta11/bin/python; D=/nfs-stor/yuqi.lei/HTA11/derived
$P scripts/detect_tables.py    $D $D/detect          # D1 + D3 tables (~10 s)
$P scripts/detect_conformal.py $D $D/detect          # D2 (~5 s)
$P scripts/detect_genes.py     $D $D/detect          # D4 (~10 s)
$P scripts/make_detect_figures.py $D/detect figures  # fig23–25
```

Runs analysed. Logs have no errors, and the AUROCs recomputed here match the logged summaries:
- 10-23 anomaly (338313): scVI latent, PCA-kNN
- recon `hvg` (341132), `detected` (341133), `hvg_all` (344293), `all` (344295)
- query `healthy` (344357), `all` (344358)

Tests: 33 person × route held-out tests (18 conventional, 15 serrated). Transfer: one DIS model
scored on VAL people, 7 + 6 tests. "own ref." = distance to the person's own healthy cells (the
query fit half). New-cell AUROC counts only tests with ≥ 5 new cells (15 conventional, 12 serrated).

## 2026-12-04 — Detect D1: one table over all finished detection runs

Leave-one-person-out. Each cell gives the median AUROC (people > 0.7 / n); the AUPRC lift
(AUPRC ÷ polyp share); and the new-cell AUROC (ASC conventional / SSC serrated vs other polyp
cells). ρ = Spearman(score, total counts) in healthy cells: pooled / median within person.
"2 healthy" = median folded AUROC between two healthy specimens of the same person (17 people;
should be 0.5 if a score ignored specimen). Source: `DET/d1_summary.tsv`, per test `DET/d1_tests.tsv`,
specimen check `DET/d1_specimen.tsv`.

| Run | Score | Conventional | Serrated | ρ depth | 2 healthy |
|---|---|---|---|---|---|
| 10-23 | PCA-kNN | 0.69 (8/18); 1.36×; new 0.67 | 0.78 (8/15); 1.46×; new 0.79 | 0.37 / 0.28 | 0.55 |
| 10-23 | scVI distance | 0.66 (6/18); 1.17×; new 0.56 | 0.73 (8/15); 1.56×; new 0.90 | 0.02 / 0.02 | 0.59 |
| recon hvg | error, log–log adjusted | 0.62 (5/18); 1.18×; new 0.76 | 0.54 (2/15); 1.10×; new 0.42 | −0.01 / 0.00 | 0.58 |
| recon hvg | distance | 0.69 (6/18); 1.19×; new 0.59 | 0.73 (8/15); 1.56×; new 0.89 | 0.16 / 0.18 | 0.61 |
| recon detected | error, raw | 0.64 (5/18); 1.29×; new 0.58 | 0.49 (1/15); 0.99×; new 0.41 | −0.93 / −0.94 | 0.59 |
| recon detected | error, log–log adjusted | 0.68 (9/18); 1.41×; new **0.78** | 0.60 (3/15); 1.17×; new 0.50 | −0.03 / −0.01 | 0.64 |
| recon detected | distance | 0.68 (7/18); 1.19×; new 0.66 | 0.68 (6/15); 1.44×; new 0.85 | 0.02 / 0.00 | 0.57 |
| recon hvg_all | error, raw | 0.70 (10/18); 1.33×; new 0.76 | 0.56 (1/15); 1.03×; new 0.34 | −0.43 / −0.44 | 0.59 |
| recon hvg_all | error, built-in calibration | 0.76 (13/18); 1.60×; new 0.61 | 0.72 (8/15); 1.46×; new 0.80 | 0.11 / 0.16 | 0.62 |
| recon hvg_all | error, log–log adjusted | 0.71 (9/18); 1.33×; new **0.80** | 0.56 (1/15); 1.10×; new 0.42 | 0.00 / 0.00 | 0.58 |
| recon hvg_all | distance | 0.67 (7/18); 1.20×; new 0.57 | 0.72 (8/15); 1.50×; new **0.89** | 0.14 / 0.19 | 0.62 |
| recon all | error, raw | 0.64 (5/18); 1.29×; new 0.58 | 0.49 (1/15); 1.00×; new 0.41 | −0.93 / −0.94 | 0.59 |
| recon all | error, built-in calibration | 0.79 (12/18); 1.47×; new 0.66 | 0.65 (7/15); 1.52×; new 0.83 | −0.02 / 0.00 | 0.62 |
| recon all | error, log–log adjusted | 0.69 (9/18); 1.45×; new 0.78 | 0.63 (4/15); 1.17×; new 0.53 | −0.03 / −0.01 | 0.63 |
| recon all | distance | 0.65 (7/18); 1.22×; new 0.69 | 0.63 (6/15); 1.25×; new 0.81 | 0.02 / 0.03 | 0.56 |
| query healthy | distance to other people | 0.71 (9/18); 1.19×; new 0.61 | 0.63 (7/15); 1.23×; new 0.79 | 0.10 / −0.04 | 0.59 |
| query healthy | distance, own ref. | 0.81 (14/18); 1.27×; new 0.59 | 0.73 (9/15); 1.22×; new 0.76 | −0.08 / −0.13 | 0.62 |
| query healthy | **error, own ref.** | **0.85 (14/18)**; 1.43×; new 0.62 | **0.89 (12/15)**; 1.48×; new 0.86 | 0.08 / 0.08 | 0.59 |
| query all | own-query distance, own ref. | 0.94 (15/18); 1.41×; new 0.66 | 0.88 (12/15); 1.44×; new 0.87 | −0.12 / −0.18 | 0.61 |
| query all | **all-cell query distance, own ref.** | **0.95 (16/18)**; 1.39×; new 0.66 | **0.90 (13/15)**; 1.47×; new 0.87 | −0.12 / −0.18 | 0.61 |
| query all | all-cell query, polyp-neighbour share | 0.92 (14/18); 1.48×; new 0.72 | 0.83 (12/15); 1.44×; new 0.85 | −0.06 / −0.18 | 0.67 |
| query all | all-cell query, cluster polyp share | 0.81 (14/18); 1.37×; new 0.65 | 0.80 (10/15); 1.37×; new 0.79 | 0.11 / −0.06 | 0.59 |
| D3 | PCA-kNN, 50 PCs, pooled HVG | 0.82 (11/18); 1.64×; new 0.75 | 0.74 (10/15); 1.65×; new 0.84 | 0.35 / 0.26 | 0.55 |
| D3 | PCA distance, own ref. (all-mode split) | 0.84 (15/18); 1.33×; new 0.74 | 0.87 (11/15); 1.33×; new 0.80 | 0.18 / 0.05 | 0.56 |
| D3 | classifier (uses labels) | 0.94 (14/18); 1.97×; new 0.72 | 0.92 (13/15); 1.99×; new **0.91** | −0.22 / −0.15 | 0.65 |

The `query all` `own_` scores use the person's healthy-only query fit; the remaining `query all`
scores (own-query distance to other people, own-query polyp-neighbour / cluster) are in
`d1_summary.tsv`. Query runs score half of each person's healthy cells, so their lift is not
comparable to recon lifts (higher base). Compare their AUROC instead.

Depth check (`recon_cal`, built-in calibration). In healthy cells, ρ with counts is 0.178 (DIS) and
0.270 (VAL) for `hvg_all`, and −0.079 (DIS) and 0.158 (VAL) for `all`, so |ρ| < 0.3 everywhere.
Per person, |ρ| > 0.3 in 3 / 32 (`hvg_all`) and 6 / 32 (`all`). The 10-26 test-run value
(−0.35 / −0.67) was a 3-epoch underfit. The 10-24 per-person log–log adjustment (`recon_adj`) is
shown for comparison; it is not needed for depth.

Transfer (DIS model → VAL people) vs LOPO on the same VAL people, median AUROC conventional /
serrated, `d1_summary.tsv` settings `transfer` vs `lopo VAL`:

| Score | LOPO (VAL people) | DIS → VAL transfer |
|---|---|---|
| query healthy error, own ref. | 0.86 / 0.88 | 0.82 / 0.80 |
| query healthy distance, own ref. | 0.80 / 0.76 | 0.82 / 0.76 |
| query all all-cell query distance, own ref. | 0.91 / 0.89 | 0.96 / 0.88 |
| query all all-cell query, polyp-neighbour share | 0.95 / 0.78 | 0.99 / 0.79 |
| D3 PCA distance, own ref. | 0.83 / 0.80 | 0.84 / 0.80 |
| D3 classifier (labels) | 0.96 / 0.83 | 0.99 / 0.81 |

Matched per-test comparisons, LOPO (Wilcoxon signed-rank; `DET/d1_paired.tsv` vs 10-23 PCA;
others computed from `d1_tests.tsv`):

| Comparison | Metric | Conventional: medians, wins, p | Serrated: medians, wins, p |
|---|---|---|---|
| query all all-cell distance (own ref.) vs 10-23 PCA | AUROC | 0.95 vs 0.69, 18/18, p < 0.001 | 0.90 vs 0.78, 13/15, p < 0.001 |
| query all all-cell distance (own ref.) vs PCA distance (own ref.) | AUROC | 0.95 vs 0.84, 17/18, p = 0.0002 | 0.90 vs 0.87, 13/15, p = 0.0006 |
| same | new-cell AUROC | 0.66 vs 0.74, 3/15, p = 0.003 | 0.87 vs 0.80, 9/12, p = 0.06 |
| query healthy error (own ref.) vs PCA distance (own ref.) | AUROC | 0.85 vs 0.85, 13/18, p = 0.30 | 0.89 vs 0.84, 12/15, p = 0.004 |
| same | new-cell AUROC | 0.62 vs 0.75, 3/15, p = 0.010 | 0.86 vs 0.80, 10/12, p = 0.021 |
| query healthy error (own ref.) vs recon all error (other-people model) | AUROC | 0.85 vs 0.79, 16/18, p = 0.0003 | 0.89 vs 0.65, 13/15, p = 0.0003 |
| classifier (labels) vs query all all-cell distance (own ref.) | AUROC | 0.94 vs 0.95, 10/18, p = 0.47 | 0.92 vs 0.90, 10/15, p = 0.64 |
| classifier (labels) vs query all all-cell distance (own ref.) | new-cell AUROC | 0.72 vs 0.66, 13/15, p = 0.001 | 0.91 vs 0.87, 9/12, p = 0.05 |
| recon hvg_all distance vs D3 PCA-kNN | new-cell AUROC | 0.57 vs 0.75, 1/15, p < 0.001 | 0.89 vs 0.84, 8/12, p = 0.34 |
| recon all error, log–log adjusted vs D3 PCA-kNN | new-cell AUROC | 0.78 vs 0.75, 8/15, p = 0.12 | 0.53 vs 0.84, 0/12, p < 0.001 |

- **Best configuration for polyp vs own healthy: an own-reference score from the person-corrected
  scArches model.** The all-cell query distance to own healthy cells reaches 0.95 / 0.90 (16/18,
  13/15 above 0.7). That is +0.26 / +0.12 over the 10-23 PCA baseline. It matches the supervised
  ceiling (0.94 / 0.92, no significant difference). Among healthy-only models, the own-reference
  error reaches 0.85 / 0.89. The choice is post hoc over about 30 scores (see the record).
- **Most of the gain comes from using the person's own healthy cells as the reference, not from
  the deep model.** The same own-reference distance in plain PCA gives 0.84 / 0.87. It beats the
  10-23 PCA (other people as reference) in 18/18 and 12/15 tests. The scArches distance adds about
  0.06–0.09 on top (p ≤ 0.001). Its error axis adds nothing over PCA for conventional polyps (13/18,
  p = 0.30), and +0.05 for serrated.
- **Models of other people's healthy cells stay weak.** In the four recon runs, AUROC for polyp vs
  own healthy is 0.62–0.79 (conventional) and 0.49–0.73 (serrated). The built-in calibrated error
  is the best of them for conventional polyps: 0.79 with `all`, 0.76 with `hvg_all`. A plain
  50-PC kNN in a pooled-HVG space (0.82 / 0.74) beats every recon score on this contrast.
- **New cells.** The two-score split from 10-24 holds in all four gene sets.
  - Depth-adjusted error finds ASC: 0.76–0.80 (best label-free, above the classifier's 0.72), and
    is at chance for SSC (0.42–0.53).
  - Latent distance finds SSC: 0.81–0.89 vs 0.57–0.69 for ASC.
  - PCA-kNN is about as good on both (0.75 / 0.84). The VAE distance beats it on SSC only
    insignificantly (p = 0.34), and the depth-adjusted error ties it on ASC (p = 0.12).
  - The person-calibrated own-reference scores do **not** improve ASC (0.59–0.66).
- **Pooled-HVG vs all genes.** For error, `all` ≥ `hvg_all` ≥ `detected` > `hvg` with the built-in
  calibration (conventional 0.79 / 0.76). For distance, `hvg_all` is the best gene set
  (SSC 0.89). Neither gene choice helps serrated polyp-vs-healthy beyond 0.73.
- **Transfer holds.** DIS → VAL transfer is within about ±0.05 of LOPO on the same VAL people for
  every own-reference score (e.g. 0.96 / 0.88 vs 0.91 / 0.89).
- **Negative — the specimen floor.** Every score separates two *healthy* specimens of the same
  person: folded AUROC median 0.55–0.67 (`d1_specimen.tsv`). The cleaner PCA control (reference
  from one healthy specimen only; `DET/specimen_control.tsv`) gives a median of **0.74** (0.60–0.87,
  17 people). The polyp scores 0.86 in that control (0.58–0.94) and beats the second healthy
  specimen in 14 / 18 contrasts (median +0.12); it does not in HTA11_5216, HTA11_83, HTA11_546 and
  HTA11_7862. So a large part of any "polyp vs own healthy" AUROC can be specimen / processing-batch
  (or biopsy-site) difference. Only the new-cell AUROC (within one specimen) is free of it.
- **Negative — person failures.**
  - Best label-free score (all-cell distance, own ref.): HTA11_10167 serrated 0.50, HTA11_6025
    0.60, HTA11_5216 0.63, HTA11_7469 0.65.
  - Healthy-only own-reference error: HTA11_78 0.46, HTA11_6025 0.54, HTA11_5216 0.55,
    HTA11_7862 0.63, HTA11_10167 0.65.
  - Most of these are the few-new-cell polyps of 10-23. HTA11_78 (33 % ASC) is the exception.

## 2026-12-04 — Detect D2: per-person conformal p-values and FDR control

Conformal p-value per cell from a random half of the person's own healthy cells (seed crc32 of the
donor ID). In query runs this is half of the saved scored healthy half: median calibration size
378 conventional / 295 serrated, vs 755 / 590 in recon runs. BH is applied within each person ×
route test. FPR = share of the held-out healthy half flagged. Source: `DET/d2_summary.tsv`,
`DET/d2_tests.tsv`; specimen null `DET/d2_specimen_null.tsv`.

**Validity.** The share of held-out healthy cells with p ≤ 0.05 pools to 0.041–0.061 over all
configurations (nominal 0.05). Pooled FPR at BH 10 % is 0.002–0.042, at BH 5 % 0.000–0.020. The
maximum per person is 0.13 (query all, conventional, BH 10 %). Healthy cells are flagged at or
below the nominal level.

Primary configuration, chosen post hoc in D1: query `healthy`, depth-calibrated error, own
reference. LOPO medians over people (n = 18 / 15). The "zero" column counts tests where BH flags
nothing.

| Route | BH | FPR, healthy (pooled) | Polyp flagged | New cells (ASC / SSC) flagged | Other polyp cells flagged | Tests with zero flags | FDP (median) |
|---|---|---|---|---|---|---|---|
| conventional | 5 % | 0.000 (0.015) | 0.09 | 0.45 | 0.08 | 9 / 18 | 0.013 |
| conventional | 10 % | 0.022 (0.034) | 0.29 | 0.59 | 0.25 | 6 / 18 | 0.024 |
| serrated | 5 % | 0.008 (0.013) | 0.38 | 0.77 | 0.28 | 5 / 15 | 0.008 |
| serrated | 10 % | 0.042 (0.040) | 0.67 | 0.95 | 0.55 | 3 / 15 | 0.028 |

All configurations at BH 10 %, LOPO, as median share flagged: polyp / new cells (route's) / pooled
healthy FPR.

| Configuration | Axis | Conventional | Serrated |
|---|---|---|---|
| query healthy | error (own ref.) | 0.29 / 0.59 / 0.034 | 0.67 / 0.95 / 0.040 |
| query healthy | distance (own ref.) | 0.00 / 0.00 / 0.006 | 0.00 / 0.00 / 0.008 |
| query healthy | Cauchy (error + distance) | 0.20 / 0.55 / 0.029 | 0.58 / 0.92 / 0.036 |
| query all | all-cell distance (own ref.), one axis | **0.72 / 0.92 / 0.035** | 0.52 / **0.97** / 0.031 |
| PCA own ref. | distance, one axis | 0.00 / 0.00 / 0.017 | 0.00 / 0.00 / 0.013 |
| recon all | calibrated error | 0.02 / 0.28 / 0.019 | 0.13 / 0.38 / 0.010 |
| recon all | distance | 0.00 / 0.00 / 0.004 | 0.00 / 0.00 / 0.005 |
| recon all | Cauchy | 0.00 / 0.00 / 0.010 | 0.13 / 0.37 / 0.011 |
| recon hvg_all | calibrated error | 0.02 / 0.19 / 0.015 | 0.13 / 0.56 / 0.017 |
| recon hvg_all | Cauchy | 0.00 / 0.00 / 0.011 | 0.00 / 0.27 / 0.014 |
| recon detected | adjusted error (fit on calibration half) | 0.00 / 0.14 / 0.011 | 0.00 / 0.00 / 0.001 |

Transfer (query `healthy` error, BH 10 %): conventional 0.00 / 0.74 / 0.034; serrated 0.25 / 0.81 / 0.027.

Uncorrected view: share beyond the 95th percentile of own healthy (p ≤ 0.05), primary
configuration. Polyp 0.42 / 0.67, new cells 0.61 / 0.96, other polyp cells 0.35 / 0.53. The
held-out healthy half is at 0.05 by construction.

Per person, primary configuration, BH 10 % (`d2_tests.tsv`). Polyps with zero flags:
- conventional: HTA11_104, 6025, 7469, 7862, 78, 9408
- serrated: HTA11_10167, 5216, 83

Most of these have few new cells (ASC 0.1–0.5 % in 7469 / 7862, SSC 0–0.1 % in 5216 / 83). The
exceptions are HTA11_78 (33 % ASC, AUROC 0.46) and HTA11_9408 (59 % ASC, only 140 polyp cells).
Highest: HTA11_866 0.91, HTA11_6134 0.92, HTA11_6818 0.84, HTA11_696 0.84, HTA11_411 0.83.

- **Calibration works.** Conformal p-values from the person's own healthy cells are valid. At BH 5 %
  / 10 % the healthy false-positive rate stays at or below nominal in every configuration, and the
  FDP among flagged cells has a median of 0.3–6 % (1–3 % in the primary configuration).
- **Final score.** The calibrated error of the person-corrected healthy model, conformalised on own
  healthy cells, flags a median 95 % of SSC and 59 % of ASC at 10 % FDR. Healthy cells flagged:
  3–4 %. It flags 29 % / 67 % of all polyp cells; the non-new polyp cells are flagged less (25 % /
  55 %).
- **Negative — the Cauchy combination does not help.** The distance axes give AUROC 0.73–0.95 but
  rarely produce small enough p-values. At BH 10 %, nothing is flagged in 13–16 of 18 conventional
  tests (recon, query healthy, PCA own ref.); the exception is `query all` (7 / 18).
  Averaging them in dilutes the error axis (ASC 0.59 → 0.55, SSC 0.95 → 0.92). Each axis alone is
  reported; the combined score is not the best.
- **The label-free all-cell distance flags most.** `query all` (all-cell distance, own ref.) flags
  the most cells (ASC 0.92, SSC 0.97, polyp 0.72 / 0.52) at the same FPR (0.035 / 0.031). Its model
  saw other people's polyp cells (unlabelled), and the person's own polyp cells entered their query
  fit.
- **Negative — BH is all-or-nothing per person.** In 3–9 primary tests per route nothing is flagged;
  otherwise usually more than 20 %. Polyps whose cells lie just outside the healthy bulk (low new-cell
  share) give no BH discoveries.
- **Negative — the binomial specimen call is not specific.** A one-sided binomial test of the share
  beyond the 95th percentile calls 17/18 conventional and 14/15 serrated polyps (primary). It calls
  0 of the held-out healthy halves. But it also calls a person's *second healthy specimen* in 7 / 17
  (primary error axis) and in 5–12 / 17 across configurations. In those second specimens the median
  share beyond the 95th percentile is only 0.04–0.09, vs 0.42–0.67 for polyps. At the cell level,
  BH 10 % flags a median of 0 % of the second healthy specimen in every configuration. Exceptions:
  in recon `all` / `hvg_all`, the error axis flags part of the second specimen in 3 / 2 people,
  up to 58 % / 73 % of it. These are healthy cells, so this is a real false-positive mode when the reference is
  another specimen.

## 2026-12-04 — Detect D3: benchmark (PCA-kNN baseline, supervised ceiling)

New job 455557 (`detect_supervised.py`). One fold per held-out person within each object, plus the
DIS-trained model scored on VAL. Per fold: 2,000 pooled HVGs on the training people's cells
(≤ 60k), 50 PCs, then
- logistic regression healthy vs polyp, class-balanced, using labels;
- PCA-kNN to training healthy cells;
- the PCA twin of the own-reference distance, on the exact query split.

Per-cell scores: `DET/supervised_cells.tsv.gz`. Metrics are in the D1 table (rows D3).

| Score | Conventional | Serrated | Transfer (conv / serr) |
|---|---|---|---|
| 10-23 PCA-kNN (healthy HVG, 30 PCs) | 0.69; new 0.67 | 0.78; new 0.79 | — |
| D3 PCA-kNN (pooled HVG, 50 PCs) | 0.82; new 0.75 | 0.74; new 0.84 | 0.82 / 0.70 |
| D3 PCA distance, own ref. | 0.84; new 0.74 | 0.87; new 0.80 | 0.84 / 0.80 |
| best label-free (query all all-cell distance, own ref.) | 0.95; new 0.66 | 0.90; new 0.87 | 0.96 / 0.88 |
| best label-free new cells | 0.80 (hvg_all adjusted error) | 0.89 (hvg_all distance) | — |
| supervised ceiling (labels) | 0.94; new 0.72 | 0.92; new 0.91 | 0.99 / 0.81 |

- **The best label-free score reaches the supervised ceiling** on polyp vs own healthy: 0.95 vs
  0.94 and 0.90 vs 0.92, with no significant difference. But it needs the person's own healthy cells
  as a reference; the classifier does not.
- **The classifier is not a ceiling for the new cells.** It was trained on polyp vs healthy, not on
  ASC. ASC: 0.72, below the depth-adjusted VAE error (0.76–0.80). SSC: 0.91, the highest of all.
  The best label-free SSC score is 0.89 (`hvg_all` distance).
- **PCA is as good as the VAE** for ASC (PCA-kNN 0.75 vs adjusted error 0.78, p = 0.12) and for SSC
  (PCA-kNN 0.84 vs VAE distance 0.89, p = 0.34). On polyp vs own healthy, PCA with the own reference
  (0.84 / 0.87) is within 0.03–0.11 of the best VAE score.
- A better baseline space alone (pooled HVG, 50 PCs vs healthy HVG, 30 PCs) lifts the conventional
  PCA-kNN from 0.69 to 0.82 (18/18 tests, p < 0.001). Part of the earlier "VAE does not beat PCA"
  gap was the baseline's gene choice.

## 2026-12-04 — Detect D4: genes the healthy model cannot rebuild

Per held-out person × route: the 30 genes whose excess deviance rises most from own healthy to polyp
(`recon_genes_{all,detected,hvg_all}.tsv`). DE hit = padj < 0.05 and |log2FC| > 1 in the paired DE,
`de_{DIS,VAL}_{route}_all.tsv`. "Other cohort" = DE of the other object, so it contains none of the
person's cells. Random expectation: genes of the same expression decile (DE-table baseMean).
Baselines without a model: per-person pseudobulk top 30 by |log2 CPM fold change| or |CPM
difference|. Source: `DET/d4_summary.tsv`, `DET/d4_tests.tsv`, `DET/d4_top_genes.tsv`.

Median person, share of top-30 genes that are DE hits (tested genes):

| Ranking | Same cohort conv / serr | Other cohort conv / serr | Random, other cohort conv / serr | Noise share conv / serr |
|---|---|---|---|---|
| VAE all genes | 0.42 / 0.60 | 0.32 / 0.59 | 0.08 / 0.03 | 0.13 / 0.07 |
| VAE detected | 0.40 / 0.55 | 0.37 / 0.55 | 0.09 / 0.03 | 0.13 / 0.10 |
| VAE 2,000 pooled HVG | 0.50 / 0.55 | 0.42 / 0.57 | 0.08 / 0.03 | 0.07 / 0.07 |
| pseudobulk fold change | **0.63 / 0.70** | **0.50 / 0.57** | 0.08 / 0.03 | 0.10 / 0.10 |
| pseudobulk count difference | 0.13 / 0.30 | 0.34 / 0.23 | 0.10 / 0.02 | 0.23 / 0.20 |

Every person beats the random rate in every VAE run: 18/18 and 15/15, same and other cohort.
Consensus genes (in ≥ 3 people's top 30) that are DE hits in either cohort:
- `all`: 53 genes, 53 % (conventional); 43 genes, 77 % (serrated)
- `hvg_all`: 64 genes, 53 %; 48 genes, 77 %
- pseudobulk fold change: 71 % / 76 %

People with each gene in their top 30, `all` run, conventional 18 / serrated 15 (* = DE hit):
- **conventional:** S100P 13*, ID1 12, REG4 11*, LINC00486 10, DEFA5 9*, REG1A 8*, LCN2 8*,
  REG1B 8*, S100A6 7, DEFA6 7*, REG3A 7*, **NKD1 7***, TGFBI 6*, CEMIP 5*, **APCDD1 5***, PITX1 5*.
  In `hvg_all`: CLDN2 8*, **BMP4 7***, NKD1 7*.
- **serrated:** S100P 13*, REG4 12*, S100A6 12*, **TFF1 12***, MUC2 10*, KLK10 9*, S100A11 9*,
  **MUC5AC 9***, TIMP1 9*, KRT19 8*, SERPINB5 7*, PITX1 7*, **CTSE 6***, **AQP5 6***, AGR2 6*.
  In `hvg_all`: CLCA1 8*, MUC17 6*.

- **The healthy model's residual recovers the paired-DE biology** without cohort DE or cell-type
  labels. 32–42 % (conventional) and 55–59 % (serrated) of a person's top-30 genes are DE hits in
  the *other* cohort, vs 3–9 % expected (4–20× over random). The lists carry Wnt targets for
  conventional polyps (NKD1, APCDD1, BMP4; CLDN2 in `hvg_all`) and gastric / metaplasia genes for
  serrated ones (TFF1, MUC5AC, CTSE, AQP5, MUC17). This matches 10-24 and Chen 2021.
- **Negative — a simple per-person fold change does at least as well.** The pseudobulk log fold
  change of the person's polyp vs own healthy rediscovers 0.50 / 0.57 (other cohort), vs 0.32–0.42 /
  0.55–0.59 for the VAE. On this measure the healthy model adds no gene information over a fold
  change. The gene ranking also uses which of the person's specimens is the polyp, so it is not
  fully label-free.
- Noise: unnamed loci (ENSG…), ambient immunoglobulin and haemoglobin (IGKC, IGLC2/3, HBB, HBA2) and
  housekeeping genes (EEF1A1, ACTB, B2M) make up a median 7–13 % of a top-30 list. Two frequent
  top genes are not DE hits:
  - **LINC00486** (10/18 conventional, 5/15 serrated in `detected`), also among the top CPM
    differences in both routes. Probably a specimen / technical signal.
  - **ID1** (12/18 conventional). Not a hit at |log2FC| > 1.
  Neither should be read as polyp biology without a check.

# Predict arm — results (P1–P4)

Week ending 2026-12-04. Question: does a person's own healthy lining add information about their
polyp beyond the average polyp of other people? Decisions and leakage notes:
[predict.record.md](12_04_record.md). All tables live in `/nfs-stor/yuqi.lei/HTA11/derived/predict/`
(below: `predict/`). Units: 33 person × route tests (18 conventional, 15 serrated; HTA11_6801 under
both), the same 33 as the 10-23 flow run. Sign tests are two-sided with ties dropped. "Swap" = the
same predictor started from another held-out person's healthy cells.

**Answer.** Only a little, and almost all of it is the person's overall offset.
- The own healthy lining is closer to the own polyp than another person's lining (gene space 27 / 33).
- A polyp keeps about 40 % of its person's healthy offset. Adding that share to other people's
  polyps is the only predictor that beats other people's polyps (gene space 23 / 33, p = 0.035;
  pseudobulk 24 / 33, p = 0.014; both exploratory, rung added post hoc).
- The gain sits mostly in polyps that barely changed. It vanishes once the person effect is removed
  (scVI: λ 0.11, 12 / 33).
- How a polyp changes (flow, mean shift, the polyp − healthy shift, the new-cell share) is not
  predicted beyond the population by any method, conditioned or not.
Figures: `figures/fig26_predict_ladder.png` (P1–P3), `figures/fig27_predict_direct.png` (P4).

Jobs (all finished; no tracebacks in the logs; `sacct` down, checked with `squeue` and logs):
- 455551 `sbatch scripts/predict_ladder.sh pca,scvi,scvi_saved --test` (test, 1 fold/object).
- 455560 / 455561: first full P1 runs; superseded (455561 cancelled) after the "pop + shrunk offset"
  rung was added. The numbers below come from the reruns.
- **455564** `sbatch scripts/predict_ladder.sh pca,scvi_saved` → `predict/predict_cells_{pca,scvi_saved}.tsv`.
- **455565** `sbatch scripts/predict_ladder.sh scvi` → `predict/predict_cells_scvi.tsv`.
- 455558 `sbatch scripts/predict_direct.sh --test`; 455562 cancelled (rung added);
  **455566** `sbatch scripts/predict_direct.sh` → `predict/direct_{units,loo,perm,skill,ladder,transfer}.tsv`.
- Summaries (seconds, login node): `python scripts/predict_summary.py predict/` →
  `predict_ladder_summary.tsv`, `predict_swap_summary.tsv`, `direct_summary.tsv`,
  `direct_ladder_summary.tsv`, `direct_transfer_summary.tsv`.
- Figures: `python scripts/make_predict_figures.py predict/ figures` → `figures/fig26_predict_ladder.png`,
  `figures/fig27_predict_direct.png`.

## 2026-12-04 — Predict P1: baseline ladder with a swapped-person null (gene space)

Design: grouped folds, 4 paired people held out per fold (DIS 5 folds, VAL 3). Everything is fitted
on training people only. Space: 30 PCs of 2,000 per-fold HVGs. Score: unbiased energy distance to the
person's real polyp cells (≤ 1,500); lower is better. "pop + shrunk offset" was added after the first
PCA run (see record); λ is fitted on training people only (median 0.40, range 0.29–0.90 over folds).
Source: `predict/predict_ladder_summary.tsv` (space = pca, subset = all) and `predict/predict_swap_summary.tsv`.

| Predictor (start = own healthy) | Median distance | Closer than population: conv / serr / all | Sign p (all) | Own start better than mean of 3 swaps (all) | Swap rank p |
|---|---|---|---|---|---|
| population (others' polyps) | 0.209 | — | — | — | — |
| identity (healthy unchanged) | 0.289 | 5 / 6 / 11 | 0.080 | 27 / 33 | 0.0005 |
| mean shift | 0.223 | 7 / 7 / 14 | 0.49 | 25 / 33 | 0.002 |
| pop + own offset | 0.218 | 6 / 5 / 11 | 0.080 | 27 / 33 | 0.001 |
| **pop + shrunk own offset** | **0.187** | **12 / 11 / 23** | **0.035** | **28 / 33** | 0.001 |
| flow | 0.254 | 7 / 5 / 12 | 0.16 | 21 / 33 | 0.081 |
| flow + growth | 0.254 | 7 / 5 / 12 | 0.16 | 20 / 33 | 0.11 |
| cond flow (P3) | 0.234 | 7 / 4 / 11 | 0.080 | 26 / 33 | 0.0009 |
| cond flow + growth (P3) | 0.239 | 7 / 4 / 11 | 0.080 | 25 / 33 | 0.002 |

Swap rank p: one-sided Monte Carlo test that the own start's mean rank among own + 3 swaps
(expected 2.5) is lower than chance. Right-route flow + growth closer than wrong-route: 26 / 33
(conv 15 / 18, serr 11 / 15; sign p = 0.001).

Sensitivity, polyps with ≥ 5 % new cells (25 tests; `subset = new>=5%`): population median 0.168;
pop + shrunk offset beats it 15 / 25 (p = 0.42); every other rung 3–9 / 25; flow + growth 8 / 25.
The shrunk offset beats population in all 8 polyps with < 5 % new cells (`predict_cells_pca.tsv`).

- Reproduces the 10-23 negative under the new design: the flow beats "other people's polyps" in
  12 / 33 (10-23: 8 / 33). The 10-23 population also used polyp-only donors and a slightly larger
  training set, so the two counts are not strictly comparable.
- **The person adds something, but it is small.** In gene space, every rung that starts from the
  own healthy lining is closer to the own polyp than the same rung started from another held-out
  person (identity 27 / 33, pop + offset 27 / 33, p ≤ 0.002). So the healthy lining carries
  information about the polyp that is specific to the person.
- **The full person offset hurts. Part of it helps.** Adding the whole healthy offset to the
  population polyp makes it worse (11 / 33). Adding about 40 % of it (λ from training people) is the
  only predictor that beats the population: 23 / 33, p = 0.035, median 0.187 vs 0.209. The win comes
  mostly from polyps that barely changed (8 / 8 with < 5 % new cells; 15 / 25 otherwise, n.s.).
  This rung was added after seeing the first run (see record), so p = 0.035 is exploratory.
- **Negative:** no flow (plain or conditioned) beats the population; mean shift does not either (14 / 33).

## 2026-12-04 — Predict P2: the same ladder in the person-corrected scVI latent

Same folds, predictors and scoring as P1, in two person-corrected spaces. **scvi** (main, no leakage):
scVI with donor as batch key (2 layers, 10 latent, NB, 300 epochs in all 8 folds), refitted per fold
on training people's cells plus the held-out people's healthy cells only. Held-out polyps are
embedded afterwards. **scvi_saved** (leaky; sensitivity only): the 10-23 latent, trained on all cells
including the held-out polyps. Sources: `predict/predict_ladder_summary.tsv`, `predict/predict_swap_summary.tsv`
(space = scvi / scvi_saved, subset = all, route = both); λ from `predict/predict_cells_scvi.tsv`.

| Predictor | scvi: median distance | scvi: beats population (conv / serr / all) | scvi: own better than swaps (rank p) | scvi_saved: beats population | scvi_saved: own better than swaps (rank p) |
|---|---|---|---|---|---|
| population | 0.243 | — | — | — | — |
| identity | 0.351 | 4 / 5 / 9 (p = 0.014) | 24 / 33 (0.0004) | 7 / 33 | 17 / 33 (0.44) |
| mean shift | 0.275 | 7 / 5 / 12 (0.16) | 21 / 33 (0.031) | 5 / 33 | 16 / 33 (0.32) |
| pop + own offset | 0.334 | 5 / 3 / 8 (0.005) | 23 / 33 (0.043) | 4 / 33 | 17 / 33 (0.44) |
| pop + shrunk own offset | 0.258 | 4 / 8 / 12 (0.16) | 16 / 33 (0.82) | 13 / 33 | 15 / 33 (0.68) |
| flow + growth | 0.279 | 7 / 4 / 11 (0.080) | 24 / 33 (0.015) | 4 / 33 | 15 / 33 (0.44) |
| cond flow + growth | 0.346 | 7 / 2 / 9 (0.014) | 21 / 33 (0.059) | 4 / 33 | 17 / 33 (0.78) |

Right-route flow + growth closer than wrong-route: scvi 24 / 33 (p = 0.014); scvi_saved 21 / 33.
λ (person offset carried into the polyp, training people): scvi median 0.11 (range −0.27 to 0.55
over 16 fold × route fits) vs 0.40 (0.29–0.90) in gene space.

- **Negative:** in the person-corrected space, nothing beats other people's polyps. The best rungs
  are 12 / 33 (mean shift, shrunk offset); the flow is 11 / 33.
- **Most of the person's carry-over is removed by the person correction.** λ drops from 0.40 to 0.11,
  and the shrunk-offset rung no longer favours the own start (16 / 33, p = 0.82). The own-start
  advantage that remains is smaller than in gene space (identity 24 / 33 vs 27 / 33). This fits the
  10-23 finding that healthy cells still have 4× chance same-person neighbours after correction.
- Person and processing batch are the same thing in this data (one batch per specimen), so the
  carry-over removed here cannot be called biology or batch.
- The leaky saved latent removes all own-start advantage (identity 17 / 33). Every healthy-based rung
  is much worse than the population there (4–7 / 33), so it is not a usable evaluation space.

## 2026-12-04 — Predict P3: flow conditioned on the person's healthy composition

Same runs and folds as P1. Conditioning vector: healthy shares of STM, TAC and GOB plus 2 PCs of the
person's mean healthy cell, fixed in advance. Source: `predict/predict_ladder_summary.tsv`.

| Space | Route | Beats population: plain / conditioned flow (+ growth) | Conditioned closer than plain | New-share r (Pearson): plain → conditioned | New-share MAE: population / plain / conditioned |
|---|---|---|---|---|---|
| pca | conventional | 7 / 7 of 18 | 10 / 18 | −0.23 → **+0.26** | 0.269 / 0.241 / 0.198 |
| pca | serrated | 5 / 4 of 15 | 8 / 15 | −0.47 → −0.48 | 0.247 / 0.294 / 0.273 |
| pca | both | 12 / 11 of 33 | 18 / 33 (p = 0.73) | −0.28 → −0.11 | 0.259 / 0.265 / 0.232 |
| scvi | conventional | 7 / 7 of 18 | 7 / 18 | −0.12 → −0.03 | 0.266 / 0.236 / 0.244 |
| scvi | serrated | 4 / 2 of 15 | 5 / 15 | −0.38 → −0.45 | 0.241 / 0.289 / 0.276 |
| scvi | both | 11 / 9 of 33 | 12 / 33 (p = 0.16) | −0.15 → −0.10 | 0.255 / 0.260 / 0.258 |

- **Negative:** conditioning does not make the flow beat the population (gene space 11 / 33 vs 12 / 33
  for the plain flow; scVI 9 / 33 vs 11 / 33). It is not closer than the plain flow (18 / 33; scVI 12 / 33).
- The predicted new-cell share now goes the right way in conventional polyps (r = +0.26, Spearman
  +0.27; was −0.23), and its error drops (MAE 0.198 vs 0.241). Not in serrated polyps (r −0.48).
  Over both routes r = −0.11 (was −0.28). In the scVI space the conventional gain is gone
  (−0.12 → −0.03). 18 conventional people, no planned test of r, and the result does not repeat across
  spaces, so read it as a direction, not a result.
- The population baseline has r = −0.42 against the real share. That is the leave-out artefact
  noted on 10-23: holding out a person with many new cells lowers the pool's share.

## 2026-12-04 — Predict P4: direct test without a flow (pseudobulk, leave-one-person-out)

Units: 33 person × route; DIS and VAL pooled within route; every quantity centred per object on
training units. Ridge (alpha by inner LOO on training units) from healthy features: comp (5 state
shares), pb (3 healthy pseudobulk PCs) or both. Skill = 1 − ΣSSE(ridge) / ΣSSE(training mean); > 0
beats the population mean. Null: 500 permutations of the healthy ↔ polyp pairing within
route × object. Sources: `predict/direct_skill.tsv`, `predict/direct_summary.tsv`.

| Target | Route | Features | Skill | Null 95th pct | Perm p | Ridge closer than mean (people) |
|---|---|---|---|---|---|---|
| new-cell share | conventional | both | 0.161 | 0.143 | 0.050 | 10 / 18 |
| new-cell share | conventional | comp | −0.014 | 0.192 | 0.25 | 10 / 18 |
| new-cell share | serrated | both | −0.311 | 0.142 | 0.33 | 6 / 15 |
| new-cell share | serrated | comp | −0.247 | 0.137 | 0.52 | 4 / 15 |
| polyp profile (2,000 genes) | conventional | comp | **0.156** | 0.001 | **0.002** | 11 / 18 |
| polyp profile | conventional | both | 0.112 | 0.005 | 0.002 | 9 / 18 |
| polyp profile | serrated | comp | −0.033 | 0.003 | 0.52 | 6 / 15 |
| polyp profile | serrated | both | −0.045 | −0.005 | 0.49 | 7 / 15 |
| polyp − healthy shift | conventional | both | 0.003 | 0.135 | 0.53 | 8 / 18 |
| polyp − healthy shift | serrated | both | −0.021 | 0.154 | 0.78 | 6 / 15 |
| polyp profile within ABS | conventional | comp | 0.103 | 0.002 | 0.002 | — |
| shift within ABS / GOB / TAC | conventional | both | 0.005 / −0.055 / −0.091 | 0.08–0.11 | 0.45 / 0.92 / 0.97 | — |
| shift within ABS / GOB / TAC | serrated | both | −0.070 / −0.089 / −0.071 | 0.05–0.10 | 0.82 / 0.83 / 0.70 | — |

All 54 route × target × feature skills are in `direct_skill.tsv`. Seven have perm p ≤ 0.05: six
conventional (polyp profile with comp / both / pb, ABS polyp profile with comp / both, new-cell share
with both) and one serrated (GOB polyp profile, pb, p = 0.032). With 500 permutations the smallest
attainable p is 0.002, so nothing can pass a Bonferroni threshold over 54 tests (0.0009). Read these
as exploratory. New-cell share, Spearman of prediction vs truth (both features): conventional +0.32,
serrated −0.81; training-mean baseline −0.84 / −0.75 (leave-out artefact).

Pseudobulk ladder (no fitting except λ; `direct_ladder_summary.tsv`): distance to the real polyp
log-CPM (2,000 genes). Swapped starts = all other people of the same object with ≥ 100 healthy cells
(~21 per test).

| Predictor | Median distance | Beats population mean: conv / serr / all | Sign p | Own rank among ~22 starts (expected 11.3) | Rank p |
|---|---|---|---|---|---|
| population mean | 25.0 | — | — | — | — |
| own healthy | 30.0 | 8 / 6 / 14 | 0.49 | 4.97 | < 0.0001 |
| own healthy + mean shift (= pop + full offset) | 26.6 | 10 / 6 / 16 | 1.0 | 4.55 | < 0.0001 |
| **pop + shrunk own offset** | **23.5** | **13 / 11 / 24** | **0.014** | 4.15 | < 0.0001 |

λ (training units): DIS conventional 0.51, VAL conventional 0.76, serrated 0.39 / 0.40. With ≥ 5 % new
cells: 16 / 25 (p = 0.23).

DIS → VAL (fit on DIS, predict the 7 + 6 VAL units; `direct_transfer_summary.tsv`): new-cell share,
comp features, conventional 6 / 7 closer than the DIS mean (skill 0.37, r = +0.72); serrated 2 / 6
(skill −0.29). Shift: conventional both 7 / 7 (skill 0.08, sign p = 0.016); serrated both 0 / 6
(skill −8.7; alpha hit the grid floor, 0.01, and the 8-feature fit on 9 DIS units extrapolates).

- **The conventional polyp profile is partly predictable from the person's healthy lining**
  (skill 0.16, perm p = 0.002), beyond the population mean. It wins in only 11 / 18 people, so a few
  people carry it. It does not hold in serrated polyps (p = 0.52).
- **Negative:** the polyp − healthy *change* is not predictable from the healthy lining, overall or
  within ABS, GOB or TAC (all perm p ≥ 0.13). What carries over is the person's baseline, not how the
  polyp changes.
- **Negative:** the new-cell share is not predictable in a way that holds up: conventional both
  p = 0.050 with 10 / 18 wins; serrated worse than the mean; DIS → VAL conventional 6 / 7 rests on 7
  people.
- The same shrunk-offset result as P1 appears at pseudobulk level, independently: 24 / 33,
  p = 0.014. The own healthy is closer than ~17 of ~21 other people's (rank 4.2).

# Map arm — results (final sprint, week ending 2026-12-04)

Common to both sections below. Data: 7 Visium polyp captures (OSF `ST_master`, all spots in tissue),
6 people, all also in our scRNA. Only 4 captures have `normal_mucosa` spots (8270_1, 8270_2, 8270_3,
8270_5), and in only 2 of them (8270_2, 8270_5) does normal lining touch the polyp. The section is
the unit. Every number is per section. Spot AUCs are descriptive because neighbouring spots are not
independent, so no spot-level p-value is used as a result.

- Run: `sbatch scripts/map_analysis.sh` (job **455550**; `--test` job 455545 on the 4 labelled
  sections gave the same numbers) → `/nfs-stor/yuqi.lei/HTA11/derived/map/`. Logs:
  `/nfs-stor/yuqi.lei/HTA11/logs/map_analysis_455550.{out,err}`. The `.err` holds warnings only.
- Figures: `/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_map_figures.py
  /nfs-stor/yuqi.lei/HTA11/derived/map figures` (about 5 s on the login node) →
  `figures/fig28_map_borders.png`, `figures/fig29_map_signals.png`.
- Inputs were all saved earlier, and no model was retrained: DestVI shares from job 338316
  (`derived/visium_mapping/props_*_{same,other}.tsv.gz`), marker-gene scores from job 332760
  (`derived/visium/marker_calls_spots.tsv.gz`), DIS gene-set scores from job 325109
  (`derived/visium/spots_*.tsv.gz`), and the authors' `cnv_score` and NMF columns (`ST_master` obs).
- Signal names (higher = more polyp in every case): **purity** = DestVI ASC + SSC share; **route
  cell** = DestVI share of the section's own new state (ASC for TA/TVA, SSC for SSL/HP); **own** =
  reference built from the person's own cells; **other** = reference built from other people only;
  **marker** = marker-gene polyp_score; **gene set** = DIS conventional_up or serrated_up score by
  route; **CNV** = `cnv_score`; **NMF** = SSC program for serrated sections and STM program for
  conventional ones (the files have no ASC program). "Smoothed" = mean over the spot and its 6
  hex neighbours.
- Thresholds: **Otsu** is computed on that section's own spot values with no labels. **LOSO** is
  the median Youden threshold of the other labelled sections.

## 2026-12-04 — Map: M1, purity against the pathologist's outline

Source: `derived/map/map_signal_metrics.tsv` (signals `new_same`, `new_other`).

### Purity (ASC + SSC share), adenoma vs normal_mucosa spots

| Section (person, route) | Adenoma / normal spots | AUC own | AUC own, smoothed | AUC other | AUC other, smoothed | Otsu Dice own, smoothed | Otsu bal. acc. own, smoothed | Muscle/lymphoid called polyp (own, smoothed) |
|---|---|---|---|---|---|---|---|---|
| 8270_1 (07862, conv.) | 377 / 388 | 0.62 | 0.69 | 0.47 | 0.53 | 0.44 | 0.61 | 0 % |
| 8270_2 (10711, conv.) | 291 / 123 | 0.66 | 0.68 | 0.54 | 0.52 | 0.42 | 0.62 | 0 % |
| 8270_3 (07663, serr.) | 539 / 253 | 0.64 | 0.67 | 0.57 | 0.59 | 0.68 | 0.64 | 0 % |
| 8270_5 (06134, serr.) | 86 / 143 | 0.85 | 0.95 | 0.92 | 0.97 | 0.79 | 0.84 | — |

Without smoothing, Otsu Dice (own) is 0.48 / 0.28 / 0.63 / 0.65 and balanced accuracy is
0.60 / 0.56 / 0.61 / 0.68.

### Polyp-only sections (no normal spots; only sensitivity is defined)

Share of adenoma spots called polyp by own purity, smoothed:

| Section | Otsu | LOSO | Mean purity in adenoma, own / other |
|---|---|---|---|
| 7319_2 (08622, serr.) | 64 % | 76 % | 0.28 / 0.33 |
| 7319_3 (08622, serr.) | 52 % | 80 % | 0.30 / 0.31 |
| 7319_4 (01938, conv.) | 57 % | 81 % | 0.21 / 0.39 |

### LOSO threshold (fixed from the other sections)

It does not transfer for DestVI purity. In own purity on 8270_5, every adenoma value is about 0.002,
so LOSO sensitivity is 0 %. In other-people purity on 8270_1 and 8270_2, everything is about 0, so
LOSO calls nothing and balanced accuracy is 0.50. Source: the `*_loso` columns of
`map_signal_metrics.tsv`.

### Is `adenoma_border` intermediate?

Source: `map_border_intermediate.tsv`. Only 3 sections have border spots.

| Section | Edge spots | Own purity: normal / edge / adenoma | Intermediate? | AUC edge vs normal | AUC adenoma vs edge |
|---|---|---|---|---|---|
| 8270_1 | 29 | 0.138 / 0.160 / 0.253 | yes | 0.51 | 0.60 |
| 8270_2 | 30 | 0.021 / 0.027 / 0.076 | yes | 0.56 | 0.61 |
| 8270_3 | 9 | 0.196 / 0.104 / 0.267 | no (edge lowest) | 0.34 | 0.76 |

The edge spots sit close to normal, not halfway. With the other-people reference the edge is not
intermediate on any section. The marker score is intermediate on all 3 sections
(8270_3: 0.32 / 0.73 / 0.87).

### Purity against distance to the annotated boundary

Sources: `map_distance_summary.tsv` and `map_distance_bins.tsv`. Distance is signed and measured in
spot spacings (44.8 px); it is positive inside the polyp. Only the 2 contiguous sections can show
anything.

| Section | Normal spots ≤ 2 / > 5 spacings | Normal side, own: ≤ 2 vs > 5 | Normal side, other: ≤ 2 vs > 5 | ρ(distance, purity) normal side, own / other | Polyp side, own: ≤ 2 vs > 5 deep | ρ(depth, purity) polyp side, own |
|---|---|---|---|---|---|---|
| 8270_2 | 3 / 106 | 0.000 vs 0.024 | 0.000 vs 0.000 | −0.17 / −0.36 | 0.000 vs 0.082 | +0.22 |
| 8270_5 | 21 / 71 | 0.002 vs 0.002 | 0.152 vs 0.097 | +0.05 / −0.14 | 0.002 vs 0.002 | 0.00 |

On the normal side, negative ρ means more purity closer to the polyp.

- 8270_2: the polyp is purer away from its edge (ρ +0.22). On the normal side, lining next to the
  polyp holds no polyp-only cells. Only 3 normal spots lie within 2 spacings.
- 8270_5, other-people reference: normal spots near the polyp carry somewhat more SSC (0.15) than
  far ones (0.10). But the far normal spots already carry 0.10 SSC, so this is low specificity
  across the whole strip, and it is one section. The person's own reference shows nothing (all
  about 0.002).
- Smoothed values are not used for this question: smoothing mixes polyp spots into the normal
  spots at the boundary.

### Conclusions (M1)

- The purity of the person's own reference separates polyp from normal spots modestly:
  AUC 0.62–0.85, and 0.67–0.95 after hex smoothing.
- Smoothing over the 6 neighbours raises AUC in every section for own purity (+0.01 to +0.11). It
  also removes all own-purity polyp calls on muscle and lymphoid spots (0 % in 8270_1–8270_3).
- A label-free Otsu threshold draws the polyp only partly: Dice 0.42–0.79. On the two adenomas the
  predicted region is a core inside the outline (sensitivity 27–31 %, specificity 90–97 %).
  fig28, column 4.
- A threshold carried over from other sections fails for DestVI, because the purity scale changes
  with person and reference.
- The pathologist's edge spots are not clearly intermediate (2 / 3 sections, both near normal).
- No support for "lining next to the polyp carries polyp cells". The opposite holds in 8270_2, and
  8270_5 has a weak, non-specific other-reference gradient. Two sections cannot carry a field-effect
  claim either way.

## 2026-12-04 — Map: M2, which signal maps the polyp best

Source: `derived/map/map_signal_metrics.tsv`. AUC is adenoma vs normal_mucosa spots.

| Section | Marker | Purity own | Purity other | Route cell own | Route cell other | Gene set | CNV | NMF | Best |
|---|---|---|---|---|---|---|---|---|---|
| 8270_1 (conv.) | **0.66** | 0.62 | 0.47 | 0.64 | 0.47 | 0.64 | 0.46 | 0.44 (STM) | marker |
| 8270_2 (conv.) | 0.57 | **0.66** | 0.54 | 0.66 | 0.54 | 0.63 | 0.46 | 0.46 (STM) | purity own |
| 8270_3 (serr.) | 0.63 | 0.64 | 0.57 | **0.67** | 0.60 | 0.62 | 0.54 | 0.59 (SSC) | route cell own |
| 8270_5 (serr.) | 0.82 | 0.85 | 0.92 | 0.85 | 0.92 | **0.96** | 0.44 | 0.85 (SSC) | gene set |
| Smoothed: 8270_1 | **0.72** | 0.69 | 0.53 | 0.72 | 0.54 | 0.71 | 0.45 | 0.41 | marker |
| Smoothed: 8270_2 | 0.62 | 0.68 | 0.52 | 0.68 | 0.52 | **0.68** | 0.47 | 0.42 | gene set |
| Smoothed: 8270_3 | 0.67 | 0.67 | 0.59 | **0.72** | 0.63 | 0.65 | 0.52 | 0.61 | route cell own |
| Smoothed: 8270_5 | 0.89 | 0.95 | 0.97 | 0.96 | 0.97 | **0.99** | 0.46 | 0.91 | gene set |

### Supplementary AUCs (raw)

| Section | Shared up − down | Absorptive program (negated) |
|---|---|---|
| 8270_1 | 0.65 | 0.60 |
| 8270_2 | 0.48 | 0.42 |
| 8270_3 | 0.64 | 0.56 |
| 8270_5 | 0.93 | 0.40 |

### Best-signal counts

Over the 8 headline signals and the 4 labelled sections (`map_best_signal.tsv`):

| Metric | Raw | Smoothed |
|---|---|---|
| AUC | 1 each: marker, purity own, route cell own, gene set | gene set 2, marker 1, route cell own 1 |
| Otsu balanced accuracy | gene set 2, marker 1, route cell own 1 | — |
| Otsu Dice | marker 3, gene set 1 | marker 3, purity other 1 |

- The marker's Dice wins come from calling much of the tissue polyp. Its Otsu threshold also
  calls 51–94 % of muscle and lymphoid spots polyp; DestVI purity calls 0–17 %. The marker rule
  was designed for mucosa spots only.
- The top signals differ by ≤ 0.04 AUC in 8270_1, 8270_2 and 8270_3, so "best" is not a stable
  ranking.

### Own vs other-people reference

Source: `map_own_vs_other.tsv`.

| Section | Route-cell share in adenoma, own / other | AUC purity own / other | Own better? |
|---|---|---|---|
| 7319_2 (serr.) | 0.265 / 0.324 | no normal spots | — |
| 7319_3 (serr.) | 0.263 / 0.313 | no normal spots | — |
| 7319_4 (conv.) | 0.121 / 0.222 | no normal spots | — |
| 8270_1 (conv.) | 0.189 / 0.000 | 0.62 / 0.47 | yes |
| 8270_2 (conv.) | 0.076 / 0.000 | 0.66 / 0.54 | yes |
| 8270_3 (serr.) | 0.233 / 0.301 | 0.64 / 0.57 | yes |
| 8270_5 (serr.) | 0.002 / 0.364 | 0.85 / 0.92 | no |

- By AUC, the own reference is better in 3 / 4 sections, raw and smoothed. The other-people
  reference wins on serrated 8270_5.
- By level, the own reference puts more route cells in the polyp in only 2 / 7 sections, the two
  VAL adenomas. There, other people's cells place no ASC at all.
- On all 4 serrated sections, and on 7319_4 (conventional), the other-people reference gives the
  higher share.

### Route call per section

Source: `map_route_calls.tsv`. A call is "none" when both ASC and SSC average < 0.01.

| Section | Truth | Marker genes (share of called spots) | DestVI own | DestVI other |
|---|---|---|---|---|
| 7319_2 | serrated | serrated (92 %) ✓ | serrated ✓ | serrated ✓ |
| 7319_3 | serrated | serrated (73 %) ✓ | serrated ✓ | serrated ✓ |
| 7319_4 | conventional | conventional (99 %) ✓ | conventional ✓ | conventional ✓ |
| 8270_1 | conventional | conventional (95 %) ✓ | conventional ✓ | none |
| 8270_2 | conventional | conventional (98 %) ✓ | conventional ✓ | none |
| 8270_3 | serrated | serrated (84 %) ✓ | serrated ✓ | serrated ✓ |
| 8270_5 | serrated | serrated (92 %) ✓ | none (0.000 / 0.002) | serrated ✓ |
| **Total** | | **7 / 7** | **6 / 7** | **5 / 7** |

- The marker-gene result restates `derived/visium/marker_calls_summary.tsv` (job 332760) and
  matches it exactly.
- The DestVI calls come from adenoma spots. Calling from all in-tissue spots, with no spot labels
  at all, gives the same 6 / 7 and 5 / 7.

### Conclusions (M2)

- No signal dominates. Marker genes, own-reference DestVI and the DIS route gene set are close
  (AUC 0.57–0.68 on 8270_1–8270_3) and trade first place.
- 8270_5 is easy for every expression signal (0.82–0.99).
- The authors' `cnv_score` does not find the polyp: AUC 0.44–0.54, below 0.5 in 3 / 4 sections.
  Their NMF route program works only for serrated (SSC 0.59, 0.85). The STM program on adenomas is
  below chance (0.44, 0.46).
- The gene set's best result (8270_5, 0.96) is not independent: person 06134 is a DIS donor and so
  helped define the DIS signature. Person 01938 (7319_4) is in the same position.
- The person's own cells are needed to find ASC in the two VAL adenomas. For serrated polyps,
  other people's cells give higher SSC levels, and on 8270_5 also the better outline.
- Route per section: 7 / 7 by marker genes, 6 / 7 by own-reference DestVI, 5 / 7 by
  other-reference DestVI.

## 2026-12-04 — Extra E1: can a person's healthy lining alone tell which route their polyp took?

Classify route (conventional TA/TVA vs serrated SSL/HP) from the person's **healthy** specimens only.
The classified person's polyp cells are never read. Decisions and problems:
[e1.record.md](12_04_record.md).

- Code: `scripts/extra_route_from_healthy.py` (+ `scripts/extra_route_from_healthy.sh`).
  Run: `sbatch scripts/extra_route_from_healthy.sh [--test]` → `/nfs-stor/yuqi.lei/HTA11/derived/extra_e1/`.
  Test job **455610** (20 permutations, 111 s), full job **455616** (1,000 permutations per null,
  8 CPUs, 2,361 s). Logs: `/nfs-stor/yuqi.lei/HTA11/logs/extra_e1_455616.{out,err}`; `.err` is empty
  of errors.
- Figure: `/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_extra_e1_figure.py
  /nfs-stor/yuqi.lei/HTA11/derived/extra_e1 figures` (seconds) → `figures/fig33_route_from_healthy.png`.
- Inputs: `derived/pseudobulk/{DIS,VAL}_{specimens,composition,pb_specimen*,genes}.tsv/.npz`;
  pooled route sets from `derived/core/pooled/route_compare_POOL_all.tsv`.
- People: 32 = 18 conventional / 14 serrated (DIS 11 / 9, VAL 7 / 5). HTA11_6801 (TA + SSL, one
  shared healthy lining) is left out of every fit. HTA11_6182 (50 healthy cells) is kept and
  dropped in the `POOL_min100` sensitivity run.
- Evaluation: leave one person out, within DIS, VAL, pooled, inside proximal people and inside
  distal people. DIS → VAL trains on DIS and tests on VAL. Every model is an L2 logistic regression
  with a fixed C (no tuning). Two nulls with 1,000 permutations each, and the whole fold loop is
  refitted every time. **Global** shuffles route within cohort. **Within-site** shuffles route only
  within cohort × tissue, so the route–site link is kept. 95 % CIs come from 2,000 bootstraps over
  people. `r_` = features with site (7-level tissue) and cohort regressed out inside the fold.

### Route × site first (`e1_counts.tsv`, `e1_site_assoc.tsv`)

| Site | Conventional | Serrated (HP / SSL) |
|---|---|---|
| cecum | 2 | 2 (1 / 1) |
| ascending | 4 | 3 (0 / 3) |
| hepatic flexure | 1 | 0 |
| transverse | 4 | 1 (1 / 0) |
| **proximal total** | **11** | **6 (2 / 4)** |
| descending | 4 | 2 (2 / 0) |
| sigmoid | 2 | 5 (4 / 1) |
| rectum | 1 | 1 (1 / 0) |
| **distal total** | **7** | **8 (7 / 1)** |

HP/SSL split per site is from `e1_people.tsv`. Association without any cross-validation:

| Variable vs outcome | Test | Effect | p |
|---|---|---|---|
| proximal/distal vs route | Fisher | OR 0.48, Cramér's V 0.18 | 0.48 |
| 7-level tissue vs route | χ² | V 0.37 | 0.61 |
| sex vs route (female 4/18 conv, 7/14 serr) | Fisher | OR 0.29, V 0.29 | 0.14 |
| cohort vs route | Fisher | V 0.03 | 1.0 |
| proximal/distal vs HP/SSL (serrated only, 14) | Fisher | OR 14, V 0.56 | 0.09 |

- **In these 32 people site tells us little about route.** HP polyps sit distal and SSL polyps sit
  proximal, so the two serrated subtypes cancel out. The "serrated = proximal" confound holds for
  SSL vs HP, not for serrated vs conventional. Both routes appear in both site groups (proximal
  11 / 6, distal 7 / 8), so within-site evaluation was possible.

### Pooled, leave one person out (32 people; `e1_summary.tsv`, analysis `POOL`)

Primary tests are in bold (declared in the record before the full run; Bonferroni 0.0125).
"Null median" = median AUROC of the global null, i.e. chance under this procedure.

| Model | AUROC [95 % CI] | Bal. acc. | Null median | p global | Within-site null q95 | p within-site |
|---|---|---|---|---|---|---|
| site, 7 labels | 0.40 [0.18, 0.63] | 0.43 | 0.44 | 0.62 | (= observed) | — |
| proximal / distal | 0.35 [0.16, 0.56] | 0.59 | 0.29 | 0.47 | (= observed) | — |
| sex | 0.39 [0.17, 0.63] | 0.64 | 0.28 | 0.09 | 0.43 | 0.09 |
| **cell-state mix** | 0.55 [0.33, 0.76] | 0.46 | 0.49 | 0.32 | 0.73 | **0.41** |
| **expression, 5 PCs** | 0.35 [0.15, 0.57] | 0.49 | 0.48 | 0.81 | 0.72 | **0.91** |
| **expression, 2,000 genes** | 0.37 [0.17, 0.58] | 0.35 | 0.48 | 0.75 | 0.70 | **0.79** |
| expression, top 50 genes (in fold) | 0.30 [0.13, 0.50] | 0.31 | 0.49 | 0.86 | 0.73 | 0.91 |
| **polyp gene sets, redefined in fold** | 0.35 [0.17, 0.56] | 0.39 | 0.49 | 0.83 | 0.71 | **0.90** |
| polyp gene sets, pooled (not held out) | 0.61 [0.40, 0.80] | 0.64 | 0.48 | 0.18 | 0.75 | 0.41 |
| r_ cell-state mix | 0.44 [0.24, 0.67] | 0.48 | 0.49 | 0.62 | 0.72 | 0.62 |
| r_ 5 PCs | 0.26 [0.10, 0.45] | 0.34 | 0.48 | 0.93 | 0.73 | 0.93 |
| r_ 2,000 genes | 0.33 [0.15, 0.52] | 0.35 | 0.47 | 0.87 | 0.74 | 0.85 |
| r_ top 50 genes | 0.34 [0.15, 0.54] | 0.35 | 0.48 | 0.84 | 0.73 | 0.84 |
| r_ gene sets, in fold | 0.30 [0.13, 0.50] | 0.37 | 0.49 | 0.90 | 0.70 | 0.92 |
| r_ gene sets, pooled (not held out) | 0.58 [0.37, 0.79] | 0.59 | 0.48 | 0.24 | 0.72 | 0.31 |

Cohort-only scores AUROC 0.00, which is a pure leave-one-out artefact (record). `POOL_min100` (31
people, without HTA11_6182) changes nothing: the best is the not-held-out pooled gene sets at 0.66
(p global 0.07, within-site 0.22), and every held-out expression model scores 0.38–0.52 with p ≥ 0.41.

### Per cohort, inside one site group, DIS → VAL (`e1_summary.tsv`)

AUROC (p global / p within-site) for the site baseline and the main expression models.

| Analysis (conv / serr) | site, 7 labels | cell mix | 5 PCs | 2,000 genes | top 50 | gene sets, in fold |
|---|---|---|---|---|---|---|
| DIS (11 / 9) | 0.60 (0.21 / —) | 0.65 (0.18 / 0.23) | 0.52 (0.40 / 0.54) | 0.40 (0.62 / 0.77) | 0.37 (0.71 / 0.85) | 0.52 (0.39 / 0.62) |
| VAL (7 / 5) | 0.23 (0.74 / —) | 0.37 (0.66 / 0.59) | 0.31 (0.68 / 0.60) | 0.17 (0.87 / 0.79) | 0.14 (0.91 / 0.88) | 0.31 (0.74 / 0.56) |
| proximal only (11 / 6) | 0.35 (0.68 / —) | 0.55 (0.36 / 0.32) | 0.65 (0.17 / 0.17) | 0.73 (0.075 / 0.035) | 0.80 (0.037 / 0.027) | 0.61 (0.21 / 0.13) |
| distal only (7 / 8) | 0.36 (0.66 / —) | 0.38 (0.73 / 0.62) | 0.59 (0.26 / 0.42) | 0.61 (0.21 / 0.28) | 0.66 (0.15 / 0.20) | 0.66 (0.12 / 0.20) |
| DIS → VAL (7 / 5 tested) | 0.33 (0.92 / —) | 0.43 (0.65 / 0.82) | 0.29 (0.99 / 0.96) | 0.40 (0.85 / 0.54) | 0.37 (0.90 / 0.76) | 0.49 (0.55 / 0.30) |

Every test with p ≤ 0.05 among the 210 (105 model × analysis rows × 2 nulls, cohort-only left out).
About 10 are expected by chance.

| Analysis | Model | AUROC | p global | p within-site | Holds elsewhere? |
|---|---|---|---|---|---|
| proximal only | top 50 genes | 0.80 | 0.037 | 0.027 | no: distal 0.66 (p 0.15), pooled 0.30 |
| proximal only | 2,000 genes | 0.73 | 0.075 | 0.035 | no: distal 0.61 (p 0.21), pooled 0.37 |
| distal only | sex | 0.63 | 0.031 | 0.072 | (not expression) |
| DIS → VAL | r_ gene sets, in fold | 0.74 | 0.009 | 0.021 | no: pooled r_ 0.30, DIS 0.21, VAL 0.74 (p 0.12) |
| DIS → VAL | r_ gene sets, pooled (not held out) | 0.83 | 0.076 | 0.047 | no: pooled r_ 0.58 (p 0.24) |

The site-residualised gene-based models score 0.19–0.24 in DIS (below their null median of about
0.48; lower-tail p ≈ 0.06–0.10) and 0.63–0.74 in VAL (p 0.12–0.24). The direction flips between
cohorts.

### Genes (`e1_genes.tsv`)

Per gene, an OLS fit of healthy log-CPM ~ route + cohort (+ tissue) over the 2,000 most expressed
genes in 32 people. **No gene reaches FDR < 0.1, with or without site (minimum FDR 0.99).** The top
site-adjusted rows are listed only so the table is complete, not as a finding: IGFBP2 (serrated −0.59
log2, p 0.016), VWA5A, FBXO7, SERPINA1 (all lower in serrated-route people's healthy lining),
SCHLAP1, TRPM6 (higher).

### HTA11_6801 (both routes; `e1_6801.tsv`)

The models fitted on all 32 people give P(serrated) between 0.11 and 0.94 depending on the model:
cell mix 0.94, 5 PCs 0.55, 2,000 genes 0.34, in-fold gene sets 0.45, site 0.66. The models do not
agree, which matches the null results above. This is descriptive only.

### Conclusions (plain)

- **No. In these 32 people the healthy lining alone does not tell which route the polyp took.** None
  of the four primary models beats its null, either globally or with route shuffled within site
  (pooled AUROC 0.35–0.55; within-site p 0.41–0.91). Removing site first does not help.
- **Site does not tell the route either.** Site-only classifiers sit at their own chance level
  (pooled 0.40 / 0.35, p 0.62 / 0.47), and without any cross-validation site and route are only
  weakly associated (Fisher p 0.48). The reason is that HP polyps are distal and SSL polyps are
  proximal, so lumping them into "serrated" cancels the site effect. So the answer is "nothing",
  not "it is site".
- The only pooled model with any lean is the gene-set score built from these same people's polyps
  (0.61, p 0.18). It is not held out, and its held-out version scores 0.35.
- Five scattered secondary hits (proximal-only gene models, DIS → VAL residualised gene sets,
  distal-only sex) fall within the ~10 false positives expected from 210 tests, and none repeats in
  a second analysis. They are not evidence.
- Power caveat: 32 people. A modest real effect (AUROC ≈ 0.65) could not be told apart from chance
  here: the 95 % null band is about 0.22–0.71. The result is "no detectable signal", not "proven
  absent". This fits Predict P4, where the healthy lining carried the person's baseline but not
  how the polyp changes.

## 2026-12-04 — Extra E2: a label-free healthy-reference anomaly score does not find the polyp on Visium

Question: in tissue, can a score that knows only healthy lining find the polyp? This moves the
Detect idea (score a unit by how far it lies from a model of healthy lining) from single cells to
Visium spots. The pathologist's outline is used only to judge the score.

**Answer: no.** None of the three label-free references separates polyp from normal-lining spots
better than chance in a consistent direction, and none comes close to the Map M2 signals.
- The pre-declared primary scores give AUC 0.38–0.53 (raw) on the 4 sections with normal spots.
- A reference built from the section's *own* normal spots also fails on 3 of 4 sections
  (0.38 / 0.51 / 0.43). That reference uses labels, so it is a ceiling for the distance idea.
- So the failure is not mainly platform or section shift. At spot level, polyp spots are not
  further from healthy lining than normal spots are from each other.

Source directory `/nfs-stor/yuqi.lei/HTA11/derived/extra_e2/` (`E2` below):
- `e2_metrics.tsv`: per section × score.
- `e2_spots.tsv.gz`: per spot, raw and smoothed scores.
- `e2_vs_map.tsv`: primary scores next to the Map M2 AUCs, which are taken from
  `derived/map/map_signal_metrics.tsv`.

### Provenance

```bash
sbatch scripts/extra_spot_anomaly.sh [--test]     # CPU, ~5 min; writes E2/e2_*.tsv*
/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_extra_e2_figure.py \
    /nfs-stor/yuqi.lei/HTA11/derived/extra_e2 figures   # fig34_spot_anomaly.png (seconds)
```

Jobs (CPU, `cscc-cpu-p`):
- Tests 455614, 455617, 455619, 455621. The design changes between them are in the record.
- Full run **455626**: log `/nfs-stor/yuqi.lei/HTA11/logs/extra_spot_anomaly_455626.{out,err}`,
  empty stderr.

No GPU was used.

Setup, in brief (the full design is in `e2.record.md`):
- Gene universe: 16,678 genes shared by all 7 Visium sections and the scRNA objects.
- Spot space: 2,000 HVGs of the reference, z-scored, 30 PCs.
- Score `knn`: mean distance to the 15 nearest reference units.
- Score `recon`: residual off the reference PCs.
- References:
  - R1: the other sections' normal spots, leave-one-section-out.
  - R2: pseudo-spots of 10 healthy scRNA cells, thinned to the section's spot depths. `own` uses
    the person's cells; `other` uses other people's cells.
  - R3: within-section outlier with no external reference (control).
  - R0: a random half of the section's own normal spots (uses labels; ceiling).
- Primary scores, fixed before running: R1 `plain knn`, R2 `own offset knn`, R3 `local`.
- `__eq` = the depth-equalised twin of a score (added after the test, see the depth section).
- AUC is adenoma vs normal_mucosa spots. "Smoothed" means the mean over the spot and its 6 hex
  neighbours.

Person 10711 (8270_2) has no healthy scRNA cells, so R2-own is undefined there.

### Per-section AUC, primary scores next to the Map M2 signals

Source: `E2/e2_vs_map.tsv`. Raw / smoothed.

| Section | R1 other sections' normal spots | R2 own healthy cells | R3 within-section (control) | R0 same-section normal spots (labels) | Marker genes | Purity, own | Route cell, own | Route gene set | CNV |
|---|---|---|---|---|---|---|---|---|---|
| 8270_1 (conv.) | 0.46 / 0.45 | 0.50 / 0.48 | 0.41 / 0.36 | 0.38 / 0.35 | 0.66 / 0.72 | 0.62 / 0.69 | 0.64 / 0.72 | 0.64 / 0.71 | 0.46 / 0.45 |
| 8270_2 (conv.) | 0.45 / 0.45 | — | 0.25 / 0.11 | 0.51 / 0.48 | 0.57 / 0.62 | 0.66 / 0.68 | 0.66 / 0.68 | 0.63 / 0.68 | 0.46 / 0.47 |
| 8270_3 (serr.) | 0.44 / 0.43 | 0.53 / 0.55 | 0.35 / 0.33 | 0.43 / 0.42 | 0.63 / 0.67 | 0.64 / 0.67 | 0.67 / 0.72 | 0.62 / 0.65 | 0.54 / 0.52 |
| 8270_5 (serr.) | 0.38 / 0.33 | 0.48 / 0.44 | 0.77 / 0.82 | 0.84 / 0.88 | 0.82 / 0.89 | 0.85 / 0.95 | 0.85 / 0.96 | 0.96 / 0.99 | 0.44 / 0.46 |

R0 comes from `E2/e2_metrics.tsv`, score `R0_own_section_knn`. It is scored on adenoma vs the half
of the normal spots not used as reference.

Depth-equalised twins (`__eq`), raw / smoothed:

| Section | R1 | R2 own | R3 | R0 (labels) |
|---|---|---|---|---|
| 8270_1 | 0.47 / 0.47 | 0.61 / 0.67 | 0.42 / 0.35 | 0.47 / 0.48 |
| 8270_2 | 0.39 / 0.27 | — | 0.42 / 0.32 | 0.41 / 0.39 |
| 8270_3 | 0.48 / 0.47 | 0.55 / 0.55 | 0.32 / 0.26 | 0.39 / 0.37 |
| 8270_5 | 0.19 / 0.08 | 0.54 / 0.54 | 0.63 / 0.69 | 0.77 / 0.83 |

- **On every section, each Map signal in this table except CNV beats every primary label-free
  score and its `__eq` twin.**
  - Highest single-section value over all 55 R1/R2 variants (`e2_metrics.tsv`, smoothed):
    0.71 on 8270_1, 0.58 on 8270_2, 0.64 on 8270_3 and 0.84 on 8270_5. Each comes from a
    different variant, picked post hoc.
  - The 8270_1 winner, `R2other_offset_knn_adj`, gives 0.15 on 8270_2.
  - The weakest Map signals in the table are 0.62–0.72 (smoothed, 8270_1–8270_3).
- **R1 points the wrong way.** R1 is < 0.5 on all 4 sections, raw and smoothed. Normal spots of a
  section look slightly *less* like the other sections' normal spots than its polyp spots do.
- **R2-own is at chance.** It gives 0.48–0.53 raw, and 0.54–0.61 after depth equalisation.
- **R3's AUC is the "any structure" effect.** It is far from 0.5, but with a section-dependent
  sign: 0.11 on 8270_2 (folded 0.89) and 0.82 on 8270_5. Folded smoothed AUC per section:
  0.64 / 0.89 / 0.67 / 0.82. Without labels you cannot know which end is the polyp.
- **8270_5 is the only section where distance works,** and only with a within-section or
  same-section reference: R3 0.82, R0 0.88 (smoothed). There, normal spots are much deeper than
  adenoma spots (median 8,947 vs 4,116 UMI). Every Map signal is also near ceiling on it.

### All score variants, median over sections (post hoc view)

Source: `E2/e2_metrics.tsv`, 55 label-free score variants (R1/R2, 2–4 normalisations, knn /
knn_adj / recon, raw depth / `__eq`, scaled / unscaled).
- Best by median smoothed AUC: `R2own_plain_knn__eq` 0.62 (3 sections; min 0.52).
- Then `R2own_plain_recon__eq` 0.61 and `R2own_centred_knn` 0.60.
- No variant reaches a median of 0.65. Variants with all 4 sections defined (R1, R2-other) top
  out at a median of 0.58 (`R2other_offset_knn_adj`, but 0.15 on 8270_2).

The pick is post hoc over 55 variants, so even 0.62 is an optimistic estimate.

### Platform / section shift (measured on normal spots)

Shift is measured as `auc_normal_vs_ref`: the scored section's normal spots vs held-out reference
units. 0.5 means no shift; 1 means fully separated by shift alone. Source: `E2/e2_metrics.tsv`.
Columns are 8270_1 / 8270_2 / 8270_3 / 8270_5.

| Score | auc_normal_vs_ref | Normal spots above the reference's 95th pct. | Adenoma spots above it |
|---|---|---|---|
| R1 `plain knn` | 0.72 / 0.72 / 0.62 / 0.56 | 0.01 / 0.18 / 0.00 / 0.06 | 0.00 / 0.09 / 0.01 / 0.09 |
| R2-own `offset knn` | 0.61 / — / 0.56 / 0.59 | 0.05 / — / 0.00 / 0.05 | 0.09 / — / 0.01 / 0.01 |
| R2-other `offset knn` | 0.46 / 0.66 / 0.41 / 0.57 | 0.00 / 0.07 / 0.00 / 0.08 | 0.02 / 0.00 / 0.00 / 0.03 |
| R2-own `offset recon` | 1.00 / — / 1.00 / 0.95 | 1.00 / — / 1.00 / 0.75 | 1.00 / — / 1.00 / 0.94 |
| R0 same-section `knn` (labels) | 0.48 / 0.61 / 0.52 / 0.50 | 0.02 / 0.00 / 0.11 / 0.00 | 0.04 / 0.00 / 0.12 / 0.00 |

- **The kNN distance is only mildly shifted.** Cross-section (R1) gives 0.56–0.72. Cross-platform
  after the offset (R2) gives 0.41–0.66. Normal spots are rarely flagged at the reference's 95th
  percentile (≤ 0.18).
- **But polyp spots are not flagged either** (≤ 0.09). The score has no polyp signal to lose to
  the shift.
- **The reconstruction axis is swamped by the platform.** Against scRNA pseudo-spots, recon error
  separates the section's *normal* spots from the reference completely (0.95–1.00), and it flags
  every spot. The per-gene offset does not fix this; the plain and centred versions are the same
  (0.80–1.00).

### Depth

Spearman ρ of score with spot UMI, all spots (`rho_depth`). Median UMI by annotation is from the
job log.

| Section | Median UMI adenoma / normal | R1 knn | R2-own knn | R3 local | R1 knn `__eq` | R2-own knn `__eq` |
|---|---|---|---|---|---|---|
| 8270_1 | 973 / 1,183 | −0.28 | 0.58 | 0.12 | 0.23 | 0.21 |
| 8270_2 | 1,398 / 1,653 | 0.09 | — | −0.36 | −0.14 | — |
| 8270_3 | 5,802 / 5,483 | −0.46 | −0.25 | −0.75 | −0.39 | 0.04 |
| 8270_5 | 4,116 / 8,947 | −0.14 | −0.23 | −0.88 | 0.17 | −0.23 |

- Many raw scores depend strongly on depth, in both directions (|ρ| up to 0.96 for recon). Normal
  and polyp spots differ in depth by section (8270_5: 2× deeper normal), so depth alone can move
  AUC either way.
- Equalising depth removes most of the dependence (|ρ| ≤ 0.39 for the R1 and R2 primaries; R3 still reaches −0.52 on 8270_5), but it does not
  create a polyp signal.
- The pre-declared `knn_adj` (a log-depth fit on reference units) leaves |ρ| up to 0.84 and is not
  better.

### Muscle and lymphoid spots

Median within-section percentile of the raw primary score, from `E2/e2_metrics.tsv` (`pct_*`).
Values are adenoma / smooth muscle / lymphoid follicle.

| Section | R1 knn | R2-own knn | R3 local |
|---|---|---|---|
| 8270_1 | 0.47 / 0.61 / — | 0.51 / 0.30 / — | 0.43 / 0.61 / — |
| 8270_2 | 0.44 / 0.55 / 0.78 | — | 0.30 / 0.71 / 0.84 |
| 8270_3 | 0.47 / 0.78 / — | 0.50 / 0.82 / — | 0.39 / 0.99 / — |
| 7319_2 (polyp-only) | 0.28 / 0.68 / 0.82 | 0.36 / 0.72 / 0.56 | 0.28 / 0.64 / 0.90 |
| 7319_3 (polyp-only) | 0.41 / 0.69 / — | 0.46 / 0.62 / — | 0.39 / 0.72 / — |

- As expected, a healthy-lining reference ranks muscle and lymphoid tissue above the polyp. This
  holds in every row except R2-own on 8270_1, where muscle is at 0.30.
- So the all-tissue AUC (adenoma vs normal + muscle + lymphoid) is lower than the epithelial
  AUC. For R1 it is 0.46 / 0.40 / 0.43 / 0.38 (`auc_all`).
- On the polyp-only sections, adenoma spots rank below muscle and lymphoid.
  - `auc_all` (adenoma vs muscle + lymphoid) is 0.10–0.38 for every R1 / R2 / R3 primary and
    `__eq` twin on 7319_2 and 7319_3.
  - The exception is R2-other (`offset knn`) on 7319_3, at 0.50.
- 7319_4 is all adenoma, so no contrast is defined there.

### Sensitivity: unscaled HVG space (post hoc)

The same scores with log-normalised HVGs centred but not scaled to unit variance. Raw AUC,
8270_1 / 8270_2 / 8270_3 / 8270_5 (`*unscaled*` rows of `e2_metrics.tsv`):
- R1 `knn`: 0.53 / 0.51 / 0.43 / 0.25.
- R2-own `offset knn`: 0.56 / — / 0.55 / 0.48.
- R0 `knn`: 0.40 / 0.55 / 0.46 / 0.84.

No change to the conclusion.

### Figure

`figures/fig34_spot_anomaly.png`:
- Maps: one row per labelled section. Columns are the pathologist's annotation, then R1, R2-own
  and R3, smoothed and shown as within-section rank. The black line is the pathologist's polyp
  outline. AUC is printed under each map.
- Right panel: smoothed AUC per section, label-free scores, the R0 ceiling and the Map signals.

### Conclusions

- **Negative: a label-free healthy-reference anomaly score does not find the polyp in Visium
  tissue.** Primary scores give AUC 0.38–0.53. The best of 55 variants, picked post hoc, has a
  median of 0.62. The Map signals that use polyp cells or genes give 0.57–0.99.
- **The reason is not mainly the reference.** Cross-section and cross-platform shift is real but
  moderate for the kNN distance (0.56–0.72). Even the section's own normal spots as reference
  give 0.38–0.51 on three sections.
  - A Visium spot of normal mucosa (crypts + lamina propria at ~1,000–9,000 UMI) varies as much
    as a polyp spot does.
  - "Distance from healthy" over 2,000 genes does not isolate the few genes that mark the polyp;
    the marker and route gene sets do.
- **Contrast with single cells.** In scRNA, the same idea worked with the person's own healthy
  cells (D1, AUROC 0.84–0.95). The spot is a mixture of cell types, which blurs this. The person's
  own healthy cells as pseudo-spots do not rescue it (0.48–0.53).
- **Within-section structure separates tissue types without labels** (folded AUC 0.64–0.89), but
  its direction flips between sections (8270_2 vs 8270_5). This is the negative control behaving
  as feared: structure, not "polyp-ness".
- **The reconstruction-error axis against scRNA pseudo-spots measures the platform.** It flags
  75–100 % of normal spots.
- **For mapping the polyp on Visium, use the label-using signals of M2.** These are marker genes,
  own-reference DestVI and the route gene set.

## 2026-12-04 — Extra F1: driver mutations against route and the single-cell picture

Question: do the polyps' driver mutations match the route, and do they match what scRNA shows?
Textbook expectation: APC (or CTNNB1) in conventional adenomas, BRAF V600E in serrated lesions,
KRAS in some of each.

Code: `scripts/extra_drivers.py` (tables) and `scripts/make_extra_f1_figure.py` (figure). Both
are small and ran on the login node in under a minute:

```bash
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
$PY scripts/extra_drivers.py /nfs-stor/yuqi.lei/HTA11/data/osf_hftq2/WES /nfs-stor/yuqi.lei/HTA11/derived \
    /nfs-stor/yuqi.lei/HTA11/data/genesets/MSigDB_Hallmark_2020.gmt /nfs-stor/yuqi.lei/HTA11/derived/extra_f1
$PY scripts/make_extra_f1_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_f1 figures
```

Outputs are in `/nfs-stor/yuqi.lei/HTA11/derived/extra_f1/` (`f1_*.tsv`; stdout in `f1_run.log`).
Figure: `figures/fig35_drivers.png`.

### Step 1. Inventory (`f1_inventory.tsv`)

| | Samples | People |
|---|---|---|
| WES samples with calls (OSF `master_depth15_maftools.maf`) | 97 | 29 |
| Carcinoma (MSS 48 / MSI 37 samples) | 85 | 22 (MSS 12 / MSI 10) |
| Polyp | 12 | 7 |
| Polyp, HTA11 people (`MAP.<donor>_polyp`, one bulk sample per Visium capture) | 7 | 6 |
| Polyp, one other person (`WD86055` bulk + 4 ROIs, TA/TVA, PAT71397, no scRNA) | 5 | 1 |
| HTA11 WES polyp people who are in our scRNA (DIS 2, VAL 4) | — | 6 of 55 scRNA people |
| ... who also have healthy lining in scRNA (paired) | — | 5 (HTA11_10711 has no normal) |
| ... who are among the 7 Visium polyps | 7 | 6 (all of them) |

By route, counting people: conventional 4 (HTA11_1938 TVA, HTA11_7862 TA, HTA11_10711 TA,
PAT71397 TA/TVA), serrated 3 (HTA11_8622 two SSLs, HTA11_7663 SSL, HTA11_6134 HP). The route
comes from `master_depth15_clinicalData.txt` (TA/TVA vs SSL/HP) and agrees with our scRNA
`Polyp_Type` for all 6 HTA11 people. The other two OSF MAFs (`LCM_depth15_maftools.maf`, 84 ROI
samples, and `pseudobulk_depth15_maftools.maf`, the same 97 samples with renamed columns) add no
new polyps. HTA11_6801, the person whose TA looked serrated in earlier work, has **no WES**.

### Step 2. Are the calls usable? (`f1_calls_qc.tsv`, `f1_drivers_all.tsv`)

- All 62,361 calls are `FILTER = PASS`, and every INFO field carries `NALOD`/`NLOD`. These fields
  exist only when Mutect2 is given a matched normal, so these are **tumour vs matched-normal
  calls**, not tumour-only calls. The normal BAMs are not on OSF.
- The known hotspots are present (table below). In the carcinomas they fall where the textbook
  puts them (panel B):

| Carcinoma people (`f1_carcinoma_check.tsv`) | MSI (n = 10) | MSS (n = 12) | Fisher p |
|---|---|---|---|
| BRAF V600E | 3 | 0 | 0.078 |
| KRAS hotspot | 0 | 5 | 0.040 |
| APC truncating | 2 | 10 | 0.008 |
| Median burden (non-silent, VAF ≥ 0.05) | 468 per sample | 154 per sample | — |

- Per polyp sample:

| Sample | Calls | Median depth | Median VAF | Share of calls with VAF < 0.05 | Burden (non-silent, VAF ≥ 0.05, ≥ 4 alt reads) |
|---|---|---|---|---|---|
| MAP.01938 (TVA) | 3,584 | 456 | 0.009 | 96 % | 100 |
| MAP.10711 (TA) | 727 | 100 | 0.038 | 73 % | 131 |
| MAP.07862 (TA) | 100 | 387 | 0.015 | 81 % | 15 |
| WD86055 bulk (TA/TVA) | 113 | 99 | 0.148 | 12 % | 98 |
| MAP.08622_1 (SSL) | 437 | 108 | 0.037 | 74 % | 76 |
| MAP.08622_2 (SSL) | 83 | 148 | 0.060 | 36 % | 34 |
| MAP.07663 (SSL) | 341 | 202 | 0.023 | 86 % | 35 |
| MAP.06134 (HP) | 1,338 | **27** | 0.143 | 15 % | 706 |

  Most MAP calls are very low VAF. This holds most strongly in 01938 (96 % below 0.05), so raw
  call counts are not a usable burden. MAP.06134 is different from the rest: median depth 27,
  1,338 calls, VAF centred near 0.14. This looks like low-depth noise more than real mutations,
  so its burden of 706 is not trusted.
- **Driver definition** (fixed before looking at the scRNA side): truncating (nonsense,
  frameshift, splice site) in APC, RNF43, ZNRF3, AMER1, SMAD4, FBXW7, TP53; hotspot missense in
  BRAF V600, KRAS/NRAS G12/G13/Q61/K117/A146, CTNNB1 codons 32–45, PIK3CA E542/E545/Q546/H1047,
  FBXW7 R465/R479/R505, TP53 R175/G245/R248/R249/R273/R282. A call counts if it has ≥ 4 alt
  reads and VAF ≥ 0.05. Hotspot codons are matched over every RefSeq transcript, because the
  MAF's `aaChange` uses a short TP53 isoform (R273C appears as p.R141C).

### Step 3. Mutation × route (`f1_polyp_drivers.tsv`, `f1_route_fisher.tsv`; fig35 A)

| Polyp | Route | Driver calls (VAF) |
|---|---|---|
| HTA11_1938 TVA | conventional | APC R1096X (0.30) + APC M1413Ifs (0.29); KRAS G12V (0.32) |
| HTA11_10711 TA | conventional | APC S1303Rfs (0.12) |
| HTA11_7862 TA | conventional | CTNNB1 T41A (0.08) |
| PAT71397 TA/TVA (WD86055) | conventional | APC R546X (0.20) + APC Q1426fs (0.15); KRAS G12S (0.17); PIK3CA E545K in ROI2 only (0.15) |
| HTA11_8622 SSL a / b | serrated | BRAF V600E (0.26) / BRAF V600E (0.10) |
| HTA11_7663 SSL | serrated | none called |
| HTA11_6134 HP | serrated | none called (median depth 27) |

The only sub-threshold driver call is a third APC frameshift in 01938 (P2035Kfs, 3 reads,
VAF 0.007).

| Person level | Conventional | Serrated | Fisher p (two-sided) |
|---|---|---|---|
| Wnt-gene hit (APC or CTNNB1) | 4 / 4 | 0 / 3 | 0.029 |
| BRAF V600E | 0 / 4 | 1 / 3 | 0.43 |
| KRAS hotspot | 2 / 4 | 0 / 3 | 0.43 |
| Any driver | 4 / 4 | 1 / 3 | 0.14 |

In the 4 + 3 people we have, every conventional polyp has a Wnt-pathway hit and no serrated
polyp does. The one serrated person with a call has BRAF V600E in both of her polyps. This
matches the textbook. With n = 7 people, only the Wnt split reaches p < 0.05.

Side fact: PAT71397's carcinoma (WD86056, MSS) carries the same two APC changes (R546X, Q1426fs)
as the polyp, with KRAS G12D instead of G12S.

### Step 4. Genotype next to the single-cell picture (`f1_scrna_people.tsv`, `f1_visium.tsv`; fig35 C)

Scores: for each pseudobulk specimen, take the mean per-gene z of log2 CPM over each gene set,
then subtract the person's own healthy specimens (polyp − own healthy). The gene sets are the
pooled conventional-only up genes (132; `route_compare_POOL_all.tsv`, category
conventional-specific with log2FC_conv > 0), the serrated-only up genes (140), and Hallmark
Wnt-beta Catenin (38 of 42 genes expressed).

| Person | Genotype | New route cells in scRNA polyp (healthy) | Conv-only Δ | Serr-only Δ | Wnt Δ | Expression call |
|---|---|---|---|---|---|---|
| HTA11_1938 TVA | APC ×2, KRAS | ASC 76.7 % (4.5 %) | 1.53 | 0.55 | 0.65 | conventional |
| HTA11_10711 TA | APC | ASC 46.3 % (no healthy) | — | — | — | — |
| HTA11_7862 TA | CTNNB1 (0.08) | ASC 0.5 % (0.8 %) | 0.29 | 0.12 | 0.23 | conventional (narrowly) |
| HTA11_8622 SSL | BRAF V600E | SSC 62.0 % (0.04 %) | 0.26 | 2.71 | −0.10 | serrated |
| HTA11_7663 SSL | none | SSC 0.2 % (0.1 %) | −0.06 | 0.24 | −0.10 | serrated (narrowly) |
| HTA11_6134 HP | none (low depth) | SSC 33.3 % (0 %) | 0.29 | 2.41 | 0.03 | serrated |

Context over all 34 paired person × route units (19 conventional, 15 serrated): median Wnt Δ is
0.55 in conventional and 0.02 in serrated. The expression call agrees with pathology in 18/19
and 14/15. The two that disagree (HTA11_5212 TA, HTA11_5216 HP) have no WES.

- **No person has genotype and expression route in disagreement.** Every WES person whose
  expression gives a clear route matches their genotype. HTA11_6801 cannot be checked (no WES).
- The two polyps with the weakest scRNA change are 7862 (TA, 0.5 % ASC) and 7663 (SSL, 0.2 % SSC).
  They are also the two with the weakest or no driver evidence: CTNNB1 at VAF 0.08, and nothing
  called in 7663 at depth 202 with median VAF 0.023. The likeliest reading is that little lesion
  tissue went into both assays. It is not evidence for a driver-free polyp.
- HTA11_6134 (HP) shows a strong serrated expression change (SSC 33 %, serrated-only Δ 2.41) but
  no driver call. Its WES is the low-depth outlier, so a missed BRAF/KRAS call cannot be ruled
  out. HPs often carry BRAF or KRAS.
- Mutation burden vs route (VAF ≥ 0.05 burden): conventional 100, 131, 15, 98; serrated 76/34,
  35, 706 (unreliable). There is no route difference we can claim.

Visium polyps (`f1_visium.tsv`). "Purity own" = the section's mean DestVI ASC + SSC share over
adenoma spots, from `map_spots.tsv.gz`.

| Capture | Route (truth) | Marker route call (share) | Purity own | Driver (VAF) |
|---|---|---|---|---|
| 7319_2 8622_A | serrated | serrated (0.92) | 0.28 | BRAF V600E (0.26) |
| 7319_3 8622_B | serrated | serrated (0.73) | 0.30 | BRAF V600E (0.10) |
| 7319_4 01938 | conventional | conventional (0.99) | 0.21 | APC ×2, KRAS G12V (0.32) |
| 8270_1 07862 | conventional | conventional (0.95) | 0.25 | CTNNB1 T41A (0.08) |
| 8270_2 10711 | conventional | conventional (0.98) | 0.08 | APC S1303Rfs (0.12) |
| 8270_3 07663 | serrated | serrated (0.84) | 0.27 | none |
| 8270_5 06134 | serrated | serrated (0.92) | 0.002 | none |

Genotype, marker route call and pathology agree in all 5 Visium polyps that have a driver call.

### Step 5. Driver VAF as a purity proxy (`f1_purity.tsv`, `f1_purity_people.tsv`; fig35 D)

Person level, using the strongest driver VAF (max over 8622's two polyps), n = 4 people with a
driver:

| vs | Spearman ρ | Exact permutation p |
|---|---|---|
| scRNA new route-cell share in the polyp | 1.00 | 0.083 |
| Visium purity own (DestVI) | 0.00 | 1.0 |
| Visium marker share | 0.40 | 0.75 |

The order is the same in bulk DNA and scRNA: 1938 (VAF 0.32, ASC 77 %) > 8622 (0.26, SSC 62 %)
> 10711 (0.12, ASC 46 %) > 7862 (0.08, ASC 0.5 %). With 4 people the smallest possible exact p
is 0.083, so this is a pattern, not a test. The Visium DestVI purity does not follow the VAF,
which fits the earlier map finding that its scale shifts between sections. The WES and scRNA
pieces are from the same person and lesion type. Whether they are the same piece of tissue is
not recorded.

### Conclusions

- **Yes, at the small n available.** Wnt-pathway hits (APC truncations, one CTNNB1 exon-3
  hotspot) occur in 4/4 conventional people and 0/3 serrated people (Fisher p = 0.029). BRAF
  V600E appears only in serrated polyps (1 person, both polyps). KRAS hotspots appear in 2
  conventional polyps. This is the textbook pattern.
- The calls look like matched-normal somatic calls. They reproduce the known carcinoma split:
  BRAF V600E only in MSI, KRAS hotspots only in MSS, APC truncations 10/12 MSS vs 2/10 MSI.
- No WES person has genotype and expression route in disagreement. The one known
  expression-discordant person, HTA11_6801, has no WES.
- Where the bulk DNA shows little driver signal, the scRNA polyp also shows almost no new cells
  (7862, 7663). With 4 people, driver VAF and new-cell share fall in the same order.
- Negatives and limits: 2 of 3 serrated people have no driver call (one at depth 27). The
  burden comparison is uninformative. Visium DestVI purity does not track VAF. Bulk calls say
  nothing about which cells carry a mutation. Seven people is too few for anything beyond a
  description.

## 2026-12-04 — Extra F2: does carcinoma look like either polyp route?

Question: do colorectal carcinomas resemble one of the two polyp routes on the route gene sets?
Textbook expectation: microsatellite-stable (MSS) cancers follow the conventional route and MSI-H
cancers the serrated route. This is a cross-sectional resemblance check. It makes no progression
or lineage claim.

**Plain answer.** In tissue sections (Visium), yes, and cleanly. All 11 MSS people score more
conventional than all 9 MSI people (AUROC 1.00). By the polyp-based cut, 11 / 11 MSS look
conventional and 6 / 9 MSI look serrated; the other 3 MSI sit between the routes, never inside
the conventional polyps' range.

The same order holds in the typed single-cell object, but only 5 MSS and 2 MSI specimens. The 7
carcinomas in our own scRNA are untyped, so they cannot test the expectation. They split 4
conventional-like and 3 serrated-like, and one of the 4 barely looks like a lesion at all.

The difference is carried by Wnt target genes (NKD1, ASCL2, RNF43, AXIN2, ZNRF3, APCDD1; higher in
MSS) and gastric / mucus genes (TFF1, TFF2, AGR2, CTSE, MUC2; higher in MSI). It survives these
checks:
- MSI comparison restricted to proximal tumours;
- thinning every spot to 1,000 UMI;
- removing interferon genes;
- 1,000 expression-matched random gene sets (none reaches it).

Chen 2021 and Heiser 2023 already describe MSI-H CRC as serrated-like and MSS as conventional on
this cohort (KNOWLEDGE.md, 2026-10-22 entry). This is therefore a confirmation with our
within-person polyp gene sets, not a discovery.

**Code**
- `scripts/extra_cancer_routes.py`, run through `scripts/extra_cancer_routes.sh` (Slurm, cscc-cpu).
  Modes: `download`, `scrna`, `abnormal`, `visium`, `genes`, `mlh1`, `all`; `--test` is accepted.
- `scripts/make_extra_f2_figure.py` makes the figure in seconds on the login node.
- Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_f2/`. Logs: `/nfs-stor/yuqi.lei/HTA11/logs/extra_f2_<job>.{out,err}`.

```bash
sbatch scripts/extra_cancer_routes.sh download           # job 455670: 41 carcinoma/other ST_master captures, md5-checked, 4.93 GB
sbatch --time=00:40:00 scripts/extra_cancer_routes.sh all --test   # job 455673 (test)
sbatch scripts/extra_cancer_routes.sh all                 # job 455682: scrna part used; abnormal step crashed (pandas .axis clash), fixed
sbatch --time=00:30:00 scripts/extra_cancer_routes.sh abnormal   # job 455683
sbatch scripts/extra_cancer_routes.sh visium              # job 455684
sbatch --time=00:40:00 scripts/extra_cancer_routes.sh genes      # job 455690
sbatch --time=00:30:00 scripts/extra_cancer_routes.sh mlh1       # job 455702
/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_extra_f2_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_f2 figures
```

Figure: `figures/fig36_cancer_routes.png`. It has three panels:
- (A) the 7 untyped scRNA carcinomas against the polyps of each route;
- (B) the typed single-cell object, by specimen;
- (C) Visium, one point per person, with the polyp sections as reference.

### Gene sets (`gene_sets.tsv`)

The sets are the Core C1 pooled DIS+VAL paired fit (`derived/core/pooled/route_compare_POOL_all.tsv`). The sign comes
from the route's own log2FC.

| Set | Genes | In Hallmark IFN-γ / IFN-α / allograft | MMR genes |
|---|---|---|---|
| conventional-only up | 132 | 3 (C2, IL27RA, ST3GAL5) | 0 |
| conventional-only down | 79 | 1 | 0 |
| serrated-only up | 140 | 5 (ACHE, F2R, GZMA, ISG20, SOCS3) | 0 |
| serrated-only down | 15 | 0 | 0 |
| shared up | 264 | 6 | 0 |
| shared down | 94 | 1 | 0 |

**Route score** = conventional-only-up score − serrated-only-up score. A higher score means more
conventional. The serrated-only-down set has only 15 genes, so it is reported but not used.

### Step 1. Inventory

| Material | Carcinoma units | MSS / MSI known? | Source |
|---|---|---|---|
| DIS + VAL epithelial scRNA, `UNC` specimens | 7 specimens / 7 people / 5,514 cells; 5 with own healthy (392, 6298, 7029, 7956, 8099), 2 without (5994, 7179) | **No.** The non-epithelial object's MSS (5) / MSI-H (2) people are *other* people (`HTA11_99999965062` … `HTA11_99999974143`); the 7 UNC donors carry only `NL` cells there. | `derived/pseudobulk/*_specimens.tsv`, non-epithelial h5ad `obs` |
| OSF `abnormal_epithelium.h5ad` | MSS 4 specimens / 2,434 cells, MSI 1 / 272 (`Tumor_Type`); plus 2 untyped specimens typed via the non-epithelial object: WD79442 → MSS (441 cells), WD69753 → MSI (759 cells). Total MSS 5 / MSI 2. | yes | `abnormal_specimen_scores.tsv` |
| | Also present: 7 polyp specimens (TA/TVA 454 cells, SSL/HP 389) from the Visium HTA11 people, and 41 untyped `MPP…` specimens (not used) | | |
| OSF `ST_master` Visium | 48 captures: 22 MSS (12 people), 17 MSI (10 people), 8 polyp, 1 normal-only (`8578_4_SR00001`) | WES label = `obs["Tumor Type"]` in 39 / 39 carcinoma captures | `visium_capture_scores.tsv` |
| …with pathologist `carcinoma` spots | **21 MSS captures / 11 people (30,123 spots); 16 MSI / 9 people (19,193 spots)**. `8578_1_WD33473` (MSS) and `8578_1_WD33474` (MSI) are smooth muscle only. | | |
| …with ≥ 10 `normal_mucosa` spots | 5 captures, all MSS (5 people); **no MSI capture has normal lining** | | |

People overlap: 5 of the 20 Visium people (PAT71397, PAT71662, PAT73899, PAT74143 MSS; PAT73458
MSI) are also the typed carcinomas in the abnormal object. The two objects are therefore not
independent replications.

### Step 2. The 7 untyped scRNA carcinomas (`scrna_crc_summary.tsv`, `scrna_polyp_reference.tsv`)

Method:
- Pseudobulk of each specimen's epithelium; each set's score is the mean log2(CPM+1) change of its
  genes.
- The change is measured against the person's own healthy lining where it exists, else against the
  object's healthy mean.
- ρ = Spearman correlation between the carcinoma's change and each route's polyp log2FC, over the
  366 route-specific genes.
- The polyps are scored the same way. They are in-sample, because the sets were built from them.
  Medians: conventional (29 specimens) route score +1.21, serrated (19) −1.26.
- Cut = midpoint −0.03, fixed before reading the carcinomas.

| Person | Site | Ref | conv-up | serr-up | shared-up | Route score | ρ conv / ρ serr | % ASC / % SSC | stem / mature | Reading |
|---|---|---|---|---|---|---|---|---|---|---|
| 7029 | ascending | own | 2.21 | 0.20 | 1.71 | +2.01 | 0.85 / 0.02 | 62.6 / 2.6 | 3.00 / 0.18 | conventional-like |
| 6298 | transverse | own | 2.07 | 0.39 | 1.44 | +1.68 | 0.82 / 0.05 | 34.7 / 1.0 | 3.04 / 0.67 | conventional-like |
| 7179 | descending | object | 1.58 | 0.50 | 1.25 | +1.08 | 0.68 / 0.05 | 20.4 / 0.6 | 1.27 / 2.21 | conventional-like |
| 7956 | ascending | own | 0.07 | −0.17 | −0.01 | +0.24 | 0.41 / 0.10 | 0.4 / 0.0 | 0.45 / 3.27 | barely lesion-like (69 % ABS, shared-up ≈ 0); conventional by the cut only |
| 8099 | transverse | own | 0.45 | 1.81 | 1.69 | −1.37 | 0.06 / 0.78 | 2.2 / 28.5 | 0.48 / 2.70 | serrated-like |
| 392 | hepatic cecum | own | 0.87 | 2.17 | 2.60 | −1.31 | 0.20 / 0.71 | 28.7 / 26.6 | 1.27 / 0.71 | serrated-like, mixed (ASC and SSC both present) |
| 5994 | ascending | object | 0.88 | 1.65 | 1.61 | −0.77 | 0.32 / 0.67 | 13.9 / 19.5 | 1.27 / 2.74 | serrated-like, mixed |
| *conventional polyps (median)* | | | 1.43 | 0.15 | 1.25 | +1.21 | 0.75 / 0.03 | 31.8 / 0.5 | 1.81 / 1.59 | |
| *serrated polyps (median)* | | | 0.22 | 1.66 | 1.15 | −1.26 | −0.10 / 0.65 | 3.5 / 21.9 | 0.64 / 3.00 | |

Notes on the columns:
- Stem / mature are per-cell means of log2(CPM+1) over the four marker genes, as in
  `crypt_axis_scores.py`, then averaged per specimen. Healthy lining medians: 0.54 / 4.03.
- The two routes' ρ correlations and the route score give the same call in 7 / 7.
- Six of the 7 carcinomas score as high as polyps on the shared-up set (1.25–2.60). 7956 does not
  (≈ 0), so that specimen holds little lesion epithelium.

Where the cells fall (`scrna_crypt_specimen_state.tsv`):
- Carcinoma cells labelled ASC sit high on the stem axis with mature ≈ 0. Medians: stem 3.4–5.2.
  Polyp ASC: 2.7.
- Carcinoma cells labelled SSC sit at stem 0 and mature 1.6–1.8, like SSC in serrated polyps
  (0 / 1.8).
- So the carcinoma's lesion cells occupy the same two corners as the polyps' new cells.

**Conclusion for step 2:** 4 conventional-like and 3 serrated-like. Of the 4 conventional-like
carcinomas, one (7956) barely looks like a lesion.

The three serrated-like carcinomas are all proximal (hepatic cecum, ascending, transverse). The
conventional-like ones are at mixed sites.

Without MSS/MSI labels this cannot test the expectation (n = 7, no p-value). 3 / 7 serrated-like is
more than the ~15 % MSI rate of sporadic CRC. The serrated pathway also produces MSS (CIMP-high,
BRAF) cancers, so the rate alone does not settle it.

**MSI proxy** (`mlh1_proxy.tsv`, `mlh1_calibration.tsv`). MLH1 is checked because sporadic MSI-H
usually silences it.

| Data | MLH1, MSS vs MSI | AUROC (MSS higher) |
|---|---|---|
| Abnormal object, specimens (5 vs 2) | log2 5.59 vs 2.98 | 1.00 |
| Visium, people (11 vs 9) | 2.97 vs 1.24 | 0.79; overlapping ranges |

- MLH1 in the 7 scRNA carcinomas is 4.05–4.78, inside the healthy range (object medians 4.32 / 4.58).
  The largest drop against own healthy is −0.53, in 8099.
- EPM2AIP1, which shares MLH1's promoter, is low in 392 (1.75 vs own 3.97) and 5994 (1.84 vs object
  3.08). Those are two of the three serrated-like carcinomas.
- EPM2AIP1 is weakly expressed, and 7029 also drops by 1.1. **The proxy is inconclusive.** No MSI
  call is made for the 7.

### Step 3. Abnormal object (`abnormal_*.tsv`, job 455683)

Method:
- Scored with scanpy `score_genes` after `normalize_total` + `log1p` on the object's 16,464 genes.
- `X` is integer-valued (max 1,744). It looks like counts restricted to a filtered gene list, not the
  full raw matrix.
- Scores are therefore comparable within the object only, not with DIS/VAL.

Cell level, median route score:

| Group | Cells | Median route score |
|---|---|---|
| TA/TVA | 454 | +0.073 |
| SSL/HP | 389 | −0.360 |
| MSS | 2,434 | +0.097 |
| MSI | 272 | −0.147 |

| Unit | Labels | MSS | MSI | AUROC (MSS higher) | MWU p |
|---|---|---|---|---|---|
| cell | `Tumor_Type` only | 2,434 | 272 | 0.94 | 3e-125 (cells not independent) |
| cell | + recovered labels | 2,875 | 1,031 | 0.90 | < 1e-300 |
| specimen | `Tumor_Type` only | 4 | 1 | 1.00 | 0.40 |
| specimen | + recovered labels | 5 | 2 | 1.00 | 0.095 |

Specimen route scores:
- MSS: WD87478 +0.167, WD87482 +0.133, WD87480 +0.116, WD79442 +0.108, WD86056 −0.082.
- MSI: WD69753 −0.127, WD85806 −0.200.
- Polyp-route cut −0.155: TA/TVA median +0.055 (n 3), SSL/HP median −0.366 (n 4).
- Calls: MSS 5 / 5 conventional-like. MSI 1 / 2 serrated-like; WD69753 sits just on the
  conventional side of the cut.

Notes:
- WD86056 (63 % ASC-labelled cells) is the least conventional MSS specimen.
- One SSL/HP polyp specimen, MAP07663 (13 cells, 85 % ASC-labelled), scores conventional.

**Conclusion for step 3:** the order is as expected, every MSS above every MSI. The sample is only
5 vs 2 specimens, and 5 of those people are also in Visium.

### Step 4. Visium — the powered part (`visium_*.tsv`, job 455684)

Method:
- Each capture is scored with scanpy `score_genes` after `normalize_total` + `log1p`, the same as
  `visium_scoring.py`, but with the full pooled sets.
- The route score is averaged over `carcinoma` spots (polyp captures: `adenoma` spots), then over
  each person's captures.
- The relative-to-normal score is not usable for MSS vs MSI, because no MSI capture has normal
  lining.
- The headline is therefore the absolute score with three robustness checks.
- Cut = midpoint between the polyp-route medians in the same scoring, −0.087. Polyp sections:
  TA/TVA +0.061, −0.008, +0.003, +0.008; SSL/HP −0.169, −0.110, −0.191, −0.234.

| Test | Unit | MSS | MSI | Median MSS / MSI | AUROC (MSS higher) | 95 % bootstrap | MWU p |
|---|---|---|---|---|---|---|---|
| **route score, carcinoma spots** | person | 11 | 9 | +0.044 / −0.164 | **1.00** | 1.00–1.00 (complete separation) | 1.2e-5 exact (2 / C(20,9)) |
| same | capture | 21 | 16 | +0.050 / −0.149 | 0.99 | 0.96–1.00 | < 0.001 |
| proximal tumours only | person | 6 | 9 | +0.046 / −0.164 | 1.00 | — | < 0.001 |
| spots thinned to 1,000 UMI | person | 11 | 9 | +0.028 / −0.079 | 1.00 | 1.00–1.00 | < 0.001 |
| IFN / allograft / MMR genes removed | person | 11 | 9 | +0.045 / −0.168 | 1.00 | 1.00–1.00 | < 0.001 |
| conventional-only up alone | person | 11 | 9 | +0.049 / −0.037 | 1.00 | 1.00–1.00 | < 0.001 |
| serrated-only up alone | person | 11 | 9 | −0.002 / +0.087 | 0.06 (MSI higher) | 0.00–0.18 | 0.001 |
| shared up | person | 11 | 9 | −0.012 / +0.023 | 0.14 | 0.00–0.35 | 0.008 |
| conventional-only down | person | 11 | 9 | +0.020 / +0.056 | 0.38 | 0.13–0.67 | 0.40 |
| serrated-only down | person | 11 | 9 | −0.015 / −0.021 | 0.61 | 0.34–0.86 | 0.45 |

Source: `visium_mss_vs_msi.tsv`. The MWU p in the headline row is the exact value for complete
separation. The script prints the asymptotic p (< 0.001).

**Calls with the polyp-route cut** (`visium_calls.tsv`, people):

| Score | Cut | MSS conventional-like | MSI serrated-like |
|---|---|---|---|
| route score | −0.087 | **11 / 11** | **6 / 9** |
| thinned to 1,000 UMI | −0.058 | 11 / 11 | 6 / 9 |
| relative to own normal | −0.062 | 5 / 5 (MSS only) | — (no MSI has normal) |

The 3 MSI people on the conventional side of the cut are PAT54273 (−0.036), PAT40364 (−0.059)
and PAT59460 (−0.078). They sit between the routes, and all lie below the lowest MSS (PAT71397,
+0.007). Per-person scores are in `visium_person_scores.tsv`.

**Which genes carry it** (`visium_gene_auroc.tsv`, job 455690). Per-gene AUROC over the 20 people:
- **Conventional-only up:** 89 % of 84 genes are higher in MSS (median gene AUROC 0.69). Top: NKD1
  1.00, ASCL2 0.99, CTTNBP2 0.98, RNF43 0.97, SHROOM4 0.97, AXIN2 0.96, ZNRF3 0.88, DPEP1 0.88,
  APCDD1 0.87. These are mostly Wnt targets and Wnt feedback genes.
- **Serrated-only up:** 77 % of 103 genes are higher in MSI (median AUROC 0.34). Top: TFF2 0.03,
  TFF1 0.03, AGR2 0.04, MYRF 0.05, CTSE 0.07, CD55 0.16, MUC2 0.17. These are gastric / mucus genes.
- **Shared up:** 43 % higher in MSS (median 0.47). No direction.

**Is it specific to the route sets?** (`visium_random_set_null.tsv`)
- Null: 1,000 random pairs of gene sets, each gene matched to a set gene on expression bin (25
  bins), scored as mean per-gene z over people.
- Null AUROC median 0.48, 95th percentile 0.75, 99th 0.82.
- Observed with the same scoring: 1.00. **0 / 1,000 random pairs reach it.**

**Confounds** (`visium_confounds.tsv`, `visium_site_by_msi.tsv`):

| Check | Result |
|---|---|
| Site | MSI 9 / 9 proximal. MSS 6 proximal / 5 distal. Score vs proximal ρ −0.45 (p 0.046). **Restricted to proximal tumours: still AUROC 1.00 (6 vs 9).** |
| Depth | Median UMI in carcinoma spots 2.6k–68k. Score vs UMI ρ 0.09 (p 0.71). UMI MSS vs MSI AUROC 0.61 (p 0.45). Score at full depth vs thinned to 1,000 UMI: ρ 0.98. |
| MSI / immune genes in the sets | 3 / 5 Hallmark IFN / allograft genes in conv-up / serr-up; no MMR genes. Removing them: ρ 0.998 with the full score. |
| Tumour dilution by stroma or immune cells | Would lower both epithelial sets. Here conv-up is lower *and* serr-up higher in MSI, and shared-up is not lower in MSI (+0.023 vs −0.012). So general dilution cannot explain it. |
| Label source | WES label = section `Tumor Type` in 39 / 39. The section's `CIN Status` reads "CIN+" for 3 WES-MSI people (PAT73458, SG00001, SG00002). Those 3 are among the most serrated scores (−0.195, −0.169, −0.232). |

Mucinous histology is more common in MSI. TFF1/TFF2/AGR2/MUC2 partly read it, and it cannot be
separated here from the "serrated" signal.

**Adenoma spots inside carcinoma sections** (descriptive only; 9 sections, 33–1,222 spots each):
- In MSS sections the carcinoma minus adjacent-adenoma route score is: +0.26, +0.18, +0.15, +0.14,
  +0.08, +0.02, −0.02, −0.03.
- In the one MSI section it is −0.03.
- The adenoma spots in 3 MSS sections score on the serrated side: 7003_8 −0.27, 7003_5 −0.10,
  8270_6 −0.09.
- Spot numbers are small and border spots mix, so no claim is made.

### Step 5. One-line answer

**Yes in tissue: MSS carcinomas look conventional (11 / 11 people) and MSI carcinomas look
serrated (6 / 9; all 9 below every MSS, AUROC 1.00).** The order also holds in the typed single
cells (5 MSS above 2 MSI). Our 7 untyped scRNA carcinomas split 4 conventional-like / 3
serrated-like. They are untested against MSS/MSI because their type cannot be recovered.

Resemblance only: this says nothing about which polyp a cancer came from.

## 2026-12-04 — Extra F3: the neighbourhood around the epithelium, by route

Question: Chen et al. 2021 reported a cytotoxic immune microenvironment in serrated polyps. Does a
within-person look (polyp vs the same person's healthy lining) confirm it? This is a confirmation
attempt, not a new claim. The person is the unit; Visium sections are reported one by one.

Provenance

- Script: `scripts/extra_neighbourhood.py`, Slurm wrapper `scripts/extra_neighbourhood.sh`
  (cscc-cpu, 2 CPU, 16 GB, about 5 min). Figure: `scripts/make_extra_f3_figure.py`.
- Commands: `sbatch scripts/extra_neighbourhood.sh --test` (jobs 455672, 455676), then
  `sbatch scripts/extra_neighbourhood.sh`. Job 455678 failed when it reached Visium, because the
  ST_master folder now also holds carcinoma captures. Job 455681 ran, but it picked up a non-HTA11
  polyp capture. **Job 455686 is the run of record.** Figure command:
  `/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_extra_f3_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_f3 figures`.
- Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_f3/f3_*.tsv` (paths below are relative to that
  folder). Log: `/nfs-stor/yuqi.lei/HTA11/logs/extra_f3_455686.out`.
- Figure: `figures/fig37_neighbourhood.png`.

### F3.1 Inventory: how thin the non-epithelial data are

Source: `f3_inventory_specimens.tsv`, `f3_pairing_counts.tsv`, `f3_units.tsv`.

The non-epithelial object holds 10,696 cells over 116 specimens and 59 people. It has 7 coarse
labels only: T 4,410, plasma 2,236, B 1,228, myeloid 1,209, fibroblast 713, mast 506,
endothelial 394. There is no NK or CD8 label, so NK cells sit inside "T" (written T/NK below).
GZMK is not in the gene list.

| Class | Specimens | People | Cells | Median cells / specimen | Specimens ≥ 20 cells | Joined to an epithelial specimen | Median non-epithelial per epithelial cell |
|---|---|---|---|---|---|---|---|
| Healthy (NL) | 64 | 44 | 3,918 | 20.5 | 33 | 62 | 0.026 |
| Conventional (AD) | 28 | 25 | 2,051 | 56.5 | 18 | 28 | 0.065 |
| Serrated (SER) | 17 | 16 | 2,418 | 92 | 15 | 17 | 0.090 |
| MSS carcinoma | 5 | 5 | 1,261 | 117 | 4 | 0 | — |
| MSI-H carcinoma | 2 | 2 | 1,048 | 524 | 2 | 0 | — |

People with a healthy and a polyp unit, by the minimum number of non-epithelial cells per unit
(unit = all specimens of one person and one class, pooled):

| Min. cells per unit | Paired conventional | Paired serrated | Both routes + healthy |
|---|---|---|---|
| 1 | 18 | 13 | 1 |
| 10 | 13 | 10 | 1 |
| **20 (used)** | **6** | **6** | 0 |
| 50 | 4 | 4 | 0 |

- At the pre-set threshold of 20 cells, **6 conventional and 6 serrated people** are paired. This
  compares with 19 / 15 for the epithelium. The paired units hold 23–906 non-epithelial cells and
  10–235 T/NK cells. Person 6310's healthy unit has only 10 T/NK cells.
- Non-epithelial cells are 0.1–157 % of the epithelial count of the same specimen (median 2.6 %
  in healthy tissue). That is far below the immune content of real mucosa. The object is a small,
  post-QC remainder of each specimen's dissociation and its share is set by the authors'
  processing. Any per-epithelial-cell density below is biased by sorting/QC and is a proxy only.
- No carcinoma specimen joins the epithelial objects, so the MSS / MSI-H columns below are
  unpaired and n = 4 / 2.

### F3.2 Composition, polyp vs own healthy (6 + 6 people)

Source: `f3_composition_paired.tsv`, per-person values in `f3_composition_paired_deltas.tsv`.
Cytotoxic T/NK = a T-labelled cell with ≥ 2 UMIs over GZMA GZMB GZMH PRF1 NKG7 GNLY (45.5 % of
all T/NK cells). CD8 = CD8A or CD8B ≥ 1 UMI. The tests are Wilcoxon signed-rank within route, and
Mann–Whitney comparing the conventional and serrated deltas. BH is applied over the 14 measures.

| Measure | Conv.: median Δ, people up | p | Serr.: median Δ, people up | p | Serr. vs conv. Δ, p (padj) |
|---|---|---|---|---|---|
| T/NK share of non-epithelial | +7.0 pp, 4/6 | 1.00 | +17.9 pp, 4/6 | 0.16 | 0.39 (0.66) |
| Cytotoxic T/NK share | −1.8 pp, 3/6 | 0.69 | +3.0 pp, 4/6 | 0.31 | 0.31 (0.62) |
| CD8 among T/NK | +1.5 pp, 3/6 | 1.00 | +14.3 pp, 4/6 | 0.16 | 0.18 (0.50) |
| Cytotoxic among T/NK | −6.5 pp, 1/6 | 0.31 | +0.5 pp, 3/6 | 0.84 | 0.49 (0.68) |
| B share | −4.6 pp, 2/6 | 0.31 | −21.3 pp, 0/6 | 0.06 | 0.26 (0.61) |
| Plasma share | −1.8 pp, 2/6 | 1.00 | +12.2 pp, 5/6 | 0.16 | 0.70 (0.82) |
| Myeloid / fibroblast / endothelial / mast | within ±2.6 pp | ≥ 0.31 | within ±2.6 pp | ≥ 0.44 | ≥ 0.42 |
| Non-epithelial per 100 epithelial cells | −0.5, 2/6 | 0.84 | +9.0, 5/6 | 0.06 | 0.009 (0.12) |
| T/NK per 100 epithelial cells | −0.0, 3/6 | 1.00 | +3.7, **6/6** | 0.031 | 0.041 (0.19) |
| Cytotoxic T/NK per 100 epithelial cells | −0.1, 3/6 | 1.00 | +1.4, **6/6** | 0.031 | 0.026 (0.18) |

Unpaired, all people with ≥ 20 cells in the class (`f3_composition_unpaired.tsv`; Mann–Whitney,
BH over 14 measures):

| Measure | Healthy (27) | Conv. (16) | Serr. (14) | MSS (4) | MSI-H (2) | Serr. vs conv. p (padj) |
|---|---|---|---|---|---|---|
| T/NK share | 0.46 | 0.42 | 0.68 | 0.34 | 0.37 | 0.071 (0.25) |
| Cytotoxic T/NK share | 0.20 | 0.19 | 0.32 | 0.11 | 0.27 | 0.048 (0.25) |
| CD8 T share | 0.11 | 0.13 | 0.25 | 0.07 | 0.13 | 0.088 (0.25) |
| Cytotoxic among T/NK | 0.48 | 0.42 | 0.48 | 0.35 | 0.73 | 0.12 (0.28) |
| B share | 0.092 | 0.013 | 0.004 | 0.002 | 0.082 | 0.97 |
| Cytotoxic T/NK per epithelial cell | 0.008 | 0.015 | 0.030 | — | — | 0.036 (0.25) |

- Every number points the way Chen 2021 described: serrated polyps carry more T/NK, more
  cytotoxic T/NK and more CD8 cells than conventional polyps and than healthy lining. **None
  survives correction.** The paired route difference is 6 vs 6 people.
- The cleanest paired signal is density. In **6 of 6** serrated people the polyp has more T/NK
  and more cytotoxic T/NK per epithelial cell than their own healthy lining; for conventional
  polyps it is 3 of 6. But all non-epithelial cells rise too (5/6), and the *cytotoxic fraction of
  T/NK* does not change (3/6). The data therefore show more lymphocytes in serrated specimens, not
  a shift of the lymphocytes towards cytotoxicity. Density is also the measure most exposed to the
  sorting/QC bias (F3.1).
- B cells are lost in polyps of both routes, most clearly in serrated (0/6 up, −21 pp). This is
  the plain composition change; it also lowers MHC-II in pooled immune cells (F3.3).

### F3.3 Programmes in the non-epithelial cells

Source: `f3_programmes_paired.tsv`, `f3_programmes_unpaired.tsv`, `f3_programmes_units.tsv`.
Score = mean log2(CPM + 1) over the programme genes, from the pseudobulk of one compartment in one
unit. The compartment needs ≥ 10 cells.

| Compartment, programme | Conv. paired: median Δ, up | Serr. paired: median Δ, up | p serr. vs conv. Δ |
|---|---|---|---|
| T/NK, cytotoxic | −0.60, 2/6 | +0.34, 4/6 | 0.39 |
| T/NK, exhaustion | +0.19, 3/6 | +0.59, 5/6 (p 0.06) | 0.39 |
| T/NK, interferon | −0.13, 2/6 | −0.10, 1/6 (p 0.06) | 0.82 |
| All non-epithelial, cytotoxic | −0.32, 3/6 | +0.25, 4/6 | 0.59 |
| All non-epithelial, interferon | −0.10, 2/6 | **−0.47, 0/6** (p 0.031) | 0.041 (padj 0.29) |
| All non-epithelial, MHC-I | −0.17, 1/6 | −0.41, 0/6 (p 0.031) | 0.31 |
| All non-epithelial, MHC-II | +0.01, 3/6 | −1.21, 1/6 | 0.49 |

- Myeloid and fibroblast compartments reach ≥ 10 cells in a healthy + polyp pair for only 1–2
  people. They are reported unpaired only: myeloid 4 / 6 / 2 people (healthy / conv. / serr.),
  fibroblast 4 / 3 / 1. No route comparison is possible there.
- Interferon is **not** high around serrated polyps. In pooled non-epithelial cells it is *lower*
  than in the person's own healthy tissue in 6 of 6 serrated people. Part of this is
  composition: fewer B cells, more plasma cells.
- The cytotoxic programme inside T/NK cells leans serrated-up (4/6), the same direction as Chen,
  but it is far from significant.
- Unpaired, the MSI-H carcinomas (n = 2) have the highest T/NK cytotoxic (8.4 vs 6.3–6.7) and
  exhaustion (7.0 vs 3.8–5.7) scores. This matches the textbook MSI-H picture, but n = 2.

### F3.4 Epithelial pseudobulk, full power (19 conventional / 15 serrated people)

Source: `f3_epithelial_paired.tsv`, `f3_epithelial_paired_deltas.tsv`; gene-level from Core's
pooled DE in `f3_epithelial_gene_lookup.tsv` (= `derived/core/pooled/route_compare_POOL_all.tsv`).
Specimens with ≥ 30 epithelial cells, units from Core's `pooled_specimens.tsv`.

| Programme (log2 CPM) | Conv.: median Δ, up | p (padj) | Serr.: median Δ, up | p (padj) | Serr. vs conv. Δ p (padj) |
|---|---|---|---|---|---|
| Interferon | −0.03, 7/19 | 1.00 | +0.08, 9/15 | 0.49 | 0.60 (0.73) |
| MHC-I | −0.25, 6/19 | 0.026 (0.10) | −0.16, 3/15 | 0.022 (0.040) | 0.73 |
| MHC-II | +0.48, 12/19 | 0.47 | +0.40, 11/15 | 0.030 (0.040) | 0.60 |
| Cytotoxic genes | +0.04, 10/19 | 0.59 | **+0.27, 13/15** | 0.005 (0.022) | 0.022 (0.088) |

The same split by object: serrated cytotoxic genes are up in DIS 7/9 and VAL 6/6, conventional in
DIS 3/11 and VAL 7/8. MHC-I is down in both objects and both routes.

Gene level, Core pooled DE (log2FC conv. / serr.; padj):

- MHC-I falls in both routes: HLA-B −0.50 / −0.59, HLA-C −0.52 / −0.33, B2M −1.03 / −0.41 (all
  padj < 0.03).
- The interferon genes are mixed and mostly not significant. Conventional loses IFIT1 (−1.66) and
  OAS1 (−0.90).
- The cytotoxic genes rise only in serrated: GZMA +1.27 (padj 0.002, "serrated-specific"),
  GNLY +2.25 (padj 0.003, "serrated-specific"), NKG7 +1.29 (0.058), CD8A +1.12 (0.048). In
  conventional they are flat.

Where the cytotoxic reads in the epithelial objects come from (`f3_epithelial_cyto_cells_*.tsv`;
per-cell UMIs of the 6 call genes, read from `raw/X`):

| Per specimen (paired Δ) | Conv. up | Serr. up | p serr. | p serr. vs conv. (padj) |
|---|---|---|---|---|
| Cells with ≥ 1 cytotoxic UMI | 9/19 | 12/15 | 0.013 | 0.008 (0.019) |
| Cytotoxic UMIs per 10k | 9/19 | 11/15 | 0.022 | 0.009 (0.019) |
| The same, without lymphocyte-like cells (cytotoxic ≥ 2 and PTPRC/CD3/CD2/CD7 ≥ 1) | 11/19 | 12/15 | 0.015 | 0.037 (0.056) |
| Share of lymphocyte-like cells | 3/19 | 6/15 | 0.17 | 0.13 |

- Over all cells, 5.3 % (DIS) and 1.0 % (VAL) of epithelial cells carry ≥ 1 cytotoxic UMI. Only
  0.28 % / 0.04 % look lymphocyte-like.
- The SSC state carries cytotoxic reads most often: 4.5 % of DIS SSC cells have ≥ 2 cytotoxic
  UMIs, against 0.1–1.5 % for the other states (log of job 455686).
- The signal is spread thinly over many epithelial cells. It does not sit in a few lymphocyte
  doublets. That pattern fits ambient RNA from the dissociated specimen, or intraepithelial
  lymphocytes merged with epithelial barcodes. Either way, serrated *specimens* carry more
  cytotoxic transcripts than the same person's healthy specimen, and conventional ones do not.
  These data cannot separate ambient RNA from cells touching the epithelium.

### F3.5 Tissue: Visium, 7 HTA11 polyp captures

Source: `f3_visium_region_pb.tsv`, `f3_visium_region_contrasts.tsv`,
`f3_visium_adenoma_vs_normal.tsv`, `f3_visium_follicle_control.tsv`, `f3_visium_zone_pb.tsv`,
`f3_visium_edge_core.tsv`, `f3_visium_distance_bins.tsv`.

Two readouts were used:

- **Spot score:** `sc.tl.score_genes` on log-normalised spots.
- **Region pseudobulk:** summed programme UMIs per 10k summed UMIs over all spots of one
  annotation in one section.

The cytotoxic genes are very sparse at about 1,300 UMIs per spot. Only 0–29 % of spots carry even
one UMI of the 6 call genes, and a whole region holds 20–267 such UMIs. The spot-level cytotoxic
score is therefore noise, and the region pseudobulk is the number used.

Positive control, lymphoid follicle vs polyp spots (the 2 sections with follicles):

| Section | Lymphoid score, spot AUC | log2 follicle / polyp: lymphoid | MHC-II | cytotoxic genes | Spot AUC, cytotoxic score |
|---|---|---|---|---|---|
| 7319_2 (serr.) | 0.82 | +3.85 | +2.71 | +1.10 (21 UMIs) | 0.45 |
| 8270_2 (conv.) | 0.88 | +4.04 | +3.21 | +1.27 (15 UMIs) | 0.51 |

The scoring finds immune tissue: the lymphoid and MHC-II scores pass the control. The cytotoxic
signal passes only as a region total, and follicles are not cytotoxic-rich in the first place.

Polyp vs normal spots, the 4 sections with both (region pseudobulk, log2 polyp / normal):

| Section (person, route) | Cytotoxic genes (UMIs polyp / normal) | Interferon | MHC-I | MHC-II | Lymphoid |
|---|---|---|---|---|---|
| 8270_1 (07862, conv.) | −0.85 (20 / 41) | +0.94 | −0.53 | −0.35 | −0.26 |
| 8270_2 (10711, conv.) | +0.18 (44 / 17) | +0.12 | +0.08 | −1.13 | −1.12 |
| 8270_3 (07663, serr.) | −0.17 (160 / 78) | +0.54 | +0.23 | +0.26 | +0.27 |
| 8270_5 (06134, serr.) | +1.40 (34 / 44) | +0.69 | −0.27 | −0.99 | −0.49 |

- **Cytotoxic:** more in the polyp in 1 of 2 serrated and 1 of 2 conventional sections. There is
  no route pattern. The 8270_5 rise rests on 34 vs 44 UMIs.
- **Interferon:** higher in the polyp in **4 of 4** sections, in both routes (+0.12 to +0.94). The
  spot AUCs are only 0.53–0.61. This looks like a general polyp feature, not a serrated one.
- **MHC-II and lymphoid:** lower in the polyp in 3 of 4 sections. The exception is serrated
  8270_3. In tissue, the polyp is a denser epithelial mass with less lamina propria per spot.
- The authors' own spot programmes agree. `Cytotoxicity` AUC is 0.48–0.62, `T cell CD8` 0.45–0.69
  and `Interferon` 0.41–0.56; the highest values are on serrated 8270_5, which is also the easiest
  section for every polyp signal (Map M2).
- **Absolute levels are not comparable across sections.** MHC-I per 10k is 17–71 in polyp regions
  and is batch-shaped: the 7319 captures run high. Mean polyp-region cytotoxic genes per 10k are
  conventional 0.26 / 0.33 / 0.65 vs serrated 0.57 / 0.41 / 0.42 / 0.76. The serrated median is
  higher, but the ranges overlap; 3 vs 4 sections.

Distance to the polyp boundary (signed, in spot spacings; boundary = adenoma + adenoma_border vs
all other in-tissue spots; 6 sections, since 7319_4 is all polyp):

- The lymphoid spot score falls from outside to inside the polyp in every section with outside
  tissue (fig37 f). This is the lamina propria / muscle → epithelium change, not a route effect.
- Polyp edge (≤ 2 spacings) vs core (> 4), lymphoid score: conventional +0.11 / −0.01; serrated
  +0.08 / 0.00 / −0.01 / +0.01. Cytotoxic spot score: all within ±0.03.
- Healthy lining next to the polyp: only 2 sections have normal mucosa that touches the polyp.
  8270_2 has 4 near spots holding 0 cytotoxic UMIs. 8270_5 has 21 near spots: cytotoxic 0.37 per
  10k vs 0.28 far, from 5 vs 27 UMIs. Nothing can be read from this.

### F3.6 Answer

| Level | n | Serrated more cytotoxic than own healthy? | More than conventional? | Interferon-high in serrated? |
|---|---|---|---|---|
| Non-epithelial cells: share | 6 + 6 people | 4/6 up, ns | ns (p 0.31) | No; lower in 6/6 (pooled immune cells) |
| Non-epithelial cells: per epithelial cell | 6 + 6 | **6/6 up** (p 0.031) | p 0.026, padj 0.18 | — |
| Unpaired people | 16 conv. / 14 serr. | — | 0.32 vs 0.19 share, p 0.048, padj 0.25 | No |
| Epithelial pseudobulk | 19 + 15 people | **13/15 up** (padj 0.022) | p 0.022, padj 0.088 | No (9/15, ns) |
| Visium | 2 + 2 sections (3 + 4 total) | 1/2 | No pattern | Polyp > normal in 4/4, both routes |

**Plain answer: partly.**

- **Confirmed in direction.** The cytotoxic reading is confirmed in direction within persons. In
  the epithelial objects, 13 of 15 serrated people (and 10 of 19 conventional) carry more cytotoxic
  transcripts (GZMA, GNLY, NKG7) in the polyp than in their own healthy lining. In the small
  non-epithelial object, serrated polyps hold more T/NK and more cytotoxic T/NK per epithelial
  cell in 6 of 6 people (conventional 3 of 6).
- **Not established.** None of the route differences survives multiple testing. The non-epithelial
  pairing is only 6 + 6. The cytotoxic fraction of the T/NK cells does not change, so the gain is
  more lymphocytes, not more cytotoxic lymphocytes. The epithelial signal may be ambient RNA.
- **Interferon-high is not supported.** In the epithelium interferon is unchanged (9/15 vs 7/19).
  In immune cells it is lower in serrated polyps (0/6 up). Tissue shows interferon up in the polyp
  for both routes alike.
- **Tissue cannot judge.** With 2 vs 2 sections and tens of cytotoxic UMIs per region, Visium
  neither confirms nor refutes the claim.

# Extra F4 — change inside the ordinary cell types, and the published NMF programmes (results)

Results only; decisions and problems in [f4.record.md](12_04_record.md). All tables are under
`/nfs-stor/yuqi.lei/HTA11/derived/extra_f4/` (not in git): `de/` (PyDESeq2 tables),
`cells/` (per-cell scores, trimmed pseudobulk, marker sets), `summary/` (every number below).
Figure: `figures/fig38_within_state.png`.

Code: `scripts/extra_within_state.py` + `.sh`. It imports, and does not copy, `run_deseq` / `route_compare` / `sig`
(`paired_analysis.py`), `load_specimen_level` (`core_de.py`) and `read_obs` / `read_raw`
(`build_pseudobulk.py`). The model is the Core C1 pooled model: design `~ unit + condition`, unit = object|person, genes = DIS ∩ VAL
ids, then ≥ 10 counts in ≥ 3 pseudobulks. A hit is padj < 0.05 and |log2FC| > 1. The route split uses
the Core rules. **The new part is the pseudobulk = one specimen × one ordinary state, with ≥ 20 cells.**

Commands (submitted from the project root; partition `cscc-cpu-p`, logs
`/nfs-stor/yuqi.lei/HTA11/logs/extra_f4_<job>.out`; every `.err` is empty):

| Job | Command | What |
|---|---|---|
| 455674 | `sbatch scripts/extra_within_state.sh de primary --test` | ABS conventional only |
| 455675 | `sbatch scripts/extra_within_state.sh cells` | new-cell scores per cell, trimmed pseudobulk |
| 455677 | `sbatch scripts/extra_within_state.sh de primary` | 8 within-state fits + route split per state |
| 455680 | `sbatch scripts/extra_within_state.sh de trim` | 32 trimmed refits |
| 455694 | `sbatch scripts/extra_within_state.sh summary` | all tables below (455688 / 455689 were earlier summary runs; see record) |
| — | `python scripts/make_extra_f4_figure.py /nfs-stor/yuqi.lei/HTA11/derived figures` | fig38 (seconds, login node) |

## 2026-12-04 — Extra F4, step 1: paired DE inside each ordinary state (pooled DIS + VAL)

Source: `summary/s1_hits.tsv` (= `de/de_summary_primary.tsv`). The whole-specimen row comes from
`derived/core/pooled/de_summary_POOL.tsv`.

| Scope | Conv. people (DIS/VAL) | Conv. up / down | Conv. hits | Serr. people (DIS/VAL) | Serr. up / down | Serr. hits |
|---|---|---|---|---|---|---|
| whole specimen (Core C1) | 19 (11/8) | 750 / 372 | 1,122 | 15 (9/6) | 664 / 182 | 846 |
| ABS | 19 (11/8) | 242 / 120 | **362** | 15 (9/6) | 239 / 74 | **313** |
| GOB | 13 (8/5) | 616 / 235 | **851** | 13 (7/6) | 246 / 67 | **313** |
| TAC | 13 (7/6) | 365 / 173 | **538** | 12 (6/6) | 100 / 22 | **122** |
| STM | 5 (1/4) | 2 / 1 | 3 | 6 (1/5) | 2 / 1 | 3 |

STM is too thin to read (5 / 6 people, 1 of them in DIS). CT, EE and TUF have ≤ 3 paired people at ≥ 20 cells,
so they were not fitted.

### Within-state vs whole-specimen fold changes (`summary/s1_lfc_vs_whole.tsv`)

| State | Route | Spearman, all genes | Spearman, whole-specimen hits | Whole hits, same sign in state | State hits that are whole hits | State hits, same sign as whole |
|---|---|---|---|---|---|---|
| ABS | conv | 0.86 | 0.90 (706) | 99 % | 274 / 362 | 100 % |
| ABS | serr | 0.78 | 0.89 (601) | 100 % | 273 / 313 | 100 % |
| GOB | conv | 0.77 | 0.90 (622) | 97 % | 435 / 851 | 97 % |
| GOB | serr | 0.66 | 0.82 (402) | 97 % | 191 / 313 | 99 % |
| TAC | conv | 0.68 | 0.89 (474) | 97 % | 255 / 538 | 96 % |
| TAC | serr | 0.65 | 0.87 (289) | 99 % | 83 / 122 | 100 % |
| STM | conv / serr | 0.37 / 0.41 | 0.75 / 0.71 | 89 % / 85 % | 2 / 3, 1 / 3 | 100 % |

### Are the whole-specimen route sets also hits inside ordinary states? (`summary/s1_category_inside_states.tsv`)

"Hit in a state" means padj < 0.05 and |log2FC| > 1, with the same sign, in at least one of ABS / GOB / TAC / STM, in that route.

| Whole-specimen set | Route | Genes | Hit in a state | padj < 0.05, same sign, in a state | ABS / GOB / TAC hits |
|---|---|---|---|---|---|
| shared, up | conv | 264 | 157 (59 %) | 161 (61 %) | 80 / 134 / 90 |
| shared, up | serr | 264 | 145 (55 %) | 150 (57 %) | 109 / 87 / 41 |
| shared, down | conv | 94 | 62 (66 %) | 71 (76 %) | 42 / 34 / 23 |
| shared, down | serr | 94 | 54 (57 %) | 68 (72 %) | 41 / 24 / 4 |
| conventional-only, up | conv | 132 | **106 (80 %)** | 113 (86 %) | 49 / 86 / 57 |
| conventional-only, down | conv | 79 | 52 (66 %) | 65 (82 %) | 25 / 41 / 11 |
| serrated-only, up | serr | 140 | **81 (58 %)** | 102 (73 %) | 57 / 44 / 24 |
| serrated-only, down | serr | 15 | 7 (47 %) | 9 (60 %) | 6 / 0 / 1 |

The rest (20–53 %) are either explained only by the new cells arriving, or too weak to pass inside one state. Step 2 measures this
directly.

### Route split inside each state (`summary/s1_route_split_by_state.tsv`; Core rules)

| State | Shared | Conv-only | Serr-only | One route, diff n.s. | Conv-only also conv-only in whole | Serr-only also serr-only in whole |
|---|---|---|---|---|---|---|
| ABS | 116 | 6 | 8 | 368 | 4 | 6 |
| GOB | 170 | 69 | 9 | 492 | 37 | 6 |
| TAC | 68 | 40 | 3 | 344 | 20 | 1 |
| STM | 1 | 0 | 0 | 4 | 0 | 0 |

Inside ordinary cells the change is mostly **shared** between routes. A route-specific split appears
only in GOB and TAC on the conventional side (69 / 40 genes). Inside ABS almost nothing is route-specific (6 / 8).

### Textbook genes (`summary/s1_textbook.tsv`; log2FC, * = hit; "–" = not testable, too few counts)

| Gene | Route | Whole | ABS | GOB | TAC | STM |
|---|---|---|---|---|---|---|
| APCDD1 | conv | +4.67* | +2.58* | +3.56* | +4.54* | – |
| NKD1 | conv | +4.67* | +2.10* | +4.88* | +4.22* | – |
| AXIN2 | conv | +1.59* | +0.99 (padj 4e-4, under the LFC cut) | +1.01* | +1.61* | +1.33 |
| LGR5 | conv | +1.95* | +1.42* | +2.85* | +0.56 | +0.32 |
| ASCL2 | conv | +2.30* | +2.46* | +1.66* | +2.02* | +0.77 |
| same five | serr | −0.38 to +0.40, none a hit | ABS/GOB/TAC: none a hit (LGR5 GOB +1.05, padj 0.16) | | | |
| TFF1 | serr | +4.87* | +4.23* | +2.82* | +5.85* | +2.60 |
| TFF2 | serr | +4.87* | +3.03* | +3.78* | +4.03 (padj 0.25) | – |
| MUC5AC | serr | +8.16* | +5.63* | +8.29* | +5.05* | – |
| CTSE | serr | +3.05* | +3.10* | +1.06* | +2.39* | – |
| ANXA10 | serr | +2.58* | +0.46 | +0.60 | – | – |
| TFF1 / CTSE | conv | +0.42 / +0.16 | +1.12 / +1.10 (n.s.) | −0.25 / −0.18 | **+2.96* / +1.06** | – |
| MUC5AC | conv | +3.86* | – | +5.30* | – | – |

Absolute levels (`summary/s1_textbook_cpm_by_state.tsv`, pooled CPM; healthy → own-route polyp):

| Gene | ABS | GOB | TAC | new state in the polyp |
|---|---|---|---|---|
| NKD1 | 0.4 → 3.2 | 0.6 → 37 | 1.1 → 37 | ASC 90 |
| APCDD1 | 0.2 → 2.0 | 0.3 → 10 | 0.7 → 24 | ASC 60 |
| LGR5 | 3.1 → 6.0 | 2.9 → 21 | 27 → 50 | ASC 124 |
| TFF1 | 15 → 394 | 309 → 4,017 | 5 → 435 | SSC 5,561 |
| TFF2 | 0.4 → 17 | 10 → 366 | 0.1 → 17 | SSC 493 |
| MUC5AC | 0.1 → 22 | 1.3 → 404 | 0.2 → 39 | SSC 253 |

Also in the table: conventional-polyp TUF cells carry NKD1 201 and APCDD1 111 CPM, above ASC. Few cells, not fitted; this looks like
labelling leakage into a small state.

## 2026-12-04 — Extra F4, step 2: composition vs expression split of the whole-specimen change

Source: `summary/s2_decomposition_summary.tsv`, `s2_decomposition_genes.tsv`,
`s2_decomposition_people.tsv`, `s2_textbook.tsv`. Units are the Core C1 people (19 conventional / 15 serrated),
with the exact specimens of the C1 fit (`derived/core/pooled/meta_POOL_*.tsv`).

Method. For each person, the polyp CPM minus the healthy CPM is split per gene. Each state has a weight w = its UMI share and a profile
e = its CPM; the split is exact.
- Composition: Σ Δw·e_healthy.
- Expression: Σ w_healthy·Δe.
- Interaction: Σ Δw·Δe.

ASC / SSC have no healthy counterpart. Their whole contribution change (w_P·e_P − w_H·e_H) counts as composition,
and the three terms run over the 7 ordinary states. Healthy lining holds 0.8 % / 0.4 % new-state UMI
(median), polyps 36 % / 29 %. The headline is the Shapley share, composition + ½ interaction. Each gene's share =
mean over people of the term / mean over people of the change. 3 conventional hits whose mean CPM change disagrees in sign with the
fit are left out.

| Route | Genes (whole hits) | Composition share, median (Shapley) | Bounds (expr. at healthy / at polyp) | Genes > 0.5 composition |
|---|---|---|---|---|
| conventional, all | 1,119 | **0.46** | 0.61 / 0.33 | 43 % |
| conventional, up | 748 | 0.52 | 0.63 / 0.43 | 54 % |
| conventional, down | 371 | 0.37 | 0.58 / 0.18 | 20 % |
| conventional-only, up | 132 | 0.57 | 0.68 / 0.46 | 70 % |
| shared, up (conv fit) | 264 | 0.48 | 0.63 / 0.38 | 48 % |
| serrated, all | 846 | **0.48** | 0.58 / 0.39 | 46 % |
| serrated, up | 664 | 0.53 | 0.62 / 0.45 | 56 % |
| serrated, down | 182 | 0.32 | 0.46 / 0.17 | 9 % |
| serrated-only, up | 140 | 0.58 | 0.65 / 0.49 | 67 % |
| shared, up (serr fit) | 264 | 0.52 | 0.61 / 0.42 | 51 % |

Per person, the Shapley composition share is the median over the person's hit genes that move with the fit's sign.

| Route | Median (IQR) | Range | Spearman with the person's new-state UMI share |
|---|---|---|---|
| conventional (19) | 0.38 (0.28–0.53) | −0.01 to 0.62 | 0.86 |
| serrated (15) | 0.42 (0.14–0.58) | −0.02 to 0.69 | 0.89 |

Textbook genes, Shapley composition share. Conventional: APCDD1 0.77, NKD1 0.76, LGR5 0.79, ASCL2 0.75,
AXIN2 0.64. Serrated: ANXA10 0.92, CTSE 0.68, TFF1 0.67, TFF2 0.65, MUC5AC 0.54. MUC5AC in
conventional is 0.29; its rise there sits in goblet cells.

## 2026-12-04 — Extra F4, step 3: labelling leakage and ambient RNA

### Trimming the most new-cell-like polyp cells (`summary/s3_trim_survival.tsv`, `s3_textbook_trim.tsv`)

Per-cell score: the mean log1p(CP10k) of 50 marker genes. Each marker set is one new state (ASC from conventional polyps, SSC from
serrated polyps, pooled) against the same ordinary state in healthy lining (`cells/marker_sets.tsv`).
Textbook genes, MT- and RP genes are excluded from the markers. Within each polyp specimen × state, the top 10 % or 20 % of cells by
the route's score were dropped. Two versions: "polyp" trims only polyps, "both" trims healthy cells too, by the same score.
Same people and specimens as the main fit.

| State | Route | Main hits | Trim 20 % polyp: hits / kept / same sign / median LFC ratio | Trim 20 % both: hits / kept / same sign / LFC ratio |
|---|---|---|---|---|
| ABS | conv | 362 | 198 / 49 % / 93 % / 0.88 | 315 / 71 % / 88 % / 0.99 |
| ABS | serr | 313 | 205 / 54 % / 89 % / 0.87 | 195 / 54 % / 86 % / 0.90 |
| GOB | conv | 851 | 611 / 68 % / 91 % / 0.91 | 679 / 72 % / 87 % / 0.95 |
| GOB | serr | 313 | 228 / 62 % / 87 % / 0.90 | 181 / 51 % / 85 % / 0.88 |
| TAC | conv | 538 | 408 / 69 % / 89 % / 0.92 | 437 / 67 % / 81 % / 0.96 |
| TAC | serr | 122 | **33 / 23 %** / 85 % / 0.83 | 28 / 22 % / 80 % / 0.85 |

At 10 % trimming, 65–83 % of hits are kept (TAC serrated 35–38 %). No random-drop control was run, so part of the loss in
hit count is just fewer cells. The LFC ratio (median 0.83–0.99) is the cleaner read: effect sizes
shrink by about 10 %, not to zero.

Textbook genes after trimming 20 % of polyp cells, log2FC (main → trimmed):

| Gene | Route | ABS | GOB | TAC |
|---|---|---|---|---|
| NKD1 | conv | 2.10 → 1.79 | 4.88 → 3.74 | 4.22 → 3.67 |
| LGR5 | conv | 1.42 → 0.54 | 2.85 → 1.88 | 0.56 → 0.54 |
| ASCL2 | conv | 2.46 → 1.45 | 1.66 → 1.23 | 2.02 → 1.90 |
| AXIN2 | conv | 0.99 → 0.45 | 1.01 → 0.72 | 1.61 → 1.43 |
| TFF1 | serr | 4.23 → 3.29 | 2.82 → 1.71 | 5.85 → 3.77 |
| TFF2 | serr | 3.03 → 1.71 | 3.78 → 2.71 | — |
| MUC5AC | serr | 5.63 → 5.16 | 8.29 → 7.01 | 5.05 → 3.73 |
| CTSE | serr | 3.10 → 2.18 | 1.06 → 0.64 | 2.39 → 2.14 |

LGR5 and ASCL2 inside ABS lose most of their rise; the Wnt genes inside GOB / TAC keep most of theirs.

Shift of the whole state (`summary/s3_leakage_summary.tsv`): the share of a person's polyp cells above the 95th
percentile of the same person's healthy cells of that state, on the new-cell score. With no shift this would be 5 %.

| State | Conv. median (IQR), people | Serr. median (IQR), people |
|---|---|---|
| ABS | 37 % (29–65), 19 | 41 % (12–66), 15 |
| GOB | 66 % (55–88), 13 | 61 % (20–79), 13 |
| TAC | 86 % (69–95), 13 | 43 % (16–81), 12 |
| STM | 39 %, 5 | 28 %, 6 |

The polyp's ordinary cells are shifted as a group toward the new-cell profile, well beyond a 10–20 % tail.

### Ambient-RNA check (added; `summary/s3_ambient_ratio.tsv`, `s3_ambient_ratio_genes.tsv`)

If the change inside a state were only ambient RNA from the polyp, it would be a small fraction (≈ 0.02–0.10) of the
whole-specimen change, the same for every gene. rho = the state's CPM change / the whole-specimen CPM change, each a mean over people. It is computed
for genes that are hits in both, with the same sign.

| State | Route | People | Genes | Median rho (IQR) | rho < 0.1 | rho > 0.3 |
|---|---|---|---|---|---|---|
| ABS | conv | 19 | 274 | 0.76 (0.48–1.16) | 1 % | 89 % |
| GOB | conv | 13 | 435 | 0.99 (0.64–1.58) | 2 % | 92 % |
| TAC | conv | 13 | 255 | 0.93 (0.70–1.22) | 2 % | 95 % |
| ABS | serr | 15 | 273 | 0.62 (0.43–0.93) | 0 % | 89 % |
| GOB | serr | 13 | 191 | 1.25 (0.77–2.07) | 0 % | 95 % |
| TAC | serr | 12 | 83 | 1.04 (0.62–1.46) | 2 % | 93 % |

Textbook genes, rho in ABS / GOB / TAC:
- conventional: NKD1 0.09 / 0.52 / 0.61; APCDD1 0.25 / 0.18 / 0.62; LGR5 0.29 / 0.30 / –; ASCL2 0.26 / 0.31 / 0.81.
- serrated: TFF1 0.26 / 1.44 / 0.25; TFF2 0.16 / 2.81 / –; MUC5AC 0.22 / 2.93 / 0.35; CTSE 0.49 / 0.24 / 0.24.

## 2026-12-04 — Extra F4, step 4: the authors' k = 30 NMF programmes

Source: `summary/s4_nmf_paired.tsv`, `s4_nmf_route_difference.tsv`, `s4_nmf_programmes.tsv`,
`s4_nmf_paired_by_state.tsv`, `s4_nmf_route_difference_by_state.tsv`, `s4_nmf_topn_sensitivity.tsv`.
Spectra: `/nfs-stor/yuqi.lei/HTA11/data/osf_hftq2/scRNA/VUMC_NMF/VUMC_NMF.gene_spectra_score.k_30.dt_0_1.txt`.
The file was already present.

Method:
- Score = the mean, over a programme's top 50 genes by spectra score, of log2(CPM + 1), z-scored per gene within each object.
- 47–50 of each programme's 50 genes are found.
- Scored on the whole-specimen pseudobulk (≥ 30 cells), and per state at ≥ 20 cells.
- Per person: mean polyp score − mean healthy score.
- Per route: signed-rank test, BH over 30 × 2.
- Route difference: Mann–Whitney on the people's changes, BH over 30.

18 of the 30 programmes are non-epithelial (B, T, myeloid, stromal, endothelial) and are scored here on epithelial cells only. Labels are our reading of
the top genes.

| Programme (top genes) | Conv. median Δ (people up / 19), FDR | Serr. median Δ (up / 15), FDR | Route FDR |
|---|---|---|---|
| **P11 gastric (TFF1, REG4, KRT19, S100P, TM4SF4, CTSE)** | **−0.34 (5), 0.012** | **+0.64 (14), 0.006** | **0.001** |
| P21 Wnt / stem (NOTUM, IGF2, NKD1, APCDD1) | +0.49 (17), 0.004 | +0.28 (11), 0.049 | 0.34 |
| P22 mature colonocyte (AQP8, CLCA4, CEACAM7) | −0.80 (2), 0.003 | −0.24 (4), 0.19 | 0.085 |
| P10 BEST4 / CA7 | −0.94 (3), 0.003 | −0.34 (2), 0.004 | 0.26 |
| P5 KRT7 / PSCA / AQP5 | +0.53 (16), 0.003 | +0.61 (12), 0.006 | 0.53 |
| P9 CEACAM6 / CLDN4 / GDF15 | +0.39 (14), 0.016 | +0.61 (13), 0.005 | 0.52 |
| P12 MTRNR2L / CYP11A1 | +0.37 (16), 0.004 | +0.22 (11), 0.064 | 0.53 |
| P29 EC cell (TPH1, CHGA) | −0.24 (6), 0.42 | +0.36 (11), 0.064 | 0.11 |
| P6 lipid macrophage / P15 plasma cell | +0.06 / +0.05, n.s. | +0.41 / +0.49, 0.004 / 0.007 | 0.085 / 0.085 |

- **Only P11 separates the routes at FDR < 0.05.** It is also the only one with an epithelial-only correction
  (BH over 12 programmes; next P22 0.056, P29 0.073). Top-20 and top-100 genes give the same single
  programme (route FDR 0.0015 / 0.0009). P21 (Wnt) never separates (route FDR 0.27 / 0.53).
- 31 of 60 programme × route changes have FDR < 0.05: 12 of 24 epithelial, 19 of 36 non-epithelial.
  Of the non-epithelial ones, 15 are in serrated and 4 in conventional.
- DIS → VAL: all 31 FDR < 0.05 changes have the same sign of the median in DIS and VAL. Over all 60, 42 do.
- Inside ordinary states, P11 still separates the routes in ABS (route FDR 0.036; conv −0.34, serr +0.30) and
  GOB (0.026; −0.33 / +0.26), but not in TAC (0.90) or STM (0.67). Inside each state, P21 rises in
  conventional (ABS +0.29, FDR 0.062; GOB +0.51, 0.007; TAC +0.31, 0.034) and less in serrated
  (+0.26 / +0.16 / +0.06). P10 and P22 fall in both routes in ABS and GOB.
  P6 (ABS) and P26 (ABS) also pass the route test inside a state; both are non-epithelial.

## 2026-12-04 — Extra F4: conclusions

- **(a) The route signal is not only the new cells.** The polyp's ordinary ABS, GOB and TAC cells change as well:
  - 122–851 hits per state × route.
  - Within-state fold changes have the same sign as the whole-specimen ones for 97–100 % of whole-specimen hits (Spearman 0.82–0.90).
  - 55–80 % of the whole-specimen shared / route-only genes are hits inside an ordinary state.
- **About half the whole-specimen change is cell mix.** Shapley composition share, median over hits: 0.46 conventional, 0.48 serrated
  (bounds 0.33–0.61 / 0.39–0.58). Up genes and route-only genes lean toward composition (0.57 / 0.58);
  down genes toward change inside cells (0.32–0.37). Per person, the composition share follows how many new
  cells the polyp has (Spearman 0.86 / 0.89).
- **The textbook route genes are mostly the new cells arriving** (composition 0.64–0.92). They do also rise inside ordinary
  cells, strongly in GOB and TAC. Inside ABS the rise is small in absolute terms (NKD1 0.4 → 3 CPM vs ASC 90), is near the
  ambient range (rho 0.09–0.29), and LGR5 / ASCL2 in ABS lose most of it when the most ASC-like 20 % is
  trimmed. In serrated goblet cells TFF1 / TFF2 / MUC5AC reach SSC-like levels (rho 1.4–2.9); that part is
  goblet cells changing, not leakage or ambient RNA.
- **Inside ordinary cells the change is mostly shared between routes.** ABS has 6 / 8 route-only genes against 116 shared. The
  route split inside ordinary cells shows mainly in conventional GOB / TAC (69 / 40 conventional-only).
- **The leakage caveat does not remove the within-state signal.** After trimming the 20 % most new-cell-like polyp
  cells, effect sizes keep 83–99 % (median ratio) and signs agree for 85–93 % of hits. Hit counts fall to 23–72 %.
  TAC serrated is the fragile one (23 %). The polyp's ordinary cells are shifted as a whole (37–86 % of cells above the
  healthy 95th percentile). This alone cannot tell a mislabelled whole population from genuinely changed ordinary cells.
- **(b) Of the authors' 30 programmes, only one separates the routes: P11, the gastric programme** (TFF1, REG4,
  CTSE). It goes up in serrated (14 / 15 people) and down in conventional (5 / 19 up); route FDR 0.001. This is robust to
  10 / 50 / 100 top genes, and the split also holds inside ABS and GOB. The Wnt programme P21 rises in both routes,
  more in conventional, but does not separate them (route FDR 0.34), although its genes APCDD1 / NKD1 do at the gene level.
  Non-epithelial programmes scored on epithelial cells drift up in serrated; they are not read as biology.

## 2026-12-04 — Extra G3: regulators and pathways behind the pooled gene sets

Merged from the G3 part file. Results only; choices, job
log and caveats in [12_04_record.md](12_04_record.md). Figure: `figures/fig41_regulators.png`.

All tables are under `/nfs-stor/yuqi.lei/HTA11/derived/extra_g3/` (`G3/` below; not in git).
Every number below is printed by `python scripts/extra_regulators.py summary
/nfs-stor/yuqi.lei/HTA11/derived` (saved as `G3/summary_stdout.txt`) or read directly from the named
table. Input: pooled DIS + VAL paired PyDESeq2 fit (`derived/core/pooled/`), categories from
`route_compare_POOL_all.tsv`, LOPO cores from `core/summary/c2_POOL_core_*.txt`.
Slurm job 456465 (preranked GSEA, 1,000 permutations), test job 456464; ORA and summary on the
login node.

**Library versions** (all in `/nfs-stor/yuqi.lei/HTA11/data/genesets/`, md5 in `SOURCES.tsv`):
MSigDB_Hallmark_2020, KEGG_2021_Human, Reactome_Pathways_2024, GO_Biological_Process_2025,
TRRUST_Transcription_Factors_2019 (human entries), ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X,
ChEA_2022 (all from Enrichr, downloaded 2026-12-04; Hallmark cached 2026-10-19), CollecTRI and
DoRothEA A–C (OmniPath REST, downloaded 2026-12-04).

Methods in one line each: **ORA** = hypergeometric, background = 16,570 symbols tested in both
route fits, restricted per library to genes in that library; BH within library × set. **GSEA** =
gseapy prerank on the pooled Wald stat per route and on the route-difference z (+ = larger in
conventional). **Signed activity** = per TF, t of the slope of the stat on CollecTRI edge signs
(ULM-style; + = activated targets up).

### Gene sets tested (`G3/query_sets.tsv`; Ensembl-only ids dropped)

| Set | Up | Down | LOPO core up | core down |
|---|---|---|---|---|
| shared | 253 | 87 | 163 | 43 |
| conventional-only | 116 | 76 | 70 | 27 |
| serrated-only | 136 | 15 | 71 | 7 |

### ORA: terms at FDR < 0.05 per library and set (`G3/ora_all.tsv.gz`, `ora_fdr05.tsv`)

| Library (genes in universe) | shared up | shared down | conv up | conv down | serr up | serr down |
|---|---|---|---|---|---|---|
| Hallmark 2020 (3,765) | 2 | 0 | 0 | 1 | 4 | 0 |
| KEGG 2021 (6,025) | 4 | 8 | 1 | 0 | 0 | 0 |
| Reactome 2024 (8,702) | 0 | 0 | 1 | 0 | 0 | 0 |
| GO BP 2025 (11,608) | 2 | 0 | 5 | 0 | 0 | 0 |
| TRRUST 2019 (1,757) | 0 | 0 | 0 | 0 | 0 | 0 |
| ENCODE/ChEA consensus (11,808) | 3 | 1 | 2 | 0 | 0 | 0 |
| ChEA 2022 (14,089) | 62 | 1 | 60 | 3 | 19 | 3 |
| CollecTRI (5,210) | 4 | 1 | 0 | 1 | 20 | 0 |
| DoRothEA A–C (8,053) | 0 | 0 | 1 | 0 | 0 | 0 |

### ORA: main pathway terms, with the LOPO-core re-test (`G3/ora_top.tsv`, `ora_robustness.tsv`)

| Set | Term (library) | Overlap / set size | Fold | FDR | Core FDR |
|---|---|---|---|---|---|
| conv up | Wnt signaling pathway (KEGG) | 11 / 132 | 12.6 | 1.6e-7 | **8.0e-8** |
| conv up | Negative regulation of Wnt signaling (GO:0030178) | 9 / 113 | 12.2 | 2.2e-4 | **9.7e-5** |
| conv up | Regulation of FZD by ubiquitination (Reactome) | 4 / 19 | 33.3 | 0.010 | **0.0014** |
| conv down | Fatty acid metabolism (Hallmark) | 6 / 141 | 5.2 | 0.042 | 0.93 |
| shared up | Cytokine-cytokine receptor interaction (KEGG) | 13 / 146 | 6.2 | 4.0e-5 | **0.0032** |
| shared up | Inflammatory response (Hallmark) | 10 / 140 | 3.9 | 0.0095 | **0.014** |
| shared up | IL-17 signaling pathway (KEGG) | 6 / 60 | 6.9 | 0.016 | **0.043** |
| shared up | Antimicrobial humoral response (GO:0019730) | 9 / 68 | 8.5 | 0.0045 | 0.86 |
| shared down | Bile secretion (KEGG) | 7 / 58 | 20.2 | 1.1e-5 | 0.11 |
| shared down | Steroid hormone biosynthesis / retinol metabolism (KEGG) | 4 / 34, 4 / 39 | 19.7, 17.2 | 0.0069, 0.0080 | 1.0, 1.0 |
| serr up | Complement (Hallmark) | 11 / 171 | 3.8 | 0.0056 | 0.47 |
| serr up | Coagulation (Hallmark) | 8 / 99 | 4.8 | 0.0056 | 0.13 |
| serr up | Cholesterol homeostasis (Hallmark) | 6 / 70 | 5.0 | 0.018 | 0.21 |
| serr up | TNF-α signalling via NF-κB (Hallmark) | 9 / 167 | 3.2 | 0.022 | 0.13 |

Robustness over all libraries (main-set terms at FDR < 0.05 still < 0.05 on the core set):
conv up 34 / 70, shared up 46 / 77, conv down 3 / 5, serr up 3 / 43, shared down 0 / 11,
serr down 0 / 3. Serrated-up survivors: SOX2 (ChEA, SW620), SREBF1 and PPARG (CollecTRI).

### ORA: transcription-factor target sets (`G3/tf_evidence.tsv`; best FDR over the 5 TF libraries)

| Set | TF | Best library / term | Overlap | FDR | Core best FDR |
|---|---|---|---|---|---|
| conv up | **CTNNB1** | ChEA 2022, ChIP in LGR5+ intestinal stem cells | 9 (APCDD1, AXIN2, EDAR, IL17RD, LEF1, LGR6, LRRC2, NKD1, ZNRF3) | 2.3e-6 | 2.2e-4 |
| conv up | **TCF7L2** | DoRothEA A–C | 8 (AXIN2, LEF1, LGR6, MMP7, NKD1, PLCB4, TGFBR3, ZNRF3) | 2.1e-5 | 3.3e-4 |
| conv up | MTF2 (PRC2) | ChEA 2022, mouse ES cells | 43 | 1.6e-11 | 8.5e-6 |
| shared up | EZH2 (PRC2) | ChEA 2022, mouse ES cells | 47 | 2.3e-7 | 1.3e-5 |
| shared up | SOX2 | ChEA 2022, SW620 (1,794-gene set) | 61 | 2.7e-7 | 1.3e-5 |
| serr up | SOX2 | same set | 41 | 5.0e-6 | 0.014 |
| conv down | SOX2 | same set | 21 | 0.024 | 0.043 |
| serr up | FOSL1 (AP-1) | ChEA 2022 | 25 | 0.0030 | 0.092 |
| serr up | AP-1 dimers (FOS/FOSL/JUN family) and JUNB, EGR1 | CollecTRI | 14–15 | 0.042 | n.s. |
| serr up | SREBF1 / SREBF2 | CollecTRI | 8 / 5 | 0.042 / 0.047 | 0.050 / n.s. |
| shared down | HNF1A | CollecTRI | 8 | 9.5e-4 | 0.44 |
| conv down | CDX2 | ChEA 2022, CACO-2 | 8 | 0.036 | 0.30 |
| shared down | CDX2 | CollecTRI | 5 | 0.057 | 1.0 |

Polycomb (PRC1/PRC2) ChIP sets dominate shared up and conv up: EZH2, SUZ12, RNF2, RING1B, JARID2,
KDM2B, PHC1 are 7 of the top 12 shared-up TFs (MTF2 tops conventional up). EZH2 and SUZ12 themselves are unchanged
(EZH2 log2FC −0.08 / −0.22, padj 0.45 / 0.20; `G3/tf_textbook.tsv`). These ChEA sets (>1,000 genes)
are outside the GSEA size window; the ENCODE EZH2 consensus set gives GSEA NES +1.33, FDR 0.056
(conventional) and +1.25, FDR 0.26 (serrated).

### Preranked GSEA on the full ranking (`G3/gsea_all.tsv.gz`)

Sets at FDR < 0.05 / tested:

| Library | conventional | serrated | difference |
|---|---|---|---|
| Hallmark | 29 / 50 | 31 / 50 | 35 / 50 |
| KEGG | 76 / 304 | 28 / 303 | 100 / 303 |
| Reactome | 261 / 1,254 | 98 / 1,243 | 368 / 1,237 |
| GO BP | 97 / 2,296 | 37 / 2,236 | 184 / 2,221 |
| TRRUST | 2 / 162 | 5 / 159 | 3 / 155 |
| ENCODE/ChEA consensus | 27 / 78 | 7 / 79 | 26 / 79 |
| ChEA 2022 | 81 / 351 | 73 / 353 | 87 / 353 |
| CollecTRI | 2 / 505 | 38 / 505 | 46 / 501 |
| DoRothEA A–C | 88 / 266 | 100 / 265 | 14 / 265 |

Selected sets, NES / FDR (FDR 0.000 = no permutation of 1,000 reached the observed score):

| Set (library) | Conventional | Serrated | Difference (+ = conv larger) |
|---|---|---|---|
| Wnt/β-catenin (Hallmark) | **+1.95 / 0.001** | −1.38 / 0.041 | +2.27 / 0.000 |
| Wnt signaling pathway (KEGG) | +1.76 / 0.054 | +0.76 / 0.93 | +1.86 / 0.044 |
| CTNNB1 ChIP, LGR5+ stem cells (ChEA) | **+1.89 / 0.009** | +1.08 / 0.41 | +2.02 / 0.002 |
| TCF7L2 (DoRothEA) | +2.44 / 0.000 | +1.53 / 0.046 | +2.01 / 0.011 |
| Myc targets V1 (Hallmark) | −2.32 / 0.000 | −0.92 / 0.72 | −2.12 / 0.000 |
| E2F targets (Hallmark) | −2.18 / 0.000 | −2.25 / 0.000 | +0.69 / 0.98 |
| Oxidative phosphorylation (Hallmark) | −3.65 / 0.000 | −2.62 / 0.000 | −3.11 / 0.000 |
| TNF-α via NF-κB (Hallmark) | −1.24 / 0.12 | **+1.94 / 0.000** | −2.29 / 0.000 |
| Inflammatory response (Hallmark) | +1.29 / 0.19 | **+1.95 / 0.000** | −2.01 / 0.000 |
| Cholesterol homeostasis (Hallmark) | −1.62 / 0.006 | **+2.16 / 0.000** | −2.74 / 0.000 |
| Steroid biosynthesis (KEGG) | −1.27 / 0.19 | +2.04 / 0.001 | −2.27 / 0.000 |
| Unfolded protein response (Hallmark) | −1.22 / 0.13 | +2.01 / 0.000 | −2.30 / 0.000 |
| mTORC1 signalling (Hallmark) | −2.30 / 0.000 | +1.69 / 0.004 | −2.77 / 0.000 |
| KRAS signalling up (Hallmark) | −1.29 / 0.082 | +1.47 / 0.027 | −1.72 / 0.002 |
| Interferon-γ response (Hallmark) | −1.58 / 0.009 | +1.22 / 0.17 | −1.84 / 0.000 |
| Interferon-α response (Hallmark) | −1.41 / 0.032 | +1.25 / 0.15 | −1.90 / 0.000 |
| MAPK signaling pathway (KEGG) | −1.10 / 0.36 | +1.12 / 0.51 | −1.37 / 0.11 |
| SREBF1 (CollecTRI) | −1.51 / 0.27 | **+2.16 / 0.002** | −2.36 / 0.000 |
| SPDEF (CollecTRI) | +1.02 / 0.72 | +2.08 / 0.006 | −1.91 / 0.020 |
| ETS1 (CollecTRI) | +1.28 / 0.65 | +2.01 / 0.007 | −1.71 / 0.046 |
| CDX2 (TRRUST) | −1.69 / 0.23 | +1.16 / 0.45 | −1.98 / 0.019 |

### Signed TF activity (CollecTRI ULM, `G3/tf_activity_collectri.tsv`) and the TF's own change

Regulators with target activity FDR < 0.05: conventional 11 / 721, serrated 72 / 720, difference
76 / 715 (regulators with ≥ 5 targets in the ranking, AP-1 dimers counted separately). Of those with
a measured own change (575 in fig41 b, 571 in c): 11 conventional, 45 serrated at FDR < 0.05. Activity FDR < 0.05 **and** own
pooled padj < 0.05 in the same direction (`fig41` b–c, filled outlined points): conventional 4
(NFYA, NR1H4, E2F4, FEV — all down), serrated 7 (JUNB, NFKB2, SPDEF, STAT3, PAX9, ATF4 up; MBD2 down).

| TF | Expected | Activity t / FDR conv | serr | difference | Own log2FC (padj) conv | serr |
|---|---|---|---|---|---|---|
| TCF7L2 | conv: Wnt | **+3.67 / 0.022** | +1.84 / 0.29 | +1.78 / 0.32 | +0.03 (0.87) | +0.15 (0.53) |
| CTNNB1 | conv: Wnt | +3.25 / 0.070 | **+4.27 / 0.0006** | −0.53 / 0.83 | −0.11 (0.45) | +0.08 (0.70) |
| LEF1 | conv: Wnt | +2.71 / 0.16 | +0.53 / 0.86 | +2.07 / 0.21 | **+1.27 (0.0002)** | +0.10 (0.81) |
| TCF7 | conv: Wnt | +1.29 / 0.61 | +1.26 / 0.55 | +0.10 / 0.97 | **+1.44 (<1e-4)** | +0.67 (0.004) |
| ASCL2 | conv: stem | −0.98 / 0.69 | +0.94 / 0.70 | −2.12 / 0.20 | **+2.30 (<1e-4)** | +0.18 (0.69) |
| MYC | conv: Wnt target | **−3.61 / 0.025** | −1.12 / 0.60 | −2.55 / 0.088 | +0.06 (0.86) | +0.16 (0.70) |
| JUN (AP-1) | serr: MAPK | −0.66 / 0.84 | **+6.49 / <1e-4** | −6.77 / <1e-4 | +0.28 (0.12) | −0.33 (0.13) |
| JUNB (AP-1) | serr: MAPK | +0.15 / 0.96 | **+6.00 / <1e-4** | −5.84 / <1e-4 | −0.02 (0.93) | **+0.46 (0.042)** |
| ETS1 | serr: MAPK | +1.26 / 0.62 | **+6.46 / <1e-4** | −4.20 / 0.0004 | −0.18 (0.24) | −0.40 (0.052) |
| FOSL1 | serr: AP-1 | +0.99 / 0.69 | +1.93 / 0.26 | −0.40 / 0.88 | **+2.20 (<1e-4)** | **+3.28 (<1e-4)** |
| NFKB1 | serr: NF-κB | −1.39 / 0.57 | **+4.61 / 0.0001** | −5.72 / <1e-4 | −0.10 (0.32) | −0.05 (0.64) |
| NFKB2 | serr: NF-κB | −1.97 / 0.41 | **+3.88 / 0.002** | −5.46 / <1e-4 | +0.43 (0.033) | **+0.67 (0.003)** |
| RELA | serr: NF-κB | −1.55 / 0.51 | **+4.04 / 0.0014** | −5.05 / <1e-4 | +0.15 (0.21) | +0.21 (0.15) |
| STAT3 | inflammation | +1.43 / 0.56 | **+3.63 / 0.005** | −2.41 / 0.12 | +0.29 (0.004) | **+0.22 (0.027)** |
| STAT1 | serr: interferon | −0.17 / 0.95 | +2.79 / 0.053 | −3.03 / 0.026 | −0.08 (0.72) | +0.04 (0.85) |
| IRF1 | serr: interferon | −0.97 / 0.69 | +0.90 / 0.70 | −1.56 / 0.41 | −0.10 (0.62) | −0.01 (0.98) |
| SREBF1 | — | −1.77 / 0.43 | **+4.47 / 0.0003** | −6.27 / <1e-4 | +0.11 (0.30) | +0.14 (0.26) |
| SREBF2 | — | −2.96 / 0.10 | **+4.98 / <1e-4** | −7.31 / <1e-4 | −0.25 (0.019) | +0.10 (0.45) |
| SPDEF | goblet | +0.63 / 0.84 | **+4.01 / 0.0015** | −3.20 / 0.015 | −0.31 (0.34) | **+0.70 (0.015)** |
| FOXA1 | serr: foregut | −1.24 / 0.63 | **+3.03 / 0.030** | −4.25 / 0.0004 | −0.80 (0.0005) | −0.54 (0.020) |
| FOXA2 | serr: foregut | −3.05 / 0.10 | +2.17 / 0.18 | −5.52 / <1e-4 | +0.31 (0.48) | +0.70 (0.059) |
| SOX2 | serr: gastric | +0.38 / 0.90 | −0.45 / 0.90 | +0.62 / 0.82 | not tested | +2.13 (0.061) |
| PDX1 | serr: pyloric | −1.05 / 0.68 | −0.21 / 0.95 | −0.76 / 0.77 | +1.54 (0.0004) | **+2.79 (<1e-4)** |
| GATA4 | serr: gastric | −0.81 / 0.77 | −0.62 / 0.83 | −0.45 / 0.86 | +0.08 (0.79) | **+1.01 (0.009)** |
| ONECUT2 | serr: gastric | no CollecTRI regulon | | | −0.06 (0.89) | **+1.07 (0.001)** |
| CDX2 | serr: loss | −1.23 / 0.63 | +1.23 / 0.56 | −2.59 / 0.083 | **−0.36 (<1e-4)** | **−0.67 (<1e-4)** |
| HNF4A | serr: loss? | −1.06 / 0.68 | −0.13 / 0.97 | −1.32 / 0.49 | −0.31 (0.001) | −0.11 (0.34) |
| PPARG | — | **−5.47 / <1e-4** | −2.52 / 0.090 | −3.59 / 0.004 | −0.17 (0.36) | −0.41 (0.047) |
| E2F4 | — | **−4.08 / 0.0065** | **−3.77 / 0.003** | −0.42 / 0.88 | −0.33 (0.030) | −0.03 (0.91) |
| NR1H4 (FXR) | — | **−4.30 / 0.003** | −3.20 / 0.018 | −1.47 / 0.44 | **−1.04 (0.0009)** | −0.79 (0.12) |

Own-change columns: `G3/tf_textbook.tsv` (same values as
`core/pooled/de_POOL_{route}_all.tsv`). Bold = activity FDR < 0.05, or own padj < 0.05 in the
direction that supports the claim.

### Conclusions (plain)

- **Conventional: Wnt / β-catenin–TCF, confirmed on every line of evidence.** Wnt genes are the
  top pathway in conventional-only up (KEGG FDR 1.6e-7, core 8.0e-8); β-catenin and TCF7L2 target
  sets are enriched (FDR 2.3e-6 and 2.1e-5, both hold on the core set); TCF7L2 target activity is up
  (t +3.67, FDR 0.022); the TCF-family / Wnt-target TFs LEF1, TCF7 and ASCL2 are themselves up,
  while CTNNB1 and TCF7L2 mRNA are not (as expected for a post-translational pathway).
- **MYC does not behave as the textbook expects:** MYC mRNA is unchanged and MYC targets go *down*
  in conventional polyps vs own healthy lining (activity t −3.61, FDR 0.025; Hallmark Myc V1 −2.32).
  Conventional polyps also lose PPARG / PPARA / FXR (NR1H4) target activity and oxidative
  phosphorylation.
- **Serrated: NF-κB, AP-1 and SREBP (cholesterol) programmes.** Strongest signed activity in serrated:
  JUN +6.49, ETS1 +6.46, JUNB +6.00, SREBF2 +4.98, NFKB1 +4.61, SREBF1 +4.47 (all FDR ≤ 3e-4), each
  significantly larger than in conventional (difference FDR < 1e-3). JUNB, NFKB2, STAT3 and FOSL1
  are themselves up. Hallmark TNF-α/NF-κB, inflammatory response and cholesterol homeostasis are up
  in serrated GSEA (NES +1.94 / +1.95 / +2.16, FDR < 0.001).
- **Interferon is not a serrated programme here:** IFN-γ / IFN-α GSEA n.s. in serrated (FDR 0.17 /
  0.15), STAT1 activity borderline (FDR 0.053), IRF1 flat. KEGG MAPK is n.s. (FDR 0.51); the "MAPK"
  signal is AP-1 / ETS1 target activity, not the MAPK pathway gene set.
- **Gastric programme: visible in the TFs' own expression, not in their targets.** PDX1 (+2.79),
  ONECUT2 (+1.07), GATA4 (+1.01) and SPDEF (+0.70) are up in serrated; CDX2 is down in both routes,
  more in serrated (−0.67 vs −0.36). SPDEF (goblet) and FOXA1 target activity are up in serrated.
  The SOX2 target hit comes from one large SW620 ChIP set and is also enriched in conventional-down,
  so it is not evidence for SOX2.
- **Shared by both routes:** inflammatory / cytokine / IL-17 genes up and bile-acid, steroid and
  retinol metabolism down (HNF1A targets down, FDR 9.5e-4), plus Polycomb-target developmental
  genes switched on (EZH2 ChIP set FDR 2.3e-7, holds on the core set) without any change in
  EZH2 / SUZ12 themselves.
- **Robustness:** conventional-only and shared-up terms hold on the LOPO core sets (34 / 70 and
  46 / 77 terms, incl. every Wnt and β-catenin / TCF7L2 term); serrated-only ORA terms do not
  (3 / 43), so the serrated claims rest on the cut-off-free GSEA and signed activity.

## 2026-12-04 — Extra G2: normal → polyp → carcinoma, which polyp genes continue, hold or reverse

Question: of the pooled polyp gene sets (Core C1: 358 shared / 211 conventional-only / 155
serrated-only), which keep changing in the same direction from polyp to carcinoma, which hold,
which reverse, and which genes change only in carcinoma? This is cross-sectional. Polyps and
carcinomas come from **different people**, so step 2 is an **unpaired** comparison. It makes no
lineage claim.

**Plain answer.**
- The **shared** polyp genes continue into MSS carcinoma more often than chance: 50 / 267 tested (19 %)
  against 8.5 % for expression-matched random genes. Almost all of these are up-genes. Down-genes
  mostly hold.
- The **conventional-only** genes do **not** continue: 6 / 159 (4 %), against a 6.6 % null. Most hold,
  including the Wnt targets APCDD1, NKD1 and ASCL2 (step 2 |log2FC| ≤ 0.2).
- 36 / 159 conventional-only genes (23 %) reverse in the single-cell fit. In tissue this reversal
  does not hold: inside the same Visium section, only 7 / 22 move the same way. The continuing genes
  do replicate in tissue (41 / 46).
- **Genes that change only in carcinoma** (MSS: 645 up, 433 down) are mainly proliferation
  (E2F 59 / 198, G2-M 56 / 190, MYC), EGFR ligands (EREG, AREG, HBEGF), TNF-α / NF-κB,
  interferon and mTORC1. Part of the TNF-α and interferon signal reads like dissociation stress
  (FOS, JUNB, ATF3, IER2) and immune-cell carry-over (PRF1, GZMB). See the confounds below.
- MSI (2 tumours, descriptive only): the shared down-genes keep falling. These are mature
  colonocyte genes: AQP8 −8.8, CLCA4 −8.2, GUCA2B, CA1, CA4 (42 / 56 by effect size). Of the
  serrated-only up-genes, 51 / 127 fall back, among them ANXA10, MUC17 and ARX.

**Code and runs**
- `scripts/extra_progression.py` (modes `de`, `classify`, `visium`, `all`), run through
  `scripts/extra_progression.sh` on Slurm `cscc-cpu-p`. `--test` uses one fit, 2,000 genes and
  3 Visium captures, and writes to `extra_g2/test/`.
- Figure script: `scripts/make_extra_g2_figure.py` (seconds, login node).
- Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_g2/` (written `G2/` below).
- Logs: `/nfs-stor/yuqi.lei/HTA11/logs/extra_g2_<job>.{out,err}`.

```bash
sbatch --time=00:30:00 scripts/extra_progression.sh all --test   # job 456475 (test; crashed in the last Visium step, index name; fixed)
sbatch scripts/extra_progression.sh all                          # job 456478 (full)
python scripts/extra_progression.py classify ...                  # login node, 6 s: adds the Visium split by set; class tables byte-identical
python scripts/make_extra_g2_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_g2 figures
```

Figure: `figures/fig40_progression.png`.
- A: conventional route; step 1 against step 2 log2FC per set gene, coloured by class.
- B: serrated route against MSI (descriptive).
- C: share that continues or reverses, against random genes.
- D: Hallmark terms among the genes up only in MSS carcinoma.

### Inputs and units (`G2/units.tsv`, `G2/fit_summary.tsv`)

- **Step 1** comes from the Core C1 pooled paired fit, whole epithelium
  (`derived/core/pooled/route_compare_POOL_all.tsv`).
- **Step 2 uses lesion cells on both sides.**
  - Carcinoma: the OSF abnormal-epithelium object holds only lesion cells (labels CSC / ASC / SSC).
  - Polyps: DIS/VAL cells labelled ASC or SSC, one pseudobulk per person and route, ≥ 30 cells.
  - Model: PyDESeq2, carcinoma vs polyp. The genes are DIS ∩ VAL ∩ the abnormal object's 16,400
    genes. The UNC fits use the 30,032 DIS ∩ VAL genes.

| Fit | Carcinoma | Polyp people | Carcinoma / polyp cells | Genes tested | Hits up / down | Use |
|---|---|---|---|---|---|---|
| MSS_all | MSS, 5 specimens | conventional, 20 | 2,875 / 10,670 | 13,281 | 1,130 / 739 | **primary, conventional route** |
| MSS_indep | MSS, 5 | conventional, 6, none in step 1 | 2,875 / 1,297 | 11,399 | 670 / 294 | check for shared polyp noise |
| MSI_all | MSI, 2 | serrated, 14 | 1,031 / 6,234 | 12,697 | 861 / 766 | **descriptive only (< 3 tumours)** |
| UNC_conv | 6 untyped DIS/VAL carcinomas | conventional, 20 | 1,562 / 10,670 | 16,682 | 234 / 18 | same-object check, `~object + condition` |
| UNC_serr | same 6 | serrated, 14 | 1,562 / 6,234 | 14,699 | 129 / 30 | same |

Hit = padj < 0.05 and |log2FC| > 1.

**Carcinoma specimens per class.**
- MSS: 5 specimens. Four are separate people: WD86056 / PAT71397, WD87478 / PAT74143,
  WD87480 / PAT71662 and WD87482 / PAT73899. The fifth, WD79442, has no patient ID; it was typed
  through the non-epithelial object.
- MSI: 2 specimens. WD85806 / PAT73458, and WD69753 (no patient ID, typed through the
  non-epithelial object).
- Cells are mostly labelled CSC (e.g. WD87482 842 / 861). WD86056 is the exception: 366 ASC of 580.
- Untyped (UNC): 7 DIS/VAL carcinoma specimens. 7956 has only 6 lesion cells and is dropped, leaving 6.

**Polyp people**
- Conventional: 20 people with ≥ 30 lesion cells. 14 are in the step-1 fit. The 6 never used in
  step 1 are HTA11_1391, 10623, 10711, 11156, 11167 and 7128.
- Serrated: 14 people; only 2 are outside step 1, so there is no independent serrated check.

**Rank-test check.** Mann-Whitney over units, on log2 CPM. Share of DESeq2 hits that have
MWU p < 0.05 in the same direction:

| Fit | Share |
|---|---|
| MSS_all | 84.6 % |
| MSS_indep | 84.9 % |
| UNC_conv | 57.5 % |
| UNC_serr | 96.2 % |
| MSI_all | 65.9 % (with 2 vs 14 the smallest possible MWU p is 0.014) |

**Set genes missing from the abnormal object** (`G2/set_genes_missing_in_abnormal.tsv`): 66 / 358
shared, 43 / 211 conventional-only and 15 / 155 serrated-only. These are almost all lncRNAs,
unnamed ENSG IDs or recently renamed genes (DEPP1, PLAAT2/3, CAVIN3, PVT1, MIR31HG). They are
counted as "not tested" below.

### Classes per set (`G2/class_counts.tsv`, direction = all)

Definitions:
- **Continues / reverses**: step-2 padj < 0.05 and |log2FC| > 1, with the same / opposite sign as step 1.
- **Holds**: tested but not that.
- **Null**: 1,000 draws of genes matched on expression (20 bins of step-2 baseMean) from genes that
  were not step-1 hits in the route. Each drawn gene inherits the direction of the set gene it
  replaces.
- p = share of draws ≥ the observed share.

| Fit | Set | Tested / set | Continues | Holds | Reverses | Continues, null mean (95 %) | p | Reverses, null mean (95 % hi) | p |
|---|---|---|---|---|---|---|---|---|---|
| **MSS_all** | shared | 267 / 358 | **50 (18.7 %)** | 193 | 24 (9.0 %) | 8.5 % (5.6–12.0) | 0.001 | 7.0 % (10.1) | 0.12 |
| **MSS_all** | conventional-only | 159 / 211 | 6 (3.8 %) | 117 | **36 (22.6 %)** | 6.6 % (3.1–10.7) | 0.95 | 6.4 % (10.1) | 0.001 |
| MSS_indep | shared | 213 / 358 | **30 (14.1 %)** | 181 | 2 (0.9 %) | 4.3 % (1.9–7.5) | 0.001 | 2.8 % (5.2) | 0.99 |
| MSS_indep | conventional-only | 146 / 211 | 3 (2.1 %) | 123 | **20 (13.7 %)** | 4.5 % (1.4–8.2) | 0.96 | 3.6 % (6.8) | 0.001 |
| UNC_conv | shared | 308 / 358 | 18 (5.8 %) | 290 | 0 | 0.9 % (0.0–2.3) | 0.001 | 0.3 % (1.0) | 1.0 |
| UNC_conv | conventional-only | 199 / 211 | 0 | 177 | 22 (11.1 %) | 0.9 % | 1.0 | 0.5 % (1.5) | 0.001 |
| MSI_all* | shared | 264 / 358 | 128 (48.5 %) | 104 | 32 (12.1 %) | 15.8 % (11.7–20.1) | 0.001 | 11.4 % (15.2) | 0.38 |
| MSI_all* | serrated-only | 133 / 155 | 19 (14.3 %) | 63 | 51 (38.3 %) | 9.8 % (5.3–15.0) | 0.055 | 11.9 % (17.3) | 0.001 |
| UNC_serr | shared | 311 / 358 | 13 (4.2 %) | 298 | 0 | 0.8 % | 0.001 | 0.3 % | 1.0 |
| UNC_serr | serrated-only | 150 / 155 | 0 | 150 | 0 | 0.7 % | 1.0 | 0.2 % | 1.0 |

\* MSI_all uses the effect-size rule (|log2FC| > 1, no padj) because there are only 2 tumours. Under
the significance rule MSI gives: shared 62 continue / 11 reverse; serrated-only 7 / 24.

Effect-size rule for the powered fits (same table, rule = effect):

| Fit | Set | Continues / holds / reverses |
|---|---|---|
| MSS_all | shared | 73 / 149 / 45 |
| MSS_all | conventional-only | 8 / 101 / 50 |
| MSS_indep | shared | 64 / 124 / 25 |
| MSS_indep | conventional-only | 6 / 97 / 43 |

**By direction (MSS_all, significance rule; `class_counts.tsv`):**

| Set | Direction | Continues | Holds | Reverses |
|---|---|---|---|---|
| shared | up | 48 / 212 (22.6 %; null 9.2 %) | 144 | 20 |
| shared | down | 2 / 55 | 49 | 4 |
| conventional-only | up | 5 / 95 | 64 | 26 (27.4 %; null 5.4 %) |
| conventional-only | down | 1 / 64 | 53 | 10 (15.6 %; null 7.9 %) |

MSI, effect-size rule: shared-down continues 42 / 56 (75 %; null 10.5 %); shared-up 86 / 208 (41 %).

**Step 1 against step 2 over all genes** (`G2/step_correlation.tsv`, Spearman of log2FC):

| Fit | All genes tested in both | Step-1 hits of the route |
|---|---|---|
| MSS_all | −0.25 (n 13,208) | −0.15 (n 679) |
| MSS_indep | −0.25 | −0.10 |
| UNC_conv | −0.26 | −0.22 |
| MSI_all | +0.08 | +0.20 |
| UNC_serr | −0.01 | +0.00 |

### Named genes (`G2/class_top_genes.tsv`; step 1 / step 2 log2FC)

| Fit · set | Continues | Holds (\|step 2\| < 0.5, largest step 1) | Reverses |
|---|---|---|---|
| MSS · shared | LY6E +1.7/+4.7, GAL +2.0/+4.5, PDX1 +1.5/+3.7, RGCC, FOSL1 +2.2/+3.0, RUNX3, FKBP10, EGR1, FOSB, CXCL1 | PITX1 +5.3/−0.1, MSX2 +4.6/0.0, MSX1, DUOX2 +4.1/+0.1, IRX3, IRX5, TIMP1, S100P, CLCA4 −3.4/−0.3 | SLITRK6 +3.2/−4.4, CLIC3, SLC16A2, CCL26 +3.0/−3.2, TCN1 +4.5/−2.4, GATA2 |
| MSS · conventional-only | ACSL6 +1.4/+2.6, CPNE7 +2.8/+2.1, C2, PMEPA1, PHGR1 −1.2/−1.4, NCS1 | **APCDD1 +4.7/+0.2, NKD1 +4.7/+0.2**, DPEP1 +3.3/+0.5, **ASCL2 +2.3/+0.2**, CHGA −2.6/−0.4, CA2 | ATOH8 +4.0/−3.8, DUSP1 −1.7/+3.2, IFIT1 −1.7/+2.9, MMP7 +2.8/−2.6, DUSP5, SMAD9 |
| MSS check (indep) · shared | GAL, PDX1, SIM2, LY6E, FKBP10, ETV4, FOSL1, FOSB, TNFSF9 | PITX1, MSX2, MSX1, BMP4, SP5, SERPINB5 | CCL26, GALNT6 (only 2) |
| MSI* · shared | AQP8 −2.6/−8.8, CLCA4 −2.0/−8.2, GUCA2B, UGT2B17, CA4, CA1 −1.4/−4.9, KRT7 +2.7/+5.0, AQP3, LY6E | PITX1 +6.2/+0.4, TIMP1, PRSS22, S100P, IL1RN, SLC6A14 | TACSTD2 +3.6/−7.3, IRX2, DUOX2 +4.1/−5.9, DUOXA1, NXF3 |
| MSI* · serrated-only | PRODH, SLC43A3, CHAC1, F3, PIWIL1, GNLY, SLC7A11, AREG; down SELENBP1, SEMA5A | ANXA1 +3.9/−0.2, PNPLA3, PTAFR, VAX2, KRT15 | ARHGDIG, CIDEC, ARX +2.6/−5.3, ACHE, SI, ANXA10 +2.6/−4.5, MUC17 +2.5/−3.4 |

### Do the fits agree? (`G2/replication.tsv`)

| From | Checked in | Genes | Same step-2 sign | Same class (sig rule) |
|---|---|---|---|---|
| MSS_all continues | MSS_indep | 56 | 100 % | 58.9 % |
| MSS_all reverses (tested in both) | MSS_indep | 46 | 100 % | 41.3 % |
| MSS_all set genes, Spearman of step-2 log2FC | MSS_indep | 359 | ρ 0.93 | — |
| MSS_all continues | UNC_conv | 53 | 75.5 % | 7.5 % |
| MSS_all reverses | UNC_conv | 58 | 79.3 % | 6.9 % |
| MSS_all set genes, Spearman | UNC_conv | 418 | ρ 0.33 | — |
| MSI_all continues (effect) | UNC_serr | 146 | 74.7 % | 6.2 % |

In the MSS_all fit, 24 shared genes reverse. When only the 6 independent polyp people are used, 2
do. Shared polyp noise therefore inflates "reverses" in MSS_all. The conventional-only reversal
stays in the independent fit (20 / 146, null 3.6 %).

### Carcinoma-only genes (`G2/carcinoma_only_genes.tsv`, `G2/carcinoma_only_hallmark.tsv`)

Definition: a step-2 hit in the fit that is not significant in step 1 for the route (step-1 padj ≥ 0.05,
or not tested in step 1).

| Fit | Genes | Up | Down | Not tested in step 1 |
|---|---|---|---|---|
| MSS_all | 1,078 | 645 | 433 | 67 |
| MSS_indep | 499 | 338 | 161 | 17 |
| MSI_all* (effect rule) | 2,344 | 1,396 | 948 | 55 |
| UNC_conv | 122 | 112 | 10 | 5 |
| UNC_serr | 126 | 107 | 19 | 4 |

Top genes, ranked by the Wald statistic, baseMean ≥ 20:
- **MSS_all up:** EREG +5.9, MAFG, DIAPH3, PROSER1, EIF2S2, CSE1L, RRM2 +2.9, CEBPB, AREG +3.5,
  DKC1, FANCD2, RECQL4, BST2 +5.3, MX2 +3.3.
- **MSS_all down:** LTBP4 −1.9, SMAD7 −1.6, CRACD, ABO, SLC3A1, ZMIZ1, C19orf33 −2.7, TNFRSF11A,
  AVIL, SLC24A3 −2.7, FAM83B.
- **MSS_indep up:** IRS2, EREG, CXCL2, HBEGF, CEBPB, AREG, MYC +2.1, DUSP6, RRM2.
- **MSI\* up:** KRT17 +9.1, C3, SAA1, PTGES, HLA-DQA1 / DPA1 / DRA / DRB1 / DPB1, CD74, REG1A, MMP7 +4.7.
- **MSI\* down:** C11orf86, PRAC1, CHGA −8.6, AKR1B10, VSIG2, OLFM4 −5.3, KRT20 −4.9, MUC12.
- **UNC_conv up:** TFF1, TFF2, TM4SF4, MUC2. These are serrated-route genes, because 3 of the 6
  untyped carcinomas look serrated (F2).

**Hallmark over-representation** (gseapy `enrich`, offline MSigDB Hallmark 2020 GMT; this is the
only library in `data/genesets/`). Background = genes tested in step 2.

| Fit, up genes | Sets at FDR < 0.05 | Top sets (overlap, FDR) |
|---|---|---|
| MSS_all (645 genes, background 13,281) | 21 | E2F 59/198 (3e-29), G2-M 56/190 (1e-27), TNF-α/NF-κB 33/166 (5e-11), mTORC1 33/188 (1e-9), IFN-γ 26/166 (1e-6), mitotic spindle 27/197, UPR 16/107, IFN-α 13/87, allograft 16/125, cholesterol 11/69, IL-2/STAT5, EMT 17/144, MYC V1 / V2, hypoxia |
| MSS_indep (338 genes) | 20 | same list; also p53 13/174 |
| UNC_conv (112 genes) | 9 | TNF-α/NF-κB 8/161 (4e-4), inflammatory 6/131, complement 7/160 |
| UNC_serr (107 genes) | 2 | Wnt/β-catenin 3/35, coagulation |
| Any fit, down genes | 0 | MSS_all best: KRAS signalling down 8/104, FDR 0.63 |

Gene content of two of these sets:
- TNF-α / NF-κB in MSS_all includes FOS, JUNB, IER2, ATF3, EGR3, PPP1R15A and NR4A2. These are
  immediate-early / dissociation genes.
- Allograft rejection includes PRF1, GZMB, CCL4, ITGB2 and LCP2. These are immune-cell genes inside
  a lesion-cell pseudobulk.

**Do the carcinoma-only genes replicate?** (`replication.tsv`)

| From | Checked in | Same sign | Also a hit |
|---|---|---|---|
| MSS_all carcinoma-only up | MSS_indep (625 tested) | 100 % | 45.6 % |
| MSS_all carcinoma-only up | UNC_conv (558) | 57.2 % | 3.8 % |
| MSS_all carcinoma-only down | UNC_conv (433) | 61.9 % | 0 % |

**The carcinoma-only list does not replicate in the untyped carcinomas from the same objects as
the polyps.** Only 57–62 % of genes keep the same sign there.

### Visium direction check (`G2/visium_direction_check.tsv`)

Method:
- Pseudobulk per capture of `carcinoma` spots and of `adenoma` spots (≥ 30 spots), log2 CPM.
- Genes with mean CPM ≥ 10 in the compared rows.
- **Between captures:** MSS carcinoma (11 people) minus TA/TVA polyp captures (4 people). One of
  those polyps, 6723_4_WD86055, is from MSS person PAT71397.
- **Same section:** carcinoma minus adenoma spots inside 8 MSS sections, averaged within each of
  7 people.
- 4 of the 5 scRNA MSS people are also in Visium, so this is the same tumours on another assay, not
  new people.

Share of genes whose Visium difference has the same sign as the scRNA step 2:

| Genes (MSS_all) | Between captures (11 vs 4) | Same section (7 people) |
|---|---|---|
| continues, all (47 / 46 expressed) | **89.4 %** | **89.1 %** |
| continues, top 50 by \|step 2\| | 90.2 % | 92.5 % |
| reverses, shared (10 / 11) | 90.0 % | 63.6 % |
| **reverses, conventional-only (24 / 22)** | 62.5 % | **31.8 %** |
| carcinoma-only up, top 50 (35 / 34) | 91.4 % | 73.5 % |
| carcinoma-only down, top 50 (11 / 11) | 100 % | 72.7 % |
| all step-2 hits (1,171 / 1,140) | 85.5 % | 79.0 % |
| reference: no step-2 change, \|log2FC\| < 0.25 | 53.0 % | 52.9 % |
| Spearman, scRNA log2FC vs Visium difference, all expressed genes | 0.38 | 0.30 |

MSI against SSL/HP polyp captures, 9 people vs 4 SSL/HP captures, descriptive:

| Genes | Same sign |
|---|---|
| continues | 91.0 % |
| reverses | 82.8 % |
| carcinoma-only up, top 50 | 94.7 % |
| reference genes | 53.9 % |

- The 4 SSL/HP captures come from 3 people: HTA11_08622's two captures carry separate patient labels
  and were not merged.
- The MSI same-section check has only 1 section (8578_2_WD84226, 59 adenoma spots) and is not
  interpreted.

### Confounds, stated plainly

- **Different people, unpaired.** No polyp→carcinoma pair exists in the scRNA data, so step 2 mixes
  person, site and stage differences with progression.
- **Batch and source.** The carcinomas come from the spatial cancer cohort (library tags such as
  `5898-YX-*-Cancer-2021`, `MSS_A_2-2020`). The polyps come from the polyp libraries (for example
  `TUBTV-2020`, `5779-Polyp-2021`).
  - The count definition is the same. Every abnormal-object polyp cell has a barcode match in the
    DIS/VAL person (e.g. 39 / 39 for MAP06134). For 5 cells checked against DIS `raw/X`, counts
    differ by at most 2 UMI per gene.
  - Library chemistry and handling are not.
  - Resection versus endoscopic biopsy may explain the immediate-early genes (FOS, JUNB, ATF3, EGR1)
    among the continues and carcinoma-only genes.
- **Purity and cell labels.**
  - Carcinoma cells are mostly CSC-labelled; polyp cells ASC/SSC-labelled, from different annotation
    passes.
  - Immune genes (PRF1, GZMB, HLA class II) among the MSS carcinoma-only and MSI genes point to
    immune carry-over or doublets.
  - MSI carcinomas are known to be immune-rich.
- **Site.** MSI tumours are proximal (F2). Site is not modelled here.
- **Shared polyp noise.** Step 1 and step 2 share most polyp people. That pushes selected genes
  towards "reverses": shared reversals fall from 24 to 2 when only independent polyps are used.
- **Power.** "Holds" means no further change was detected, not shown to be absent. The MSS check fit
  has 6 polyp people. Tumour counts: MSS 5, MSI 2.
- **Whole epithelium vs lesion cells.** Step 1 includes the cell-mix change (F4: about half), while
  step 2 compares lesion cells only. Genes that rose in step 1 only because lesion cells replaced
  normal cells will "hold" in step 2 by construction.

### Conclusions

- **Shared changes keep going, mainly upward.**
  - MSS: 50 / 267 shared genes continue, 2.2 × the matched-random rate (p 0.001). This holds with
    independent polyps (30 / 213, 3.3 ×).
  - Visium agrees, within the same section: 89 % same direction.
  - Examples: GAL, PDX1, LY6E, FOSL1, FKBP10, RUNX3. Some are stress or immediate-early genes.
- **Route-specific conventional changes do not go further in MSS carcinoma.** 3.8 % continue,
  below chance. The classic Wnt targets (APCDD1, NKD1, ASCL2, DPEP1) stay at polyp level. This fits
  F2's finding that MSS carcinomas still look conventional.
- **The scRNA "reverse" call for conventional-only genes is not supported in tissue.** Within
  sections only 32 % move the same way, and the untyped same-object carcinomas give it only 7 %
  class agreement. Treat it as unreliable.
- **What appears in carcinoma is proliferation plus EGFR-ligand / NF-κB / interferon programs.**
  - Proliferation is consistent: E2F / G2-M were *down* in polyps vs normal (Core C1), so carcinoma
    lesion cells regain proliferation.
  - The list does not replicate in the untyped same-object carcinomas: 57–62 % same sign, ≤ 4 % hits.
  - Batch, handling and immune carry-over remain plausible for part of it.
- **MSI (descriptive, 2 tumours).** Mature colonocyte genes keep falling (AQP8, CLCA4, CA1, GUCA2B).
  Several serrated-only gastric/mucus genes fall back (ANXA10, MUC17). HLA class II and complement
  rise. No claim is made beyond description.

## 2026-12-04 — Extra G1: driver genotype against route on more people

Week 2026-12-04 (2026-11-27 18:00 to 2026-12-04 18:00, Asia/Dubai). Results only; plan, access
log and caveats are in `G1_record.md`.

Question: F1 found that driver mutations follow the polyp route (APC/CTNNB1 in 4/4 conventional
people, 0/3 serrated; n = 7). Can that be checked on more people?

**Plain answer.**
- **(a) The 253 Synapse polyp VCFs cannot be downloaded from this host without a credential.**
  All 253 are anonymously visible but not downloadable. 209 need a logged-in Synapse account.
  The other 44 cannot be downloaded even by an ordinary logged-in account.
- **(b) Fallback on the 22 OSF carcinoma people with WES, 20 of them with Visium:**
  - APC status tracks the conventional side **beyond MSS/MSI status**. In the 9 MSI people, the only
    two with APC truncations are the two most conventional cancers (AUROC 1.00, exact p 0.028).
    Pooled over both groups, the MSI-stratified permutation p is 0.023.
  - **BRAF V600E / RNF43 status does not track the serrated score beyond MSI.** Within MSI the
    AUROC is 0.60 (p 0.64).
  - Verdict: **partly**. n is small, and two people carry the APC result.

Code:
- `scripts/extra_drivers_expanded.py` with three modes: `access` and `analyze` run on the login
  node; `visium` runs through `scripts/extra_drivers_expanded.sh` (Slurm, cscc-cpu).
- `scripts/make_extra_g1_figure.py` makes the figure.

Outputs are in `/nfs-stor/yuqi.lei/HTA11/derived/extra_g1/`. Figure: `figures/fig39_drivers_expanded.png`.

```bash
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
$PY scripts/extra_drivers_expanded.py access    # ~13 min, network-bound; log g1_access_run.log
sbatch scripts/extra_drivers_expanded.sh        # job 456508 (test 456492; 456497 crashed on a capture without LCM_ROI, fixed)
$PY scripts/extra_drivers_expanded.py analyze   # seconds; log g1_analyze_run.log
$PY scripts/make_extra_g1_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_g1 figures
```

### Step 1. The Synapse VCFs (`g1_synapse_vcf_inventory.tsv`, `g1_access_attempts.tsv`)

| | Files | People | Source |
|---|---|---|---|
| HTA11 Bulk DNA Level-3 VCFs in the portal manifest | 253 | 153 | `g1_synapse_vcf_inventory.tsv` |
| anonymous `canDownload` | 0 / 253 | — | same, column `anon_canDownload` |
| `isEntityOpenData` | 0 / 253 | — | same |
| downloadable by any logged-in Synapse user (ACL "authenticated users" = READ, DOWNLOAD), all version 2 | 209 | 124 | same, `acl_registered_users` |
| logged-in users READ only (not downloadable without a further grant), all version 1 | 44 | 43 | same |
| total size | 2.69 GB | | same, `size_bytes` |

The 253 files carry five name prefixes: WD 102, MPP 78, MAP 29, S 20, SG 16. They are not all
`MAP.*_polyp`.

| Histology on the biospecimen record | Files | People |
|---|---|---|
| tubular adenoma (M82110) | 66 | 53 |
| tubulovillous (M82630) | 7 | 7 |
| serrated (M82130) | 22 | 20 |
| atypia / hyperplasia | 13 | 13 |
| primary carcinoma | 92 | 54 |
| not otherwise specified | 53 | 12 |

Route labels these files would add:
- From histology: 56 conventional and 19 serrated people, plus 1 with both.
- From our scRNA polyp route: 35 people (21 conventional, 13 serrated, 1 both). F1 had 6.
- 2 of the 7 DIS/VAL scRNA carcinoma people (HTA11_6298, HTA11_7179) also have a VCF.

None of these could be used. Every download route returned 403, 401 or UNAUTHORIZED; the full
list is in the record.

### Step 2. Genotype by MSI status in the carcinomas (`g1_genotype_by_msi.tsv`)

The calls are F1's tumour-vs-matched-normal OSF calls; driver definition as F1. Counts are
people, with a call in any of the person's samples.

| Genotype | MSS (12) | MSI (10) | Fisher p |
|---|---|---|---|
| APC truncating (= Wnt-on; no CTNNB1 exon-3 hotspot in any carcinoma) | 10 | 2 | 0.008 |
| BRAF V600E | 0 | 3 | 0.078 |
| RNF43 truncating | 0 | 4 | 0.029 |
| BRAF V600E or RNF43 ("serrated genotype") | 0 | 5 | 0.010 |
| RNF43 / ZNRF3 / AMER1 truncating | 0 | 6 | 0.003 |
| KRAS hotspot | 5 | 0 | 0.040 |
| TP53 (any driver call) | 4 | 0 | 0.096 |

Every genotype group except APC sits entirely inside one MSI group. So BRAF, RNF43 and KRAS
cannot be separated from MSS/MSI status. Only APC varies inside a group: 2 MSI people have it,
2 MSS people do not.

### Step 3. Overlap (`g1_overlap.tsv`)

| Set | People |
|---|---|
| OSF WES carcinoma people (F1) | 22 (MSS 12 / MSI 10) |
| …with Visium carcinoma spots (F2) | **20 (MSS 11 / MSI 9)** |
| …without Visium (only smooth-muscle captures) | 2 (PAT01586 MSI, PAT15211 MSS) |
| …in the OSF abnormal-epithelium scRNA (typed carcinoma specimens) | 5 (4 MSS, 1 MSI) |
| …in DIS/VAL scRNA | 0 |

### Step 4. Genotype against carcinoma expression (Visium, person level; `g1_tests.tsv`, `g1_person_table.tsv`; fig39)

Scores are the F2 route scores on carcinoma spots, as a person mean of capture means. The new
Wnt and MAPK programme scores are scanpy `score_genes`, from `g1_visium_programmes_capture.tsv`.
AUROC = P(score of mutant person > score of wild-type person). p = exact two-sided permutation of
the mean difference. "Stratified" permutes genotype labels within MSS and within MSI. Primary
scores were fixed in advance: route score, conventional-only, serrated-only. Everything else is
exploratory.

| Genotype | Score | Mutant / n | AUROC all | p all | MSS: mut, AUROC, p | MSI: mut, AUROC, p | **p stratified by MSI** | R² MSI → MSI + genotype |
|---|---|---|---|---|---|---|---|---|
| APC | route score | 11/20 | 0.90 | 0.001 | 9/11, 0.67, 0.55 | **2/9, 1.00, 0.028** | **0.023** | 0.77 → 0.83 |
| APC | conventional-only | 11/20 | 0.91 | 0.002 | 9/11, 0.83, 0.22 | 2/9, 0.86, 0.36 | 0.092 | 0.76 → 0.79 |
| APC | serrated-only | 11/20 | 0.14 | 0.001 | 9/11, 0.56, 0.84 | 2/9, 0.00, 0.028 | 0.077 | 0.60 → 0.67 |
| BRAF or RNF43 | route score | 5/20 | 0.11 | 0.003 | 0/11 | 5/9, 0.40, 0.52 | 0.52 | 0.77 → 0.78 |
| BRAF or RNF43 | serrated-only | 5/20 | 0.84 | 0.008 | 0/11 | **5/9, 0.60, 0.64** | **0.64** | 0.60 → 0.61 |
| BRAF or RNF43 | conventional-only | 5/20 | 0.12 | 0.004 | 0/11 | 5/9, 0.45, 0.49 | 0.49 | 0.76 → 0.76 |
| BRAF V600E | serrated-only | 3/20 | 0.88 | 0.021 | 0/11 | 3/9, 0.67, 0.45 | 0.45 | 0.60 → 0.63 |
| BRAF V600E | route score | 3/20 | 0.12 | 0.011 | 0/11 | 3/9, 0.33, 0.30 | 0.30 | 0.77 → 0.79 |
| RNF43 | serrated-only | 4/20 | 0.80 | 0.036 | 0/11 | 4/9, 0.55, 0.85 | 0.85 | 0.60 → 0.60 |

The unstratified AUROCs (0.84–0.91) mostly restate MSI status. Only the MSI-stratified column
answers the question.

Per person (`g1_person_table.tsv`). Route score > −0.087 is conventional-like (F2 polyp cut).

| MSI people, by route score | Genotype | Route score | Serrated-only | Call |
|---|---|---|---|---|
| PAT54273 | APC ×2, RNF43 | −0.036 | 0.014 | conventional-like |
| PAT40364 | APC ×2, AMER1 | −0.059 | 0.035 | conventional-like |
| PAT59460 | none | −0.078 | 0.079 | conventional-like |
| PAT33430 | none | −0.118 | 0.071 | serrated-like |
| PAT01587 | BRAF | −0.164 | 0.130 | serrated-like |
| SG00001 | BRAF, RNF43, ZNRF3 | −0.169 | 0.087 | serrated-like |
| PAT73458 | BRAF, RNF43 | −0.195 | 0.158 | serrated-like |
| PAT00222 | RNF43, ZNRF3 | −0.208 | 0.167 | serrated-like |
| SG00002 | none | −0.232 | 0.179 | serrated-like |

- F2's three conventional-leaning MSI people are PAT54273, PAT40364 and PAT59460. Two of them
  carry APC truncations, and they are the only MSI people with APC.
- Both have two APC hits:
  - PAT40364: R226X + K1444fs, APC called in 3 of 5 WES samples;
  - PAT54273: S278fs + F1482fs, in 3 of 3.
  (`g1_carcinoma_genotype.tsv`, `f1_drivers_all.tsv`)
- MSI: Visium call × APC = 2/3 of conventional-like people have APC vs 0/6 of serrated-like (from
  `g1_analyze_run.log`).
- All 4 MSI people with BRAF V600E or RNF43 and no APC (PAT01587, SG00001, PAT73458, PAT00222)
  are serrated-like. But so are 2 of the 3 MSI people with neither gene. Inside MSI, BRAF/RNF43
  add nothing measurable.
- MSS: all 11 are conventional-like. The two without APC (PAT06439, SG00004) sit at route score
  +0.058 and +0.012, inside the APC range (+0.007 to +0.131). They are also the two lowest-burden
  MSS people in F1 (19 and 43), so a missed APC call cannot be excluded.

**Wnt programme** (exploratory; `g1_tests.tsv`):

| Score | Genes (in conventional-only set) | APC: AUROC all | MSS AUROC, p | MSI AUROC, p | p stratified |
|---|---|---|---|---|---|
| Hallmark Wnt-beta-catenin | 42 (3: AXIN2, NKD1, LEF1) | 0.92 | 0.94, 0.036 | 0.71, 0.28 | **0.020** |
| AXIN2 alone | 1 (yes) | 0.91 | 0.94, 0.055 | 0.86, 0.47 | 0.032 |
| Wnt targets (14) | 14 (8) | 0.82 | 0.72, 0.38 | 0.50, 0.64 | 0.32 |
| Wnt targets outside the route sets (NOTUM, SP5, NKD2, DKK1, DKK4, TCF7) | 6 (0) | 0.52 | 0.50, 0.89 | 0.29, 0.19 | 0.95 |

Median Hallmark Wnt score:
- MSS: APC 0.148 vs no APC 0.070.
- MSI: APC 0.060 vs no APC 0.044.

The 14-gene Wnt-target score correlates with conventional-only at Spearman ρ 0.77 (p 8e-5). With
the shared genes removed, the 6-gene score correlates at ρ 0.25 (p 0.3) and shows no APC effect.
So the Wnt reading rests on AXIN2 / NKD1 / Hallmark, not on independent target genes.

**Other exploratory results** (`g1_tests.tsv`; 95 genotype × score tests in all, none corrected):
- KRAS hotspot (4 MSS people, all also APC) against the other 7 MSS people:
  - Hallmark Wnt AUROC 1.00 (p 0.009);
  - the 6 outside-the-set Wnt targets AUROC 1.00 (p 0.003);
  - MAPK activity score (MPAS) AUROC 0.57 (p 0.52).
  This was not expected and was not looked for in advance.
- BRAF V600E against MPAS (MAPK output) within MSI: AUROC 0.61, p 0.44. No MAPK readout of BRAF on
  Visium.
- Within MSI, MLH1 RNA is *higher* in BRAF/RNF43 people (AUROC 0.90, p 0.040). This is the
  opposite of the sporadic MLH1-silencing expectation. Visium MLH1 counts are low, and F2 found the
  MLH1 proxy weak (AUROC 0.79 MSS vs MSI).

### Step 5. OSF abnormal-epithelium scRNA (`g1_abnormal_specimens.tsv`)

| Specimen | Person | Type | Cells | Route score | % ASC | % SSC | Genotype |
|---|---|---|---|---|---|---|---|
| WD87478 | PAT74143 | MSS | 352 | +0.167 | 1.7 | 0 | APC |
| WD87482 | PAT73899 | MSS | 861 | +0.133 | 1.5 | 0.7 | APC |
| WD87480 | PAT71662 | MSS | 641 | +0.116 | 0.8 | 0 | APC, KRAS |
| WD86056 | PAT71397 | MSS | 580 | −0.082 | 63.1 | 9.0 | APC, KRAS |
| WD85806 | PAT73458 | MSI | 272 | −0.200 | 0 | 0 | BRAF, RNF43 |

The two other typed specimens (WD79442 MSS, WD69753 MSI) have no OSF WES.
- The order agrees with genotype: the one BRAF/RNF43 person has the most serrated score.
- But genotype and MSI coincide perfectly in these 5, so this adds no test beyond MSI.
- ASC/SSC shares in carcinoma cells are mostly near 0. The exception is WD86056 (63 % ASC), and
  they do not follow genotype.

### Step 6. ROI level (`g1_roi_table.tsv`, descriptive only)

- 75 of 80 Visium ROI × capture rows match a WES ROI sample.
- 5 people have a driver called in some of their ROIs but not others.
- Read depth at the called driver sites is 9–73 in ROI samples (median ~22), against 75–201 in bulk samples
  (`f1_drivers_all.tsv`, these 5 people). So these differences are mostly detection limits and are
  not interpreted.
- The one consistent case is PAT74143: the ROI without an APC call (ROI2) has the lowest Hallmark
  Wnt score of its 4 ROIs (0.054 vs 0.113–0.160). That is one person, one ROI.

### Conclusions

- **Blocked:** the expanded polyp test (planned on 35 scRNA-routed people with a VCF, against F1's
  6) cannot run without a Synapse login. F1 stays at n = 7 for polyps.
- **Partly holds in carcinomas, beyond MSI:**
  - APC truncation goes with a more conventional route score within MSI (2 people, exact p 0.028;
    stratified p 0.023).
  - It goes with a higher Hallmark Wnt score (stratified p 0.020), mostly from MSS.
  - Neither p survives correction over the 4 primary tests (Bonferroni 0.0125).
- **Negative:** BRAF V600E / RNF43 status does not track the serrated score beyond MSI (within-MSI
  AUROC 0.60, p 0.64). BRAF, RNF43 and KRAS occur only in one MSI group each, so they cannot be
  separated from MSI here.
- Textbook reading of the positive part (not tested here): MSI cancers that arise through the
  conventional APC route are the Lynch-type ones; sporadic MSI comes through the BRAF / serrated
  route. Germline MMR status is not available, so this stays an interpretation.
