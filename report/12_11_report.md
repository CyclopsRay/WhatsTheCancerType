# HTA11 — Weekly Report, week ending Friday 2026-12-11

Reporting interval: [2026-12-04T18:00:00+04:00, 2026-12-11T18:00:00+04:00) — Asia/Dubai.

Measured results only, with provenance; include positive and negative findings.

## 2026-12-04 — Extra H3: is the serrated cytotoxic signal real? (results)

Question: F3 found serrated polyps more cytotoxic than the person's own lining, in direction
only. Does that hold inside T/NK cells, and is the epithelial-pseudobulk signal more than T-cell
RNA? Which ligand–receptor pairs could link the new cells (ASC, SSC) to T/NK cells? Chen et al.
2021 reported a cytotoxic microenvironment in serrated polyps. Anything here is a within-person
check of their finding, not ours. The person is the unit. **The numbers are small:** 8
conventional and 6 serrated paired people for anything inside T/NK cells.

Provenance

- Script: `scripts/extra_immune.py`, Slurm wrapper `scripts/extra_immune.sh` (cscc-cpu, 2 CPU,
  32 GB; the full run took about 1 min). Figure: `scripts/make_extra_h3_figure.py`.
- Commands: `sbatch scripts/extra_immune.sh --test` (job 457199 failed with a pandas index bug;
  job 457203 ran), then `sbatch scripts/extra_immune.sh`. **Job 457204 is the run of record.**
  Figure: `/nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/make_extra_h3_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_h3 figures`.
- Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_h3/h3_*.tsv`; the file names below are relative
  to that folder. Log: `/nfs-stor/yuqi.lei/HTA11/logs/extra_h3_457204.out` (`.err` empty).
- Figure: `figures/fig44_immune.png`.
- Tests: Wilcoxon signed-rank on per-person differences (polyp − own normal) within a route.
  Mann–Whitney on conventional vs serrated differences ("route p"). BH within each table.

### H3.1 Inside T/NK cells (8 conventional / 6 serrated people)

Source: `h3_tnk_paired.tsv` (rows with `min_T_cells` 10 / 5 / 20), `h3_tnk_paired_deltas.tsv`,
`h3_tnk_units.tsv`, `h3_tnk_specimens.tsv`, `h3_tnk_call_fractions.tsv`, `h3_tnk_genes_paired.tsv`,
`h3_tnk_unpaired.tsv`.

The pseudobulk is the T/NK cells of one specimen, and a specimen enters with ≥ 10 T/NK cells.
That gives 74 specimens (10–255 T/NK cells each). **8 conventional and 6 serrated people** have
a qualifying polyp and a qualifying normal specimen. Their paired units hold 10–235 T/NK cells. The
smallest is HTA11_6310, with 10 normal / 15 polyp cells. With 6 people, the smallest possible
signed-rank p is 0.031.

Marker calls over all T/NK cells (`h3_tnk_call_fractions.tsv`; healthy / conventional / serrated):

| Call | Healthy | Conventional | Serrated | MSS | MSI-H |
|---|---|---|---|---|---|
| CD8 | 0.388 | 0.400 | 0.448 | 0.231 | 0.354 |
| CD4 | 0.131 | 0.151 | 0.093 | 0.156 | 0.153 |
| FOXP3+ | 0.008 | 0.016 | 0.014 | 0.029 | 0.028 |
| NK-like | 0.007 | 0.013 | 0.008 | 0.029 | 0.048 |
| γδ (TRDC+) | 0.116 | 0.072 | 0.091 | 0.010 | 0.145 |
| Cytotoxic (F3 call) | 0.396 | 0.415 | 0.494 | 0.371 | 0.720 |
| Unassigned | 0.466 | 0.419 | 0.437 | 0.554 | 0.417 |
| T/NK cells | 1,490 | 977 | 1,243 | 307 | 393 |

Paired, at ≥ 10 T/NK cells per specimen:

| Measure | Conv.: median Δ, up | p | Serr.: median Δ, up | p (padj) | Route p (padj) |
|---|---|---|---|---|---|
| Cytotoxic programme (log2 CPM) | −0.78, 2/8 | 0.20 | +0.51, 4/6 | 0.31 | 0.18 (0.50) |
| Exhaustion programme | +0.18, 4/8 | 0.64 | +0.65, **6/6** | 0.031 (0.34) | 0.28 (0.52) |
| Tissue-residency programme | −0.11, 3/8 | 0.25 | +0.14, 3/6 | 0.56 | 0.35 |
| Circulating programme | −1.68, 2/8 | 0.31 | +0.15, 3/6 | 0.84 | 0.85 |
| CD8 share (pp) | −0.4, 4/8 | 0.64 | +13.5, 5/6 | 0.16 | 0.11 (0.50) |
| CD4 share (pp) | +11.5, 6/8 | 0.078 | −2.2, 3/6 | 0.84 | 0.11 (0.50) |
| FOXP3+ share (pp) | 0.0, 2/8 | 0.88 | +0.3, 3/6 | 0.38 | 0.64 |
| NK-like share (pp) | 0.0, 0/8 | 1.00 | −0.2, 1/6 | 0.63 | 0.41 |
| γδ share (pp) | −6.7, 1/8 | 0.055 | +1.4, 4/6 | 0.69 | 0.14 (0.50) |
| Cytotoxic share (pp) | −12.6, 1/8 | 0.078 | −1.8, 3/6 | 1.00 | 0.28 (0.52) |
| Cytotoxic programme inside CD8 cells | 1 person | — | 1 person | — | — |

Sensitivity to the minimum-cell rule (same file):

| Rule | People | Serr. cytotoxic programme | Serr. exhaustion | Serr. CD8 share | Route p, cytotoxic |
|---|---|---|---|---|---|
| ≥ 5 T/NK | 9 / 9 | +0.66, 7/9, p 0.074 | +1.32, **9/9, p 0.004 (padj 0.043)** | +15.6 pp, 8/9, p 0.027 (padj 0.13) | 0.064 |
| ≥ 10 (primary) | 8 / 6 | +0.51, 4/6, p 0.31 | +0.65, 6/6, p 0.031 (0.34) | +13.5 pp, 5/6, p 0.16 | 0.18 |
| ≥ 20 | 3 / 3 | +0.66, 3/3, p 0.25 | +0.20, 3/3, p 0.25 | +22.9 pp, 2/3 | 0.70 |

Gene level, primary rule (`h3_tnk_genes_paired.tsv`, 46 genes, BH over the 44–45 testable; none has padj < 0.2):

- **The three genes behind the F3 epithelial signal do not rise inside serrated T/NK cells.**
  GZMA is −0.17 (2/6), GNLY +0.26 (3/6) and NKG7 −0.18 (2/6).
- PRF1 differs by route, nominally: conventional −1.20 (1/8, p 0.039), serrated +0.87 (5/6,
  p 0.094); route p 0.013 (padj 0.22).
- Other nominal route differences: LAYN (serrated 6/6 up, route p 0.013), CD160 (0.020), CTSW
  (0.028), KLRK1 and IL2RB (0.029). All have route padj ≥ 0.22.
- IL2RA rises in conventional T/NK cells (7/8, p 0.016, padj 0.35).
- IFNG, PDCD1, SELL and S1PR1 are almost undetected (median Δ 0).

Unpaired, all people with a qualifying specimen (`h3_tnk_unpaired.tsv`; healthy 28, conv. 16,
serr. 15, MSS 4, MSI-H 2): the median cytotoxic programme is 5.82 / 5.94 / 6.00 / 6.02 / 8.32. The
serrated vs conventional p is 0.42. CD8 share is 0.34 / 0.33 / 0.40 (p 0.082). Exhaustion is
higher in serrated than in healthy (p 0.028, padj 0.17). The cytotoxic programme inside CD8 cells
is 5.93 / 6.52 / 6.12 (13 / 11 / 12 people; serrated vs conventional p 0.28).

Reading:

- Inside T/NK cells, serrated polyps lean towards more CD8 cells and more exhaustion markers,
  and lean cytotoxic-up. The cytotoxic programme itself is not significant at any threshold, and
  the share of cytotoxic cells does not change (3/6).
- Only the serrated exhaustion trend survives BH, and only at the loosest rule (≥ 5 cells,
  9/9 people).
- Conventional polyps lean the other way: less cytotoxic, more CD4 cells, fewer γδ cells. The
  route differences carry no correction-surviving p.

### H3.2 Ambient / doublet check of the epithelial cytotoxic reads (19 / 15 people)

Source: `h3_ambient_specimens.tsv` (114 epithelial specimens, ≥ 30 cells, Core units),
`h3_ambient_paired.tsv`, `h3_ambient_paired_deltas.tsv`, `h3_ambient_correlations.tsv`,
`h3_ambient_class_ratios.tsv`, `h3_new_vs_other_cyto.tsv`, `h3_new_vs_other_cyto_summary.tsv`.
The per-cell reads of 72 genes over 122,811 epithelial cells are cached in `h3_epi_cells.npz`.

The reads involved are very few. Cytotoxic UMIs (GZMA GZMB GZMH PRF1 NKG7 GNLY) per epithelial
specimen have a median of 11 (healthy), 10 (conventional) and 25 (serrated). Summed over all
specimens they total 1,582 / 1,259 / 1,803.

**Expectation.** For each specimen:

> expected cytotoxic UMIs = anchor UMIs in its epithelial cells × the cytotoxic : anchor ratio
> in its own non-epithelial cells.

The ratio comes from the specimen's own cells when it has enough of them (≥ 10 T/NK or ≥ 20
non-epithelial cells). Otherwise it comes from the class-pooled cells ("fallback"). There are two
anchors:

- **T anchor:** TRAC TRBC1 TRBC2 CD3D CD3E CD3G CD2 CD7. The class-pooled cytotoxic : T ratio in
  T/NK cells is 0.48 healthy, 0.35 conventional, 0.59 serrated, 0.55 MSS and 1.78 MSI-H.
- **Soup anchor:** non-T immune genes (plasma Ig, B, myeloid, mast).

Across specimens:

| Expectation | Specimens | Spearman ρ with observed | Median observed / expected |
|---|---|---|---|
| T anchor, own T/NK ratio | 66 | **0.80** (healthy 0.70, conv. 0.85, serr. 0.84) | 0.66 |
| T anchor, with fallback | 114 | 0.75 | 0.61 |
| Soup anchor, own non-epithelial ratio | 65 | 0.67 | 0.93 |
| T reads per 10k alone | 114 | 0.80 (serr. 0.92) | — |
| T/NK cells per epithelial cell (F3 density) | 107 | 0.31 | — |

Paired, polyp − own healthy (log2 per 10k; residual = log2((observed + 1) / (expected + 1))):

| Measure | Conv.: median Δ, up | p | Serr.: median Δ, up | p (padj) | Route p (padj) |
|---|---|---|---|---|---|
| Observed cytotoxic reads | +0.08, 11/19 | 0.54 | **+1.19, 12/15** | 0.013 (0.062) | 0.013 (0.079) |
| Expected from T reads (fallback) | −0.36, 6/19 | 0.14 | +0.79, 13/15 | 0.007 (0.062) | 0.004 (0.060) |
| **Residual vs T expectation** | +0.23, 11/19 | 0.35 | **+0.12, 8/15** | 0.45 | 0.75 |
| Residual vs T expectation, own ratio only | +0.70, 5/8 | 0.20 | +0.20, 3/6 | 0.84 | 0.28 |
| Expected from immune soup (fallback) | −0.19, 9/19 | 0.54 | +0.65, 11/15 | 0.041 (0.088) | 0.020 |
| Residual vs soup expectation | +0.21, 10/19 | 0.80 | −0.85, 4/15 | 0.21 | 0.16 |
| T-cell reads in epithelial cells | +0.24, 11/19 | 0.98 | +0.80, 12/15 | 0.022 (0.065) | 0.026 |
| Non-T immune reads in epithelial cells | +0.25, 12/19 | 0.49 | +1.73, 12/15 | 0.041 | 0.11 |
| Cytotoxic reads in barcodes with no T read | 0.00, 9/19 | 0.47 | +0.71, 12/15 | 0.022 (0.065) | 0.037 (0.094) |

The residual against the T expectation is −0.79 / −0.46 / −0.59 per specimen (median; healthy /
conventional / serrated). Epithelial barcodes therefore carry slightly fewer cytotoxic reads per
T read than real T/NK cells do. The routes do not differ.

Doublets and concentration (Poisson expectation from each specimen's own rate; specimen
medians, healthy / conventional / serrated):

- Barcodes with both a cytotoxic and a T read, observed / expected: **1.00 / 1.11 / 1.15**. This
  is co-occurrence at chance level. The paired change is n.s. (serrated 9/15, p 0.25).
- Cells with ≥ 2 cytotoxic UMIs, observed / expected: 0.99 / 0.99 / 1.53 (serrated paired 11/15,
  p 0.15).
- Share of cytotoxic UMIs in barcodes that also carry a T read: 0.14 / 0.14 / 0.33 (serrated
  paired 9/15, p 0.10).
- Share in the top 1 % of barcodes: not informative. Most specimens have fewer cytotoxic UMIs
  than 1 % of their cells, so the value is 1 by construction.

New cells vs the other epithelial cells of the same polyp (within-specimen label permutation,
1,000; `h3_new_vs_other_cyto_summary.tsv`):

| | Specimens / people | New cells higher (people) | Perm p < 0.05, higher / lower (specimens) | Signed-rank p (people) |
|---|---|---|---|---|
| ASC, cytotoxic reads | 23 / 22 | 14/22 (median +0.36 log2) | 3 / 0 | 0.054 |
| SSC, cytotoxic reads | 13 / 12 | 9/12 (+0.22) | 2 / 0 | 0.23 |
| ASC, T reads | 23 / 22 | 13/22 | 2 / 0 | 0.21 |
| SSC, T reads | 13 / 12 | 7/12 | 3 / 1 | 0.79 |

SSC barcodes are deeper than the other cells of their polyp (median 10,960 vs 7,304 UMIs).
Per-cell counts therefore favour SSC (11/12 people).

What this can and cannot say:

- **Can:** the serrated rise in epithelial cytotoxic reads (12/15) comes with a matching rise in
  T-cell reads in the same barcodes. Once the T-cell reads are accounted for, nothing is left
  (residual 8/15, p 0.45). The cytotoxic : T read ratio in epithelial barcodes follows the
  specimen's own T/NK cells (ρ 0.80).
  - The signal is T-cell RNA, not epithelial expression.
  - It is not a shift towards more cytotoxic T cells: serrated epithelial barcodes carry more
    T-cell RNA in general.
- **Can:** it is not carried by a few doublets. Cytotoxic and T reads co-occur at chance level,
  and the rise persists in barcodes with no T read at all (12/15, p 0.022).
- **Cannot:** ambient RNA (free RNA in the droplet) and intra-epithelial T-cell material
  (fragments, sub-doublet contact) cannot be told apart. No empty droplets are held, and the
  expectation's ratio comes from the authors' post-QC non-epithelial remainder.
- **Cannot:** the absolute contamination fraction is unknown.
- **Cannot:** the new-cell vs other-cell difference is weak and partly depth-driven. It cannot
  place the T-cell RNA next to SSC specifically.

### H3.3 Ligand–receptor candidates (hypotheses only)

Source: `h3_lr_pairs.tsv`, `h3_lr_person.tsv`, `h3_lr_ligand_specimens.tsv`,
`h3_lr_ligand_specificity.tsv`.

- **Pair list:** 24 pairs, curated by hand and hard-coded in the script. They are not from a
  database.
- **Ligand:** new cells (≥ 20 per polyp specimen) vs the same person's healthy epithelium (all
  states). **15 conventional / 10 serrated people.**
- **Receptor:** T/NK pseudobulk, polyp vs normal (8 / 6 people). 6 / 4 people have both sides.
- **Moves:** ligand BH padj < 0.05 over 48 tests; receptor nominal p < 0.05.
- **Specificity:** the number of polyp specimens where the new cells exceed the other epithelial
  cells of the same polyp at permutation p < 0.05 (23 conventional / 13 serrated specimens).
- **Missing receptors:** CCR6 is not in the non-epithelial object, and CD27 has 0 UMIs in every T
  cell. The receptor side of CCL20–CCR6 and CD70–CD27 cannot be read.

| Pair | Route | Ligand: median Δ, up, padj | New > other (specimens) | Receptor in T/NK: median Δ, up, p | Status |
|---|---|---|---|---|---|
| CXCL16–CXCR6 | conv. | +1.88, 13/15, 0.003 | 7/23 | +0.01, 4/8, 0.64 | ligand up |
| CXCL16–CXCR6 | serr. | +2.33, 10/10, 0.008 | 10/13 | +0.34, 4/6, 0.31 | ligand up |
| NECTIN2/PVR–CD226 | serr. | +1.11, 10/10, 0.008 | 11/13 | **+0.91, 6/6, 0.031** (padj 0.47) | **both up** |
| NECTIN2–TIGIT | serr. | +1.24, 10/10, 0.008 | 11/13 | +0.02, 3/6, 1.00 | ligand up |
| PVR–TIGIT | serr. | +0.83, 10/10, 0.008 | 5/13 | +0.02, 3/6, 1.00 | ligand up |
| CD58–CD2 | serr. | +0.74, 10/10, 0.008 | 6/13 | +0.02, 4/6, 0.44 | ligand up |
| TNFSF9–TNFRSF9 | conv. | +1.46, 14/15, 0.002 | 2/23 | −0.19, 2/8, 0.22 | ligand up |
| TNFSF9–TNFRSF9 | serr. | +1.25, 8/10, 0.052 | 5/13 | −0.04, 2/6, 1.00 | — |
| ULBP/RAET1–KLRK1 | conv. | +0.22, 14/15, 0.005 | 3/23 | −0.83, 1/8, 0.016 | opposite |
| ICAM1–ITGAL/ITGB2 | conv. | +0.36, 10/15, 0.019 | 1/23 | +1.92, 6/8, 0.15 | ligand up |
| HLA-I (A, B, C, B2M)–CD8 | conv. | −0.78, 1/15, 0.002 | 0 higher / 21 lower | +0.03, 4/8, 1.00 | ligand down |
| HLA-I–CD8 | serr. | −0.56, 1/10, 0.031 | 5 / 6 | +0.67, 5/6, 0.16 | ligand down |
| LGALS9–HAVCR2 | conv. | −0.53, 4/15, 0.029 | 1 / 10 | −0.31, 4/8, 0.64 | ligand down |
| LGALS9–HAVCR2 | serr. | −0.63, 0/10, 0.008 | 0 / 7 | +1.21, 5/6, 0.062 | ligand down |
| CEACAM1–HAVCR2 | conv. | −2.37, 0/15, 0.002 | 2 / 16 | −0.31, 4/8, 0.64 | ligand down |
| CDH1–ITGAE | conv. | −0.59, 1/15, 0.002 | 0 / 7 | +0.00, 4/8, 0.84 | ligand down |
| CD274–PDCD1 | conv. | −0.24, 4/15, 0.045 | 1 / 2 | 0.00, 3/8, 0.81 | ligand down |

No other pair × route has ligand padj < 0.05 or receptor p < 0.05. That covers CXCL9 / 10 / 11–CXCR3,
CCL20, CCL25, PDCD1LG2, HLA-E, HLA-II, MICA/MICB, CD70 and IL15. The interferon chemokines
CXCL9 / 10 / 11 have median Δ 0 in both routes: they are barely detected in epithelium.

Route differences in the ligand (Mann–Whitney p): the TIGIT / CD226 ligands NECTIN2 and PVR
(p 6e-5 / 4e-5), CEACAM1 (7e-5), CDH1 (0.001), ICAM1 (0.010), CXCL16 (0.038). Receptor
specificity: T/NK exceed the other non-epithelial cells of the same specimen at permutation
p < 0.05 for CD2 (58/59 specimens), IL2RB 57, KLRK1 56, CD8 55, CXCR6 52, TIGIT 50. PDCD1, CCR9
and HAVCR2 reach this in only 9–12 of 59 specimens.

Reading (hypotheses, not findings):

- **The one candidate where both sides move in the same direction is serrated-only: SSC
  over-express the CD226 / TIGIT ligands NECTIN2 and PVR, and T/NK cells in the same people
  carry more CD226 (6/6).** The receptor p would not survive any correction.
- CXCL16 up in new cells of both routes is the strongest ligand change. Its receptor CXCR6 does
  not move.
- Antigen presentation (HLA-I) and the inhibitory ligands LGALS9 / CEACAM1 go down in new cells.
  This is the opposite of a "more checkpoint ligand" picture.
- Caveat: the ligand comparison is new cells vs the whole healthy epithelium. Part of each
  difference is cell-state composition, not change; the new > other column is the partial
  control.

### H3.4 Visium: polyp vs normal spots, 4 sections

Source: `h3_visium_sections.tsv`. The sections are the HTA11 captures holding both adenoma and
normal_mucosa spots. Region totals, log2 polyp / normal per 10k UMIs, with UMIs polyp / normal in
brackets. The p is a spot-label permutation; it ignores spatial autocorrelation, so it is
optimistic.

| Section (person, route) | Cytotoxic (6 genes) | T-cell genes | CD8 | PTPRC | Cytotoxic per T-cell UMI, polyp / normal |
|---|---|---|---|---|---|
| 8270_1 (07862, conv.) | −0.83 (20/41), p 0.044 | −0.97 (28/63), p 0.007 | −1.50 (9/30) | −0.93 (15/33) | 0.71 / 0.65 |
| 8270_2 (10711, conv.) | +0.15 (44/17), p 0.74 | −1.04 (89/80), p 0.002 | −0.23 (18/9) | −0.63 (46/31) | 0.49 / 0.21 |
| 8270_3 (07663, serr.) | −0.18 (160/78), p 0.45 | −0.17 (238/116), p 0.33 | −0.59 (37/24) | −0.30 (94/50) | 0.67 / 0.67 |
| 8270_5 (06134, serr.) | +1.41 (34/44), p 0.003 | −0.18 (34/133), p 0.52 | +0.08 (8/27) | −0.18 (19/75) | 1.00 / 0.33 |

- Cytotoxic UMIs are higher in the polyp in 1 of 2 serrated and 1 of 2 conventional sections.
  There is no route pattern; the counts are those of F3.
- T-cell genes are lower in the polyp in all 4 sections: about −1.0 in both conventional
  sections and about −0.2 in both serrated ones. On 2 vs 2 sections, the serrated polyps lose less
  T-cell signal than the conventional ones. This is descriptive only.
- Cytotoxic per T-cell UMI is higher in the polyp in 3 of 4 sections. The rise is large only in
  8270_5 (34 cytotoxic UMIs) and 8270_2 (44).

### H3.5 Answer

| Level | n | Serrated more cytotoxic than own normal? | More than conventional? |
|---|---|---|---|
| Inside T/NK, cytotoxic programme | 8 + 6 people | 4/6, p 0.31 (≥ 5 cells: 7/9, p 0.074) | route p 0.18 (≥ 5: 0.064) |
| Inside T/NK, cytotoxic cell share | 8 + 6 | 3/6, no | no (p 0.28) |
| Inside T/NK, CD8 share | 8 + 6 | +13.5 pp, 5/6, p 0.16 (≥ 5: 8/9, p 0.027) | p 0.11 |
| Inside T/NK, exhaustion | 8 + 6 | 6/6, p 0.031, padj 0.34 (≥ 5: 9/9, padj 0.043) | p 0.28 |
| Epithelial reads, raw | 19 + 15 | 12/15, p 0.013 | p 0.013 |
| Epithelial reads after T-read expectation | 19 + 15 | 8/15, p 0.45 | p 0.75 |
| Visium | 2 + 2 sections | 1/2 | no pattern |

**Plain answer: partly, and narrower than F3.**

- What holds:
  - Serrated specimens carry more T-cell material: more T/NK per epithelial cell (F3, 6/6) and
    more T-cell RNA in the epithelial barcodes (12/15).
  - Inside T/NK cells, serrated polyps lean towards more CD8 cells and more exhaustion markers
    than the person's own lining.
- What does not hold:
  - A **cytotoxic shift** is not shown. The epithelial "cytotoxic" signal is fully accounted for
    by T-cell reads (residual 8/15).
  - Inside T/NK cells, the cytotoxic programme and the share of cytotoxic cells are not
    significantly changed. GZMA, GNLY and NKG7 do not rise there.
  - Nothing survives correction at the primary cell rule.
- Chen et al.'s claim is therefore neither confirmed nor refuted by these data. The data agree
  with "more T cells" and, weakly, "more exhausted / CD8", with 6–9 paired people.
- Ligand–receptor: one hypothesis worth a stain or a larger cohort, NECTIN2 / PVR on SSC with
  CD226 up on T/NK in serrated polyps. Also CXCL16 up on new cells in both routes, and HLA-I and
  LGALS9 down on new cells.

## 2026-12-04 — Extra H2: does the polyp change scale with how advanced the polyp is?

Results only; choices in [12_11_record.md](12_11_record.md). Tables under
`/nfs-stor/yuqi.lei/HTA11/derived/extra_h2/` (not in git), written by `scripts/extra_histology.py`
(steps `portal` and `deseq` via `scripts/extra_histology.sh`, Slurm jobs 457181, 457188; `meta`,
`summaries`, `tests` on the login node). Figure `figures/fig43_histology.png`
(`scripts/make_extra_h2_figure.py derived/extra_h2 figures`).

Cohort: the exact polyp specimens of the pooled paired fit (`core/pooled/meta_POOL_{route}.tsv`):
conventional 20 polyps / 19 people, serrated 16 polyps / 15 people. HTA11_6818 has a TA and a TVA,
HTA11_8622 two SSLs, HTA11_6801 a TA and an SSL.

### 1. What metadata exists (`h2_completeness.tsv`; polyps with a value / polyps)

| Variable (source) | Conventional | Serrated | Values |
|---|---|---|---|
| Polyp size, cm (portal biospecimen `BiospecimenDimension1`) | 20 / 20 | 15 / 16 | conv median 0.8 [0.4–2.5], 8 distinct; serr 0.6 [0.5–8.8], 6 distinct; HTA11_411 (HP) missing |
| Dysplasia grade (portal `DegreeofDysplasia`) | **0 / 20** | **0 / 16** | empty for all 886 HTA11 biospecimens |
| Dysplasia fraction, preinvasive morphology (portal) | 0 / 20 | 0 / 16 | empty for all 886 |
| Tumour grade, largest diameter (portal diagnosis) | 0 / 20 | 0 / 16 | "Not Reported" / empty for all 179 HTA11 participants |
| Histology subtype (h5ad `Polyp_Type`) | 20 / 20 | 16 / 16 | TA 17, TVA 3 / HP 9, SSL 7 |
| Histology (Supplementary Table 4 `Polyp Type`) | 20 / 20 | 16 / 16 | agrees with h5ad for all 36 (Table 4 writes TV for 2 TVAs) |
| Histology code (portal ICD-O-3) | 20 / 20 | 8 / 16 | M82110 17, M82630 3 / M82130 8 (7 SSL + 1 HP); 5 HP "Unknown", 3 HP "0" |
| Site (h5ad `tissue`; Table 4 `SEGMENT`) | 20 / 20 | 16 / 16 | conv proximal 11 / distal 9; serr proximal 7 / distal 9 |
| Age (h5ad `development_stage`; Table 4; portal collection day / 365.25) | 20 / 20 | 16 / 16 | conv median 62.5 [46–74]; serr 62 [50–72]; h5ad = Table 4 exactly, portal within 1 year |
| Sex (h5ad; Table 4) | 20 / 20 | 16 / 16 | conv male 16 / female 4; serr 8 / 8; sources agree 100 % |
| Family history (Table 4) | 15 / 20 | 13 / 16 | "Polyps only" 26, "Cancer" 2 — nearly constant, not tested |
| scRNA clonal SNV % (Table 4) | 5 / 20 | 7 / 16 | too few, not tested |
| WES APC mutation count (Table 4) | 15 / 20 | 13 / 16 | not a histology variable, not tested |

Size: the field is filled on polyp specimens and empty ("Not Applicable") on all paired normal
specimens; aliquots of one lesion share one value (e.g. HTA11_6818 TA 1.0 / 1.0, TVA 2.5 / 2.5 / 2.5);
TVAs are larger than TAs (median 2.5 vs 0.7 cm, Mann–Whitney p 0.009). Source:
`portal_hta11_biospecimen.tsv`, `h2_polyp_meta.tsv`, `h2_size_confounds.tsv`. One value is implausible:
HTA11_8920 HP = 8.8 cm (next largest serrated 1.2 cm).

**Dysplasia grade does not exist in any source on disk; grade was not tested.**

### 2. Per-polyp summaries (`h2_summaries.tsv`)

Polyp minus mean of the person's own normal specimen(s) (1–2), log2(CPM + 1) pseudobulk.
Gene-set scores use the up genes of the leave-that-person-out pooled sets (`core/lopo`): shared up
209–280 genes (median 260; full set 264), conventional-only up 99–162 (124; full 132), serrated-only up
85–179 (140; full 140). Scores with the full sets rank the polyps almost identically (Spearman 0.998 /
0.989 / 0.993), so circularity is not what drives them. Wnt targets: 14 a-priori genes (G1 list);
gastric: 8 a-priori genes (MUC5AC, TFF1, TFF2, ANXA10, AQP5, CLDN18, CTSE, MUC17). New-cell share = ASC
(conventional) or SSC (serrated) % of epithelium, polyp minus own normal. 2-fold count = the person's
route hits from the leave-that-person-out fit (conventional median 1,100, serrated 845) whose own
polyp − normal change exceeds 2-fold in the fit's direction.

Medians per subtype:

| Subtype (polyps) | Size, cm | Shared up | Conv-only up | Serr-only up | Wnt | Gastric | Δ new-cell, pp | Genes beyond 2-fold |
|---|---|---|---|---|---|---|---|---|
| TA (17) | 0.70 | 1.14 | 1.30 | 0.16 | 1.75 | 0.19 | +23.9 | 394 |
| TVA (3) | 2.50 | 1.92 | 1.53 | 0.67 | 1.68 | 1.25 | +72.3 | 566 |
| HP (9) | 0.55 | 1.40 | 0.30 | 1.62 | 0.26 | 3.35 | +21.5 | 355 |
| SSL (7) | 0.80 | 1.16 | 0.06 | 1.16 | 0.03 | 3.54 | +27.0 | 292 |

Eight polyps show almost no change (shared-up score < 0.3 and < 100 genes beyond 2-fold): TA
5212, 6025, 7469, 7862; HP 5216, 83; SSL 10167, 7663 (`h2_summaries.tsv`).

### 3. Dose tests (`h2_tests.tsv`; Spearman ρ or Cliff's δ, 95 % CI from 2,000 person-level bootstraps; BH within route × family)

Size (Spearman), polyp level:

| Summary | Conventional ρ [CI], p, BH (n 20 / 19 people) | Serrated ρ [CI], p, BH (n 15 / 14 people) |
|---|---|---|
| Shared up | **0.69** [0.29, 0.90], 0.001, **0.004** | 0.40 [−0.20, 0.78], 0.14, 0.65 |
| Conventional-only up | **0.61** [0.19, 0.84], 0.004, **0.012** | 0.11 [−0.56, 0.67], 0.70, 0.89 |
| Serrated-only up | 0.36 [−0.13, 0.73], 0.12, 0.17 | 0.36 [−0.29, 0.80], 0.19, 0.65 |
| Wnt targets | 0.48 [0.01, 0.78], 0.031, 0.062 | −0.13 [−0.66, 0.51], 0.65, 0.89 |
| Gastric genes | 0.22 [−0.22, 0.62], 0.35, 0.41 | 0.39 [−0.26, 0.81], 0.16, 0.65 |
| Δ new-cell share | **0.73** [0.31, 0.95], <0.001, **0.002** | 0.44 [−0.22, 0.79], 0.10, 0.65 |
| Genes beyond 2-fold | **0.74** [0.45, 0.87], <0.001, **0.002** | 0.31 [−0.27, 0.77], 0.26, 0.70 |

Subtype (Mann–Whitney, Cliff's δ of the more advanced subtype vs the other):

| Summary | TVA vs TA δ [CI], p, BH (3 vs 17) | SSL vs HP δ [CI], p, BH (7 vs 9) |
|---|---|---|
| Shared up | 0.73 [0.22, 1.00], 0.054, 0.095 | 0.02 [−0.82, 0.70], 1.00, 1.00 |
| Conventional-only up | 0.29 [−0.29, 0.78], 0.48, 0.52 | −0.21 [−0.92, 0.49], 0.54, 0.83 |
| Serrated-only up | 0.80 [0.47, 1.00], 0.028, 0.062 | 0.05 [−0.78, 0.70], 0.92, 0.99 |
| Wnt targets | −0.14 [−0.63, 0.37], 0.77, 0.77 | −0.33 [−0.93, 0.23], 0.30, 0.70 |
| Gastric genes | 0.65 [0.16, 1.00], 0.093, 0.15 | 0.21 [−0.64, 0.82], 0.54, 0.83 |
| Δ new-cell share | **1.00** [1.00, 1.00], 0.002, **0.006** | 0.24 [−0.60, 0.83], 0.47, 0.83 |
| Genes beyond 2-fold | 0.57 [0.13, 0.89], 0.15, 0.19 | −0.08 [−0.83, 0.58], 0.84, 0.98 |

Across all 70 tests BH (`p_BH_all`), only conventional Δ new-cell share and genes beyond 2-fold with
size (0.009 each), shared up with size (0.019) and Δ new-cell share TVA vs TA (0.031) stay < 0.05.

Nuisance variables (same table, family "nuisance"; none BH < 0.05):
- Age: no summary, either route (|ρ| ≤ 0.44, all p ≥ 0.053).
- Sex: no summary (conventional has only 4 female polyps).
- Site: in conventional polyps, distal polyps score higher on the serrated-only up set (δ −0.72 for
  proximal vs distal, p 0.008, BH 0.082) and the gastric genes (δ −0.76, p 0.005, BH 0.082); not in
  serrated polyps (all p ≥ 0.40).
- Size against the nuisances (`h2_size_confounds.tsv`): not related to site, age or cell count in
  either route; serrated polyps of women are larger (median 0.8 vs 0.5 cm, p 0.022, 7 vs 8).

### 4. Sensitivity (`h2_tests_sensitivity.tsv`, `h2_tests_person_level.tsv`)

| Scenario | Conventional: size ρ (p) shared up / conv-only up / Wnt / Δ new-cell / 2-fold | Serrated: size ρ (p) shared up / serr-only up / gastric / Δ new-cell / 2-fold |
|---|---|---|
| All (as above) | 0.69 (0.001) / 0.61 (0.004) / 0.48 (0.031) / 0.73 (<0.001) / 0.74 (<0.001) | 0.40 (0.14) / 0.36 (0.19) / 0.39 (0.16) / 0.44 (0.10) / 0.31 (0.26) |
| One polyp per person (largest), n 19 / 14 | 0.66 (0.002) / 0.59 (0.008) / 0.49 (0.032) / 0.69 (0.001) / 0.73 (<0.001) | 0.36 (0.21) / 0.32 (0.27) / 0.33 (0.26) / 0.40 (0.16) / 0.29 (0.32) |
| TA only (n 17) / HP only (n 8) | 0.63 (0.007) / 0.64 (0.006) / 0.67 (0.003) / 0.56 (0.019) / 0.69 (0.002) | HP: 0.18 (0.67) / −0.05 (0.91) / −0.05 (0.91) / 0.18 (0.67) / 0.06 (0.88) |
| SSL only (n 7) | — | 0.68 (0.093) / 0.68 (0.093) / 0.64 (0.12) / 0.57 (0.18) / 0.68 (0.093) |
| Without the 8.8 cm HP (n 14) | — | 0.53 (0.054) / 0.48 (0.086) / 0.51 (0.066) / 0.57 (0.035) / 0.41 (0.14) |
| Lesional only, Δ new-cell ≥ 5 pp (n 15 / 10) | 0.61 (0.015) / 0.44 (0.098) / 0.17 (0.54) / 0.79 (<0.001) / 0.67 (0.006) | 0.07 (0.84) / −0.07 (0.85) / 0.06 (0.87) / 0.15 (0.68) / −0.15 (0.68) |

Partial Spearman of size with each summary given Δ new-cell share (column
`size_partial_rho_given_newcell`): conventional, all polyps — shared up 0.25 (p 0.31), conventional-only
up 0.11 (0.67), Wnt 0.11 (0.67), gastric 0.25 (0.30), genes beyond 2-fold 0.31 (0.20). TA only — 0.36
(0.17), 0.36 (0.17), Wnt 0.45 (0.080), 2-fold 0.51 (0.044). Serrated, all — −0.39 to −0.05, all p ≥ 0.16.

Person level (polyps averaged per person; mixed-subtype people dropped from the subtype test):
conventional size ρ shared up 0.66 (p 0.002), Δ new-cell 0.69 (0.001), 2-fold 0.72 (<0.001); TVA vs TA
(2 vs 16 people) Δ new-cell δ 1.00, p 0.013. Serrated size ρ 0.03–0.39, all p ≥ 0.17; SSL vs HP (6 vs 9)
all p ≥ 0.27.

### 5. Subtype genes: paired PyDESeq2 interaction (`h2_deseq_summary.tsv`, `h2_deseq_overlap.tsv`, `h2_deseq_top_genes.tsv`)

Design `~ unit + group` (group = normal / subtype A polyp / subtype B polyp, unit = object|person, all
pooled paired specimens of the route); the B-vs-A polyp contrast is the difference in the
polyp-minus-own-normal change. Hit = padj < 0.05 and |log2FC| > 1.

| Contrast | People | Specimens | Genes tested | padj < 0.05 | Hits (up / down) |
|---|---|---|---|---|---|
| TVA vs TA | 3 TVA / 17 TA (6818 in both) | 49 | 16,794 | 379 | **303** (77 / 226) |
| SSL vs HP | 6 SSL / 9 HP | 40 | 18,627 | **0** | **0** |

TVA vs TA hits against the pooled conventional polyp-vs-normal fit: 54 of 303 are conventional
hits, 51 of them in the same direction (down 40 / 43, up 11 / 11); 249 are not conventional hits.
Over all conventional hits (987 genes testable in both), TVA-minus-TA log2FC correlates with the
polyp-vs-normal log2FC at Spearman 0.54 (all genes 0.13). Largest down in TVA: GUCA2A −8.5, GUCA2B
−8.3, CHGA −8.0, CA4 −7.3, CA7 −7.2, PLA2G2A −7.0, MUC5B −6.2, TMIGD1 −5.9, SPIB −5.7, CA1 −5.5
(mature colonocyte, enteroendocrine and goblet genes; most already down in polyps vs normal). Largest
up: MAGEC3 +4.9, POPDC2 +4.5, HOXB2 +4.4, SLC6A20 +3.5, ECM1 +3.4, DUSP4 +3.3, PLAAT3 +3.3, ETV4 +3.0,
TNFSF15 +2.7. Median ASC share: TVA 76.7 % vs TA 24.7 % of polyp epithelium.

SSL vs HP: no gene at padj < 0.05; log2FC correlation with the serrated polyp-vs-normal change −0.05
over the 781 serrated hits. This repeats the C3 result (0 of 16,728 genes by the z-test) with a
joint model.

### Conclusions

- **Grade cannot be tested: no dysplasia or grade field is filled anywhere on disk.** Size,
  subtype, site, age and sex are complete (size 35 / 36 polyps).
- **Conventional: the change scales with size** (shared up ρ 0.69, conventional-only up 0.61,
  genes beyond 2-fold 0.74, new-cell share 0.73; BH ≤ 0.012), and it holds inside TAs alone (ρ 0.56–
  0.69). Wnt targets follow less strongly (0.48, BH 0.062; 0.67 in TA only).
- **Most of that scaling is the ASC share.** Given the new-cell share, size adds little
  (partial ρ 0.11–0.31, n.s.; in TAs alone 0.36–0.51 for shared, conventional-only, Wnt and the 2-fold
  count, only the 2-fold count at p 0.044). Larger
  adenomas hold more adenoma cells, and the bulk change grows with them. Whether that reflects
  biology or how much lesion the biopsy caught cannot be separated here.
- **TVA vs TA:** TVAs (3 people) carry three times the ASC share (+72 vs +24 pp, δ 1.00, BH 0.006)
  and lose more healthy-lining genes (303 genes; 226 down, led by GUCA2A/B, CA1/4/7, CHGA, SPIB). TVA is
  also 2.5 vs 0.7 cm, so size and subtype cannot be split.
- **Serrated: no dose signal.** Size ρ −0.13 to 0.44, all BH ≥ 0.65 (sizes 0.5–1.2 cm plus one 8.8 cm
  HP); dropping that value lifts ρ to 0.41–0.57 for shared, serrated-only, gastric, new-cell and 2-fold
  (best p 0.035, uncorrected); given the new-cell share all partial ρ are ≤ 0; SSL-only trends (ρ ≈ 0.68,
  n 7, p 0.093). SSL vs HP: no summary differs and no gene differs.
- Site is a possible nuisance only for the gastric / serrated-only scores in conventional polyps
  (higher in distal ones, BH 0.082); age and sex show nothing.

## 2026-12-04 — Extra H1: detection at the specimen level ("is this biopsy a polyp, and which route?")

All numbers come from `/nfs-stor/yuqi.lei/HTA11/derived/extra_h1/` (`H1` below). Per-cell scores are
the saved D1–D3 tables. One new CPU job adds a one-specimen own reference and per-cell gene-panel
counts: test **457189**, full **457193**, log `/nfs-stor/yuqi.lei/HTA11/logs/extra_h1_457193.{out,err}`,
no errors. Figure: `figures/fig42_specimen_call.png`.

```bash
sbatch scripts/extra_specimen_call.sh [--test]                       # stage 1, ~6 min
P=/nfs-stor/yuqi.lei/venvs/hta11/bin/python; D=/nfs-stor/yuqi.lei/HTA11/derived
$P scripts/extra_specimen_call.py analyse $D $D/extra_h1             # stage 2, ~1 min, login node
$P scripts/make_extra_h1_figure.py $D/extra_h1 figures               # fig42
```

**Units.** 35 polyp specimens from 32 people: 19 conventional (18 people), 16 serrated (15 people);
HTA11_6801 has one of each. Healthy units depend on the reference:
- **Own reference.** The reference and calibration cells come only from the person's largest healthy
  specimen A. Two kinds of healthy unit are tested against it:
  - held-out cells of A (32 people): circular, because they come from the same specimen as the reference;
  - a second healthy specimen B (17 people, ≥ 50 cells).
- **Other people's reference:** every healthy specimen with ≥ 50 cells (49 specimens, 32 people). The
  calibration set is the other people's healthy cells of the same object, scored as held out in their
  own folds.

**Specimen score.** `frac05` is the share of a specimen's cells beyond the 95th percentile of the
calibration cells (conformal p ≤ 0.05). `glass` is the mean score minus the calibration mean, in
calibration SD.

**Thresholds** are set without the held-out person. "Sens. / spec." uses the 95th percentile of the
other people's healthy units of the same kind. AUROC is pooled over specimens; the 95 % CI is a
person bootstrap (`H1/h1_eval.tsv`; per specimen `H1/h1_units.tsv`).

### H1.1 Polyp or not, per specimen (`h1_eval.tsv`, metric `frac05`, route `any`)

| Score (reference) | Healthy units | AUROC [95 % CI] | Sens. (polyps called) | Spec. (healthy kept) |
|---|---|---|---|---|
| **PCA, own, one healthy specimen (new; B outside reference)** | B, 17 | **0.77** [0.67–0.86] | 20 / 35 (0.57) | 16 / 17 |
| same | A held-out cells, 32 (circular) | 0.91 [0.84–0.98] | 29 / 35 | 30 / 32 |
| PCA, own, all healthy (D3 `pca_own_all`; B partly in reference) | B, 17 | 0.84 [0.72–0.93] | 25 / 35 | 15 / 17 |
| scArches error, own (D2 primary; B partly in reference) | B, 17 | 0.95 [0.90–0.99] | 29 / 35 | 16 / 17 |
| same | A held-out cells, 32 (circular) | 0.98 [0.96–1.00] | 32 / 35 | 29 / 32 |
| scArches all-cell distance, own (D1 best; B partly in reference) | B, 17 | 0.90 [0.83–0.97] | 26 / 35 | 16 / 17 |
| **PCA kNN, other people (D3 `pca_knn`)** | all healthy, 49 | **0.88** [0.79–0.95] | 26 / 35 (0.74) | 46 / 49 |
| same | the same 17 B specimens | 0.87 [0.77–0.95] | 24 / 35 | 15 / 17 |
| VAE error, other people (recon `all`, calibrated) | all healthy, 49 | 0.82 [0.73–0.91] | 18 / 35 | 46 / 49 |
| VAE latent distance, other people (recon `hvg_all`) | all healthy, 49 | 0.78 [0.67–0.88] | 17 / 35 | 45 / 49 |
| classifier, other people's labels (D3 `sup_lr`; ceiling) | all healthy, 49 | 0.95 [0.89–0.99] | 29 / 35 | 46 / 49 |

Each row is one score type. The rows labelled "same" repeat the score above them with a different
set of healthy units.

By route, polyps called / AUROC (`h1_units.tsv`, `h1_eval.tsv`):
- Fair own reference (PCA one specimen vs B): conventional 9 / 19, AUROC 0.73; serrated 11 / 16, AUROC 0.82.
- PCA kNN, other people: conventional 15 / 19, AUROC 0.89; serrated 11 / 16, AUROC 0.86.
- With the effect score `glass` in place of `frac05`:
  - fair own reference: 0.81 (sens. 22 / 35, spec. 15 / 17);
  - PCA kNN: 0.86.

Specimen FDR call: a specimen is called if any of its cells is flagged at BH 10 % (BH within the
specimen; `metric bh10`). The training threshold is 0 for the own-reference scores and ≤ 0.001 for
PCA kNN, so the rule is in effect "any cell flagged".
- scArches error, own: 29 / 35 polyps; 0 / 17 B and 0 / 32 held-out healthy units called.
- PCA kNN, other people: 25 / 35, spec. 46 / 49.
- PCA, own, one specimen: 13 / 35 (AUROC 0.69). The calibration set (median 268 cells) is too small
  for BH to reach any cell.

- **With an honest healthy comparator, the own-reference call drops from 0.91 to 0.77.** Against
  held-out cells of the reference specimen (circular) the PCA own reference reaches 0.91. Against a
  second healthy specimen it falls to 0.77 and calls only 20 / 35 polyps. The scArches own-reference
  scores stay at 0.90–0.95 against B, but B's cells were partly inside their reference. In PCA that
  advantage is worth +0.07 (0.84 vs 0.77, same B units), so 0.95 is an upper bound.
- **Negative for the own-reference idea at the specimen level.** On the same 17 B specimens, PCA kNN
  with other people's reference (0.87) beats the one-specimen own reference (0.77) in the same PCA
  space. One healthy biopsy is a narrow reference: any other specimen of the same person looks a
  little off (H1.2).
- **One biopsy is enough for most polyps.** With other people's reference, PCA kNN calls 26 / 35
  polyp specimens while keeping 46 / 49 healthy specimens (threshold from other people). The
  label-trained classifier reaches 29 / 35 at the same specificity. Both healthy specimens of
  HTA11_6818 and one of HTA11_7663 are false calls for PCA kNN.
- The VAE scores of other people's healthy cells are weaker than plain PCA kNN at the specimen level
  (0.78–0.82 vs 0.88). One healthy specimen has 99.7 % of its cells beyond the 95th percentile on the
  VAE error (`frac05` max 0.997).

### H1.2 Specimen-effect baseline and per-specimen effect size (`h1_units.tsv`, `h1_paired_B*.tsv`)

The healthy-vs-healthy baseline (the score of a healthy specimen against a healthy reference), and
where polyps sit above it:

| Reference | Healthy specimen vs reference: `frac05` median (max); `glass` median (max) | Polyp: `frac05` median; `glass` median | Polyp `glass` in healthy-specimen SD units, median (> 2 SD) |
|---|---|---|---|
| own, one specimen (PCA), B vs A | 0.081 (0.338); 0.37 (1.12) | 0.300; 1.17 | 2.8 (22 / 35) |
| other people (PCA kNN), all 49 healthy specimens | 0.036 (0.259); −0.05 (1.33) | 0.348; 1.36 | 3.3 (25 / 35) |
| own, scArches error, B partly in reference | 0.052 (0.243); 0.06 (0.78) | 0.558; 3.19 | 8.1 (30 / 35) |

The SD-unit column is computed without the person (leave-one-person-out):
`(score − median of the other people's healthy units) / their SD` (`glass_z_B`, `glass_z_healthy`).

Within person, polyp vs second healthy specimen (20 polyp–B pairs, 17 people; `h1_paired_B_summary.tsv`):
- **PCA, own, one specimen:** polyp above B in 16 / 20 on `frac05` and 18 / 20 on `glass`.
  - Median `frac05` 0.32 vs 0.09 (Wilcoxon p = 0.0002); median ratio 3.1×.
  - Median `glass` difference +0.57 (range −0.26 to +1.84).
  - Polyp not above B: HTA11_7469, 7862, 83, 9408.
- **scArches error, own (B partly in reference):** 20 / 20; median `frac05` 0.61 vs 0.05; ratio 9.2×.

- **The specimen effect is real and measurable.** A second healthy biopsy scored against one healthy
  biopsy has a median 8 % of cells beyond the 95th percentile (up to 34 %, HTA11_7663). Its mean
  shift is 0.37 SD (up to 1.12 SD). A polyp sits at a median 1.17 SD, about 3× the healthy-specimen
  shift. Its effect exceeds 2 healthy-specimen SDs in 22 / 35 specimens. The 4 polyps that do not
  beat their own B all have ≤ 0.5 % new cells, except HTA11_9408 (59 % ASC in only 140 cells).
- **A pooled reference absorbs the specimen effect better than a single own biopsy.** Healthy
  specimens scored against other people's pooled healthy cells sit at a median 3.6 % beyond the
  95th percentile (−0.05 SD), below the 8 % / 0.37 SD of the own one-specimen reference.

### H1.3 Route call per polyp specimen without labels (`h1_route_specimens.tsv`, `h1_route_accuracy.tsv`)

Route score = signed mean z of the conventional-only genes minus that of the serrated-only genes.
- Genes are z-scored against the other people's healthy specimen pseudobulks of the same object.
- Call rule: conventional if the score is > 0. The rule has no fitted parameter.
- **Gene sets are refit without the person** (core C2 leave-one-person-out DESeq2 refits), so all
  35 polyps are held out. Set sizes per refit: 136–283 conventional-only, 93–205 serrated-only.
- Baselines: the full pooled sets (211 / 155, not held out) and 10 textbook markers: LGR5, ASCL2,
  AXIN2, NKD1, APCDD1 vs MUC5AC, TFF1, ANXA10, CTSE, AQP5.

| Expression used | Held-out gene sets | Full pooled sets (leaky) | 10 markers |
|---|---|---|---|
| whole specimen | **29 / 35 (0.83)**; AUROC 0.94 | 31 / 35 (0.89) | **30 / 35 (0.86)**; AUROC 0.97 |
| flagged cells (PCA kNN, BH 10 %; whole specimen if < 20 flagged) | 30 / 35 (0.86) | 32 / 35 (0.91) | 30 / 35 (0.86) |
| flagged cells only, specimens with ≥ 20 flagged (PCA kNN) | 22 / 22 (whole specimen on the same 22: 21 / 22) | 22 / 22 | 22 / 22 |
| flagged cells only, ≥ 20 flagged (scArches error, own) | 25 / 28 (whole on the same 28: 25 / 28) | 25 / 28 | 26 / 28 |
| polyp minus own healthy pseudobulk | 30 / 35 (0.86) | 32 / 35 (0.91) | 31 / 35 (0.89) |

- With a leave-one-person-out threshold (Youden on the other people's polyps) in place of 0, the
  whole-specimen held-out call drops to 24 / 35 (0.69). The sign rule is the primary call.
- Wrong calls (whole specimen, held-out sets): HTA11_5212 (conventional), 5216 (serrated),
  83 (serrated), 6801 TA, 7469 (conventional), 7663 (serrated). Five of the six have ≤ 0.9 % new
  cells; the sixth, 6801's TA, has 6.4 % and comes from the one person with both routes.

- **The route can be read from a single biopsy: 29 / 35 with gene sets held out from the person.**
- **Negative: the 211 / 155-gene sets do no better than 10 textbook markers** (30 / 35).
- **Negative: restricting to flagged cells adds little.** It gains at most one specimen (21 → 22 / 22 on
  the same specimens; 29 → 30 / 35 overall).
- Using the full sets instead of the held-out ones gains 2 specimens (31 vs 29), the size of the
  leakage.

### H1.4 Small polyps / few new cells (`h1_small_polyps.tsv`, `h1_route_accuracy.tsv`)

Polyps with < 5 % new cells (ASC for conventional, SSC for serrated): 8 / 35 specimens (3
conventional, 5 serrated).

| Score | Spearman(new-cell share, `frac05`), 35 polyps | Polyps called, < 5 % new cells | Polyps called, ≥ 5 % |
|---|---|---|---|
| PCA kNN, other people | 0.84 (p 2e-10) | 1 / 8 | 25 / 27 |
| classifier (labels) | 0.87 | 3 / 8 | 26 / 27 |
| PCA, own, one specimen (vs B) | 0.46 (p 0.005) | 2 / 8 | 18 / 27 |
| scArches error, own (vs B) | 0.54 (p 0.0008) | 4 / 8 | 25 / 27 |

Route call (whole specimen, held-out sets): 3 / 8 correct with < 5 % new cells vs 26 / 27 with ≥ 5 %.
The 10 markers give 3 / 8 vs 27 / 27; the own-healthy delta gives 5 / 8 vs 25 / 27.

- **Yes, the specimen call fails when few new cells are present.** With other people's reference the
  specimen score tracks the new-cell share (ρ 0.84). Below 5 % new cells, 7 of 8 polyps are missed.
  Missed polyps include HTA11_7469 (0.1 % ASC), 7862 (0.5 %), 83 (0.1 % SSC) and 5216 (0 % SSC).
  The only one called, HTA11_7663 (0.2 % SSC, `frac05` 0.27), belongs to a person whose healthy
  specimen HTA11_7663_2000002011 is itself a false call (0.19). That call is probably a person
  effect, not the polyp.
- The route call fails on the same polyps: at < 5 % new cells it is at chance level (3 / 8).
- The own reference depends less on the new-cell share (ρ 0.46–0.54) but does not rescue these
  polyps; it is also noisier on polyps with many new cells (18 / 27).

### Conclusions

- **Partly holds.** A single biopsy, scored against other people's healthy cells, is called polyp vs
  healthy at specimen AUROC 0.88. That is 26 / 35 polyps at 46 / 49 healthy specimens kept, with
  every threshold fixed without the person.
- The route of a called polyp is read from the same biopsy in 29 / 35 with held-out gene sets.
- Both steps work only when the polyp carries new cells: 25 / 27 detected and 26 / 27 routed at
  ≥ 5 % new cells, vs 1 / 8 and 3 / 8 below that.
- **Negative: the person's own healthy reference does not improve the specimen call once the
  comparison is fair.** Against a second healthy specimen it falls to 0.77. The cell-level 0.95 / 0.90
  (D1) does not carry over to an honest specimen-level claim. The scArches own-reference 0.95 is an
  upper bound, because the second specimen was partly in its reference.
- **Negative: 10 textbook markers route as well as the data-derived gene sets** (30 vs 29 / 35).

## 2026-12-08 — Held-out cohort test on NEWCo (third Vanderbilt cohort)

Week 2026-12-11 (2026-12-04 18:00 to 2026-12-11 18:00, Asia/Dubai). Tests and pass criteria were
written in `12_11_record.md` before any NEWCo result was seen. Nothing fitted on DIS/VAL was refitted.

**Data.** `VUMC_HTAN_NEWCo_EPI_V2.h5ad` (Synapse syn51069188): 70,296 epithelial cells in normal /
conventional / serrated specimens, 44 people, none in DIS or VAL. Paired people: 7 conventional (all
TA) and 7 serrated (4 HP, 3 SSL, 1 TS); 2 people are in both. Cells are shallower: median 2.5–3.6k
UMI and 1.1–1.5k genes per cell, against 5.3–9.6k UMI in DIS/VAL. Gene names are an older
annotation: 21,327 / 35,465 map to DIS/VAL ids, and 309 / 358, 180 / 211 and 143 / 155 of the frozen
set genes are present. Source: `derived/newco/newco_qc.tsv`, `newco_genes.tsv`; job 465741.

**Verdict, 3 of 7 pre-registered tests pass** (T1, T2a, T3; T2b, T4a, T4b, T4c fail; T4d has no
criterion). Earlier text said 4 of 7, a miscount; see the correction in `12_11_record.md`.
Source: `derived/newco/validate/verdict.tsv` (analysis run; jobs 465742 DE, 465745 cells, 465744 matching).
Figure: `figures/fig45_newco_validation.png` (`scripts/make_newco_figure.py D figures`).
Slide version `figures/fig45_talk.png` (final-talk slide `newpeople`, deck AvpT9jKMz8eTbYskeg3oqu).
In fig45 C each row is coloured by its own pass mark: ASC 0.75 and conventional-vs-own-healthy 0.85 clear
their marks, but their tests (T4a, T4b) fail on the paired row (SSC not above ASC; serrated 0.748 < 0.75).

| Test | DIS/VAL | NEWCo | Passed |
|---|---|---|---|
| T1 gene map: frozen-set genes changing in the same direction (shared conv / serr; conv-only; serr-only) | — | 95 % / 98 %; 100 %; 98 % (chance 69–71 %) | yes |
| T1 route-only genes: conv − serr difference keeps its sign | — | 99 % conv-only, 96 % serr-only | yes |
| T2a biopsy call, frozen DIS/VAL healthy reference (PCA-kNN) | 0.88 | AUROC 0.83 [0.70, 0.93]; polyps 39 / 57; healthy kept 18 / 21 | yes |
| T2b biopsy call, recipe re-run inside NEWCo | 0.88 | AUROC 0.79 [0.64, 0.91]; polyps 18 / 57; healthy kept 19 / 21 | no |
| T3 route of a biopsy, frozen gene sets | 31 / 35 | 48 / 57 (84 %), AUROC 0.90; ≥ 5 % new cells 41 / 42 | yes |
| T4a new cells vs other polyp cells (PCA-kNN) | ASC 0.75, SSC 0.84 | ASC 0.75, SSC 0.72 | no (SSC not above ASC) |
| T4b polyp vs own healthy cells (`pca_own_healthy`) | 0.85 / 0.84 | 0.85 / 0.748; two-healthy-specimen control 0.60 | no (serrated 0.002 short) |
| T4c same-person matching, top healthy target | ASC → STM 11 / 14; SSC → ABS 9 / 10 | ASC → STM 0 / 6 (ABS 4, GOB 1, ASC 1); SSC → ABS 5 / 5 | no (ASC part) |
| T4d DIS/VAL-trained classifier on NEWCo cells (no criterion) | 0.94 / 0.92 lopo | 0.91 / 0.86 | — |

**T1 gene map** (`t1_gene_map.tsv`, `t1_textbook.tsv`, `route_compare_NEWCo_all.tsv`).
- NEWCo alone (7 + 7 people) gives 691 conventional and 329 serrated hits.
- Correlation of log2 fold change with the pooled fit over set genes is r = 0.89–0.94 (all genes
  0.66–0.77).
- Textbook genes hold:
  - AXIN2 stays conventional-only.
  - TFF1, CTSE, ANXA10, TFF2 and MUC17 stay serrated-only.
  - REG4 stays shared.
  - LGR5 (+2.34), ASCL2 (+2.60) and OLFM4 (+2.86) rise in conventional polyps; with 7 people, LGR5's
    route difference is not significant.
  - MUC5AC moves from shared to serrated-only.

**T2 biopsy call** (`t2_specimen_eval.tsv`, `t2_units.tsv`). There are 57 polyp specimens (43
people, paired or not) and 21 healthy specimens with ≥ 50 cells.
- Frozen DIS/VAL reference:
  - The two fold models give 0.86 and 0.80 on NEWCo.
  - On the held-out DIS/VAL fold they give 0.90 and 0.88, which agrees with H1.
  - Called with ≥ 5 % new cells: 81 %; with < 5 %: 33 % (15 polyps).
- The frozen classifier trained on DIS/VAL labels reaches AUROC 0.88.
- The same PCA-kNN recipe re-fitted inside NEWCo (leave one person out) ranks slightly worse (0.79).
  Its threshold, set on only 21 healthy specimens, calls 18 / 57 polyps.

**T3 route** (`t3_route_accuracy.tsv`, `t3_route_specimens.tsv`).
- Conventional 31 / 34 correct, serrated 17 / 23.
- Polyps with < 5 % new cells are routed at chance (7 / 15).
- The same accuracy (48 / 57) holds with DIS/VAL healthy specimens as the z reference, and 46 / 55
  without the one TS.
- Marker baseline: 46 / 57.

**T4 cell level** (`t4_cell_level.tsv`, `specimen_control.tsv`, `t4c_top_targets.tsv`, `cm_*.tsv`).
- Matching, other results:
  - New-cell states are less matched than the person's other polyp states: 10 / 11 donor-routes.
  - The own normal is the cheapest match in 4 / 14.
- Among the 6 conventional people, 3 have ≤ 16 healthy STM cells (1, 2 and 16), so a stem-cell target
  is barely available there.

## 2026-12-08 — G1a: driver genotypes from the exome VCFs

Data: 208 of the 209 downloadable HTA11 exome VCFs (Synapse Level 3; owner's decision, see
`12_11_record.md`; one file, `WD33469_3`, failed on a DNS error and belongs to a person with no route).
124 people. Annotation on the cluster (`scripts/vcf_drivers.py`, job 466410): MAP / SG / WD batches are
hg19 and were lifted to hg38 (UCSC chain); MPP / S batches are already hg38. Plan written before the
results: `12_11_record.md`, "G1a". Outputs: `derived/extra_g1a/` (`g1a_calls.tsv`, `g1a_sanity.tsv`,
`g1a_specimens.tsv`, `g1a_histology.tsv`, `g1a_route.tsv`, `g1a_genemap.tsv`, `g1a_tests.tsv`,
`analyse_stdout.txt`). Figure: `figures/fig46_vcf_drivers.png` (`scripts/make_g1a_figure.py D/extra_g1a figures`);
slide version `fig46_talk.png` (final-talk slide `mutations`).

**Sanity** (`g1a_sanity.tsv`): REF allele of 34,698 / 34,699 checked variants matches GRCh38 after
liftover (all driver-gene variants plus a 5 % sample); 99.99 % lifted. Hotspots at the expected codons:
BRAF V600E 27 calls; KRAS G12D 11, G13D 7, A146T 8, G12V 6, G12S 4, G12A 3, G12C 1; CTNNB1 T41A 6, S45F 3,
S45P 1, T41I 1. A first run without per-file build detection matched only 22 % of REF alleles in the
hg38 batches; it was discarded and is not reported.

**1. Histology** (one row per VCF; `g1a_histology.tsv`, `g1a_tests.tsv`)

| Histology | VCFs | Wnt break (APC trunc. or CTNNB1 hotspot) | BRAF V600E | RNF43 trunc. | KRAS hotspot |
|---|---|---|---|---|---|
| Tubular adenoma | 55 | 47 (APC 40, CTNNB1 10) | 0 | 1 | 6 |
| Tubulovillous adenoma | 7 | 6 | 0 | 0 | 5 |
| Serrated lesion (8213) | 22 | 2 | 17 | 1 | 2 |

Conventional histology vs serrated: Wnt break 53 / 62 vs 2 / 22 (one-sided Fisher p = 1.6e-10);
BRAF V600E 17 / 22 vs 0 / 62 (p = 1.0e-13). Both pre-set expectations met (≥ 60 %, ≥ 50 %). The two
serrated lesions with APC + BRAF V600E: HTA11_12542, HTA11_13678.

**2. Single-cell route, per person** (`g1a_route.tsv`): conventional 21 / 21 Wnt break (APC 18, CTNNB1 5),
0 / 21 BRAF V600E or RNF43; serrated 8 / 13 BRAF V600E, 0 / 13 Wnt break (p = 1.1e-9 and 7.1e-5). Replicated
as pre-set. The 5 serrated people with neither: HTA11_5216, 6134, 6310, 7663, 8920 (KRAS hotspot in none).

**3. Genotype on the gene map** (`g1a_genemap.tsv`; H1 route score `R_whole_lopo`, 28 same-specimen links
+ 1 same-person link): Wnt-break conventional polyps R > 0 in 13 / 15 (**12 / 14 per specimen**: HTA11_7696 has two VCFs of one specimen; correction 2026-12-10 in `12_11_record.md`); the two below zero (HTA11_5212,
−0.87; HTA11_7469, −0.003) have 0.9 % and 0.07 % new cells. BRAF V600E serrated polyps R < 0 in 8 / 8.
Serrated polyps with neither mutation: R < 0 in 3 / 5; the two above zero (HTA11_5216, 7663) have
0 % and 0.2 % new cells. One conventional scRNA specimen (HTA11_6801_2000001021) is linked to a BRAF V600E
VCF from another polyp of the same person; its R is −0.67.

## 2026-12-08 — Predict on NEWCo: the own-offset guess in new people (negative)

Script `scripts/newco_predict.py D D/newco/predict` (login node, 1 s). Output
`/nfs-stor/yuqi.lei/HTA11/derived/newco/predict/newco_predict_{ladder,summary}.tsv`.
Frozen from DIS + VAL: genes (2,000 per route, symbols shared by all three cohorts, 19,965 shared)
and the offset weight lambda (conventional 0.588, serrated 0.391). NEWCo units: 7 conventional,
7 serrated (13 people with ≥ 100 healthy cells). Distances are Euclidean over the 2,000 genes.

| design | route | n | own guess beats plain average | swapped lining beats average (median) | own beats swapped |
|---|---|---|---|---|---|
| primary (average = other NEWCo polyps) | conventional | 7 | 1 | 0 | 5 |
| primary | serrated | 7 | 4 | 0 | 6 |
| primary | all | 14 | **5 / 14** | 0 / 14 | 11 / 14 |
| frozen (average = DIS + VAL polyps) | all | 14 | 10 / 14 | 13 / 14 | 9 / 14 |

Median log2(own / average): primary +0.061 (worse than the average), frozen −0.197.
DIS + VAL reference (fig27c, `predict/direct_ladder.tsv`): own beats average in 24 / 33, swapped in 5 / 33.

Reading: the main claim (own lining beats the plain average) does **not** hold in new people: 5 / 14.
Own still beats another person's lining in 11 / 14. The frozen design is not evidence for the own
offset: any person's lining moves the DIS + VAL average toward NEWCo (13 / 14 for swaps), i.e. it
corrects the cohort batch, not the person. Caveat: the NEWCo average comes from only 6 other people
per route (DIS/VAL used 8–17).

## 2026-12-10 — Direction field: which way does a healthy cell move? (job 472650, fig47)

`sbatch scripts/cell_direction.sh [--test]` → `/nfs-stor/yuqi.lei/HTA11/derived/direction/`
(`direction_pairs.tsv`, `direction_by_state.tsv`, `direction_summary.tsv`, `direction_arrows.npz`);
figure `scripts/make_direction_figure.py D/direction figures` → `figures/fig47_direction.png`.
Design in `12_11_record.md` (2026-12-10). Space: 50 PCs, DIS + VAL pooled on 30,029 shared genes, one
PCA for all 117,297 cells. Actual direction of a healthy cell: same-person entropic OT (healthy → own
polyp, every polyp cell reached), target = weighted mean of its matched polyp cells, direction =
target − cell as a unit vector. Field: MLP v(x) trained on 1 − cosine, leave one person out.
35 person × polyp tests (TA 17, TVA 3, HP 9, SSL 6; 32 people; ≤ 1,500 cells per side).

**1. Cosine between predicted and actual direction** (mean over a held-out person's healthy cells; median over 35):

| direction used | cosine | field (route) is higher in |
|---|---|---|
| same arrow for every cell (training mean displacement, by route) | 0.40 | 35 / 35 |
| mean direction of the 50 nearest training healthy cells (by route) | 0.60 | 28 / 35 |
| point at the centre of other people's polyps of that route | **0.68** | 23 / 35 |
| learned field, no polyp information | 0.64 | 25 / 35 |
| **learned field, route given** | **0.67** | – |
| learned field, wrong route given | 0.54 | 30 / 35 |
| learned field, 4 polyp types given | 0.63 | – |
| ceiling: the person's polyp cells split in two, matched separately | 0.95 | – |

- The field predicts a new person's directions well above the constant arrow and the right route's
  field beats the wrong route's (0.67 vs 0.54, 30 / 35).
- **It does not beat "point at the average polyp of that route"** (0.68 vs 0.67; mean difference
  +0.013, sd 0.07). What the network learned is close to that rule. By healthy cell state the field is
  higher for GOB (0.66 vs 0.58), TAC (0.68 vs 0.57), STM (0.68 vs 0.64); lower for ABS (0.66 vs 0.71),
  which is most cells.
- Gap to the ceiling (0.67 → 0.95) is the part that is specific to the person's own polyp.
- The 4-type field is worse than the 2-route field: 3 TVA and 6 SSL people are too few.

**2. Naming the polyp from its direction** (actual directions compared with each route's / type's field):

| rule | route right (of 35) | 4-type right (of 35) |
|---|---|---|
| learned field | **30** | 17 |
| point-at-centre directions | 29 | 19 |
| mean displacement per route / type | 29 | 23 |
| polyp cells alone, nearest training centre (no healthy cells) | 27 | 19 |
| always the most common type (TA) | – | 17 |

- Route: 30 / 35, level with the simpler rules. Misses: HTA11_5212 (TA), 78 (TA), 6801 (TA; the person
  with a BRAF V600E polyp), 5216 (HP), 83 (HP). 5212, 5216 and 83 are polyps with almost no new cells.
- Four types: 17 / 35, no better than always saying TA. TA vs TVA and HP vs SSL are not separated
  (HP 4 / 9, SSL 2 / 6, TVA 1 / 3).

**3. Forecast from healthy cells alone** (route-blind field compared with the two route fields): 15 / 35,
chance. Same answer as E1: the healthy lining does not say which route.

Caveats: the "actual direction" is the direction of a matching between two snapshots, not a watched
cell. The PCA was fitted once on all cells (unsupervised), not refitted per fold.

## 2026-12-10 — Direction field, round 2: better methods, an information ladder, new people (job 472687, fig48)

`sbatch scripts/cell_direction2.sh [--test]` → `/nfs-stor/yuqi.lei/HTA11/derived/direction/dir2_{pairs,by_state,summary}.tsv`;
figure `scripts/make_direction2_figure.py D/direction figures` → `figures/fig48_direction_ladder.png`.
Same actual directions as round 1. Genes shared by DIS, VAL and NEWCo; HVGs and PCA from DIS + VAL
only, NEWCo projected. 35 leave-one-person-out tests (DIS + VAL) and 13 NEWCo tests (12 new people;
fields trained on all DIS + VAL people and frozen). Numbers differ slightly from round 1 because the
gene set changed (centre rule 0.66 here, 0.68 there).

**1. Method changes: none raises the cosine** (median over polyps)

| direction used | DIS + VAL, raw | DIS + VAL, centred | NEWCo, raw | NEWCo, centred |
|---|---|---|---|---|
| point at the average polyp of the route | 0.66 | 0.63 | **0.69** | 0.59 |
| learned field (round 1 design, early stop) | 0.66 | 0.69 | 0.68 | 0.68 |
| residual field (centre rule + learned correction) | 0.66 | 0.68 | 0.69 | 0.66 |
| residual field + polyp size as input | 0.68 | 0.65 | – | – |

- "Centred" = each person's cells minus the mean of their own healthy cells. Inside that space the
  field beats the centre rule (26 / 35, Wilcoxon p 0.0004; NEWCo 11 / 13, p 0.006), but only because
  centring makes the centre rule worse. Against the raw centre rule the centred field wins 18 / 35
  and 7 / 13: no net gain.
- In the raw space the correction is not learnable: residual vs centre rule 9 / 35 (p 0.21); on
  NEWCo early stopping kept the uncorrected centre rule (0 / 13 differ).
- Polyp size as an input does not help (better than without it in 16 / 35 raw, 12 / 35 centred).
- All versions sit at 0.66–0.69. This looks like the limit of what other people's data can say.

**2. Replication in new people (positive).** Frozen on NEWCo the directions are predicted as well as
in the training cohorts: 0.69 (ceiling 0.95), right route above wrong route (0.69 vs 0.59), route
named from directions **11 / 13**. Misses: HTA11_10466 HP, HTA11_3997 TA.

**3. Information ladder: what would have to be known to point better?** (raw space; fig48)

| known about the person's polyp | DIS + VAL | NEWCo |
|---|---|---|
| its route only (average polyp of that route) | 0.66 | 0.69 |
| + its real cell-state mix (training state centres, weighted) | 0.68 (higher in 30 / 35) | 0.73 (10 / 13) |
| + its real centre | **0.85** (35 / 35) | **0.81** (13 / 13) |
| ceiling (split-half matching) | 0.95 | 0.95 |

- Most of the gap is **where this person's polyp sits**, not its mix of cell states: the mix adds
  0.03, the polyp's own centre adds 0.14–0.18. The last 0.10 is which healthy cell goes to which
  part of the polyp.
- So the missing information is person-specific polyp identity, which the healthy lining does not
  carry (Predict, E1). Once a polyp biopsy is in hand, one arrow target per person already gives 0.85.

**4. Where prediction works.** Cosine rises with the polyp's share of new cells (Spearman ρ 0.67
DIS + VAL, 0.36 NEWCo), and so does the right-minus-wrong route margin (ρ 0.59, 0.66). Route misses
are mostly polyps with few new cells (5212 1 %, 7469 0.1 %, 83 4 %, 5216 5 %; exception 4255, 43 %).
Cells that move far and cells that move little are predicted equally (0.67 vs 0.68). By healthy cell
state, the centred field gains most on GOB (0.51 → 0.66), TAC (0.56 → 0.68) and STM (0.61 → 0.71).

Caveats: one seed; early stopping uses every 5th training person; the centre and mix rungs use the
person's real polyp (oracle, not a prediction).

## 2026-12-10 — Direction field on tissue: can it say which spots will become polyp? (job 473936, fig49; negative)

`sbatch scripts/direction_spatial.sh [--test]` → `/nfs-stor/yuqi.lei/HTA11/derived/direction_spatial/dirsp_{spots.tsv.gz,metrics.tsv}`;
figure `scripts/make_direction_spatial_figure.py D/direction_spatial figures` → `figures/fig49_direction_spatial.png`.
Design in `12_11_record.md`. Field trained on the 30 person × polyp pairs of people without a Visium
section (18 conventional, 12 serrated). Four sections with pathologist-marked normal mucosa. Score per
spot: displacement from its matched healthy baseline (mean of its 15 nearest normal spots of the
section) projected on the field's predicted direction at that baseline, hex-smoothed.

| section (route) | finds the existing polyp, AUROC adenoma vs normal | wrong-route field | any-direction distance | normal spots: Spearman with distance to polyp (right / wrong route) |
|---|---|---|---|---|
| 8270_1 (conventional) | 0.69 | 0.57 | 0.43 | −0.01 / −0.07 (separate tissue pieces) |
| 8270_2 (conventional) | 0.57 | 0.53 | 0.59 | −0.25 (p 0.005) / −0.09 |
| 8270_3 (serrated) | 0.37 | 0.35 | 0.47 | −0.02 / −0.11 (separate tissue pieces) |
| 8270_5 (serrated) | 0.93 | 0.23 | 0.98 | −0.22 (p 0.009) / +0.11 |

- **The score does not reliably find even the polyp that is already there** (0.37–0.93; the Map signals
  gave 0.67–0.95 on the same sections). A score that cannot find today's polyp cannot be trusted to
  name tomorrow's.
- **No convincing sign that lining next to a polyp is already moving.** The two sections where
  lining touches the polyp both give a weak negative rank correlation with distance (−0.25, −0.22;
  wrong route ≈ 0; unchanged when spots within 2–3 spacings are dropped). But the distance profiles
  (fig49, right) are not gradients: 8270_2 is U-shaped and the wrong-route field follows the same
  curve; 8270_5 is flat, with normal spots at −0.02 to −0.07 against a polyp median of +0.14. In
  8270_5 no normal spot scores above the median polyp spot. Spots are spatially autocorrelated, so
  the p-values are too small. Same answer as M2 and E2 (no field effect).
- "Will become a polyp" cannot be tested at all: no tissue is followed in time. Distance to the
  existing polyp is only a stand-in.
- Depth: the direction score is weakly depth-related (|ρ| ≤ 0.36); the any-direction distance is
  depth-driven in two sections (ρ 0.72–0.78).
