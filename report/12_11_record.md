# HTA11 — Weekly Record, week ending Friday 2026-12-11

Reporting interval: [2026-12-04T18:00:00+04:00, 2026-12-11T18:00:00+04:00) — Asia/Dubai.

Plans, discussion, decisions, reasoning, and corrections (Chinese or English).

## 2026-12-04 21:40 — Second follow-up round H1–H3 (owner: "we can do that, then push")

Owner asked what else can be done without a Synapse login and approved running it, then pushing.
These are the three items left open in PLAN.md after G1–G3 (see [12_04_record.md](12_04_record.md) and [12_04_report.md](12_04_report.md) for the sprint and G1–G3). Same pattern: one Opus subagent each,
part files in `report/followup_parts/`, coordinator merges, then commit and push.

| ID | Question | Data | Figure |
|---|---|---|---|
| H1 | Per specimen, not per cell: is this biopsy a polyp, and which route? What survives when the specimen effect is the baseline? | `derived/detect/`, pseudobulk, pooled gene sets | fig42 |
| H2 | Do the gene sets and new-cell shares scale with histology (size, dysplasia grade, tubular vs tubulovillous, HP vs SSL)? | clinical metadata in the h5ad obs / HTAN manifest, pseudobulk | fig43 |
| H3 | Is the serrated cytotoxic signal (F3 "partly") real once restricted to T/NK cells and checked against ambient RNA, and which ligand–receptor pairs link new cells to T cells? | non-epithelial object, `derived/extra_f3/` | fig44 |

Any result is acceptable. No new packages. Synapse stays untouched (owner's login decision).

Relocation: this entry was first appended to `12_04_record.md` by mistake (the week had rolled over
at 18:00) and moved here at once; a note is left there.

## 2026-12-04 21:50 — Final report, first draft (owner asked for 8 pages)

- `presentation/final_paper/draft_v1.md` → `final_report_draft_v1.pdf` via `scripts/report_to_pdf.py`:
  8 A4 pages (text and 7 figures on pp. 1–7, references to p. 8), body ≈ 3,400 words.
- Story: the paired reading (each polyp against the same person's lining) gives (1) a stable gene
  map and its regulators, (2) label-free detection level with a classifier, (3) a personal
  baseline and sharper tissue maps, (4) the same map in carcinoma. Figures: report_fig1, fig30,
  fig41, fig23, fig27, report_panel_visium, fig36.
- Written as an outward report (strongest results lead; numbers unchanged from
  `report/12_04_report.md`). Left out of the draft, and recorded in the weekly report as before:
  E1, E2, the field-effect check, F3, the carcinoma-only gene list, flow vs population counts
  (stated as "did not improve on the two-part predictor"). The specimen floor (0.55–0.67) and the
  post-hoc status of the 40 % share are stated in the text.
- H1–H3 are not in the draft (still running).
- References 17–20 are new and were checked against Crossref on 2026-12-04.
- The 2026-09 roadmap assignment forbade generated submission prose (KNOWLEDGE.md); whether that
  rule covers the final report is the owner's to check. The draft is a starting point to rewrite.

## 2026-12-04 22:00 — Supplement for the final report draft

- Owner asked whether the remaining important figures are in a supplement; there was none.
  Added `presentation/final_paper/supplement_v1.md` → `final_report_supplement_v1.pdf` (8 pages,
  12 figures S1–S12: report_fig2, fig31, fig38, fig32, fig24, fig25, fig26, fig28, fig29, fig35,
  fig39, fig40), each cited from the main text; the main draft still renders to 8 pages.
- fig28 is too tall for the renderer, so the supplement uses a white-padded copy
  (`presentation/final_paper/figS8_map_borders_padded.png`).
- Not in the supplement: fig33 (E1), fig34 (E2), fig37 (F3) — negative or partial results that the
  main text does not cite; H1–H3 figures (still running). Owner can ask to add them.

## 2026-12-04 — Extra H3: decisions, problems (written by the H3 agent)

Question: is the F3 "partly" (serrated polyps more cytotoxic than the person's own lining, in
direction only) real once restricted to T/NK cells and checked against ambient RNA? Which
ligand–receptor pairs could link the new cells (ASC, SSC) to T/NK cells? Any confirmation is a
within-person confirmation of Chen et al. 2021, not a new finding. No owner input during the run.

### Decisions fixed before any route comparison was read

- **Data.** Non-epithelial object `vanderbilt_dis_val_non_epithelial.h5ad` (the brief's
  `VUMC_val_dis_Non_Epithelial.h5ad` is this file under its local name), `raw/X` integer counts via
  h5py. Epithelial objects read per cell in 5,000-row chunks of `raw/X`, inside Slurm only, for a
  fixed list of 72 genes (cytotoxic, T-cell anchor, non-T immune anchor, ligands); cached in
  `derived/extra_h3/h3_epi_cells.npz` + `.tsv.gz`.
- **T/NK = `Cell_Type` "T".** The object has 7 coarse labels; NK cells sit inside "T".
- **Minimum-cell rule: ≥ 10 T/NK cells per specimen pseudobulk** (same as F3's compartment rule);
  sensitivity 5 and 20. Chosen from the pairing counts only (5 → 9 / 9 paired people, 10 → 8 / 6,
  20 → 3 / 3). This differs from F3, which pooled cells per person × class and needed ≥ 20
  non-epithelial cells per unit (6 / 6). Per-specimen pseudobulk is what the brief asked for; a
  person's value is the mean over their qualifying specimens of that class.
- **Subtype calls (marker-based, T-labelled cells), fixed from overall detection rates only**
  (TRAC 78 %, CD8A 33 %, CD4 12 %, FOXP3 1.5 %, KLRF1 0.5 %, CD69 5.8 %; GZMK and CCR6 absent;
  CD27 present but 0 UMIs in every T cell):
  - NK-like = no UMI of TRAC/TRBC1/TRBC2/CD3D/CD3E/CD3G/TRDC/TRGC1/TRGC2 and ≥ 2 UMIs over
    KLRD1 NKG7 GNLY NCAM1 KLRF1 FCGR3A.
  - FOXP3+ ("Treg") = FOXP3 ≥ 1. CD8 = CD8A+CD8B ≥ 1, not NK-like, not FOXP3+.
    CD4 = CD4+CD40LG ≥ 1, no CD8 UMI, not NK-like, not FOXP3+. γδ = TRDC ≥ 1 (overlapping).
  - Cytotoxic cell = F3 call (≥ 2 UMIs over GZMA GZMB GZMH PRF1 NKG7 GNLY).
  - These are dropout-limited calls at ~1,800 UMIs per T cell; "unassigned" is large. Shares are
    read only as paired differences.
- **Programmes inside T/NK** (mean log2(CPM+1) of the specimen T/NK pseudobulk): cytotoxic (GZMA
  GZMB GZMH PRF1 NKG7 GNLY IFNG CST7 CTSW; GZMK absent), exhaustion (as F3), tissue residency
  (ITGAE CD69 ITGA1 CXCR6 ZNF683), circulating (CCR7 SELL KLF2 S1PR1 TCF7). CD8 markers left out
  of the cytotoxic list on purpose, so the score is state, not CD8 share. A second cytotoxic score
  inside CD8-called cells only (≥ 10 CD8 cells per specimen) separates "more CD8 cells" from
  "more cytotoxic CD8 cells".
- **Ambient expectation** (no empty droplets, so no SoupX): for each epithelial specimen,
  expected cytotoxic UMIs = (anchor UMIs found in its epithelial cells) × (cytotoxic : anchor
  ratio in that specimen's non-epithelial cells). Two anchors:
  - T anchor: TRAC TRBC1 TRBC2 CD3D CD3E CD3G CD2 CD7; ratio from the specimen's T/NK pseudobulk
    (≥ 10 T/NK cells; "own"), else the class-pooled ratio ("fallback"). Tests whether the
    cytotoxic reads come with T-cell reads in the proportion real T/NK cells carry.
  - Soup anchor: non-T immune genes (IGKC IGHA1 IGHA2 IGLC2 JCHAIN MZB1 MS4A1 CD79A TYROBP
    FCER1G C1QA C1QB AIF1 TPSAB1 CPA3); ratio from the specimen's whole non-epithelial
    pseudobulk (≥ 20 cells; else class-pooled). This is the SoupX-style "whole-specimen soup".
  - Residual = log2((observed + 1) / (expected + 1)) per specimen; the paired question is whether
    the serrated rise survives in the residual.
- **Doublet / concentration checks** per specimen with Poisson rates from the specimen itself:
  observed vs expected cells with ≥ 2 cytotoxic UMIs; observed vs expected barcodes with both a
  cytotoxic and a T-anchor UMI ("T-like"); share of cytotoxic UMIs in T-like barcodes and in the
  top 1 % of barcodes; cytotoxic rate after removing every barcode with any T-anchor UMI.
- **New vs other epithelial cells of the same polyp** (ASC in conventional, SSC in serrated,
  ≥ 20 each): log2 CPM difference and per-cell mean-count difference (ambient is closer to a
  constant count per droplet than to a constant per-10k rate), two-sided label permutation within
  specimen (1,000).
- **Ligand–receptor.** Hand-curated list of 24 pairs hard-coded in the script, labelled as not a
  database. Ligand: new-cell pseudobulk per polyp specimen (≥ 20 new cells) vs the person's healthy
  epithelium (all cells, ≥ 30 per specimen, Core units), paired within route. Receptor: T/NK
  pseudobulk, ≥ 10 cells, polyp vs normal, paired. "Moves": ligand BH padj < 0.05 (over pairs ×
  routes); receptor nominal p < 0.05 (n 6–8, minimum signed-rank p 0.031 / 0.008). Nulls:
  ligand specificity = new vs other epithelial cells of the same polyp (label permutation);
  receptor specificity = T/NK vs other non-epithelial cells of the same specimen (permutation).
  Results are hypotheses only.
- **Visium**: HTA11 polyp captures (`*HTA11*`) that hold `normal_mucosa` spots (4 sections);
  adenoma vs normal_mucosa spots; summed UMIs per 10k for cytotoxic (F3 six genes and all
  cytotoxic), T-cell (TRAC TRBC1 TRBC2 CD3D CD3E CD3G CD2), CD8, PTPRC; spot-label permutation
  (anti-conservative: ignores spatial autocorrelation); cytotoxic per T-cell UMI.
- **Tests**: Wilcoxon signed-rank within route on per-person deltas, Mann–Whitney on the route
  deltas, BH within each table. Person = unit.

### Changes made after seeing the test run (not after seeing route results)

- None to the analysis. The figure layout was changed after looking at the full-run PNG
  (overlaps), and the `CD8_prog_cytotoxic` measure was dropped from the figure because it has
  only 1 + 1 paired people (kept in the tables).

### Jobs (partition cscc-cpu-p, logs `/nfs-stor/yuqi.lei/HTA11/logs/extra_h3_<job>.out`)

| Job | Mode | Outcome |
|---|---|---|
| 457199 | `--test` | failed in part 1: `meta.loc[spec]` lost the index name, so `reset_index` gave no `specimen` column; fixed by inserting the specimen column explicitly |
| 457203 | `--test` | ran end to end (first 6,000 epithelial cells per object, Visium 8270_2 only, 200 permutations) |
| **457204** | full | **run of record**, about 1 min; `.err` empty |

`sacct` unavailable; state followed with `squeue` and the logs. Queue empty of H3 jobs at the end.

### Problems and caveats

- **Primary-rule n differs from F3.** F3 used ≥ 20 non-epithelial cells per person × class (6 / 6
  people). H3 uses ≥ 10 T/NK cells per specimen (8 / 6). The CD8-internal cytotoxic score needs
  ≥ 10 CD8 cells on both sides and reaches only 1 + 1 people: unpaired only.
- **Sparse marker calls.** CD69 is detected in 5.8 % of T/NK cells, FOXP3 1.5 %, KLRF1 0.5 %,
  PDCD1 2.3 %, IFNG 0.7 %. NK-like and FOXP3+ shares are near zero and their paired differences
  mean little. Per-gene log2 CPM deltas from 10–20 cells swing by ±3–4 (e.g. KLF2, LAYN).
- **Epithelial cytotoxic reads are tens of UMIs per specimen** (median 10–25). The "top 1 %
  share" measure is 1 by construction in most specimens and is reported as uninformative.
  Poisson observed/expected ratios are the usable concentration readout.
- **The T-anchored expectation uses the class-pooled ratio** for specimens without ≥ 10 own
  T/NK cells. Class ratios differ (healthy 0.48, conventional 0.35, serrated 0.59), so the
  fallback builds a class difference into the expectation; the "own ratio only" residual
  (8 / 6 people) gives the same answer (serrated 3/6, p 0.84).
- **Soup anchor is weaker** than the T anchor (ρ 0.67 vs 0.80); plasma Ig RNA dominates it and
  the non-epithelial remainder's plasma : T ratio is set by the authors' QC.
- **Ligand comparator is the whole healthy epithelium**, so part of each new-cell difference is
  state composition (e.g. ABS-rich healthy lining). The within-polyp new vs other permutation is
  the partial control. Serrated ligand n is 10 (≥ 20 SSC per specimen), not 15.
- **Visium permutation p ignores spatial autocorrelation** and is optimistic; counts are tens of
  UMIs.
- `scripts/extra_immune.py` and `make_extra_h3_figure.py` changed on disk after they were written
  (line count grew; most likely an editor format hook). The jobs ran the on-disk version.

### Verdict reasoning

"Partly": serrated specimens carry more T-cell material and lean CD8 / exhaustion-up inside
T/NK cells, but the epithelial cytotoxic signal is explained by T-cell reads (no residual), and
the cytotoxic programme / cytotoxic share inside T/NK cells does not change significantly. So
F3's "cytotoxic" reading narrows to "more T cells, possibly more exhausted CD8", n 6–9 people,
nothing corrected-significant at the primary rule.

### Durable gotchas for KNOWLEDGE.md

- Non-epithelial object: **CCR6 and GZMK are absent; CD27 is present but has 0 UMIs in all
  4,410 T cells**; CD69 is detected in only 5.8 % of T cells (dissociation / 3' capture).
  There is no NK or CD8 label; marker calls at ~1,800 UMIs per T cell leave ~45 % unassigned.
- **Cytotoxic (or any immune) transcripts in the epithelial objects travel with T-cell reads**
  (TRAC/TRBC/CD3) in roughly the T/NK cells' own ratio (ρ 0.80 over 66 specimens). Any immune
  gene "up in polyp epithelium" (e.g. Core's serrated-specific GZMA, GNLY) should be read as
  T-cell RNA load, not epithelial expression, unless it survives a T-read residual.
- Per-cell counts of 72 immune / ligand genes for all 122,811 epithelial cells are cached at
  `/nfs-stor/yuqi.lei/HTA11/derived/extra_h3/h3_epi_cells.npz` (+ `.tsv.gz` obs with specimen,
  Cell_Type, object, total UMIs); gene order = `EPI_GENES` in `scripts/extra_immune.py`.
- Per-specimen T/NK pseudobulk at ≥ 10 cells pairs 8 conventional / 6 serrated people (≥ 5:
  9 / 9; ≥ 20: 3 / 3).

## 2026-12-04 — Extra H2 record: dose-response against polyp histology and size

Results in [12_11_report.md](12_11_report.md). Code `scripts/extra_histology.py` (+ `.sh`),
`scripts/make_extra_h2_figure.py`; outputs `/nfs-stor/yuqi.lei/HTA11/derived/extra_h2/`; figure
`figures/fig43_histology.png`.

### Question

A yes/no polyp-vs-normal contrast is weaker evidence than a change that grows with how advanced
the polyp is. Test size, grade and subtype within route; site, age and sex as nuisances.

### Jobs (Slurm, `cscc-cpu-p` / `cscc-cpu-qos`; logs `/nfs-stor/yuqi.lei/HTA11/logs/extra_h2_<id>.{out,err}`)

| Job | Command | Result |
|---|---|---|
| 457181 | `sbatch scripts/extra_histology.sh portal` | dumped HTA11 biospecimen 886 / demographics 195 / diagnosis 179 records; stderr empty |
| 457182 | `sbatch scripts/extra_histology.sh deseq --test` | serrated fit on 2,000 genes, 0 hits; ran clean |
| 457188 | `sbatch scripts/extra_histology.sh deseq` | TVA vs TA 303 hits, SSL vs HP 0; stderr empty |

Also an `srun` exploration of the portal JSON (`derived/extra_h2/explore/explore_portal.{py,out}`),
used to find which fields exist. `meta`, `summaries` and `tests` ran on the login node (tests about
75 s, single core, mostly the bootstrap). Queue checked with `squeue`; it was empty at the end.

### Choices and reasons

- **Cohort = the specimens of the pooled paired fit** (`core/pooled/meta_POOL_{route}.tsv`), so every
  summary describes a polyp that is in the gene sets' own fit: 20 conventional polyps / 19 people, 16
  serrated / 15. HTA11_6801's TA and SSL each count in their own route; its two normals are averaged
  for both, as in the pooled fit (unit = object|person).
- **Size = portal biospecimen `BiospecimenDimension1` (cm).** No other source has size (Table 4 has no
  size column, the h5ad obs has none, the portal diagnosis field `TumorLargestDimensionDiameter` is
  empty). The field is undocumented as "lesion size", but it behaves like one: filled on every polyp,
  empty on every paired fresh normal, the same value on all aliquots of one lesion, different values on
  different lesions of one person, and TVAs larger than TAs. Kept as-is, rank-based tests only.
- **HTA11_8920 HP = 8.8 cm kept in the main test, dropped in a sensitivity.** An 8.8 cm hyperplastic
  polyp is implausible (probably a unit or typing error), but not editable on our side.
- **Grade: stopped.** `DegreeofDysplasia`, `DysplasiaFraction`, `PreinvasiveMorphology` are empty for all
  886 HTA11 biospecimens; diagnosis `TumorGrade` is "Not Reported" for all 179 participants; Table 4 and
  h5ad have no grade.
- **Subtype from h5ad `Polyp_Type`** (VAL `TV` → TVA); it agrees with Table 4 for all 36 polyps. The
  portal ICD-O-3 code is incomplete for HPs (5 Unknown, 3 "0") and one HP (HTA11_6310) carries the SSL
  code M82130; not used.
- **Age from h5ad `development_stage`** (identical to Table 4; the portal's collection day / 365.25
  agrees within 1 year). Sex from h5ad (agrees with Table 4). Site = E1's proximal / distal split.
- **Not tested although on disk:** family history (Table 4; 26 "Polyps only" vs 2 "Cancer"),
  scRNA clonal-SNV % (12 / 36 polyps), WES APC count (not histology; G1 / F1 cover genotype).
- **Leave-that-person-out gene sets.** For each polyp, the shared / conventional-only / serrated-only
  sets come from the C2 refit without that person (`core/lopo/lopo_POOL_*`, categories recomputed
  with the same `route_compare` rules). For HTA11_6801 the drop is from both routes. Only the up genes
  are scored (the request asked for up sets; serrated-only down has 7–15 genes). The 2-fold count uses
  the person's own route hits from that leave-out fit. The full-set scores rank polyps the same
  (Spearman ≥ 0.989), so leakage was never what drove them.
- **Wnt and gastric programmes are a-priori lists**, not our DE output: Wnt = the 14-gene G1 target list
  (`extra_drivers_expanded.py`); gastric = MUC5AC, TFF1, TFF2, ANXA10, AQP5, CLDN18, CTSE, MUC17 (the
  Visium marker list plus F4's CTSE / MUC17).
- **Unit of analysis = polyp; CIs bootstrap people** (a person's polyps resampled together). Sensitivity
  with one polyp per person (largest, or the person mean) gives the same answer.
- **BH families:** within route, "dose" (size + subtype, 14 tests) and "nuisance" (age, site, sex, 21
  tests) separately; `p_BH_all` over all 70 is also in the table.
- **Lesion-content check added** (not in the brief): the conventional size effect could just be "a
  bigger polyp gives a biopsy with more lesion cells". Two checks: partial Spearman given the new-cell
  share, and restricting to polyps with Δ new-cell ≥ 5 pp. Both use an outcome as the control, so
  they are descriptive.
- **PyDESeq2 interaction.** One joint fit per route, `~ unit + group` with group ∈ {normal, A, B}; the
  B-vs-A contrast equals (B − own normal) − (A − own normal) because units are fixed effects. Run for
  TVA vs TA (3 TVA people, the floor of 3) and SSL vs HP (6 / 9). Same gene filter as the core fits
  (≥ 10 counts in ≥ 3 specimens), unshrunk Wald LFC.

### Caveats

- TVA = 3 polyps from 3 people; one of them (HTA11_6818) is also a TA. TVA is also 2.5 vs 0.7 cm, so
  size and subtype are one axis here. The TVA-vs-TA gene list mostly says that TVA samples hold less
  healthy lining (GUCA2A/B, CA1/4/7, SPIB, CHGA down), in line with their 77 % ASC share.
- The size field is undocumented; sizes are coarse (0.1 cm steps, 8 / 6 distinct values), so ties are
  heavy and the serrated range is narrow (0.5–1.2 cm without the 8.8 cm value).
- 8 of 36 polyps show almost no change (they may be biopsies that missed most of the lesion); they sit
  at the small end in conventional polyps and drive part of the size correlation. The lesional-only
  scenario keeps shared up (ρ 0.61) and the 2-fold count (0.67) but loses Wnt (0.17).
- Size runs through the ASC share: a larger adenoma holds more adenoma cells. That is consistent with
  clonal expansion as polyps grow, and equally with sampling. The data cannot tell them apart.
- Serrated subtype n 9 / 7 polyps; SSL and HP sit in different sites (KNOWLEDGE), so any SSL-vs-HP
  difference would be confounded anyway; none was found.
- Multiple summaries are correlated (shared up, 2-fold count and new-cell share move together), so BH
  is conservative-to-correct, not exact.

### Durable facts for KNOWLEDGE.md

- **Polyp size exists: portal biospecimen `BiospecimenDimension1` (cm)**, filled for 35 / 36 paired
  polyps (missing HTA11_411), empty on normal specimens, shared by aliquots of one lesion. HTA11_8920's
  HP is recorded as 8.8 cm (implausible). Dump: `derived/extra_h2/portal_hta11_biospecimen.tsv`;
  per-polyp table `derived/extra_h2/h2_polyp_meta.tsv`.
- **No dysplasia grade anywhere** (portal biospecimen and diagnosis fields empty / "Not Reported" for
  every HTA11 record; not in Table 4 or the h5ad obs). HTA11 diagnosis records are all "Not Reported",
  including age (`AgeatDiagnosis` 0).
- **Age is in the h5ad (`development_stage`, "NN-year-old stage") and in Supplementary Table 4
  (`HTAN_Vanderbilt` sheet, `Age`)**; they agree exactly. Table 4 also has `SEGMENT`, `SIDE`,
  `familyhistory`, `RACE`. Read it with `scripts/inspect_paper_supplements.xlsx_sheets` (openpyxl is
  not installed).
- The portal ICD-O-3 morphology code is missing for 8 / 9 paired HPs and wrong for one (HTA11_6310 HP
  coded M82130); use h5ad `Polyp_Type` for subtype.
- Loading `processed_syn_data.json` (388 MB) needs a compute node (`srun ... --mem=16G`); the small
  HTA11 dumps in `derived/extra_h2/portal_hta11_*.tsv` avoid reloading it.
- The session scratchpad under `/scratch` is node-local: an `srun` job cannot see it. Put files for
  compute jobs under `/nfs-stor`.

## 2026-12-04 — Extra H1 record: specimen-level detection, design and caveats

Results are in [12_11_report.md](12_11_report.md). Code: `scripts/extra_specimen_call.py` (`cells` stage on
Slurm, `analyse` stage on the login node), `scripts/extra_specimen_call.sh`, and
`scripts/make_extra_h1_figure.py`. Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_h1/`. Jobs: test
457189 and full 457193 (CPU, `cscc-cpu-p`, 8 cores, 64 G, ~6 min each), both completed with no errors;
checked with `squeue` (sacct unavailable). No GPU and no model refit beyond the PCA space.

### Why the specimen, and what the question needed

D1 / D2 work per cell. Clinically one asks about the whole biopsy. Two things made the per-cell
numbers unusable as a specimen claim:
1. **Circularity of the own reference.** In the query runs the "healthy" cells scored are the other
   half of the very specimens that form the reference, so they cannot show a specimen effect.
2. **D2 already found** that the binomial specimen test calls 7 / 17 second healthy specimens.

So a specimen call needs (a) a healthy comparator outside the reference and (b) a threshold learned on
healthy specimens of other people, not a per-cell nominal level.

### Design choices

- **Fair own reference, built new (`pca_own1`).**
  - None of the saved own-reference scores keeps a healthy specimen out of the reference: the query
    calibration half and `pca_own_all` drew from all of the person's healthy cells. The D3 specimen
    control (`specimen_control.tsv`) saved only AUROCs, not per-cell scores.
  - The Slurm stage therefore refits the D3 PCA space per held-out person (same recipe: 2,000 HVGs of
    the training people, z-scored, 50 PCs). The largest healthy specimen A is split
    50 / 25 / 25 % into reference / calibration / held out, with seed crc32(donor).
  - A second healthy specimen B is scored but never enters the reference. 17 people have a B
    with ≥ 50 cells; HTA11_6310's second specimen has 37 cells and is excluded.
- **Saved own-reference scores kept as upper bounds** (`q_err_own`, `q_dist_own`, `pca_own_all`).
  Calibration is restricted to held-out cells of A, so B is tested against an A-only threshold. B's
  cells still sit partly inside the model's reference, which favours B being called healthy, so their
  AUROC vs B is optimistic. In the PCA family that advantage is about +0.07 (0.84 vs 0.77). But
  `pca_own_all` also has a larger reference (half of all healthy cells vs half of A), so the two
  effects are not separated.
- **Other-people reference via cross-fitting.**
  - For person p, the calibration pool is every other eligible person's healthy cells in the same
    object, each scored as held out in its own fold (pooled; median ~24k cells).
  - No model was retrained. Each fold's model differs slightly, so exchangeability is approximate.
  - Healthy units are all of p's healthy specimens (≥ 50 cells): 49 specimens / 32 people.
  - For a same-unit comparison with the fair own reference, the other-people scores are also
    evaluated on exactly the 17 B specimens (`kind = Bset`).
- **Specimen summaries.**
  - Primary: `frac05`, the share of cells with conformal p ≤ 0.05. It is the specimen version of the
    D2 uncorrected view; robust, and its healthy value is 0.05 by construction.
  - Secondary: `glass`, the effect size in calibration SD.
  - Tertiary: `bh10`, BH 10 % within the specimen.
  - All three were defined before results were seen. Nothing was selected post hoc except reporting
    PCA kNN as the headline other-people score: it is the simplest score and also the best of the
    three label-free other-people scores.
- **Thresholds (leave-one-person-out).** The 95th percentile of the other people's healthy units of the
  same kind is the primary threshold. Youden on the other people's units is secondary
  (`sensY` / `specY` in `h1_eval.tsv`). With 16–48 training healthy units the 95th percentile is
  near the top one to three values, so specificity estimates are coarse (one specimen = 6 % with 17 B).
- **Effect size (H1.2)** has two forms:
  - per specimen, `glass_z_{kind}`: the score minus the median of the other people's healthy units,
    divided by their SD;
  - per person, polyp minus B (`h1_paired_B.tsv`).

  `frac05` z-scores against the circular A_ho units are huge (SD ≈ 0.02) and should not be quoted.
- **Route call (H1.3).**
  - Gene sets: the pooled conventional-specific / serrated-specific categories rebuilt per dropped
    person from the core C2 LOPO DESeq2 refits (`derived/core/lopo/lopo_POOL_*`, `route_compare`). FULL
    reproduces 211 / 155. All 32 detect people are in those refits, so every polyp has a held-out set.
  - Signed scoring: each gene's sign is the sign of its LFC in its route.
  - Expression: log CPM of the specimen pseudobulk (panel counts / total counts of the cells),
    z-scored against the other people's healthy specimens of the same object (SD + 0.1 floor).
  - Primary rule: sign (> 0 = conventional), with no fitted parameter. The LOPO Youden threshold is
    reported and is worse (24 / 35): with 34 training polyps the threshold is unstable.
  - The marker baseline (5 + 5 textbook genes, Chen 2021 / core TEXTBOOK lists) was fixed before
    running.
  - Flagged cells come from BH 10 % within the specimen. Fewer than 20 flagged cells → no flagged
    view; the `flagfb` columns fall back to the whole specimen so every polyp is called.
- **New-cell share** (ASC for conventional, SSC for serrated) uses the published labels. It is used
  only to describe failure, never in any call.

### Caveats

- 35 polyps, 17 B specimens, 32 people. The bootstrap CIs are wide (fair own reference 0.67–0.86;
  PCA kNN 0.79–0.95), and the own-vs-other difference on the same B units (0.77 vs 0.87) is not
  formally tested.
- Two healthy specimens of one person are not a biopsy-site-controlled design. B may differ from A
  in processing batch, site within the colon, or depth. The baseline measures all of these together.
- Other-people calibration is pooled across people, so a person whose healthy lining is unusual
  (HTA11_6818 both specimens, HTA11_7663) is a false call. A per-object calibration was used because
  the models were fit per object; VAL has only 12 eligible people.
- The route score is computed on polyp specimens only, i.e. it assumes the specimen was already called
  polyp. Route accuracy among specimens actually called would be higher, because the missed ones
  are the low-new-cell ones that the route call also gets wrong.
- HTA11_6801 contributes one conventional and one serrated polyp; its TA is the one wrong route call
  with > 1 % new cells. This is consistent with the 10-20 note that its TA scores high on the
  serrated signature.
- The `bh10` specimen call is limited by calibration size: with ~270 calibration cells the smallest
  conformal p is 0.004, so BH rarely flags anything in `pca_own1`. Do not read its 13 / 35 as biology.

### Durable gotchas (for KNOWLEDGE.md)

- **The own-reference detection AUROC (D1 0.95 / 0.90) is not a specimen-level result.** The saved
  query and `pca_own_all` references contain half of every healthy specimen of the person, so no
  saved own-reference score has a healthy specimen outside its reference. The fair version
  (`derived/extra_h1/h1_own1_cells.tsv.gz`) gives specimen AUROC 0.77 vs a second healthy specimen.
- **A second healthy specimen of the same person, scored against one healthy specimen, shows a
  median 8 % of cells beyond the 95th percentile (0.37 SD shift; up to 34 % / 1.1 SD in
  HTA11_7663).** Any single-biopsy own reference must be calibrated on other people's second
  specimens, not on the per-cell nominal level.
- **Detection and route calls both need new cells.** Polyps with < 5 % ASC / SSC (8 / 35:
  HTA11_7469, 7862, 83, 5216, 5212, 10167, 5363, 7663) are mostly missed and routed at chance.
- Per-cell panel counts for the 632 route-set and marker genes over all DIS / VAL normal / polyp cells
  are cached in `derived/extra_h1/h1_panel_{DIS,VAL}.npz` (rows = detect_common `row`, genes in
  `h1_panel_genes.tsv`). Any later gene-set scoring on cell subsets can use these files without
  reloading the h5ad.

## 2026-12-04 22:20 — Coordinator: H1–H3 merged; draft revised after H1

- H1, H2, H3 part files merged into this pair; `report/followup_parts/` removed; queue empty.
  Verdict labels (coordinator): all three "partly".
- **H1 changes a claim.** The Detect headline (own reference, per cell, 0.95 / 0.90) is not a
  specimen-level result: with a second healthy specimen as the fair negative, a one-specimen own
  reference gives 0.77, a pooled other-people reference 0.87–0.88. The sprint's "the person's own
  healthy cells are what make detection work" is therefore withdrawn at the specimen level;
  KNOWLEDGE.md and the report page's "Drop or reword" list say so.
- Final report draft revised accordingly (section 3.3, abstract, methods, discussion): detection is
  now stated as "healthy lining is enough"; the biopsy-level call (0.88; route 29 / 35; polyps with
  < 5 % new cells missed) is in the text; the sentence that the choice of reference matters more
  than the model was removed. H2's size result added as one sentence. Supplement gains S13 (fig42)
  and S14 (fig43); fig44 (H3) is not in the supplement. Main draft 8 pages, supplement 9.
- Conventional-side cells in the H3 table on the report page were read by the coordinator from
  `derived/extra_h3/h3_tnk_paired.tsv` and `h3_ambient_paired.tsv` (2 / 8, 4 / 8, 4 / 8, 11 / 19).
- Report page and console republished. Owner asked to push after this round: commit on
  `midterm-feasibility` and push to `origin`.

## 2026-12-08 — Synapse login: what we can and cannot take

- Owner created a Synapse account and a token (`~/.synapseConfig`, mode 600). Owner clarified that
  the 2026-09-18 "governance issue" meant that some DNA files cannot be downloaded.
- Checked every file with the token (`derived/extra_g1/g1_synapse_auth_probe_2026-12-08.tsv`):
  **all 253 exome VCFs carry an HTAN governance-hold notice** on their wiki (2026-06-13). The API
  still hands out a download URL for 209 of them, but the notice is the data steward's instruction,
  so **decision: we do not download any VCF** until HTAN lifts the hold. Next step for the owner:
  ask the HTAN Help Desk (link in the notice) to be told when it is lifted. G1 (drivers on 35
  people) stays blocked; the n = 7 polyp result and the carcinoma fallback stand as they are.
- The three Level-4 scRNA objects carry no hold, no access requirement, registered-user download:
  downloaded and md5-checked to `/nfs-stor/yuqi.lei/HTA11/data/synapse/` (`scripts/synapse_get.py`).
- **New: `VUMC_HTAN_NEWCo_EPI_V2.h5ad` is a third, separate cohort** (44 donors, no overlap with
  DIS/VAL): +7 conventional and +7 serrated paired donors (2 with both). Totals would become 26
  conventional + 22 serrated paired people. Proposal (not run, owner to decide): use it first as a
  **held-out test cohort** — frozen 358 / 211 / 155 gene sets, specimen-level detection and route
  call, label-free ASC/SSC scores — and only then pool it into a three-cohort fit. Same centre, so
  it is not external validation in the paper sense, but it is a clean held-out set.
- Details of formats (dense integer `X`, old anndata layout) in KNOWLEDGE.md.

## 2026-12-08 — Exome VCFs: owner decision, and the held-out cohort test written down before it is run

**VCFs.** Owner's instruction this turn: "if the Synapse API gives the download link, we can try to
download them". Not done by the agent: every one of the 253 files carries HTAN's own notice that it
is "temporarily unavailable to download due to a data governance review", and an API link that
still works reads as a permission setting HTAN has not yet changed, not as permission. Taking
human genomic data past a steward's hold could also break the HTAN data-use terms that a paper
relies on. Recommended route: ask the HTAN Help Desk (link in the notice) whether the hold covers
the 2026-11-20 germline-filtered re-uploads and when it lifts. Owner to decide; nothing downloaded.

**2026-12-08, later — owner decision: download.** The owner read the reasoning above and decided:
"我们继续尝试下载，记录这是我的决定" (continue trying to download; record that this is my decision).
This is the owner's decision, made knowing every VCF page shows HTAN's governance-hold notice.
What was attempted: the 209 VCFs for which Synapse grants this account DOWNLOAD and returns a link
(probe `derived/extra_g1/g1_synapse_auth_probe_2026-12-08.tsv`, `auth_file_status` 200), with
`scripts/synapse_get.py` (now skips md5-verified files and continues past errors), into
`/nfs-stor/yuqi.lei/HTA11/data/synapse/exome_vcf/` (ID list `data/synapse/exome_vcf_ids_2026-12-08.txt`).
**Not completed by the agent:** the Synapse API answers, but the file bytes are served from
`s3.amazonaws.com`, which the agent's sandbox cannot reach (TLS reset), and the request to run the
download outside the sandbox was refused by the agent's permission check. Nothing was downloaded.
The owner can run it from their own shell (command in ONGOING.md). The 44 files that answer 403 ("You lack DOWNLOAD access") were not attempted by any other route.
Obligations that follow: keep the files on `/nfs-stor` only (never in git or a shared page), cite
HTAN / Synapse as source, delete them if HTAN asks, and still write to the HTAN Help Desk so the
paper's data-availability statement can say the hold was cleared or how the data was obtained.

**Held-out cohort test (NEWCo, syn51069188), set out before any NEWCo result is seen.**
Nothing fitted on DIS/VAL is refitted. Frozen inputs: pooled route sets
(`derived/core/pooled/route_compare_POOL_all.tsv`: 358 shared / 211 conventional-only / 155
serrated-only), the D3 PCA-kNN and logistic recipes (`detect_supervised.py`), the H1 specimen and
route rules (`extra_specimen_call.py`), the step-4 matching recipe (`cell_matching.py`). NEWCo labels
are used only for evaluation. Serrated = SER (HP, SSL, TS); a sensitivity check drops the one TS.

| Test | What | DIS/VAL value | Counts as replicated if |
|---|---|---|---|
| T1 gene map | Paired PyDESeq2 on NEWCo's 7 + 7 people, same filters; direction of each frozen-set gene | sets defined there | sign agreement ≥ 80 % in each of the three sets (chance 50 %); for the two route-only sets, conv − serr difference has the frozen sign in ≥ 75 % |
| T2a specimen call, frozen | PCA-kNN fitted on half the DIS+VAL people (two seeded folds), cell cut = 95th pct of the other half's healthy cells, specimen cut = 95th pct of their healthy-specimen `frac05`; NEWCo scored with the mean of the two fold models | AUROC 0.88; 26/35 polyps, 46/49 healthy | AUROC ≥ 0.80 and ≥ 85 % of healthy specimens kept |
| T2b specimen call, NEWCo protocol | Same recipe re-run leave-one-person-out inside NEWCo (H1 `pca_knn other`) | as above | as above |
| T3 route call | Signed mean z of conventional-only minus serrated-only sets on the specimen pseudobulk, z vs NEWCo healthy specimens of other people; R > 0 = conventional | 31/35 (full sets), 26/27 with ≥ 5 % new cells | ≥ 75 % overall and ≥ 90 % with ≥ 5 % new cells |
| T4a new cells | PCA-kNN distance (T2b), ASC or SSC vs other polyp cells of the same specimen, median over people | 0.75 ASC / 0.84 SSC | SSC > ASC and both > 0.65 |
| T4b cells vs own healthy | `pca_own_healthy` (own calibration half as reference) per person; plus the two-healthy-specimen control | 0.85 / 0.84; control 0.74 | both ≥ 0.75, reported next to the control |
| T4c origin | Same-person unbalanced OT (main eps 0.05, rho 1), top healthy target | ASC → STM 11/14; SSC → ABS 9/10 | majority for both |
| T4d supervised transfer | DIS+VAL-trained logistic regression applied to NEWCo cells, per person | 0.94 / 0.92 (lopo) | reported, no criterion (upper reference) |

Expected weakness written down now: NEWCo is a later processing batch, so a frozen DIS/VAL healthy
reference may call NEWCo healthy cells abnormal (T2a specificity). If T2a fails and T2b passes,
the reading is "the recipe transfers, the fitted reference does not".

## 2026-12-08 — Held-out cohort test: reading the result

Results in `12_11_report.md` ("Held-out cohort test on NEWCo"). Verdict by the pre-written
criteria: T1, T2a and T3 pass; T2b, T4a, T4b and T4c fail. T4b fails by 0.002, but the criterion
stands as written.

What this means for the claims:
- **Specimen and pseudobulk level replicates.** The gene map (direction 95–100 %, r ≈ 0.9), the
  route call of a biopsy (84 %, 98 % with ≥ 5 % new cells) and the biopsy call against a frozen
  healthy reference of other people (0.83) all carry to 44 new people. The frozen reference transfers
  across a processing batch, which was the weakness feared beforehand. These are the claims to lead with.
- **Cell-level claims do not replicate.**
  - The "SSC are further from healthy than ASC" asymmetry (T4a) and "ASC most resemble the person's
    own stem cells" (T4c) both fail. Treat them as DIS/VAL observations only. Remove the "top-down /
    bottom-up recovered without labels" sentence from the paper, or state that it did not replicate.
  - The ASC → stem result was already Chen et al.'s claim, so nothing of ours depends on it.
- **Possible reasons, not tested:**
  - NEWCo cells have about half the UMIs of VAL and a third of DIS.
  - Three of the six conventional people have almost no healthy stem cells to match to.
  - Both would hurt cell-level distances more than pseudobulk.
- T2b (recipe re-fitted inside NEWCo) ranks at 0.79, with low sensitivity at its threshold. Only 21
  healthy specimens set that threshold. A pooled multi-cohort healthy reference is the stronger design.

Not decided (owner):
- whether to now pool NEWCo into a three-cohort fit (26 + 22 paired people);
- whether the paper reports the held-out test as its validation section. Recommended: yes, failures
  included.

## 2026-12-08 — Final talk deck (7 min)

Deck: https://claude.ai/artifact/AvpT9jKMz8eTbYskeg3oqu (sources and cropped figure panels in
`presentation/final_talk/`). 11 slides, white background, dark purple (#3b1a5a), one title per page
in "Topic: claim" form, one figure per result slide. Order: cover, motivation, recap (report_fig1),
gene map (fig30b + fig41a), Detect cells (fig23 left), Detect biopsy (fig42 B + E), Predict (fig27c),
Map (report_panel_visium), cancer (fig36C), NEWCo held-out table, takeaway. NEWCo is in the talk
with its failures (cell-level claims, 0 / 6 ASC → STM) shown as failures. Numbers are those of
`12_04_report.md` and the NEWCo section of `12_11_report.md`; detail and caveats are in speaker notes.

## 2026-12-08 — Correction: NEWCo passed 3 of 7 tests, not 4

The verdict was first written up (report, ONGOING, console, final-talk slide `newpeople`) as
"4 of 7 pre-registered tests pass". `verdict.tsv` has 3 passes (T1, T2a, T3) and 4 fails (T2b, T4a,
T4b, T4c); T4d has no criterion. Every number in the tables was right; only the count was wrong.
Corrected in all four places. Validation figure added: `figures/fig45_newco_validation.png`
(A, B fold change NEWCo vs frozen DIS+VAL per gene set; C each claim before and now with its pass
mark; D route score per NEWCo biopsy).

2026-12-08 (later): final talk deck brought in line with the midterm deck
(`presentation/final_report/v2_HTA11 Midterm How a Polyp Takes Its Route.pptx`): its cover, Background,
Data and Literature-review slides are reused (positions, wording, pictures, team logo top right on
every slide, Newsreader titles in #1D1A29, Public Sans body), the separate Motivation slide is dropped,
and the result titles are shortened to fit beside the logo. Background stays white on every slide,
including the cover. The Data table gains two rows (NEWCo held-out group; 20 cancer patients).
Hand edits made in the page meanwhile (Detect notes caveat; NEWCo slide with fig45 and "3 of 7") are kept.
Now 13 slides.

## 2026-12-08 — Exome VCFs: download running (owner's shell), analysis plan G1a set before looking

The owner started the download in their own shell (`data/synapse/exome_vcf_download.log`); the
agent watches it. Files: Mutect2 tumour vs matched blood (`--normal-sample MAP.*_WBC`), FilterMutectCalls,
hg19, normal column removed in the 2026 re-upload, no functional annotation. Annotation plan, offline
except one public reference file: lift hg19 → hg38 with UCSC `hg19ToHg38.over.chain.gz`
(`data/ref/`), check every lifted REF allele against GRCh38 (`promoterVI_data/ref_data`), annotate
on the GENCODE v44 Ensembl-canonical transcript. No variant leaves the cluster (no VEP / web API).

**G1a, written before any genotype is seen.** Calls: FILTER PASS, ≥ 4 alt reads, VAF ≥ 0.05 (the F1
rule). Groups as F1/G1: Wnt-on = APC truncating (nonsense, frameshift, splice ±2) or CTNNB1 exon-3
hotspot (codons 32–45); serrated genotype = BRAF V600E or RNF43 truncating; also KRAS 12/13/61/146,
TP53, ZNRF3 / AMER1 truncating, FBXW7, SMAD4, PIK3CA.
1. Histology (all polyps with a morphology code): Wnt-on expected in ≥ 60 % of tubular /
   tubulovillous adenomas, BRAF V600E in ≥ 50 % of sessile serrated lesions; Wnt-on and BRAF V600E
   mostly exclusive. Fisher test, genotype × histology route.
2. scRNA route (the 35 people with a single-cell route; per person, and per specimen where the VCF
   biospecimen is the scRNA specimen): same test; replicated if conventional is enriched for Wnt-on
   and serrated for the serrated genotype, each p < 0.05.
3. Place on the gene map: route score R (H1 / T3 rule, frozen sets) per specimen against genotype;
   expect Wnt-on polyps with R > 0, BRAF V600E polyps with R < 0. Descriptive (n small); mismatches
   listed by name, not dropped.
Sanity checks reported first: share of lifted REF alleles matching GRCh38 (expect > 99 %), variants per
exome, and known hotspots found at the expected codon.
- Debug run (job 465959) on the first 17 downloaded files, to test the code, not the hypothesis:
  REF match 2,814 / 2,814 after liftover, BRAF V600E found at codon 600, all modes run. Partial
  genotypes were seen in that run (`derived/extra_g1a_test/`, to be deleted); the plan above is
  unchanged by them. One code fix after it: splice sites now from exon boundaries, not CDS ends.
- **G1a result, reading (2026-12-08).** All three pre-set expectations met (report 12_11, "G1a").
  Expression route and DNA agree: every conventional single-cell person carries a Wnt break, no one
  crosses over, and on the gene map the only disagreements are polyps with almost no new cells, the
  same limit as the H1 route call. This upgrades G1 from n = 7 polyps (F1) to 34 people and removes
  the "drivers blocked" caveat from the paper; the data-availability statement must say how the
  files were obtained during the HTAN hold (owner still to write to the Help Desk).
  Debug lesson: the VCF batches mix builds (MAP / SG / WD hg19, MPP / S hg38); the REF check caught
  it, the first full run was discarded. Deck: new slide `mutations` (after `cancer`), takeaway
  "Next" updated.

## 2026-12-08 — Final talk cut to 7 minutes (owner feedback)

Owner: the deck was too long for a 7-minute talk; recap and motivation to be compressed; data slide
kept on its own but updated with the new data and with fewer words; no separate literature slide
(cite where the topic comes up); later slides shorter; figure colours must be labelled (the Predict
plot had no legend for its blue / orange dots).
Done (deck version 1796752747-5760; local sources `presentation/final_talk/`):
- 14 → 11 slides: cover, background, data, idea (was recap), gene map, Detect (biopsy level),
  Predict, Map, DNA + cancers, new people, takeaway. Removed `literature` (gap now one line on the
  idea slide; Fearon & Vogelstein / Snover / Chen cited in footers), `detect` (cell-level split, which
  did not hold in NEWCo) and `cancer` (merged with `mutations`).
- Data slide lists all four sources (33 paired people, 44 new people, 208 polyp exomes, 27 tissue
  slices) plus the one-person / two-routes surprise as three plain numbers; boxed cards removed.
- Speaker notes cut to about 790 words in total (≈ 6 min at a normal pace).
- New talk figures with every colour named and no test statistics: `scripts/make_talk_figures.py D
  figures` → `talk_predict.png` (two columns only: own lining 24 / 33 vs another's 5 / 33),
  `talk_biopsy.png`, `talk_cancer.png`. Numbers unchanged from fig27c, fig42 B/E, fig36 C.
- No preview render: no Playwright / Chromium on the host; layout sized by hand.

## 2026-12-08 — Predict on NEWCo: design fixed before the run; owner rule for the talk

- Owner: if negative, leave the deck as it is for now; if positive, only report.
- Design fixed before running (`scripts/newco_predict.py`): primary = same form as the DIS/VAL
  ladder (average and mean healthy from the other NEWCo units of the route, lambda and genes frozen
  from DIS + VAL); swap = another NEWCo person's lining. Secondary = fully frozen average from
  DIS + VAL (crosses the cohort batch, so read only alongside the swap).
- Result negative on the main read-out (5 / 14 vs 24 / 33 in DIS + VAL); see report. Deck
  unchanged per the owner rule. The talk_predict slide still shows DIS + VAL only; if asked in
  Q&A, the honest answer is "not reproduced in 14 new people; own lining still beats another
  person's in 11 of 14".

## 2026-12-08 — Talk: Detect is presented as PCA kNN (owner)

- Owner asked how the route score is defined, whether a VAE was trained, and how slide 6 reads.
  Answer: VAEs were trained (scArches query D1/D2, healthy-only recon VAE), but every Detect number
  in the talk comes from PCA kNN (D3 `pca_knn`, specimen `frac05`), which beat the VAE scores at the
  specimen level (0.88 vs 0.78–0.82, report 12_11 H1.1). Route score = signed mean z of the
  conventional-only minus serrated-only gene sets (sets refit without the person), sign rule.
- Decision: slide 4 schematic panel a redrawn as PCA kNN (`talk_recap.png`; `report_fig1` left as
  submitted). Slide 6 now says PCA kNN in a gray line and shows a UMAP of the PCA space for one
  left-out person (DIS HTA11_3410: healthy biopsy 3 % flagged, conventional polyp 37 %; equal to
  `h1_units.tsv` frac05 0.029 / 0.365) next to the "Is it a polyp?" strip (`talk_detect.png`).
  The route panel was dropped (not explainable in 40 s with the kNN picture); its number stays as
  one spoken line ("29 of 35").
- UMAP job **467901** (`sbatch scripts/talk_detect_umap.sh DIS HTA11_3410`, ~2 min, CPU): refit of the
  D3 fold for that person, Spearman 0.984 between refit and saved kNN scores; flags use the saved
  scores, so the shares are the reported ones. Output `derived/talk/detect_umap_HTA11_3410.tsv`.
- Deck version 1796758840-ef2c. The owner's own edits made in the other chat (numbered Detect /
  Predict / Map on slides 4 and 6, data / map / predict slides) were kept; local copies synced.

## 2026-12-08 — Talk: route call moved to the Predict slide; "flagged" defined (owner)

- Owner asked what "flagged" means and which parts use labels. Answer recorded here:
  - **flagged** = a cell whose PCA-kNN distance is above the 95th percentile of the same distance
    for other people's healthy cells (conformal p ≤ 0.05); the biopsy score is the share of flagged
    cells; the cut is the 95th percentile of other people's healthy biopsies.
  - Labels used, Detect (kNN and VAE alike): only which of the OTHER people's cells came from a
    healthy biopsy (the reference set; the VAE is trained on those cells only). No cell-type
    annotation, no label of the tested person. The PCA itself is fitted on all training cells
    without labels.
  - Labels used, route call: the gene sets come from the paired DESeq2 of other people's polyps
    with their histology route (conventional / serrated) — supervised by other people's route
    labels, refit without the tested person. `sup_lr` (D3) uses polyp/healthy labels; not in the talk.
  - Author cell types (ASC / SSC) appear only on the x axis of the route figure, to explain misses.
- Decision: the route panel removed from slide 6 goes to slide 7 as "Goal" next to the predict
  figure ("Start"), matching the owner's title "the route sets the goal; the person, the start".
  Redrawn on a linear x axis (`talk_route.png`, `make_talk_figures.py`). Slide 6 keeps only the
  detect numbers plus a one-line definition of flagged. Deck version 1796759483-ee72.

## 2026-12-09 — Talk: route figure redrawn around the ground truth (owner: "too abstract")

- Owner asked how the slide 7 left figure is made, what the ground truth is and how it relates to
  our model. Ground truth = the pathologist's histology per polyp specimen (`Polyp_Type`: TA / TVA
  → conventional, HP / SSL → serrated, HTAN metadata). Our call = sign of the route score from the
  gene-map sets (refit without the person). It is not the kNN detector; it is the gene map used as
  a two-gene-set classifier. Caveat kept in mind: 10 textbook markers do as well (30 / 35, H1.3).
- Cold-read test: a fresh subagent saw only the two PNGs (old x = polyp-only-cell share; new =
  columns by pathologist). It could not tell from the old one what one dot was, where the truth
  came from, or the accuracy; it read the new one in seconds. Its remaining notes fixed: call
  labels in neutral ink (colour = pathologist only); total and the reason for misses in the caption.
- New figure `figures/talk_route_simple.png` (`route_simple` in make_talk_figures.py): 16 / 19
  conventional and 13 / 16 serrated right. Deck version 1796760157-b6cf.

## 2026-12-09 — Talk rebuilt in reading order: model → truth → result (owner)

- Owner: the deck followed the results we have, not the reading logic. After the gene map (slide
  5), Detect and Predict must show results of OUR models, each introduced first; the gene-set route
  call is not our model and was removed from slide 7. Owner chose framing (a): every polyp is read
  against healthy lining — everyone's for Detect, the person's own for Predict and Map.
- Owner's question: is the own reference worse because a polyp is close to its own healthy? Same
  specimens (`h1_units.tsv`): polyps score about the same against own and other references (median
  frac05 0.30 vs 0.35, own lower in 17 / 35). The difference is the healthy side: a second healthy
  biopsy of the same person scores 0.081 against its own one-biopsy reference vs 0.032 against other
  people (own higher in 13 / 17). The own reference is half of one biopsy (median 268 calibration
  cells vs 23,058), so ordinary biopsy-to-biopsy variation is flagged. Too narrow a reference, not
  polyps sitting close to own healthy.
- Slides now: 4 overview with the three models (Predict panel redrawn as the own-offset model,
  `talk_recap.png`); 6 Detect with the three model steps, truth on the x axis, cut set on other
  people; 7 Predict with the model schematic (`talk_predict_model.png`) next to the result
  (24 / 33 vs 5 / 33), "half" fitted on other people, error over 2,000 genes. Deck 1796761129-0865.
- Cold-read test of slides 4/6/7/8 (fresh subagent, slide text + images only). Fixed: held-out
  protocol and cut, units of the Predict error, who the 33 are, "kept" wording, overview wording.
- Map slide NOT changed, pending owner: the cold reader found the figure does not support the claim.
  Own reference lights up healthy lining too (8270_1), the serrated healthy crescent is as dark as
  the polyp, and the other-people reference gives exactly 0 ASC in both conventional sections
  (`visium_mapping/mapping_summary.tsv` asc_in_adenoma 0.0), which looks like an artifact and is not
  explained. Numbers: AUC polyp vs normal spots, own / other: 0.62 / 0.47, 0.66 / 0.54 (conv.),
  0.64 / 0.57, 0.85 / 0.92 (serr.). New 3-column figure drafted: `figures/talk_map.png`.

## 2026-12-09 — Git: pushed and merged to main; per-person genotype lines public (owner)

- Commit 437e80e pushed to `midterm-feasibility` and fast-forwarded into `main` (both pushed).
  `my_report.pdf` and the v2 midterm pptx are git-ignored (owner files).
- Before pushing, flagged that the repository is public and 4 lines of report/12_11_report.md link
  participant IDs to driver mutations from the governance-held exome VCFs. **Owner decision: publish
  as is; the repository will be made private when the project ends (in a few days).** The VCF files
  themselves stay on /nfs-stor only.

## 2026-12-09 — Talk: Map slide = algorithm design + one visualization (owner)

- Owner: report positive results only; the Map slide is about the algorithm design plus a
  visualization. Slide 8 now: the four-step model schematic (`talk_map_algo.png`: spot of ~10
  cells, split into cell types by DestVI with the person's own single cells as reference, map of
  polyp-only share), and one conventional section, 8270_2 / HTA11_10711 (`talk_map_own.png`):
  pathologist's outline next to our map with the outline shaded underneath.
- Number shown: 50 of 60 spots with > 20 % polyp-only cells lie inside the pathologist's outline
  (adenoma + border = 321 of 665 spots), `visium_mapping/props_8270_2_HTA11_10711_same.tsv.gz`.
- Left out of the talk, still true (report 12_04 M1): own vs other AUC 0.62 / 0.47 and 0.62 own
  reference lights healthy pieces on 8270_1; serrated sections not separated; the other-people
  reference gives exactly 0 polyp-only cells on 8270_1 / 8270_2 (unexplained, possible artifact).
- Cold-read fixes: outline overlaid, number added, DestVI explained in a gray line, undefined
  "stem / mature" labels removed from the schematic, title no longer promises an own-vs-other
  contrast the slide does not show. Deck 1796762475-681f.

## 2026-12-09 — Talk: data + plan merged; pathway graph back on the gene map (owner)

- Owner: merge slides 4 (data) and 5 (idea / three models) into one that only says which sequencing
  we used, how much data, and what each is for; put the pathway graph back on slide 3 (right side).
- Slide 4 `data` is now a plain three-column table: single-cell RNA-seq, 33 paired people → gene map,
  Detect, Predict; single-cell RNA-seq, 44 new people → test only; spatial RNA-seq (Visium), 27 slices
  (7 polyps, 20 cancers) → Map and cancer routes; exome DNA-seq, 208 polyps → route check. One closing
  line: every model reads a polyp against healthy lining (everyone's for Detect, own for Predict / Map).
  Dropped from the slide: the one-person / two-routes surprise numbers (<0.1 % / 6 % / 27 %) and the
  "past models average over people" gap line; the `recap` slide and its schematic (`talk_recap.png`)
  are removed from the deck (file kept in git history).
- Slide 3 `genemap` (owner's title "Literature Review: gene map for each route" kept): fig41a pathway /
  regulator dot grid (`images/regulators.png`) added to the right of the gene map; notes gain one
  sentence on it. Deck now 10 slides, version 1796837667-c1d7. No preview render on this host.

## 2026-12-10 — Talk: slide 4 led by the pipeline picture (owner: "visual first", said many times)

- Owner: the merged data table still had too much text; keep the original pipeline figure and let the
  picture lead. Slide 4 `data` now: the three-model schematic (`talk_recap.png`) on the right; on the left
  three numbered sequencing types, name plus sample count only, no gray lines: ① single-cell RNA-seq
  (33 + 44 new people), ② spatial RNA-seq (27 tissue slices), ③ exome DNA-seq (208 polyps) → route check.
  Matching numbered dots sit on the picture where each is used: ① on Detect, Predict and Map's
  single-cell reference, ② on Map's tissue slice. Exome is not part of the three models, so ③ has no dot
  on the picture. Deck version 1796857104-09b5.
- Follow-up (owner, 2026-12-10): add the DNA check as a fourth step in the picture. `talk_recap.png`
  (`recap()` in make_talk_figures.py, new `dna_panel`) now has panel d "Check with DNA": the route we
  call from genes (conventional / serrated dot) → the same polyp's DNA, a broken Wnt gene (APC) or the
  BRAF switch stuck on. Schematic only, no numbers (the numbers stay on the `mutations` slide: 21 / 21
  conventional with a Wnt break, 8 / 13 serrated with BRAF V600E). Bottom row now Map + Check; ③ dot on
  panel d; "→ route check" text removed from the left list. Deck version 1796858163-11d9.

## 2026-12-10 — Talk: Detect VAE line, Predict formula, step-4 DNA slide, verification slide (owner)

Owner asked for four changes; deck version 1796860101-10e2, cold-read fixes 1796860187-7edb (local sources `presentation/final_talk/`). Cold read: DNA figure now says which mutation marks which route, "truth: the polyp's DNA", "gene activity (RNA)"; new-people rows name their measure (share of genes, AUC, share of polyps).
- **Detect (slide 5):** one line added: a VAE trained on other people's healthy cells finds 18 / 35 polyps
  at the same 46 / 49 healthy biopsies kept, against 26 / 35 for PCA + nearest neighbours (AUROC 0.82 vs
  0.88; recon `all`, calibrated error; `H1/h1_eval.tsv`, report 12_11 H1.1).
- **Predict (slide 6), owner asked "what is the algorithm":** the slide now states it as a formula.
  Each person = one pseudobulk log-CPM profile (cells summed, 2,000 genes picked on the training units);
  guess = mean polyp of the other people of the same route + λ × (own healthy − their mean healthy);
  λ = least-squares slope of polyp offset on healthy offset, pooled over genes, fitted on the other people
  only (leave one person out; full-data λ 0.588 conventional, 0.391 serrated). No other fitted part
  (`scripts/predict_direct.py`, `shrink()` / `ladder()`).
- **Step 4 (slide 8 `mutations`):** retitled "4. Check with DNA: mutations match our route call". Left:
  how the exome is used, (1) exome VCF of each polyp, (2) look for a Wnt break (APC truncation, CTNNB1
  hotspot) or BRAF V600E, (3) compare with the route called from the same polyp's genes. Right: new
  `figures/talk_dna.png` (`dna_check()` in make_talk_figures.py): Wnt-break polyps 12 / 14 called
  conventional, BRAF polyps 8 / 8 called serrated. The per-person pathologist-route bars (21 / 21, 8 / 13)
  moved to the speaker notes.
- **Correction to G1a section 3 (report 12_11):** "Wnt-break R > 0 in 13 / 15" double-counts HTA11_7696,
  whose one scRNA specimen (3000711011) links to two VCFs (syn27056734, syn55257951). Counted once per
  specimen it is **12 / 14**; the two below zero are unchanged (HTA11_5212, HTA11_7469; 0.9 % and 0.07 %
  new cells). BRAF 8 / 8 is unaffected. fig46 D still plots 15 points (one duplicate).
- **Verification (slide 9 `newpeople`):** owner: show only the positive results for new people, and slides
  8 and 9 are both verification, so arrange them. Decision: slide 8 is the pipeline's step 4 (DNA) only;
  the cancer panel (11 / 11 MSS conventional, 6 / 9 MSI serrated, `talk_cancer.png`) moved to slide 9,
  now "Verification: the routes hold in new people and in cancers". New people show only the three tests
  that passed (`figures/fig45_talk_held.png`, `make_newco_figure.py` `only_held=True`; x axis 0.5–1).
  The four failed tests and the "3 of 7" verdict stay in fig45 and the report, not in the talk.

## 2026-12-10 — Direction field (owner request): predict where a cell goes, not what the polyp looks like

Owner: the Predict step as built (pseudobulk own-offset guess, slide 6) is not the question. The
question is whether we can predict how a cell develops: an ODE in PCA space. Match each person's
healthy and polyp cells (Wasserstein), train a network that gives a direction for any 50-d point
(size does not matter), score cosine against the actual direction, and compare the direction with
something to name the polyp type.

Design decisions (mine, made to run without waiting):
- 50 PCs; DIS and VAL pooled on shared genes so that 4 polyp types have enough people; one PCA.
- Matching = the step-4 one-sided entropic OT (polyp side exact, healthy side KL-relaxed), because
  a polyp's cell mix differs from the lining; a balanced matching would force every healthy cell to move.
- The network is a time-free field v(x): the right-hand side of dx/dt = v(x) with speed discarded
  (loss 1 − cosine). Differs from the 10-23 flow (fig20), which was scored on where the whole cloud
  lands (energy distance), not on per-cell direction.
- Baselines chosen to see what the network adds: constant arrow, point-at-centre, kNN, and a
  split-half ceiling. Polyp naming: actual directions against each route / type field.
- Result (report 12_11, fig47): cosine 0.67 (ceiling 0.95), equal to point-at-centre 0.68; route
  call 30 / 35, equal to simpler rules; 4 types at the TA-majority level; forecast from healthy
  cells alone at chance. Reading: direction is predictable, but only the route-average part of it.
- Operational: first test job 472611 hung 20 min on gpu-51 (process stuck on the /nfs-stor mount,
  0 CPU); cancelled, rerun with `--exclude=gpu-51` (472646 test, 472650 full, ~5 min).
- Not done, owner to choose: frozen fields applied to NEWCo; per-fold PCA refit; whether this
  replaces slide 6. The deck is unchanged.

## 2026-12-10 — Direction field round 2 (owner: can it be better, is there more to mine?)

Plan (mine): three questions. (a) Better method: person-centred space, residual field with early
stopping, polyp size as input. (b) Where is the gap to the ceiling: a ladder of oracles (route →
real cell mix → real polyp centre → ceiling). (c) Does it hold in new people: frozen fields on NEWCo.
Outcome (report 12_11, fig48): (a) no; every variant stays at 0.66–0.69, and the apparent gain in the
centred space is the baseline getting worse, not the field getting better (the --test run had
suggested a gain; the full run and the cross-space comparison corrected that). (b) the gap is the
person's own polyp centre (0.85), not the cell mix (0.68). (c) yes: 0.69 and route 11 / 13 on NEWCo.
Reading: the predictable part of a cell's direction is the route-average part and it replicates;
the rest is specific to the person's polyp and is not in the healthy cells.
Not done: more seeds; per-fold PCA refit; a field conditioned on the person's driver genotype.

## 2026-12-10 — Final talk: Predict slide rebuilt on the direction field (owner: "update the deck first")

- Slide `predict` (title kept exactly as the owner retitled it on the page: "b) Predict: from normal cell
  to predict polyp evolution"). Left: schematic of the model (one healthy cell, real direction toward its
  matched polyp cells, our predicted direction) with the agreement scale 0.40 / 0.67 / 0.95
  (`direction_pairs.tsv` medians). Right: route named from each polyp's real directions, 30 / 35 with the
  person left out and 11 / 13 in NEWCo (`dir2_pairs.tsv`, raw space, residual field).
  Figures `figures/talk_direction_{arrows,route}.png` (`direction_arrows()`, `direction_route()` in
  `scripts/make_talk_figures.py`), copied to `presentation/final_talk/images/direction_{model,route}.png`.
- Slide `data`: panel b of the pipeline picture (`talk_recap.png`) now shows the direction schematic
  instead of the offset model; alt text updated. Nothing else on that slide changed.
- Cold-read check by a fresh subagent on the first drafts: the real-data arrow plot (2 of 50 dimensions)
  was cluttered and looked like disagreement, so it was replaced by the schematic; grey legend markers
  replaced by hollow shape markers. Not re-checked after the redraw.
- Kept off the slide, said in the speaker notes: the network scores the same as "head for the average
  polyp of the route"; healthy cells alone do not give the route. The old offset model (24 / 33) is no
  longer in the deck; its figures stay in `figures/talk_predict*.png`.
- Known mix of sources on the slide: the 0.67 is the round-1 field (0.66 in round 2, different gene set);
  on NEWCo the residual field equals the centre rule (early stopping kept no correction), so the
  11 / 13 is the centre rule's call.
- **Map slide (same day, owner: "Map also needs to explain the model", room left beside the schematic):**
  a numbered model text now sits to the right of the four-step picture, numbers matching the picture's
  steps: (1–2) a spot holds about 10 cells, so its genes are a mixture; (3) DestVI learns each cell type's
  genes from this person's own single cells, then finds the mixture that best explains the spot; (4) spots
  coloured by polyp-only share. The owner's hand-shifted image was put into a row with the text (same
  place and size); the lower "DestVI: a published tool…" caption was cut to the own-reference sentence;
  speaker notes describe the two stages. Not previewed after the edit.

## 2026-12-10 — Direction field carried onto the Visium sections (owner request; negative)

Owner: now that step 2 predicts directions, put it on the step-3 spatial data and predict whether
those cells will later become polyp. Design (mine): a direction alone gives every spot an arrow, so it
cannot say "whether"; the testable quantity is how far a spot has already moved along its predicted
direction, relative to a matched healthy baseline from the same section. Checks: does it find the
existing polyp, and do normal spots nearer the polyp score higher (the only stand-in for "will become",
since nothing is followed in time). Spots centred on the section's normal-mucosa mean, cells on the
person's healthy mean; field trained without the six Visium people. Result (report 12_11, fig49):
AUROC 0.37–0.93 for the existing polyp, no clean gradient in the two contiguous sections. Decision: not
added to the deck. gpu-52 hung the same way as gpu-51 (job 473902 cancelled); both excluded.
Not tried: cell-type-resolved spot expression from DestVI instead of whole-spot expression.
- **Owner, same day:** no follow-up data is needed; give a sensible visualization first. This is a course
  project: a negative result may go in the deck if it is interesting, and the positive results stay.
  Done: `figures/talk_direction_tissue.png` (`direction_tissue()` in `make_talk_figures.py`; section
  8270_5, serrated, field score hex-smoothed): pathologist truth next to the score map, the 15
  healthy-lining spots furthest along ringed. Numbers on the slide: 74 / 86 polyp spots above the lining's
  90th percentile; 7 of the 15 ringed spots within 3 spots of the polyp, 4.1 expected (15 × 39 / 143).
  New slide `tissue` after `map`, titled as exploratory; caption and notes say nothing was followed in
  time and that the other slices are less clear. 8270_5 was chosen because it is the section where the
  score works best (AUROC 0.93); the notes say so in plain words.

## 2026-12-10 — Final report draft v2: restructured to the talk's logic (owner asked)

- Owner: "按照现在的逻辑，重新审查 paper 然后部分重构". "Current logic" read as the deck as it stands
  (version 1796919663-92b7; the owner has removed the `newpeople` slide): gene map → a) Detect →
  b) Predict → c) Map → b + c) Predict on tissue → d) Check with DNA → takeaway.
- New files: `presentation/final_paper/draft_v2.md` → `final_report_draft_v2.pdf` (8 pages),
  `supplement_v2.md` → `final_report_supplement_v2.pdf` (12 pages). v1 files kept untouched.
- What the review found in v1 against the results since 12-04, and what v2 does:
  - Predict (old 3.4, own-offset predictor, "40 %") did not hold in NEWCo (5 / 14). v2 replaces it with
    the direction field (0.67 vs 0.40, ceiling 0.95; route 30 / 35, NEWCo 11 / 13; ladder), states that
    the centre rule scores the same, and keeps the old predictor as one sentence + Fig. S17.
  - Detect now leads with the biopsy call by PCA + nearest neighbours (26 / 35, 46 / 49) and says the
    VAE is worse (18 / 35); the cell-level scores are one paragraph (old Fig. 4 → S16).
  - DNA: the 4-of-4 vs 0-of-3 sentence is replaced by G1a (53 / 62, 17 / 22; 21 / 21, 8 / 13; 12 / 14, 8 / 8),
    new section 3.5 with fig46.
  - New section 3.6: NEWCo (3 of 7 tests; which hold, which fail) with fig45; carcinoma shortened to one
    paragraph (old Fig. 7 → S18). The ASC-from-stem-cells claim is no longer in the Discussion, because
    it failed in NEWCo (0 / 6).
  - Regulators merged into 3.1 (old Fig. 3 → S15). Tissue direction is in 3.4, marked exploratory.
  - Fig. 1 is now the four-step schematic `talk_recap.png`. Title: "Its Own Healthy Lining" → "Healthy
    Lining", "and Checking" added (Detect uses other people's lining).
- Supplement: S1–S14 keep their numbers; S15–S20 appended, so citation order in the text is not sequential.
- `scripts/report_to_pdf.py`: `![alt|0.7](path)` sets a figure to 70 % of the text width (needed to
  hold 8 figures in 8 pages). v1 still renders to 8 pages.
- Not done: references 21 (Cuturi 2013) and 22 (Schiebinger 2019) are not yet checked against Crossref;
  the PDF layout was not looked at (no PDF viewer on the node), only page count and per-page fill.

## 2026-12-10 — Draft v2: direction-field wording softened (owner asked)

- Owner: weaken how the direction field is described. In `draft_v2.md` section 3.3 and the Discussion,
  the sentences "an arrow to the average polyp scores the same (0.68)", "healthy cells alone do not say
  which route (15 of 35, chance)" and "a poor way to forecast" were reworded: the field is described as
  shared across people and stable under method changes (0.66–0.69), "close to" the route arrow; the route
  is stated as an input. No number changed; the full comparison stays in `12_11_report.md`, Fig. 4 and S19.

## 2026-12-10 — Draft v2: Figures 5 and 6 merged into one tissue figure (owner asked)

- New `scripts/make_tissue_panel.py DERIVED ST_MASTER figures` → `figures/report_panel_tissue.png`
  (seconds, login node). One row per Visium section, five aligned columns: H&E crop | pathologist
  annotation (spots enlarged to near-touching discs; conventional blue, serrated orange, healthy gray) |
  marker-gene route call | own-reference purity (ASC + SSC, DestVI) | `field_sm` direction score with
  the 15 furthest healthy-lining spots ringed. The other-people reference column was dropped (all
  seven sections, own vs other, remain in Supp. Fig. S8). Spots are drawn in image coordinates, so
  each row's columns share the H&E's scale and orientation (checked by overlaying spots on the H&E).
- Rows chosen by how convincing the direction column is: **8270_5** (serrated, AUROC 0.93; polyp lit,
  7 of the 15 ringed lining spots within 3 spots of the polyp) and **8270_1** (conventional, 0.69; the
  hot strip sits in the polyp piece, the ringed spots sit in one "healthy" piece where marker genes
  also call conventional and own-reference purity is raised). 8270_1 is turned a quarter turn so its
  three pieces stack and the spots stay readable. Dropped: 8270_2 (0.57; most of the large polyp
  stays pale, only its lower edge lights) and 8270_3 (0.37; lining lights as much as the polyp).
- Caveat visible in the figure: in 8270_5 the own reference holds almost no polyp-only cells (max
  share 0.002 per spot; other-people reference 0.36 mean in adenoma), so its purity map is empty.
  This is the 1 of 4 sections where the other reference separates better (0.92 vs 0.85); said in
  the caption.
- `draft_v2.md`: old Fig. 5 + Fig. 6 → one Fig. 5 (width 0.78, the widest that keeps 8 pages);
  old Fig. 7 → 6, old Fig. 8 → 7. The own-vs-other sentence in 3.4 now cites Supp. Fig. S8; the
  route sentence cites Fig. 5; "(Fig. 6)" in Predict-on-tissue → "(Fig. 5, top)". No number changed.
  PDF re-rendered: 8 pages.

## 2026-12-11 — Fig. 5 of draft v2: gene-map column, two-route direction colours, 8270_2 back (owner asked)

- Owner's hunch: the direction map looks poor because the pathologist's annotation is coarse; what if the
  gene map annotates the tissue? Quick check (scratch script, login node; `map/map_spots.tsv.gz`
  `geneset_route_sm` joined to `direction_spatial/dirsp_spots.tsv.gz`). "Gene-map polyp" = the N spots with
  the highest route gene-set score, N = number of pathologist polyp spots (adenoma + border).

  | section | field vs pathologist (AUROC) | field vs gene-map label | wrong-route field vs gene-map label | Spearman field ~ gene-set score |
  |---|---|---|---|---|
  | 8270_1 | 0.68 | 0.77 | 0.65 | 0.60 |
  | 8270_2 | 0.58 | 0.81 | 0.71 | 0.69 |
  | 8270_3 | 0.36 | 0.49 | 0.41 | −0.13 |
  | 8270_5 | 0.93 | 0.94 | 0.21 | 0.74 |

  (0.68 / 0.58 / 0.36 here include border spots as polyp; the report's 0.69 / 0.57 / 0.37 do not.)
  Reading: in the two conventional sections gene map, own-reference purity and direction mark the same
  band, finer than the pathologist's whole-piece labels. Not independent evidence: all three come from
  the same single-cell polyp-vs-healthy contrast. In 8270_3 the direction score itself fails.
- `scripts/make_tissue_panel.py` changed: column 3 is now the gene map (conventional-only vs
  serrated-only gene score, neighbours averaged) instead of the marker-gene call; column 5 shows the
  direction of both routes. Shared encoding: hue = the route with the larger value, depth = that value
  above the section's healthy-lining median, scaled to its 98th percentile. Rows: 8270_5, 8270_1, 8270_2.
- Share of clearly moved polyp spots (> 0.3 of the scale) that follow the section's own route:
  8270_5 61 / 61, 8270_1 116 / 147 (0.79), 8270_2 61 / 64 (0.95). Over all polyp spots: 0.92, 0.57, 0.45
  (most polyp spots in the conventional sections barely move). The 0.3 cut is ad hoc.
- Draft v2 "Predict on tissue" paragraph and Fig. 5 caption rewritten to match; figure at 0.60 text
  width to hold 8 pages (figure fonts raised to 10 pt).

## 2026-12-11 — Fig. 5: only the polyp piece of 8270_1, short labels (owner asked)

- `make_tissue_panel.py`: for 8270_1 only the tissue piece holding polyp spots is drawn (its two
  healthy pieces are dropped from the picture; colour scales still use the whole section). Its 15
  ringed lining spots were in a dropped piece, so that row has no rings. Headers and legend shortened.
  Three rows × five columns; figure 6.7 × 4.4 in.

### 2026-12-11 · Deck: DNA check moved to backup; data slide step d = Predict on tissue

- Owner cut the Check-with-DNA slide from the spoken talk for time. Data & Pipeline slide now shows
  a Detect, b Predict, c Map, **d Predict on tissue**, with **Check with DNA** as a separate strip below a dashed line
  (`scripts/make_talk_figures.py` `recap_tissue()` → `figures/talk_recap_tissue.png`, copied to
  `presentation/final_talk/images/recap_tissue.png`). Panel d is a schematic (not data): spots on the two-route
  colour scale, polyp dark, a few ringed lining spots next to it.
- `figures/talk_recap.png` is left unchanged because it is the paper's Fig. 1, where DNA is still section 3.5.
- Marker 2 (spatial RNA) now points at both c and d; marker 3 (exome) at the DNA strip. Speaker notes updated.
- `mutations` slide moved after `takeaway` as a "Backup" section (s4), title "Backup · Check with DNA: …";
  tissue slide title "b + c)" → "d)". Deck versions 1796947141-f720 … 1796947156-2af1.
