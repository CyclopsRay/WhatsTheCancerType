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
