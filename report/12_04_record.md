# HTA11 — Weekly Record, week ending Friday 2026-12-04

Reporting interval: [2026-11-27T18:00:00+04:00, 2026-12-04T18:00:00+04:00) — Asia/Dubai.

Plans, discussion, decisions, reasoning, and corrections (Chinese or English).

## 2026-12-04 — Final sprint plan: Detect / Predict / Map (coordinator decisions)

Owner request: prepare the final. The coordinator session only assigns work; Opus subagents write
and run the code; no owner input during the run, so every decision below was made by the
coordinator. Each arm writes its results to `report/final_parts/<arm>.report.md` and its decisions
to `report/final_parts/<arm>.record.md`; the coordinator merges them into the weekly pair.

**How the three goals are valued (coordinator's assessment):**
- **Detect — highest value, closest to done.** It is the only arm with a positive held-out result
  and a biological reading (error finds ASC, hidden-layer distance finds SSC). What is missing is
  a single final score, calibration, a fair benchmark and the gene list. Four finished runs from
  10-26 (recon `hvg_all` / `all`, query `healthy` / `all`) were never analysed.
- **Predict — most interesting, weakest evidence.** The flow loses to "other people's polyps"
  (8 / 33). The final should answer one question plainly: does a person's healthy lining add
  information about their polyp beyond the population average? A clean "no" with a proper null is
  an acceptable final result; the flow is a tool for that question, not the goal.
- **Map — a validation arm, limited by data.** 7 captures, 4 with healthy spots, 2 where healthy
  lining touches the polyp. Realistic goal: route 7 / 7 and purity-vs-pathologist borders, section
  as the unit. No field-effect claim.
- **Core (paired DE) — the backbone under all three.** The open robustness items in PLAN.md
  (pooled DIS+VAL fit, leave-one-person-out, HP vs SSL, matching null) are cheap and make the final
  defensible, so they run as a fourth arm.

**Experiments assigned (4 Opus agents in parallel):**

| Arm | ID | Experiment | Compute |
|---|---|---|---|
| Detect | D1 | One table over the 6 finished runs (gene set × score): polyp vs own healthy AUROC / AUPRC lift, new-cell AUROC, depth ρ; DIS→VAL transfer from the query runs | CPU |
| Detect | D2 | Final score: per-person conformal p-values from a held-out half of own healthy cells, two axes (calibrated error, latent distance) combined; BH-FDR detections and false-positive rate | CPU |
| Detect | D3 | Benchmark: PCA-kNN baseline and a supervised ceiling (classifier trained on other people's labelled cells, leave-one-person-out) | CPU |
| Detect | D4 | Genes the healthy model cannot rebuild, per route, and their overlap with the paired DE hits | CPU |
| Predict | P1 | Baseline ladder redone in one space with a pairing-permutation null (own healthy vs another person's healthy as the starting point) | CPU/GPU |
| Predict | P2 | Flow in the person-corrected scVI latent | GPU |
| Predict | P3 | Flow conditioned on the person's healthy composition; does it beat the population baseline? | GPU |
| Predict | P4 | Direct test without a flow: ridge from healthy pseudobulk / composition to polyp new-cell share and polyp shift, vs population mean, leave-one-person-out | CPU |
| Map | M1 | Purity → border: DestVI new-cell share vs pathologist outline (AUC, Dice, purity by distance to the annotated border, border spots intermediate?), with and without neighbour smoothing | CPU |
| Map | M2 | Per-section comparison of marker call, DestVI purity (own / other reference) and the authors' cnv / NMF scores | CPU |
| Core | C1 | Pooled DIS+VAL paired fit (19 / 15 people) | CPU |
| Core | C2 | Leave-one-person-out stability of the route-specific and shared gene sets | CPU |
| Core | C3 | HP vs SSL unpooled sensitivity | CPU |
| Core | C4 | Cell-matching shuffled-label null and leave-one-person-out | CPU |

Decisions: no new packages installed (Milo / MELD skipped; the supervised ceiling and PCA baseline
stand in). GPU budget is 2 running / 4 submitted per user, so Predict gets the GPU first and every
other arm stays on CPU unless it must. Landmarks (exome calls) stays parked: Synapse is blocked.

**Coordinator's own extra experiments — logged, run only after D/P/M/C finish:**
- E1. Route from healthy lining alone: classify which route a person's polyp took from their
  healthy pseudobulk (leave-one-person-out, DIS→VAL), against a site-only baseline and a
  permutation null (route and site are entangled).
- E2. Detect in tissue: a label-free anomaly score on Visium spots against the pathologist outline.

## 2026-12-04 — Core arm: decisions, problems, corrections (written by the arm's agent)

## Core arm (C1–C4) — decisions, reasoning, problems

Written 2026-12-04 by the Core subagent; no owner input during the run, so every decision below
is the agent's. Results: [core.report.md](12_04_report.md). Plan: `report/12_04_record.md` (C1–C4).

### Code and where it writes

| Script | Role | Output under `/nfs-stor/yuqi.lei/HTA11/derived/core/` |
|---|---|---|
| `scripts/core_de.py` + `core_de.sh` | PyDESeq2 refits: `pooled` (C1 + C3), `lopo POOL` / `lopo DIS` (C2), `mito` | `pooled/`, `lopo/`, `mito/` |
| `scripts/core_mito_pb.py` | DIS specimen pseudobulk without cells above 50 % mito (called by `core_de.sh mito`) | `mito/pb/` |
| `scripts/core_matching_null.py` + `.sh` | C4 nulls and cell bootstrap for the same-person matching | `matching/` |
| `scripts/core_summary.py` | every summary number (seconds, login node) | `summary/` |
| `scripts/make_core_figures.py` | fig30–fig32 (seconds) | `figures/` |

Model code is imported from `scripts/paired_analysis.py` (`run_deseq`, `route_compare`, `sig`, `gsea`,
`donor_consistency`) and `scripts/cell_matching.py` (`embed_object`, `uot`, `sqdist`, `pick`),
not copied, so the core arm cannot drift from the first run. Nothing under `derived/paired` or
`derived/cell_matching` was written.

### C1 — pooled DIS + VAL fit

- **Design `~ unit + condition`, unit = object|donor.** A person's polyp is only paired with a normal
  from the same object. Each unit lies in one object, so the unit fixed effect absorbs the object
  (cohort / processing batch) offset completely; no separate object term is possible or needed.
  What pooling changes is (i) one common polyp-vs-healthy effect across 19 / 15 people and (ii) one
  dispersion fit over both objects. The model assumes the polyp effect is the same in DIS and VAL;
  the DIS→VAL replication (99 % / 97 % same sign) is the evidence for that.
- **HTA11_866** is the only person in both objects. Its DIS specimen is a TVA with no DIS normal;
  its VAL pair is TA + normal. Pairing within object keeps the DIS TVA out (it would otherwise be
  compared with a normal processed in the other object). Counted once: 19 conventional people.
- **HTA11_6801** (both routes, VAL) enters both route fits with the same two normals. The route
  difference z-test treats the two fits as independent; the shared normals make that slightly
  anti-conservative for this one person. Not corrected.
- **Genes:** DIS ∩ VAL gene ids (30,032), then the first run's filter (≥10 counts in ≥3 specimens).
  The first run's DIS-only fit used all 33,703 DIS genes, so a few DIS-only genes are absent from
  the pooled table. "Absent" in a route table means the gene failed the expression filter in one of
  the two fits (e.g. APCDD1 and NKD1 are in the VAL conventional fit, log2FC +4.6 / +5.0, but too
  low in VAL serrated polyps + normals to be tested, so they drop from `route_compare_VAL_all`;
  likewise from the SSL-only fit).
- **Thresholds unchanged:** hit = padj < 0.05 and |log2FC| > 1 (unshrunk Wald LFC);
  route-specific = hit in one route only and route-difference z BH < 0.05; shared = hit in both,
  same sign. Hallmark prerank on the Wald statistic, 1,000 permutations, seed 0 (as before).
- Extra fit, not requested: TA-only conventional (17 people), to check that the 3 TVA people do not
  drive the conventional set. Reported in C3's table only.

### C2 — leave-one-person-out

- Run on **both** the pooled fit (33 people; 19 conventional + 15 serrated refits, HTA11_6801 is
  dropped from both routes at once) and the DIS-only fit (20 people; 11 + 9 refits), because the
  first-run headline sets (224 / 53 / 68) are DIS-only. Cost was ~25 s per fit, so both were cheap.
- For a person in only one route, the other route's fit is the all-people fit; the categories are
  then recomputed with the same `route_compare`.
- "Core set" = genes in the category in every person-drop. Jaccard to the all-people set per drop
  is the set-level stability measure. Hit-level stability per route: number of refits in which a
  gene stays a hit, and whether the sign ever flips.
- The DIS-only FULL refit reproduced 727 conventional / 646 serrated hits exactly (check that the
  imported code and inputs are unchanged).

### C3 — HP vs SSL

- Paired people: **SSL 6** (2 DIS / 4 VAL; HTA11_8622 has two SSLs), **HP 9** (7 DIS / 2 VAL). Same
  unit design as C1. Per object it would be 2–7 people, so only pooled subtype fits were run.
- HP and SSL differ in site (SSL mostly ascending / cecum, HP mostly sigmoid / distal) and in
  object (HP mostly DIS, SSL mostly VAL). Any HP-vs-SSL difference is confounded with both; the
  test is only whether the serrated sets survive in each subtype alone.
- "Survive" is read three ways, from strict to loose: same category again when the subtype fit
  replaces the pooled serrated fit in `route_compare` (power drops with 6 / 9 people, so this
  under-counts); the gene is a hit in the subtype with the same sign; the gene keeps its route
  pattern (serrated-only and shared genes: larger |LFC| in the subtype than in conventional;
  conventional-only genes: smaller).
- A direct SSL-vs-HP z-test (same formula as the route test) was added.
- New-cell share by subtype: per person, polyp SSC % minus own healthy SSC % (mean over specimens
  of each kind), from `derived/pseudobulk/*_composition.tsv`.

### C4 — cell-matching nulls

- Recomputed rather than read from `cm_mapping.tsv`, because the nulls need the coupling matrix.
  The embedding and cell picks are reproduced exactly (same seed and call order; cost scales
  319.99 / 312.04 and observed ASC → STM 11/14, SSC → ABS 9/10 match the 10-20 run).
- Outcome = "best healthy match" as on 10-20: highest enrichment (mass share / target share) among
  the person's healthy states with ≥ 20 cells, healthy-labelled ASC / SSC excluded.
- **Null A, healthy-label shuffle** (the one requested): permute Cell_Type over the person's
  healthy cells, coupling fixed, 1,000 times. This only asks whether the landing state is more than
  label noise. It is a weak null: any real structure beats it.
- **Null B, polyp-label shuffle** (added, the stricter one): a random group of the person's polyp
  cells of the same size as the lesion group, 1,000 times. This asks whether lesion cells land
  somewhere different from the person's polyp cells in general. Where the lesion state is most of
  the polyp (e.g. HTA11_6818, 73 % ASC) the random group is mostly lesion cells, so the count
  under null B is high by construction; the per-person enrichment p-value is the better read there.
- Joint null for the count over people: permutations are independent per person, so the count
  distribution is the sum over people of the per-person hit indicators (empirical, and exact
  Poisson-binomial from the per-person hit rates).
- "Rest of the polyp" (all non-lesion polyp cells together) is reported as a reference.
- **Stability:** the 5 OT settings come from the existing `cm_mapping.tsv` (not rerun). Cell
  bootstrap: resample the person's polyp and healthy cells with replacement (caps 2,000 as before),
  refit the main-setting coupling, 50 times per person. Person-level uncertainty of 11/14 and 9/10:
  exact binomial interval and a bootstrap over people.
- Found on the way: the three ASC people whose best match is not STM (HTA11_1938, 3410, 6025)
  have < 20 healthy STM cells in the sampled healthy specimen, so STM was never eligible for them.
  The 11 / 14 is therefore 11 / 11 among people where the question can be asked. Kept the 10-20
  denominator (14) in the headline for comparability and report both.
- Leave-one-person-out is not meaningful here (each person's coupling uses only that person's
  cells), as the task notes.

### Mito sensitivity

- DIS only (median per-specimen mito 37–44 %; VAL 25–28 % and nearly no cell over 50 %). Cut =
  50 % mito per cell (≈ DIS 85th–90th percentile; the authors' release already caps near 70 %).
  Drops 9,367 of 65,088 DIS cells (14 %); median per specimen 8 % of normal, 9 % of conventional,
  20 % of serrated cells, so the cut is not neutral across routes, which is the point of the check.
- One DIS normal specimen (HTA11_6310_2000002011) falls below 30 cells and leaves the serrated
  fit; HTA11_6310 keeps its other normal, so people stay 11 / 9.

### Corrections and caveats to earlier numbers

- **The 10-19 DIS route-specific sets (53 conventional-specific / 68 serrated-specific) are not
  robust**: leave-one-person-out keeps only 14 / 12 of them in every drop, and dropping one HP
  person (HTA11_411) cuts them to 23 / 21. They should be replaced by the pooled sets (211 / 155,
  core 105 / 80) in the final. The DIS shared set (224) is more stable (core 94, median Jaccard
  0.85) and the per-route hits are stable. No earlier number was wrong; the DIS-only split was
  simply underpowered for a two-fit difference test.
- The 10-19 report listed "conventional-specific up APCDD1, NKD1, DPEP1, ASCL2, MMP7" and
  "serrated-specific up TFF1, TFF2, SLC6A14, ANXA1, IRS1" for DIS. In the pooled fit SLC6A14 becomes
  shared (conventional log2FC +1.53 now passes; serrated +3.78, still clearly larger); the others
  keep their category.
- Multi-polyp people weigh more. The design treats each polyp specimen as a replicate inside its
  person, so HTA11_8622 (two SSLs) and HTA11_6818 (TA + TVA) contribute two polyps each; they are
  the two most influential people in the pooled LOPO. Not changed (it is the first run's design);
  noted so the final does not present the fit as one-person-one-vote.

### Problems met

- `sacct` unavailable; job states from `squeue` and logs only.
- The per-user CPU QOS allowed ~3 running jobs shared with three other arms; my jobs queued behind
  theirs and vice versa. All DE jobs ran ≤ 25 min.
- First C4 test returned a p-value of 0.02 for a person whose healthy STM had < 20 cells (STM not
  eligible): a NaN comparison counted as "no permutation reached it". Fixed before the full run
  (p is NaN when the key state is ineligible).

## 2026-12-04 — Detect arm: decisions, problems, corrections (written by the arm's agent)

### 2026-12-04 — Detect arm (D1–D4): decisions, problems, corrections

Agent-run arm of the final sprint (plan: `report/12_04_record.md`). No owner input was available
during the run, so every choice below was made by the agent. Results are in
[detect.report.md](12_04_report.md).

#### Inputs and reuse
- All six finished runs were analysed from saved per-cell tables (recon `hvg`, `detected`, `hvg_all`,
  `all`; query `healthy`, `all`; plus the 10-23 scVI/PCA tables). No model was retrained, so no GPU
  job was used. One CPU job loaded the count matrices: the supervised ceiling, a PCA-kNN baseline, a
  PCA own-reference twin and a specimen control (`detect_supervised.py`; test 455552, full 455557).
  The first full submission (455548) was cancelled after 1.5 min to add the two extra scores. Its
  test (455544) had passed.
- Logs of the analysed runs (341132/3, 344293/5, 344357/8) have no errors. Their printed summaries
  match the AUROCs recomputed here, e.g. query `healthy` own_recon_cal 0.853 / 0.894, and recon
  `detected` depth-adjusted 0.68 / 0.60 as on 10-24.
- **Joining the tables.** The saved cell tables carry no barcode. Every upstream script scores a
  held-out person's cells in `load_object` order, so I join on the position in the object's cell
  table restricted to normal / conventional / serrated (`detect_common.py`). Checks: Cell_Type and
  donor agree row by row, and the saved `total_counts` of `hvg_all` / `all` equal the cell-table
  counts.
- **The query calibration half was not saved.** `polyp_query.py` saves only the scored healthy half.
  The half that fitted the person's query embedding is drawn from one seeded numpy Generator whose
  draws depend only on cell counts. I reproduced the whole draw sequence from the cell table: the
  reproduced eval rows match the saved rows (specimen + Cell_Type sequence) in 44 / 44 person-runs
  for both modes. This gives total counts for the query cells (depth check). The PCA own-reference
  twin uses exactly the same reference cells.

#### Decisions
- **Depth.** The built-in `recon_cal` passes the depth check in the full runs. Spearman with counts
  in healthy cells is 0.108 pooled for `hvg_all` and −0.024 for `all`; the per-person medians are
  0.155 and 0.002 (conventional). So the 10-26 watch item (|ρ| 0.35–0.67 in the 3-epoch test) was
  an underfit, and the per-person log–log fallback is not needed. I still report it for every run as
  `recon_adj`, for comparison with 10-24.
- **AUPRC lift** = AUPRC / polyp share among the scored cells. Query runs score only half the
  healthy cells, so their base is higher than in recon runs. Compare lifts within a run family, and
  compare AUROC across families.
- **Transfer vs LOPO.** Transfer covers VAL people only (7 conventional, 6 serrated), so I add
  "lopo VAL", the LOPO results on the same people, as the matched comparison.
- **D2 split.** Recon runs: each person's healthy cells are split 50/50 with seed crc32(donor ID).
  Query runs: the saved scored half is split again 50/50 the same way. The query's own calibration
  half cannot serve as the conformal calibration set: its `own_dist_own` scores would be distances
  to itself. Its scores were not saved anyway. So in query runs the conformal calibration set is
  about a quarter of the person's healthy cells (median 378 conventional / 295 serrated).
- **D2 axes.** err = `recon_cal`, or for `detected` the log–log adjustment fitted on the
  calibration half only, so the evaluation half stays held out. lat = `latent` (recon) or
  `own_dist_own` (query healthy). The Cauchy combination uses equal weights. I also added
  single-axis rows for `query all` `all_dist_own` and for PCA own-reference.
  BH is applied per person × route test (HTA11_6801 has two tests sharing one healthy half).
- **D2 metric additions (not in the brief).** BH turned out all-or-nothing per person, so I added
  two views. (a) The uncorrected share of cells beyond the 95th percentile of own healthy
  (p ≤ 0.05). (b) A specimen-level call: one-sided binomial test of that share against 5 %, with
  the held-out healthy half as the null control. Both are computed from the same p-values; nothing
  is tuned on labels.
- **Primary D2 configuration chosen post hoc.** It is query `healthy` with the err axis. It is the
  only run with both axes in one person-calibrated model, and it was the best two-axis run in D1.
  That D1 selection used the evaluation labels, so the D2 detection rates for this configuration
  are optimistic by a selection step. The other configurations are reported alongside.
- **D3 ceiling.** Logistic regression (class-balanced, C = 1) on 50 PCs of 2,000 HVGs picked on
  all training-people cells (≤ 60k), trained healthy vs polyp, with both routes as polyp. There is
  one fold per held-out person within each object, plus a DIS-trained model scored on VAL. The
  PCA-kNN in the same space is the matched label-free baseline. The 10-23 PCA-kNN (healthy HVGs,
  30 PCs) stays as the reference baseline in D1.
- **D4 baselines (added).** The per-person gene ranking is the excess deviance in the polyp minus
  the excess deviance in own healthy. That uses the person's specimen labels: the same polyp vs
  own-healthy contrast as the paired DE, though not the cohort DE fit and no cell-type labels. So a
  high DE overlap is partly expected by construction. To test whether the healthy model adds
  anything, I added two model-free per-person rankings from the specimen pseudobulk: |log2 CPM
  fold change| and |CPM difference|. The independent check uses the *other* cohort's DE, so the
  DE fit contains none of the person's cells. The expression-matched random expectation uses
  baseMean deciles of the DE table.
- **`hvg_all` naive expectation** uses the object-level pooled-HVG counts from
  `hvg_check_all_{obj}.tsv`, not the per-fold HVG list, which was not saved. This is an
  approximation; the expression-matched expectation does not depend on it.

#### Problems / caveats found
- **Specimen confound in every "polyp vs own healthy" AUROC.** Each specimen is its own
  processing batch, and polyp status is specimen-level. 18 people have two healthy specimens. With
  them, every score separates two *healthy* specimens of the same person: folded AUROC median
  0.55–0.67 across all runs. In the PCA control with a reference drawn from one healthy specimen
  only, the median is 0.74 (polyp 0.86; polyp beats the second healthy specimen in 14 / 18). So the
  practical floor is about 0.6–0.74, not 0.5. Part of every polyp-vs-healthy AUROC, especially for own-reference scores,
  can be specimen effect rather than polyp biology. The new-cell AUROC (within one polyp specimen)
  is free of this. This affects how the 10-23 and 10-24 AUROCs read too. The numbers are unchanged,
  but their floor is not 0.5.
- **BH at the cell level is all-or-nothing.** Healthy p-values are valid (share ≤ 0.05 pools to
  0.04–0.06). But many polyp cells sit just beyond the healthy bulk rather than in its far tail,
  and BH then rejects nothing for that person. The latent-distance axes rarely produce small enough
  p-values, even where their AUROC is 0.8: at BH 10 % none are flagged in 13–16 of 18 conventional
  tests. The exception is `query all` (7 / 18). In the Cauchy
  combination the weak axis dilutes the error axis, so the combined score is not better than the
  error alone.
- The `query all` scores are not from a healthy-only model. Its reference model saw other people's
  polyp cells (no labels), and the person's `all_` query was fitted on their own polyp cells. Its
  strong numbers should be read as "label-free, own-reference", not "healthy-only novelty".

- **The specimen-level binomial call is not specific.** It calls 17/18 and 14/15 polyps and 0
  held-out healthy halves. But it also calls a second healthy specimen in 5–12 / 17 people
  (`d2_specimen_null.tsv`), because a small specimen shift (4–9 % beyond the 95th percentile) is
  enough for a binomial test with hundreds of cells. A specimen-level decision would need a margin
  (e.g. share > 20 %); I did not set one, because it would be tuned on these data.
- The D4 overlap is not a strong argument for the VAE: a per-person pseudobulk fold change
  rediscovers as many DE hits or more.
- The D3 pooled-HVG 50-PC PCA-kNN is a much stronger baseline than the 10-23 PCA (0.82 vs 0.69,
  conventional). Earlier "VAE vs PCA" comparisons used the weaker baseline.

#### Corrections to earlier numbers
- None of the earlier numbers changes. One reading changes: the 10-23 / 10-24 statement that
  held-out separation is "moderate (0.66–0.78)" was measured against 0.5. Against the
  healthy-specimen floor (~0.6–0.74) it is weaker still. The person-calibrated query scores (0.85–0.95)
  are well above that floor.

## 2026-12-04 — Predict arm: decisions, problems, corrections (written by the arm's agent)

## Predict arm — record (decisions, reasoning, leakage, problems)

Week ending 2026-12-04. Opus subagent, Predict arm (P1–P4) of the final sprint
(`report/12_04_record.md`). No owner input during the run; every decision below is the agent's.
Results: [predict.report.md](12_04_report.md).

### 2026-12-04 — Question and the shape of the answer

Question: does a person's own healthy lining add information about their polyp beyond the average
polyp of other people? Every test below is built so that "no" is a clean, reportable outcome: the
predictor that uses the person is always scored against (i) the population predictor that does not,
and (ii) the same predictor started from a *different* held-out person (pairing-permutation null).

### 2026-12-04 — Design decisions (fixed before any full run)

- **Grouped folds instead of leave-one-person-out (P1–P3).** The swapped-person null needs starting
  cells from a person whose own healthy→polyp pairs were *not* used to train the flow; otherwise
  the flow, which can memorise training people, would push the swap person's cells toward *their*
  polyp, making the swap look worse and the null anti-conservative. So 4 paired people are held out
  together per fold (DIS 5 folds of 4, VAL 3 folds of 4; seeded shuffle, stratified by route, the
  two-route person HTA11_6801 in its own stratum); each held-out person's 3 fold-mates are the
  swapped starts. Cost: each fold trains on 3 fewer people than the 10-23 LOPO run (DIS 16 vs 19,
  VAL 8 vs 11). This also made per-fold scVI affordable (8 refits instead of 32).
- **Everything fitted per fold on training people only:** HVGs (now per fold; the 10-23 run chose
  them once per object on all cells, a small gene-selection leak), PCA / scVI, OT pairs, flows,
  growth, kNN labeller, mean shift, population cells, conditioning PCA and its standardisation.
- **New rung "pop + offset"**: other people's polyp cells, each moved by (mean of the start person's
  healthy cells − mean of that polyp cell's own person's healthy cells). This is the simplest
  predictor that combines the population polyp with the person's own baseline; if the person adds
  anything, the cheapest place to see it is here.
- **Population baseline restricted to paired training people** (so it uses exactly the cells
  "pop + offset" moves). The 10-23 population also used polyp-only donors' cells (e.g. HTA11_1391,
  347, 866-DIS). Slightly weaker baseline than before; noted when comparing counts.
- **Mean shift** = average over training people of (mean polyp − mean healthy) per route, not the
  OT-pair average used on 10-23. Simpler and person-weighted.
- **Energy distance now unbiased (U-statistic, weighted, self-pairs excluded).** The 10-23 V-statistic
  is biased by sample size, and the held-out people range from 79 to 1,500 sampled cells; the
  swap comparison compares predictions of different sizes, so the unbiased form is needed. Values
  are therefore not numerically identical to the 10-23 table; win counts are the comparison.
- **P3 conditioning vector, fixed in advance:** the start person's healthy shares of STM, TAC, GOB
  (published labels on healthy cells — observable from the healthy biopsy alone) and the first 2 PCs
  of the person's mean healthy cell (PCA over training people's means), standardised on training
  people, Gaussian noise sd 0.5 added during training against memorising 8–16 people by their c.
  Same steps, widths and learning rates as the plain flow; no tuning on any held-out person.
- **P2 spaces.** `scvi`: per fold, scVI (donor as batch key; 2 layers, 10 latent, NB, ≤300 epochs,
  early stopping) fitted on training people's cells plus the *held-out people's healthy cells only*.
  The held-out polyps are embedded afterwards with the encoder (scVI's default encoder does not take
  the batch, so the polyp embedding does not depend on the donor label). Leakage: none from the
  held-out polyps; the held-out healthy cells shape the model, which is the realistic setting (you
  have the person's healthy biopsy). `scvi_saved`: the 10-23 latent
  (`derived/person_free/*_latent_scvi_person.npy`) — trained on every cell including the held-out
  polyps and with their donor as a batch, so the held-out polyp has already been used to learn
  what "this person" looks like. Reported only as a sensitivity row; conclusions use `pca` and `scvi`.
- **Swap null statistic:** rank of the own start among own + 3 fold-mates (1 = best). Under the null
  (own start no better than another held-out person's), the rank is uniform; p is one-sided Monte
  Carlo for the mean rank. Also own vs the mean of the swapped distances with a sign test. Caveat:
  ranks of people in the same fold share swap sets, so they are not fully independent.
- **P4 targets.** Besides the requested new-cell share and polyp − healthy shift, the polyp profile
  itself ("polyp_dev", baseline = population mean) is included, because the shift target contains
  −healthy mechanically: a model of the shift from healthy PCs can win just by learning that polyps
  are less person-specific than healthy lining. The pairing permutation (healthy features *and* the
  subtracted healthy both taken from the permuted person) keeps that mechanical part under the null,
  so the permutation p is the valid test for the shift target; raw "ridge beats mean shift" counts
  for the shift are not.
- **P4 pooling:** DIS and VAL pooled within route (18 / 15 units), every feature and target centred
  per object on the training units of that object; the population baseline is the same-object
  training mean. Ridge alpha by efficient LOO on training units only (grid 1e-2..1e3). Features: 5
  healthy state shares, 3 healthy pseudobulk PCs, both. Matched states for the within-state shift:
  ABS, GOB, TAC (≥ 20 cells on both sides), as in the paired DE.
- **P4 pseudobulk ladder:** at pseudobulk level "population + own offset" equals "own healthy + mean
  shift" exactly (same-object training means), so only one of them is reported. Swapped starts are
  all other people of the same object with ≥ 100 healthy cells, including healthy-only people (no
  training leak at pseudobulk level: the mean shift is recomputed without the swapped person).
- **Sensitivity:** "new ≥ 5 %" subsets are evaluation filters only (models not refitted).

### 2026-12-04 — Post-hoc addition: "pop + shrunk offset" (decided after the first PCA run)

The first full PCA run (job 455560, superseded) showed two facts that seemed to conflict. The own
offset beat a swapped person's offset (pop + offset, own better in 27 / 33). Yet the full offset made
the population predictor *worse* (11 / 33). Reading: the healthy deviation carries into the polyp only
partly, so adding all of it overshoots. The obvious test is a shrunken offset, λ × (own healthy mean −
the population cell's person healthy mean). λ is the least-squares slope of training people's
(polyp mean − average) on (healthy mean − average), per route, fitted on training people only and
pooled over dimensions. One scalar per fold and route, with nothing tuned on held-out people. It was
added to P1 (all spaces) and to the P4 pseudobulk ladder. Running jobs 455561 (scVI, 1 fold in) and
455562 (P4, 50 permutations in) were cancelled and everything was rerun (455564–455566), so all
spaces carry the same rungs. Because the rung was chosen after seeing data from the same 33 people,
its p-values (P1 0.035, P4 ladder 0.014) are exploratory. Two things support it: the P4 pseudobulk
version is a separate computation in a separate space and gives the same direction (24 / 33), and λ
is fitted without the held-out people. Neither replaces a fresh cohort.

### 2026-12-04 — Problems met

- `predict_direct.py` test (455558) crashed in the DIS → VAL step: sklearn returned a 1-D prediction
  for a 1-column target. Fixed with a reshape and checked on the login node (seconds) before the full
  run.
- CPU queue saturated by the other three arms (QOSMaxJobsPerUserLimit); the P4 test waited ~10 min.
- DIS → VAL serrated shift with 8 features: inner LOO picked alpha 0.01, the grid floor, on 9 DIS
  units. The VAL prediction then extrapolated (skill −8.7). It is reported as is; the grid was fixed in
  advance and was not widened after seeing this.
- Gene-space own-vs-swap advantage vs scVI: in the leaky saved latent (`scvi_saved`), the own start
  is no better than a swapped start (identity mean rank 2.45 vs 2.5 expected, p = 0.44). Every
  predictor that starts from healthy cells loses to the population badly there (4–7 / 33); the shrunk
  offset is 13 / 33. Not used for conclusions (see leakage note above).

### 2026-12-04 — Corrections / comparisons to earlier numbers

- 10-23 flow (job 338315): flow + growth beat the population in 8 / 33, identity in 23 / 33, right
  route 25 / 33. Under the new design (grouped folds, smaller training sets, unbiased energy
  distance, population restricted to paired training people) these are 12 / 33, 19 / 33 and 26 / 33.
  The direction is unchanged: the flow does not beat the population. Nothing in the 10-23 report is
  wrong; the numbers differ because the design differs.
- 10-24 record (X1, "polyp closest to own normal 21 / 36") is consistent with the swap null here: the
  own healthy start is closer to the own polyp than other people's starts in gene space.

## 2026-12-04 — Map arm: decisions, problems, corrections (written by the arm's agent)

## Map arm — decisions, reasoning, problems (final sprint, 2026-12-04)

Owner of this file: the Map subagent (M1, M2). No owner input was available, so every choice below
was made by the agent before the results were read. Where a choice was revisited after results,
that is said.

### Decisions

- **No GPU rerun.** The saved DestVI outputs (job 338316) already hold per-spot shares for every
  state, both references, and x/y. Everything in M1/M2 is CPU post-processing:
  `scripts/map_analysis.py` with its Slurm wrapper `scripts/map_analysis.sh` (cscc-cpu, 2 CPU,
  8 GB, under a minute).
- **How purity is defined.**
  - The headline is the **ASC + SSC share** ("new-cell share"), because it needs no knowledge of
    the route.
  - Also reported is the **route state's own share** (ASC for TA/TVA, SSC for SSL/HP). Its route
    comes from the section's tumour type, a section-level diagnosis, not from spot labels.
  - The maps (fig28) use own-reference new-cell share, smoothed. This was fixed before looking.
- **Signals oriented a priori, higher = polyp.**
  - CNV is used as is.
  - The absorptive NMF program is negated, because absorptive cells are lost in polyps.
  - The "NMF route program" is SSC for serrated sections and STM for conventional ones, because
    the files carry no ASC program. STM is the nearest program to bottom-up stem expansion.
  - No sign was flipped after seeing AUCs.
- **Threshold rules, both chosen without the section's own labels.**
  1. **Otsu** on all in-tissue spot values of that section (256 bins). It uses no labels at all,
     not even the mucosa/muscle split. Muscle and lymphoid spots therefore take part, as they
     would in practice.
  2. **LOSO**: the median of the Youden-optimal thresholds of the *other* labelled sections. For
     the 3 polyp-only sections, the median over all 4 labelled sections.
  - The marker score is also scored at its a-priori threshold of 0 (as on 10-22).
  - Two-component GMM was not added: one label-free rule is enough, and more rules mean more
    chances to pick a winner.
- **Metrics.** AUC, Dice and balanced accuracy are computed on adenoma vs normal_mucosa spots only.
  Border, muscle and lymphoid spots are left out of these metrics. The share of muscle/lymphoid
  spots called polyp is reported separately as a false-positive check. Sections without normal
  spots get sensitivity only.
- **Smoothing.** Mean of the spot and its 6 hex neighbours, found from array_row/array_col offsets
  (0,±2), (±1,±1), over all in-tissue spots. The 10-22 marker smoothing used 19 nearest spots;
  6 neighbours is the smallest isotropic neighbourhood and follows the plan.
- **Distance.** Euclidean distance on spot centres divided by the section's median
  nearest-neighbour distance (44.8 px for 8270, 90 px for 7319). It is signed: + for
  adenoma/border spots (distance to the nearest normal spot), − for normal spots (distance to the
  nearest adenoma spot). Only 8270_2 and 8270_5 are analysed, because in 8270_1 and 8270_3 the
  normal tissue is a separate piece ≥ 10 spacings away. Near/far cuts are ≤ 2 vs > 5 spacings.
  The 10-23 report used ≤ 3 vs > 10, which leaves 8270_5 with only 4 far spots; > 5 gives it 71.
  Raw values only, because smoothing leaks polyp values across the boundary.
- **"Best signal".** Counted over 8 headline signals: marker, purity own/other, route cell
  own/other, route gene set, CNV, NMF route. The supplementary signals (shared gene set, NMF SSC,
  STM and ABS separately) are in the table but not in the count, to limit picking a winner from
  many.
- **Route call "none".** Both ASC and SSC mean < 0.01 in the adenoma spots. Kept from 10-23.

### Problems and caveats

- **Spots are not independent.** No spot-level p-value is used as a headline. ρ and p in
  `map_distance_summary.tsv` are descriptive.
- **Own reference on 8270_5 is close to empty.** Every spot has ASC + SSC ≈ 0.002, so the
  own-reference AUC of 0.85 is a ranking of near-zero values, not purity. The figure, which uses a
  shared colour scale, shows it as blank. The likely cause: the own reference for 06134 (HP) is
  72 % cells that are not the person's own (own fraction 0.278), and DestVI absorbed the polyp signal into other
  states.
- **The marker Otsu "wins" on Dice are partly an artefact.** The marker score is high on muscle
  and lymphoid spots, where mature-colonocyte genes are absent (z_mature low). Otsu over all
  tissue therefore calls 51–94 % of those spots polyp. The 10-22 rule evaluated mucosa spots
  only. Balanced accuracy and the false-positive column are the fairer comparison.
- **The DIS gene set is not independent on 2 sections.** People 06134 (8270_5) and 01938 (7319_4)
  are paired DIS donors (`derived/pseudobulk/DIS_specimens.tsv`), so their scRNA helped choose the
  signature genes. The gene set's top AUC on 8270_5 should be read with that in mind.
- **The LOSO threshold for DestVI is meaningless when one reference returns all zeros.** This
  happens with other people's cells on 8270_1 and 8270_2. It is reported, not fixed.
- **7319 captures use full-resolution pixel coordinates (spacing 90 px); 8270 captures use 44.8 px.**
  All distances are in spacings, so this does not matter.

### Corrections to earlier numbers

- None needed. The 10-23 DestVI AUCs (own 0.615 / 0.662 / 0.637 / 0.847; other 0.465 / 0.541 /
  0.568 / 0.923), the 6 / 7 and 5 / 7 route calls, and the 10-22 marker 7 / 7 call are all
  reproduced from the saved tables.
- The 10-25 correction (own reference better in 3 / 4 sections by AUC; other reference higher in
  SSC level on serrated sections) is confirmed. It now extends to all 4 serrated sections plus
  7319_4 (conventional), where other people's cells also give the higher ASC share (0.22 vs 0.12).
- The 10-23 "no spread" result for 8270_2 stands. The added 8270_5 numbers show a weak,
  non-specific gradient with the other-people reference only (0.15 near vs 0.10 far). This is not
  evidence for a field effect.

### Unfinished / not done

- No uncertainty interval per section. A spatial block bootstrap would be the right tool and was
  not run. With n = 4 sections, differences under about 0.05 AUC should be read as ties.
- No re-run of DestVI with a larger own reference for 06134; that would need a GPU job.

## 2026-12-04 — Coordinator: four arms merged, extras E1 / E2 started

- All four arms finished (Map, Detect, Core, Predict, in that order) with no jobs left in the
  queue. Their part files were appended to this week's report and record and then removed; the
  coordinator read all ten figures (fig23–fig32).
- Readings that change the final story (details in the arm sections above and in the report):
  - Detect: the gain comes from the person's own healthy reference, not the deep model; two healthy
    specimens of one person also separate (0.55–0.67), so only the new-cell AUROC is free of the
    specimen effect.
  - Predict: the answer is "only a little" — an own-lining offset, about 40 % of which helps
    (exploratory, added post hoc); the polyp − healthy change is not predictable.
  - Map: no single best signal; no field effect; own reference better on AUC in 3 / 4.
  - Core: use the pooled gene sets (358 / 211 / 155); the DIS-only route-specific sets (53 / 68)
    shown in the progress report are not stable under leave-one-person-out.
- E1 and E2 (logged above) start now, one Opus agent each, writing to `report/extra_parts/`.

## 2026-12-04 — Second round of extras F1–F4 (owner: "what other experiments can we do; any results are acceptable")

Owner asked mid-run what else this dataset supports. Coordinator's list, from the data actually
held (KNOWLEDGE.md), and the choice of what to run now. E2 finished (negative); E1 still running.

Run now, one Opus agent each, parts in `report/extra_parts/`:
- **F1. Driver mutations (the parked "Landmarks" step, without Synapse).** The OSF WES MAF
  (`MAP.<donor>_polyp`) is anonymous. Coverage of our scRNA people is unknown — check first; then
  APC / BRAF / KRAS / others per polyp against route, new-cell share and the Wnt / gastric scores.
- **F2. Does cancer look like either route?** 7 carcinoma specimens in DIS/VAL (untyped), the OSF
  `abnormal_epithelium` object (MSS 2,434 / MSI 272 cells) and the carcinoma Visium captures in
  `ST_master` typed by `WES/master_depth15_clinicalData.txt` (MSS 48 / MSI 37): score the pooled
  conventional-only / serrated-only / shared gene sets; expectation from the textbook is
  MSS ↔ conventional, MSI ↔ serrated.
- **F3. The neighbourhood around the epithelium.** Non-epithelial object (10,696 cells): immune and
  stromal composition and programmes, polyp vs healthy, by route (Chen 2021 reports a cytotoxic
  microenvironment in serrated polyps); plus what the Visium spots next to polyp spots contain.
- **F4. Change inside the ordinary cell types.** Within-state paired DE (ABS, GOB, TAC, STM): is the
  route signal only the new cells, or do the polyp's ordinary cells change too? Plus the published
  k = 30 NMF programmes scored per route (PLAN items 2 and 3).

Listed, not run now: TA vs TVA and polyp-to-polyp heterogeneity; sex / ethnicity effects; ordering
of ASC along the stem axis; spatial cell–cell signalling. MxIF stays out (images only, no tables).

## 2026-12-04 — Extra E1: decisions, problems (written by the experiment's agent)

### 2026-12-04 — Extra E1: decisions, reasoning, problems (written by the E1 agent)

Question: does a person's **healthy** lining alone tell which route (conventional TA/TVA vs serrated
SSL/HP) their polyp took? No owner input during the run; every decision below is the agent's.
Code: `scripts/extra_route_from_healthy.py` (+ `.sh`), figure `scripts/make_extra_e1_figure.py`.
Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_e1/`.

#### Cohort decisions

- **Unit = person.** Healthy = all `normal` specimens of that person, summed (counts and cell-state
  counts). Polyp cells of the classified person are never read: the only polyp data used anywhere are
  the training people's polyps, and only by the in-fold gene-set model (`gs_fold`).
- **HTA11_6801 dropped from every fit** (VAL, sigmoid, TA + SSL with one shared healthy lining): its
  label is ambiguous by construction. It is scored afterwards by the models fitted on all 32 others
  (`e1_6801.tsv`), descriptively only.
- **Minimum healthy cells = 50, not 100 as in Predict P4.** This keeps HTA11_6182 (VAL, TVA, 50
  healthy cells), giving 18 conventional / 14 serrated = 32 people. Sensitivity `POOL_min100` drops it
  (31 people). Minimum polyp cells = 50 (only used to assign the route label).
- Site grouping fixed before any run: proximal = cecum ("hepatic cecum"), ascending, hepatic flexure,
  transverse; distal = descending, sigmoid, rectum (splenic flexure boundary; no splenic-flexure label
  exists in the data).
- **The data do not show the strong "serrated = proximal" confound the plan assumed.** Route × site
  (32 people): proximal 11 conventional / 6 serrated, distal 7 / 8. The serrated group mixes HP
  (mostly distal: sigmoid, rectum, descending) and SSL (mostly proximal). Site predicts *HP vs SSL*
  (Fisher OR 14, p = 0.09, 14 people) far better than it predicts route (Fisher p = 0.48, Cramér's V
  0.18; seven-level tissue χ² p = 0.61). Sex is the stronger nuisance: 4 / 18 conventional vs 7 / 14
  serrated are female (Fisher p = 0.14). Source `e1_site_assoc.tsv`.

#### Model decisions (all fixed before the first run; no hyperparameter was tuned)

- L2 logistic regression with `class_weight="balanced"`, fixed C per model: 1 for ≤ 10 features,
  0.1 for the 50-gene model, 0.01 for the 2,000-gene model ("strongly regularised"). With n = 20–32
  an inner CV for C would be noise, so none was run.
- Features: (a) CLR of the 9 healthy cell-state shares (pseudocount 0.5 cells; includes the few
  ASC / SSC cells that the authors' labels put in healthy specimens — they are still healthy-specimen
  data); (b) healthy pseudobulk log2(CPM + 1), 2,000 genes picked inside each fold by training
  healthy mean (MT-/RPL/RPS out), used as 5 PCs, as all 2,000 genes (fitted in the exactly equivalent
  SVD-rotated basis for speed — the L2 penalty is rotation-invariant), or as the top 50 by in-fold
  Welch t (supervised selection inside the fold); (c) gene-set scores in healthy lining.
- (c) was done **both ways**: `gs_pooled` uses the Core C1 pooled conventional- / serrated-specific
  UP sets (132 / 140 genes found) — **not held out**, those sets were defined on these same people's
  polyps vs their own healthy; `gs_fold` redefines the sets inside every fold from training people
  only (one-sample t of polyp − healthy log-CPM shift per route over the 5,000 most expressed genes;
  top 100 by t_route − t_other with t_route > 2), and is redone inside every permutation.
- Cohort batch: every feature is centred per cohort on that cohort's training rows; in DIS → VAL the
  VAL rows are centred on themselves (inputs only, no labels).
- **Site control, three ways:** (1) site-only baselines (seven-level tissue, proximal/distal), plus
  sex-only and cohort-only; (2) `r_` models — features residualised on effect-coded tissue + cohort,
  fitted on training rows only; a test person whose tissue is absent from training gets the grand
  mean; (3) a null that shuffles route **within cohort × tissue strata** (keeps the route–site
  association, so anything that works only through site keeps its score under this null). Plus
  evaluation inside the proximal and inside the distal people only (both routes present in both).
- Nulls: 1,000 permutations each, global (route shuffled within cohort) and within-site; the whole
  leave-one-out loop, including in-fold gene selection and in-fold gene sets, is refitted per
  permutation. DIS → VAL nulls permute the DIS (training) labels only. Bootstrap: 2,000 resamples of
  people over the out-of-fold predictions.
- **Primary tests, declared here before reading the 1,000-permutation results** (the 20-permutation
  `--test` run had already printed numbers; it was a code check and nothing was changed after it except
  adding the association table and two null summary columns): POOL, within-site null, models `comp`,
  `pb_pc`, `pb_genes`, `gs_fold` (4 tests; Bonferroni 0.0125). Everything else is secondary.

#### Problems and how they were handled

- **Leave-one-out chance is below 0.5.** Removing a person shifts the training share of their class
  (and of their site), so with no signal the out-of-fold prediction anti-correlates with the held-out
  label. Extreme case: the cohort-only model scores AUROC 0.00 (DIS 11/9, VAL 7/5; leaving out a
  serrated person always lowers that cohort's serrated share). Site-only and sex-only models are biased
  the same way (pooled global-null medians: site7 0.44, site2 0.29, sex 0.28), so their raw AUROC
  (~0.35–0.40) does **not** by itself mean "site carries no information"; the non-CV association tests
  above carry that statement. For the expression models the bias is small (null medians 0.46–0.49).
  All p-values come from nulls run through the identical procedure, so they are valid; the figure
  shows each model's own null band.
- **Multiplicity.** 105 model × analysis rows (cohort-only excluded) × 2 nulls = 210 one-sided tests;
  ~10 would pass p ≤ 0.05 by chance. 7 did (5 distinct model × analysis pairs, listed in the report). None is a
  primary test, none passes any correction, and none replicates in a second analysis. Treated as noise.
- **Below-null AUROCs are not a hidden "opposite" signal we can use**: DIS site-residualised gene-based models
  sit at 0.19–0.24 (lower-tail p ≈ 0.06–0.10 against null medians ≈ 0.48), and the same
  models in VAL sit at 0.63–0.74; the direction does not hold across cohorts.
- Gene table: per-gene OLS on all 32 people, 2,000 most expressed genes; minimum FDR 0.99 with or
  without site, so no gene list is reported as a finding. The top rows are in the report for
  completeness only.
- Run: test job 455610 (20 permutations, 111 s), full job 455616 (1,000 permutations, 8 CPUs,
  2,361 s). The `_test` files stay in the output folder as the code check; the figure uses only the
  full-run files. The figure was checked by eye; the first draft clipped "hepatic flexure" and put a
  meaningless within-site tick on the site-only rows (that null keeps site, so it equals the observed
  value); both fixed.
- The within-site null is coarse in small sets: in VAL (12 people) and in DIS → VAL many cohort ×
  tissue strata hold one person, so few distinct permutations exist; site-only models score exactly
  their observed AUROC under it (sanity check: the null keeps site).
- Leave-pair-out AUROC (the usual fix for the leave-one-out bias) was considered and not run: ~250
  folds per fit × 1,000 permutations × 2 nulls was out of proportion for an extra; the permutation
  null already calibrates the p-values.
- `sacct` is down; job state was read from `squeue` and the logs.

## 2026-12-04 — Extra E2: decisions, problems (written by the experiment's agent)

### 2026-12-04 — Extra E2: label-free healthy-reference anomaly score on Visium spots (record)

Question: can a score that only knows what healthy lining looks like find the polyp in tissue?
The Detect idea moves from single cells to Visium spots. The pathologist outline is used only to
judge the score.

#### Pre-declared design (written before the first run)

Unit = section. Metrics are reported per section. AUC is computed on the 4 sections with
`normal_mucosa` spots (8270_1, 8270_2, 8270_3, 8270_5). The 3 polyp-only 7319 sections are
scored too, but get only per-annotation summaries.

Shared spot space for every reference:
- Gene universe = genes present in all 7 Visium sections and in the DIS, VAL and non-epithelial
  scRNA objects (first occurrence of a duplicated symbol).
- Spots and reference units are log-normalised to 10^4 over the universe genes.
- 2,000 HVGs are chosen on the reference units only (Seurat flavour, MT-/RPL/RPS out,
  `next_common.pick_hvg`), then z-scored with reference statistics and clipped at ±10.
- 30 PCs are fitted on 80 % of the reference units. The other 20 % are held out to measure shift.

Scores (higher = less like the reference):
- `knn`: mean distance to the 15 nearest reference units in the 30-PC space.
- `knn_adj`: log `knn` minus a linear fit of log `knn` on log spot depth. The fit uses the
  held-out reference units only, so no labels enter it.
- `recon`: norm of the z-vector residual off the 30-PC subspace / sqrt(genes). This is the
  "small healthy-only model": a linear autoencoder. D3 showed PCA is about as good as the VAE,
  and a GPU scVI model on ~800 spots is not worth the queue. **Decision: no scVI model in E2.**

References:
- **R1, other sections' normal spots** (leave-one-section-out). For a labelled section, the
  reference is the `normal_mucosa` spots of the other 3 labelled sections. For a 7319 section,
  it is the normal spots of all 4.
  - Normalisations: `plain` (reference mean/sd); `centred` (each section, the reference sections
    included, is centred on its own all-in-tissue-spot mean, so no labels are used for that
    centring; reference sd).
- **R2, healthy scRNA cells as pseudo-spots.**
  - Each pseudo-spot sums 10 cells: 4–9 healthy epithelial cells (uniform) from one person, plus
    the rest drawn from the pooled non-epithelial cells of `NL` specimens (all people, 3,918
    cells; healthy, so this does not leak polyp information).
  - The sum is binomially thinned to a depth drawn from the scored section's in-tissue spot
    depths. That uses all spots, not labels.
  - 1,500 pseudo-spots per section and reference.
  - `own`: epithelial cells of the section's person.
  - `other`: one random other person of the same scRNA object per pseudo-spot, among people with
    ≥ 50 healthy cells.
  - Normalisations:
    - `plain`;
    - `centred` (pseudo-spots and section each centred on their own mean);
    - `offset`: a per-gene platform offset added to the pseudo-spots in log space. The offset is
      the mean, over the *other* labelled sections, of [mean of that section's normal spots −
      mean of that section's pseudo-spots of the same kind]. It is learned with labels, but only
      from other sections.
- **R3, within-section, no external reference** (negative control: "any structure separates
  tissue types"). Use the section's own HVGs, z-scored on the section, and 30 PCs.
  - `local`: kNN distance to the other spots of the section (density outlier).
  - `mode`: k-means k = 5, kNN distance to the largest cluster.
  - `median`: distance from the median PC vector.
  - `lowrank`: residual off the top 10 PCs.
  - The sign of these scores cannot be known without labels. Both the AUC and the folded
    max(AUC, 1 − AUC) are reported.

Primary score per reference, fixed now:
- R1 = `knn`, `plain`.
- R2 = `own`, `knn`, `offset`. `own` mirrors the Detect lesson; `offset` is the only
  normalisation that addresses the platform shift without centring on a polyp-heavy section.
- R3 = `local`.

Every other combination is reported as secondary. If one of them is quoted as "best", it is
labelled post hoc.

Shift measurement (R1, R2):
- `shift_ratio` = median score of the section's normal spots ÷ median score of held-out
  reference units.
- `auc_normal_vs_ref` = AUC of the normal spots against the held-out reference units. 0.5 means
  the healthy spots of the scored section look like the reference; 1 means the platform or
  section shift alone separates them.
- `flag95_*` = share of each annotation above the 95th percentile of held-out reference units
  (the conformal-style flag rate of D2).

Other metrics:
- `auc_epi` (adenoma vs normal_mucosa) and `auc_all` (adenoma vs normal + muscle + lymphoid).
  Both raw and smoothed with `map_analysis.smooth` (mean of spot + in-tissue hex neighbours).
- Median within-section percentile of the score per annotation.
- Spearman ρ of score with spot UMI count, over all spots and within normal spots.

Seeds: one RNG per section, from crc32 of the capture name, so the test and full runs agree
on the shared sections.

#### Facts found while setting up

- **HTA11_10711 (8270_2) has no healthy cells in scRNA** (473 conventional, 0 normal; also
  0 NL non-epithelial). R2-`own` is therefore undefined for 8270_2: 3 of 4 labelled sections
  have an own reference.
- Healthy epithelial cells per person: 7862 1,641; 7663 2,993; 6134 496; 8622 2,999;
  1938 202. Pseudo-spots for 1938 and 6134 reuse cells heavily (about 10k draws from
  202 / 496 cells).
- Non-epithelial NL cells are few (3,918 in total; 2 for 6134, 0 for 10711), so the
  non-epithelial part is pooled over people. There is no smooth-muscle reference cell type, so
  muscle spots are expected to look anomalous to R2.
- Visium sections have different gene lists (19,143–19,320 genes), hence the intersection.

#### Changes after the test runs (in order; all decided before the full run 455626)

1. **Test 455614** (300 pseudo-spots, 3 sections) ran cleanly. Two problems showed up:
   - Scores tracked spot depth strongly (|ρ| up to 0.9, sign differing by section).
   - Normal and polyp spots differ in depth within a section (8270_5: normal 8,947 vs adenoma
     4,116 UMI).
   - The pre-declared `knn_adj` did not remove this.
   - **Decision:** add a depth-equalised twin (`__eq`) of every score. Every spot, reference
     spot and pseudo-spot is binomially thinned to one depth D = the section's 25th-percentile
     spot depth. Spots below D are not scored.
   - D is label-free. It was chosen after seeing the depth correlations and the test AUCs, so
     `__eq` is a post hoc variant, reported next to the pre-declared primaries, not instead of
     them.
   - Also fixed: `shift_ratio` for the log-scale `knn_adj` is now exp(median difference).
2. **Test 455617** (with `__eq`): the AUCs collapsed to about 0.5. The question became whether
   the distance idea can work on Visium spots at all.
   - **Decision:** add R0, a label-using ceiling. A random half of the section's own normal spots
     is the reference, and AUC is computed on adenoma vs the other half.
   - **Test 455619:** R0 gave 0.45 on 8270_1. Even the ideal healthy reference fails there.
3. **Decision:** add one post hoc space sensitivity check, log-normalised HVGs centred but not
   unit-scaled (`*unscaled*`), for R0, the R1 / R2 primaries and R3 `local`.
   - Reason: z-scoring 2,000 HVGs at ~1,000 UMI may amplify noise from sparse genes.
   - **Test 455621:** no rescue. Then the full run.
4. No reference choice was tuned on the labels.
   - The primaries stayed as declared.
   - The "best of 55 variants" in the report is explicitly post hoc.
   - The figure shows the primaries, not the best variants.

#### Problems and notes

- **8270_2 has no R2-own reference** (10711 has no healthy scRNA cells). The R2-own offset for
  the other sections is learned from 2 sections (8270_1 / 8270_3 / 8270_5 minus the scored one).
- **Pseudo-spot depth.** Before thinning, the pseudo-spots are 10–40× deeper than the spots
  (scRNA median 5.6k–9.1k UMI per cell). Thinning matches the depth distribution, but not
  cell-type composition: there is no smooth muscle or fibroblast-rich stroma at the right share.
  - The R2 recon axis separates even normal spots from pseudo-spots completely (auc_normal_vs_ref
    0.95–1.00).
  - The R2 kNN axis is much less affected (0.41–0.66).
- **The per-gene platform offset is small.** Mean |offset| over the HVGs used is 0.07–0.15
  log units (job log). It did not change the kNN AUC materially (plain 0.50–0.57, offset
  0.48–0.53 for R2-own).
- **R1 eq reference size.** On 8270_3 and 8270_5, the depth threshold D (3,167 / 3,689 UMI)
  removes most normal spots of the shallow 8270_1 / 8270_2. The R1 `__eq` reference shrinks to
  203 / 235 spots, all from the deep sections.
  - R1 `__eq` on 8270_5 (0.19 raw) is therefore essentially "distance from 8270_3's normal
    spots".
- **R0 smoothing.** For R0, the reference half is set to NaN, and smoothing averages only the
  scored neighbours.
- **Binomial thinning.** It gives depth ≈ D ± sqrt(D), not exactly D.
- **The R3 sign is arbitrary by design.** Folded AUCs are reported alongside.
- **Interpretation.** This is a negative result for spot-level, label-free, distance-based polyp
  detection.
  - The R0 ceiling indicates it is a property of Visium spots (mixtures, low depth, heterogeneous
    normal mucosa), not of our reference choice.
  - The M2 conclusion stands: marker genes / own-reference DestVI / route gene sets map the polyp
    (AUC 0.57–0.99).
- **Not done:**
  - No scVI / VAE model: the decision was made upfront, and the R0 result makes it unlikely that a
    nonlinear model of the same healthy spots would help.
  - No conformal / BH flagging per spot.

## 2026-12-04 — Extra F1: decisions, problems (written by the experiment's agent)

### 2026-12-04 — Extra F1: decisions and problems (driver mutations vs route)

Results are in `f1.report.md`. Scripts: `scripts/extra_drivers.py`, `scripts/make_extra_f1_figure.py`.
Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_f1/`. Figure: `figures/fig35_drivers.png`.

#### Data fetched
- From anonymous OSF hftq2 (md5 checked against `record/006_feasibility/osf_hftq2_inventory.tsv`)
  into `/nfs-stor/yuqi.lei/HTA11/data/osf_hftq2/WES/`: `pseudobulk_depth15_maftools.maf` (50 MB),
  `LCM_depth15_maftools.maf` (42 MB), and the small summary/clinical files. Nothing went into $HOME.
  Neither MAF adds a polyp. The LCM file is the 84 ROI samples. The "pseudobulk" file holds the same
  97 samples as `master` with renamed columns (`VAF`, `Alt_allele_depth`). All analysis uses `master`.

#### Decisions
- **Unit = person** for the route tests. HTA11_8622's two SSLs and PAT71397's bulk + 4 ROIs each
  count once ("any sample of the person").
- **The non-HTA11 polyp (WD86055, PAT71397) is included** in the mutation × route table. It has a
  route label in the WES clinical data. It is excluded from every scRNA and Visium step (no data).
- **Driver definition and call threshold (≥ 4 alt reads, VAF ≥ 0.05)** were fixed before looking at
  scRNA. The threshold was chosen because most MAP calls sit below VAF 0.05 (96 % in 01938). One
  call fell below it: a third APC frameshift in 01938 (3 reads). It changes nothing.
- **VAF is recomputed as `t_alt_count / t_depth`.** The MAF's `AF` column is missing for some rows.
- **Hotspot codons are matched over all RefSeq transcripts in `AAChange.refGene`.** First pass used
  `aaChange`, the first-listed transcript, and found almost no TP53 hotspots in the MSS cancers.
  The cause was the TP53 annotation: it uses a short isoform offset by 132 codons (R273C appears as
  p.R141C, R248W as p.R116W). Fixed. The polyp table did not change; carcinoma TP53 hotspots went
  0 → 3 people. TP53 is still low for MSS cancers (4/12 people with any TP53 driver). Most likely
  ROI depth limits sensitivity. This was noted but not pursued, as it is not F1's question.
- **Matched normal, not tumour-only:** inferred from `NALOD`/`NLOD` in every INFO field. Mutect2
  writes these only with a normal sample.
- **Gene-set scores** use the pooled route-compare categories with the up direction only
  (conventional-specific & log2FC_conv > 0: 132 genes; serrated-specific & log2FC_serr > 0: 140).
  The score is the mean per-gene z of log2 CPM within object, polyp minus own healthy. These sets
  were defined on the same people, so score vs route is circular. Only genotype vs score is new.
- **Purity comparison at person level** (n = 4). The first pass counted 8622 twice (two Visium
  polyps, one scRNA value). Replaced by person-level max VAF and an exact permutation p
  (24 permutations).
- **Visium "purity"** = mean DestVI ASC + SSC share (own reference, `new_same`) over adenoma spots,
  as defined in `scripts/map_analysis.py`.

#### Problems and caveats
- **HTA11_6801** (TA that looked serrated) has no WES, so the planned discordance check cannot be
  run on that person. No other WES person is discordant.
- **MAP.06134 (HP)** is a low-depth outlier: median depth 27, 1,338 calls, VAF centred near 0.14.
  Its driver-negative status and burden are not trustworthy.
- **Same tissue piece?** The WES (`MAP.*`), Visium and scRNA specimens share a person and lesion
  type. Specimen-level identity between assays is not recorded in what we hold. 8622 has 2 polyps
  in each assay, but the A/B ↔ scRNA 1011/1021 pairing is unknown. Both carry BRAF V600E, so this
  does not matter for genotype.
- Bulk calls say nothing about which cells carry a mutation. Nothing is claimed beyond
  "present in the bulk polyp DNA at this VAF".
- Not done: no attempt to check coverage at BRAF codon 600 or KRAS codon 12 in 7663/6134. That
  needs the BAMs (dbGaP Level 1/2, out of scope).

## 2026-12-04 — Extra F2: decisions, problems (written by the experiment's agent)

### 2026-12-04 — Extra F2: decisions, problems, corrections (written by the F2 agent)

No owner input during the run, so every choice below is the agent's. Choices were fixed before
the scores were read unless the entry says otherwise. Results: `f2.report.md`.

#### Decisions

- **Gene sets: the Core C1 pooled sets** (`route_compare_POOL_all.tsv`), all genes, signed by the
  route's own log2FC. The top-50 cap of `visium_scoring.py` was not used; the full sets are less
  open to picking.
- **One headline quantity, fixed in advance: route score = conventional-only-up − serrated-only-up.**
  Down sets and shared sets are reported as secondary. The serrated-only-down set has only 15 genes
  and is not interpreted.
- **"Looks like route X" cut, fixed in advance:** the midpoint between the two polyp-route medians,
  scored the same way in the same data. Applied per dataset:
  - scRNA: −0.03;
  - abnormal object: −0.155;
  - Visium: −0.087, and −0.058 after thinning.

  The polyp references are in-sample in scRNA, because the sets come from those polyps. They are
  partly in-sample in Visium and the abnormal object: DIS donors 01938 and 06134 helped build the
  sets.
- **scRNA scoring:**
  - specimen pseudobulk log2(CPM+1) minus the person's own healthy mean where it exists, else the
    object's healthy mean;
  - the set score is the mean change over the set's genes (interpretable as a mean log2 change);
  - a threshold-free second read is the Spearman ρ of the carcinoma's change with each route's
    polyp log2FC over the 366 route-specific genes.
- **Stem / mature axis:** recomputed per carcinoma cell from `raw/X` (h5py, in Slurm) with the same
  marker genes and formula as `crypt_axis_scores.py`, then appended to the existing per-cell tables.
  Per-specimen *means* are reported next to medians, because cell medians are 0 for most groups
  (sparse markers).
- **Abnormal object and Visium scoring:** scanpy `score_genes` after `normalize_total` + `log1p`,
  as in `visium_scoring.py`. It uses expression-matched control genes, which makes it fairly robust
  to depth.

  The depth check is explicit binomial thinning of every spot to 1,000 UMI, then rescoring. Spots
  below 1,000 UMI are dropped from that check: 0–21 % of carcinoma spots per capture; 48 % in
  polyp capture 8270_1.
- **Visium unit = person** (mean over that person's captures); captures are reported as a
  secondary unit. Lesion spots = `carcinoma` only. `carcinoma_border` / `carcinoma_edge` are
  excluded. Polyp captures use `adenoma`.
- **Relative-to-normal was planned as the primary Visium score but cannot be used.** Only 5
  carcinoma captures have ≥ 10 `normal_mucosa` spots, and all 5 are MSS. The headline therefore
  became the absolute score, backed by the thinning, IFN-removal, site and random-set checks. This
  was decided after the inventory and before the MSS/MSI comparison was run.
- **"Proximal"** = cecum, ascending, hepatic flexure, transverse. Transverse is counted as proximal:
  2 MSS people are transverse, and they make the proximal-only test harder, not easier.
- **Two abnormal-object specimens typed through the non-epithelial object:**
  - WD69753 → MSI, from `HTA11_99999965062_69753` = MSI-H;
  - WD79442 → MSS, from `HTA11_99999970781_79442`;
  - WD69814 was **not** typed. The non-epithelial object has specimen `…65104_69815` (MSS), a
    different specimen number, so the match is not safe.

  Results are shown with and without the two recovered labels.
- **Added after the main Visium result:**
  - the per-gene table and the expression-matched random-gene-set null (`genes` mode). Without the
    null, the AUROC of 1.00 might just reflect how different MSS and MSI transcriptomes are;
  - the MLH1 / EPM2AIP1 proxy (`mlh1` mode), to try to type the 7 scRNA carcinomas.

  Both are labelled as post hoc checks in the report.
- **Bootstrap intervals** use 2,000 resamples of people within each group. With complete
  separation the interval collapses to 1.00–1.00, so the exact MWU p (1.2e-5) is quoted alongside.

#### Problems met

- **The 7 UNC scRNA carcinomas cannot be typed.** The suggested route was the non-epithelial
  object's MSS/MSI labels for the same people, and it does not work. The 7 MSS/MSI-H donors there
  (`HTA11_99999965062`, `…65104_69815`, `…70781`, `…71662_82457`, `…73458_83798`, `…73899_84307`,
  `…74143_84620`) are different people. They are the Visium / abnormal-object PAT people (71662,
  73458, 73899, 74143 match the WES `PAT` ids). The 7 UNC donors appear there only as `NL` cells.

  The MLH1 proxy did not rescue this:
  - MLH1 separates MSS/MSI only at AUROC 0.79 in Visium;
  - MLH1 shows no loss in any of the 7;
  - EPM2AIP1 is low in 2 of the 3 serrated-like carcinomas but is noisy.
- **Carcinoma Visium captures were not downloaded.** 41 `ST_master` files (4.93 GB) were fetched
  to `/nfs-stor/yuqi.lei/HTA11/data/osf_hftq2/ST_master/`, md5-checked (job 455670, ~6 min). The
  list was built from the existing OSF inventory: `derived/extra_f2/osf_carcinoma_download_list.tsv`.
  `download_osf_subset.sh` was not edited; the download loop is a mode of `extra_cancer_routes.sh`.
- **Two captures are smooth muscle only:** `8578_1_WD33473` (MSS, PAT15211) and `8578_1_WD33474`
  (MSI, PAT01586). Their people drop out, so Visium has 11 / 9 people, not the WES 12 / 10.
  `8578_4_SR00001` is a normal-only section (`Tumor Type` NL) with no WES row; it is not used.
- **The first full run crashed in the abnormal step.** `df.groupby(...).axis` hits pandas'
  `GroupBy.axis` attribute. It was fixed with `["axis"]` and the abnormal and Visium steps were
  rerun (455683, 455684). The scRNA tables from 455682 are final.
- Test mode's capture filter `8270_1` also matched 8270_10–12. This was harmless.
- `sacct` is down, so job states come from `squeue` and the logs. The CPU queue was shared with
  F3 and F4.

#### Corrections / notes for KNOWLEDGE.md (for the coordinator; this agent did not edit it)

- **The abnormal object's `X` is integer-valued** (max 1,744, row sums 124–57,405) on 16,464 genes.
  KNOWLEDGE.md says "X is not raw counts". The values are counts, but over a filtered gene list, so
  library sizes are not the full raw library sizes. Usable with within-object normalisation.
- **The non-epithelial object's MSS / MSI-H people are not the 7 UNC carcinoma people.** They are
  the people of the OSF spatial / abnormal-object cancer cohort. KNOWLEDGE.md's "MSS and MSI-H
  appear only in the non-epithelial object, at 5 and 2 donors" is right, but those donors cannot
  type the UNC specimens.
- **Visium cancer cohort on OSF, now downloaded:**
  - 39 carcinoma captures over 22 people (MSS 12 / MSI 10); 37 captures / 20 people have
    `carcinoma` spots;
  - only 5 MSS captures (0 MSI) have normal-lining spots;
  - 9 sections hold adenoma spots next to carcinoma;
  - one more TA/TVA polyp section (`6723_4_WD86055`) comes from an MSS cancer patient (PAT71397).
- `obs["CIN Status"]` disagrees with the WES MSI label for 3 people (PAT73458, SG00001, SG00002
  read "CIN+"). The WES label was used, and it matches `obs["Tumor Type"]` in 39 / 39 captures.

#### Unfinished

- No spatial block bootstrap. Spots are summarised per capture and person, so it is not needed for
  the headline.
- The adenoma-inside-carcinoma-section comparison is descriptive only (9 sections, small spot
  numbers at borders).
- The 41 untyped `MPP…` specimens in the abnormal object were not used. Their type and person are
  not in `obs`.

## 2026-12-04 — Extra F3: decisions, problems (written by the experiment's agent)

### 2026-12-04 — Extra F3: decisions, problems (written by the F3 agent)

No owner input was available. Every choice below was fixed before the class or route comparisons
were read, unless it says otherwise.

#### Decisions

- **Data used:** `vanderbilt_dis_val_non_epithelial.h5ad`, read with h5py.
  - `raw/X` holds integer counts (checked). `X` is a dense normalised float matrix and was not used.
  - The object has only 7 coarse `Cell_Type` labels, so NK cells cannot be separated from T cells.
    The report says "T/NK".
- **Cytotoxic call:** fixed from the overall T-cell distribution only.
  - A T-labelled cell is cytotoxic if it has ≥ 2 UMIs over GZMA GZMB GZMH PRF1 NKG7 GNLY. That is
    45.5 % of all T/NK cells.
  - CD8 = CD8A or CD8B ≥ 1 UMI (39.6 %).
  - GZMK is absent from the gene list, so it was dropped from the call. It stays listed in the
    programme and is skipped as missing.
  - The threshold was chosen on all T cells pooled, before any class was split.
- **Unit = person × class.** All specimens of one person and one class are pooled. Pooling cells is
  better than averaging specimen shares when specimens hold 1–50 cells.
  - Minimum 20 non-epithelial cells per unit, as the task suggested.
  - Programme scores need ≥ 10 cells of the compartment.
  - Person 6801 (both routes) does not reach 20 cells on both sides, so no person enters both
    route groups at this threshold.
- **Programme score:** mean log2(CPM + 1) over the genes, taken from the unit's compartment
  pseudobulk. It is simple and is read only as a paired difference.
  - Gene lists were fixed a priori: cytotoxic, exhaustion, interferon, MHC-I, MHC-II, fibroblast
    activation, lymphoid. They are in the script header.
  - The lymphoid list was added as the follicle positive control.
- **Epithelial side:**
  - Core's `pooled_specimens.tsv` units (object|donor) and the ≥ 30-cell rule. This gives
    19 / 15 paired units, consistent with the Core arm.
  - The gene-level lookup reuses Core's pooled DE rather than refitting.
- **Tests:**
  - Wilcoxon signed-rank on per-person deltas within route.
  - Mann–Whitney on conventional vs serrated deltas.
  - BH within each table.
  - Descriptive only; no headline rests on a single p.
- **Visium:**
  - Only HTA11 polyp captures (`*HTA11*_master.h5ad` with Tumor Type TA/TVA or SSL/HP).
  - Spot scores with `score_genes` as in `visium_scoring.py`.
  - Distance is signed to the polyp boundary. Polyp = adenoma + adenoma_border; the outside is all
    other in-tissue spots, not just normal mucosa, so all 6 sections with outside tissue can
    contribute.
  - Edge ≤ 2 vs core > 4 spacings inside; near ≤ 2 vs far > 5 for normal mucosa, matching the Map
    arm's cuts.

#### Changes made after seeing the test run (not after seeing route results)

- **Region pseudobulk added for Visium.** The test on 8270_2 showed that the per-spot cytotoxic
  score does not even separate lymphoid follicles (AUC 0.51). The genes are too sparse at about
  1,300 UMIs per spot. Summed UMIs per 10k per region became the Visium readout, with UMI counts
  reported beside it.
- **Epithelial per-cell check added.** The first full epithelial pseudobulk result (cytotoxic genes
  up in serrated, 13/15) needed a source check. Cytotoxic transcripts in an epithelial object can be
  IEL doublets or ambient RNA. The check reads `raw/X` in 5,000-row chunks inside the Slurm job and
  never on the login node. It is reported as a mechanism check, not a new test of the claim.
- **Per-epithelial-cell density measures added.** These are non-epithelial, T/NK and cytotoxic T/NK
  cells per epithelial cell of the same specimens. The task asked for the epithelial denominator.
  They are flagged as biased by sorting/QC.

#### Problems

- **Job 455678 failed at Visium** with `KeyError: 'MSS'`. ST_master grew from 7 to 45 captures
  on 2026-12-04 09:21–09:27; the F2 agent most likely downloaded the carcinoma captures.
- **Job 455681 picked up a non-HTA11 polyp capture** (`6723_4_WD86055`, Heiser cohort). Fixed by
  globbing `*HTA11*`. Job 455686 is the run of record; its non-Visium outputs are identical to
  455678's.
- `sacct` is down; jobs were followed with `squeue` and the logs.
- Person 6310's healthy unit has only 10 T/NK cells and 0 cytotoxic cells. This makes the T/NK
  cytotoxic programme delta +5.4 log2 for that person, an outlier caused by a near-empty
  denominator. Medians and signed-rank tests are robust to it; it is visible in the paired deltas
  table.
- The non-epithelial object is a small, processed remainder: 2.6 % of the epithelial count in
  healthy specimens. Shares inside it are interpretable; densities only as a proxy.

#### Corrections / relation to earlier numbers

- No earlier F3 numbers exist. The Core pooled DE already listed GZMA and GNLY as
  "serrated-specific" (`route_compare_POOL_all.tsv`). F3 shows the same at programme level and
  per person (13/15), and locates it in thinly spread epithelial-cell reads.

#### Unfinished

- No ambient-RNA correction (SoupX needs the empty droplets, which we do not hold). So the
  epithelial cytotoxic signal cannot be assigned to real cell contacts.
- No sub-clustering of T/NK into CD8 / NK / γδ beyond the marker calls.
- MxIF (CD8 staining) would be the right tissue test of Chen's claim, but it exists as images only.

## 2026-12-04 — Extra F4: decisions, problems (written by the experiment's agent)

## Extra F4 — decisions, reasoning, problems (written by the F4 agent, 2026-12-04)

No owner input during the run; every decision below is the agent's. Results:
[f4.report.md](12_04_report.md). Plan: `report/12_04_record.md` (F4) and `PLAN.md` "Status at
2026-10-19" items 2–3.

### Code and outputs

| File | Role |
|---|---|
| `scripts/extra_within_state.py` | modes `cells` (per-cell scores + trimmed pseudobulk), `de primary` / `de trim` (PyDESeq2), `summary` (all tables) |
| `scripts/extra_within_state.sh` | Slurm wrapper (header copied from `core_de.sh`; 8 CPU, 48 GB) |
| `scripts/make_extra_f4_figure.py` | `figures/fig38_within_state.png` (login node, seconds) |
| `/nfs-stor/yuqi.lei/HTA11/derived/extra_f4/` | `de/`, `cells/`, `summary/` (102 MB) |

Model code is imported (`paired_analysis.run_deseq / route_compare / sig`,
`core_de.load_specimen_level`, `build_pseudobulk.read_obs / read_raw`). Nothing under
`derived/core`, `derived/paired` or `derived/pseudobulk` was written.

### Decisions

#### Step 1: within-state DE
- **Pooled DIS + VAL with the Core C1 design.** `~ unit + condition`, unit = object|person, genes = DIS ∩ VAL ids,
  then the first-run filter. The first run (10-19) had per-object ABS / GOB / TAC fits at ≥ 30 cells
  (`derived/paired/de_{DIS,VAL}_*_{ABS,GOB,TAC}.tsv`). This run is the pooled version, with STM added.
- **Minimum 20 cells per specimen × state pseudobulk** (≥ 30 would cost STM, conventional VAL ABS and
  serrated GOB people). People per fit at ≥ 20 cells:
  - ABS 19 / 15, GOB 13 / 13, TAC 13 / 12, STM 5 / 6.
  - At ≥ 30 cells: ABS 18 / 15, GOB 13 / 12, TAC 13 / 12, STM 3 / 5.
  - CT, EE and TUF have ≤ 3 paired people at ≥ 20 cells and were not fitted.
- A person enters a state's fit only if they keep both a polyp and a healthy specimen of that state at ≥ 20 cells.
  So people differ between states. Two-polyp people (HTA11_6818, HTA11_8622) count each polyp as a replicate, as
  in Core.
- "Hit inside a state" for the category overlap is the strict hit (padj < 0.05, |LFC| > 1, same sign)
  in at least one of the four states. A loose version (padj < 0.05, same sign) is reported next to it, because the
  within-state fits have fewer people and cells.
- The textbook genes are read from the within-state tables. "–" means the gene failed the
  ≥ 10 counts in ≥ 3 pseudobulks filter in that fit (e.g. APCDD1 / NKD1 in serrated states).

#### Step 2: decomposition
- **First version replaced.** It split the change against the polyp's own ordinary-cell mean profile: y = o + (1 − W)(n − o).
  That gives an ordinary-cell change full weight even when ordinary cells are 20 % of the polyp
  (e.g. HTA11_1938, 80 % new-cell UMI). Its composition medians (0.29 / 0.33) were therefore too low.
  It was replaced before any write-up by the brief's own definitions:
  - composition = Σ Δw·e_healthy (shares change, expression held at healthy);
  - expression = Σ w_healthy·Δe (shares held, expression changes);
  - interaction = Σ Δw·Δe.
  The headline is the Shapley split (half of the interaction to each). Both one-sided readings are reported as bounds.
- **Weights are UMI shares, not cell shares.** With UMI shares the split is exact for the specimen CPM the DE models.
  Cell shares would need per-state library size as an extra factor.
- **ASC / SSC:** there is no healthy counterpart, so their whole contribution change w_P·e_P − w_H·e_H is
  composition: the new cells arriving with their own profile. Healthy lining has a few ASC / SSC-labelled cells
  (median 0.8 % / 0.4 % UMI); their actual profile is kept, so the identity stays exact. It is checked by an assert
  per specimen. An ordinary state with 0 cells on one side takes the other side's profile.
  States with 1–19 cells keep their noisy profile, because the identity needs it.
- People: the exact C1 specimens (`derived/core/pooled/meta_POOL_*.tsv`). Several polyps per person are averaged
  per person; several healthy specimens are summed.
- Gene-level share = mean over people of the term / mean over people of the change. A per-person median of ratios is
  unstable where one person's change is near zero. The person-level view is in `s2_decomposition_people.tsv`,
  over each person's hits that move in the fit's direction.
- Genes: the route's whole-specimen hits from Core C1. 3 conventional hits whose mean CPM change disagrees in sign
  with the fitted LFC are left out of the medians.

#### Step 3: leakage
- **Marker score** per cell = mean log1p(CP10k) of 50 genes. They are the top genes by log2 ratio of the new state's
  CPM (ASC in conventional polyps / SSC in serrated polyps, pooled DIS + VAL) over the same ordinary state's CPM in
  healthy lining, with a minimum of 20 CPM in the new state. There is one set per (new state, ordinary state) pair, 8 sets
  (`cells/marker_sets.tsv`).
- **Textbook genes, MT- and RP genes excluded from the markers.** Otherwise trimming would mechanically
  remove the very genes being tested. Correlated genes (e.g. DEFA5, REG4, MMP7) are still in the markers, so
  part of the drop after trimming is mechanical; this is the nature of the check.
- Variants:
  - "polyp" trimming drops the top 10 % / 20 % of polyp cells (the brief's version);
  - "both" also trims healthy cells by the same score, as a control for the bias of trimming one side only.
- Same specimen set as the main fit, so only the trimming differs.
- **No random-drop control.** Hit counts after trimming are partly lower just because there are fewer cells. The median LFC
  ratio is the read that does not depend on power. Not run for time; listed as unfinished.
- A descriptive per-person table was added: the share of polyp cells above the person's healthy 95th percentile of the
  score. It showed a whole-population shift (37–86 %). A shift of the whole state cannot be told from "the whole
  state is mislabelled" with these data.

#### Ambient-RNA check (added, not in the brief)
- Reason: a polyp's ambient RNA is rich in new-cell transcripts, so every ordinary cell would show a small rise in
  new-cell genes. This mimics "ordinary cells change", and trimming cannot remove it.
- Check: rho = the state's CPM change / the whole-specimen CPM change, each a mean over people, for genes that are hits in both
  with the same sign. Pure ambient would give rho ≈ the ambient fraction (typically 0.02–0.10) for every gene.
- The data have no empty-droplet profiles, so ambient RNA cannot be estimated directly. This is an indirect bound.

#### Step 4: NMF
- The file is `VUMC_NMF.gene_spectra_score.k_30.dt_0_1.txt`, already under `/nfs-stor`; no download was needed.
  It holds 30 rows × 16,464 gene symbols. Symbols are mapped to our ids by `feature_name`, first match.
- **Scoring:** top 50 genes per programme by spectra score; mean of per-gene z-scored log2(CPM + 1).
  - The z-score is within each object (DIS, VAL), over all whole-specimen pseudobulks with ≥ 30 cells, or over all
    ≥ 20-cell pseudobulks of one state for the per-state scores.
  - Each person lies in one object, so the z-scoring cancels in the polyp − healthy change except for gene weighting.
  - Not cNMF usage (NNLS against the spectra). Top-gene scoring is simpler and uses no per-cell data.
- Tests:
  - Person = unit. Change = mean polyp − mean healthy score.
  - Signed-rank per programme × route, BH over 60.
  - Route difference: Mann–Whitney between the conventional and serrated people's changes, BH over 30. HTA11_6801 is in
    both groups.
  - DIS → VAL agreement: the sign of the median change per object.
- **18 of the 30 programmes are non-epithelial** (B, T, NK, myeloid, mast, stromal, endothelial). They are scored on epithelial
  pseudobulk, so they read low-level or ambient transcripts. All 30 are reported, as asked, with labels from the
  top-10 genes (our reading, not the authors' names). A secondary FDR over the 12 epithelial programmes is also given.
  P17 (IL1B, CXCL3, NFKBIA) was labelled non-epithelial (myeloid-like); this is a judgement call.
- Sensitivity: top 20 and top 100 genes.

### Problems met

- `sacct` unavailable; job state from `squeue` and logs. The per-user QOS limit queued my jobs behind the F2 / F3
  agents' jobs for a few minutes. All F4 jobs ran in under 15 min; all `.err` logs are empty.
- The first summary print of the NMF table failed on a MultiIndex join (`pivot_table`); it was fixed before the Slurm summary runs.
- The summary was run three times:
  - 455688: original decomposition;
  - 455689: with the ambient check added;
  - 455694: final, with the brief-defined decomposition.
  Only 455694's numbers are in the report. Steps 1, 3 and 4 are identical across the three runs.

### Readings that matter for the final story

- The conventional-specific Wnt genes (APCDD1, NKD1, LGR5, ASCL2) are about three-quarters new-cell arrival (Shapley
  0.75–0.79). Their rise inside ABS is small in absolute terms and near the ambient range. Inside GOB and TAC
  it is large (NKD1 0.6 → 37 CPM).
- The serrated gastric genes rise strongly inside goblet cells (TFF1 309 → 4,017 CPM; MUC5AC 1 → 404). That is the
  clearest "ordinary cells change" result, and it cannot be ambient RNA (rho 1.4–2.9).
- The published-programme answer is narrower than the gene-level one. Only the gastric programme P11 splits the routes; the
  Wnt programme P21 is up in both.
- Gastric P11 goes *down* in conventional polyps (5 / 19 people up). Nothing earlier in the project had shown this.

### Unfinished

- No random-drop control for the trimming (see above).
- No cNMF-style usage projection; top-gene scoring only.
- CT / EE / TUF not tested (≤ 3 people). TUF in conventional polyps carries ASC-level Wnt genes (NKD1 201 CPM).
  This is likely labelling leakage into that small state; not followed up.

## 2026-12-04 — Coordinator: all ten groups merged; docs updated

- E1, E2 and F1–F4 finished; their parts were appended to this week's report and record and the
  part files removed. The coordinator read figures fig33–fig38.
- Found by F3 and confirmed: F2's download left 45 captures in `ST_master`, and four older scripts
  glob every capture there. Existing results are unaffected; the hazard is recorded in KNOWLEDGE.md
  with the fix (restrict the glob to the HTA11 polyp captures before any rerun). Not patched, since
  nothing is being rerun.
- KNOWLEDGE.md corrected from F2: the abnormal object's X is integer counts.
- ONGOING.md cleared of the 10-26 run entries (analysed as D1) and now carries one sprint entry;
  PLAN.md has a 2026-12-04 status; CLAUDE.md lists the new commands.
- Final report page being built by an Opus agent in `presentation/final_report/`; the coordinator
  reviews and publishes it. Nothing is committed: the owner did not ask for a commit.
- Final report page published (private to the owner): https://claude.ai/artifact/CqBeLodsiLGc3CZYRr7Q7f, source `presentation/final_report/`, all sixteen sprint figures included.

## 2026-12-04 15:30 — Follow-up round G1–G3 (owner approved "sounds good")

Owner asked what else the data supports; coordinator proposed six directions and recommended
three. Owner approved. Same pattern as the sprint: one Opus subagent per experiment, part files
in `report/followup_parts/`, coordinator merges.

| ID | Question | Data | Figure |
|---|---|---|---|
| G1 | Do driver mutations follow the route on more than 7 people, and does mutation status track Wnt-programme strength / ASC share? | 253 Synapse Level-3 polyp VCFs if reachable (no Synapse credentials on this host; owner reported a governance block on 2026-09-18). Fallback: the OSF exomes already on disk (85 carcinoma + 12 polyp) linked to expression. | fig39 |
| G2 | Which pooled polyp genes (358 shared / 211 conventional / 155 serrated) strengthen, hold or fade in carcinoma, and what is carcinoma-only? | F2 carcinoma scRNA + Visium, `derived/core/pooled` | fig40 |
| G3 | Which regulators and pathways sit behind the pooled gene sets? | gseapy (installed), `data/genesets`, pooled DE tables | fig41 |

Reasoning: G1 and G2 extend the two "confirmed" results (F1, F2) with data already downloaded;
G3 is cheap and gives a mechanism sentence. Not run: specimen-level detection, histology
dose-response, cleaner immune follow-up (kept in PLAN.md); H&E route prediction (7 sections) and
scRNA copy number (new packages, polyps mostly diploid) dropped.
Decision rule for G1: do not create or use any Synapse credential; if anonymous access fails,
record it as blocked and run the fallback.

# G3 record — regulators and pathways behind the pooled gene sets (2026-12-04)

Merged from the G3 part file. Results are in
[12_04_report.md](12_04_report.md).

## Question and plan

Name the pathways and transcription factors (TFs) behind the pooled DIS + VAL gene sets
(358 shared / 211 conventional-only / 155 serrated-only; leave-one-person-out cores 214 / 105 / 80),
so that the final talk can give one mechanism sentence per route. Three lines of evidence, chosen
so that no single choice of cut-off carries the claim:

1. **Over-representation (ORA)** of each set split by direction (6 sets), hypergeometric, BH within
   library × query set.
2. **Preranked GSEA** on the full pooled ranking (Wald `stat`) per route, plus the route-difference
   z (`diff_z`, + = larger change in conventional). Independent of the hit / category cut-offs.
3. **Signed TF activity** from CollecTRI (ULM-style: per TF, t of the slope in `stat ~ w`, w = +1
   activated target, −1 repressed target, 0 otherwise, over all ranked genes). Uses edge sign, which
   ORA and GSEA ignore, and needs no cut-off.

Then cross-check each TF's own pooled log2FC / padj: "targets enriched AND TF itself changed in the
same direction" is the stronger claim. Robustness: re-run ORA on the LOPO core sets.

## Choices and reasons

- **Background** = genes in `route_compare_POOL_all.tsv` (18,344 tested in both route fits; the
  universe in which the categories are defined) with a gene symbol: 16,570 after dropping 1,773
  Ensembl-only ids and 1 duplicate symbol. Per library, the universe is further restricted to
  background genes that occur in at least one set of that library (clusterProfiler convention; more
  conservative than using all 16,570). Query sets are intersected with that universe.
- **Set sizes after dropping Ensembl-only ids** (`query_sets.tsv`): shared up 253 (of 264) / down 87
  (of 94); conventional up 116 (132) / down 76 (79); serrated up 136 (140) / down 15. Core: 163 / 43,
  70 / 27, 71 / 7. Direction = sign of the all-people pooled log2FC in the set's own route.
- ORA term size 5–2,000 genes in the universe. GSEA: pathway libraries 15–500 genes (same as the
  existing Hallmark run), TF libraries 10–1,000 (ChIP sets are large); 1,000 permutations, seed 0;
  duplicate symbols averaged (same as `paired_analysis.gsea`).
- TRRUST restricted to human entries. ChEA_2022 kept whole (human, mouse, rat ChIP); the TF name is
  the first token of the term. For the TF summary each TF takes its best FDR over the five TF libraries
  (`tf_evidence.tsv`, `best_library`), with `n_libs_fdr05` counting how many libraries agree.
- "TF changed" = pooled padj < 0.05 in the set's route (both routes for shared), with the sign of
  the set's direction. No |log2FC| threshold: TFs act at modest expression changes.
- CollecTRI sign: −1 only when the OmniPath consensus is inhibition without stimulation (decoupler
  convention); complexes (e.g. `FOS_JUN`) are kept as their own regulators and have no own-change.
- Robustness = main-set term at FDR < 0.05 that is still < 0.05 on the core set
  (`ora_robustness.tsv`). The core sets are smaller, so loss of significance is partly power.

## What was downloaded (2026-12-04 ~11:30 UTC; network open)

Into `/nfs-stor/yuqi.lei/HTA11/data/genesets/`, with URL, time and md5 in `SOURCES.tsv` there. Only
the library name was sent. No packages installed.

| File | Source | Sets |
|---|---|---|
| `TRRUST_Transcription_Factors_2019.gmt` | Enrichr `geneSetLibrary?mode=text` | 571 (human + mouse) |
| `ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X.gmt` | Enrichr | 104 |
| `ChEA_2022.gmt` | Enrichr | 756 |
| `KEGG_2021_Human.gmt` | Enrichr | 320 |
| `Reactome_Pathways_2024.gmt` | Enrichr | 2,104 |
| `GO_Biological_Process_2025.gmt` | Enrichr | 5,342 |
| `CollecTRI_omnipath.tsv` | `omnipathdb.org/interactions?datasets=collectri` | 64,515 edges, 1,201 regulators |
| `DoRothEA_ABC_omnipath.tsv` | `omnipathdb.org/interactions?datasets=dorothea&dorothea_levels=A,B,C` | 32,628 edges |

`MSigDB_Hallmark_2020.gmt` was already on disk (cached 2026-10-19). decoupler is not installed, so
CollecTRI is read from the OmniPath REST table and the ULM is reimplemented in numpy.

## Runs

- `python scripts/extra_regulators.py ora /nfs-stor/yuqi.lei/HTA11/derived` — login node, 12 s.
- Slurm `cscc-cpu-p` / `cscc-cpu-qos`, logs `/nfs-stor/yuqi.lei/HTA11/logs/extra_g3_<job>.{out,err}`:
  **456464** `sbatch scripts/extra_regulators.sh --test` (100 permutations, Hallmark + TRRUST; completed;
  Hallmark NES vs the existing `core/pooled/gsea_POOL_conventional.tsv` Pearson 0.98),
  **456465** `sbatch scripts/extra_regulators.sh` (full, 3 rankings × 9 libraries; finished in about
  6 minutes on cn-10, stderr empty; output `gsea_all.tsv.gz`). `squeue` only (sacct unavailable).
- `python scripts/extra_regulators.py summary ...` — seconds; writes the TF evidence, textbook and
  robustness tables and prints every number quoted in the report.
- `python scripts/make_extra_g3_figure.py /nfs-stor/yuqi.lei/HTA11/derived/extra_g3 figures` →
  `figures/fig41_regulators.png`.

## Interpretation notes and caveats

- **The largest ORA signal in shared-up and conventional-up is Polycomb (PRC2/PRC1) target genes**
  (EZH2, SUZ12, RNF2/RING1B, JARID2, MTF2 ChIP, mostly mouse ES cells). These sets are the classic
  "bivalent developmental gene" lists (homeobox: PITX1, MSX1/2, IRX2/3/5, PAX9, GATA2, ONECUT3,
  SIM2; Wnt targets LGR5, ASCL2, NKD1, LEF1 in conventional). Read it as "developmental genes that
  are silenced in healthy lining are switched on", not as a change in PRC2 itself: EZH2 and SUZ12
  are not changed in either route (`tf_textbook.tsv`).
  The ChEA ES-cell Polycomb sets have > 1,000 genes and fall outside the GSEA TF size window
  (10–1,000), so the cut-off-free check uses the ENCODE EZH2 consensus set only: NES +1.33,
  FDR 0.056 (conventional), +1.25, FDR 0.26 (serrated). The Polycomb signal is therefore a
  property of the strongest hits (the developmental genes switched on hardest), not a shift of
  the whole ranking.
- **SOX2 target enrichment is not evidence for a gastric programme.** The hit comes from a single
  ChEA set (SOX2 ChIP in SW620 colorectal cancer cells, 1,794 genes) and is enriched in shared-up,
  serrated-up *and* conventional-down. SOX2 itself is not testable in the conventional fit (too low)
  and is +2.13 in serrated at padj 0.061. Its CollecTRI activity is flat in both routes.
- **The gastric / pyloric programme shows up as the TFs' own expression, not as target
  enrichment**: PDX1, ONECUT2, GATA4, SPDEF up in serrated; CDX2 down in both routes, more in
  serrated. Target libraries are built from ChIP in cell lines / ES cells and from literature; they
  have few foregut-specific target sets, so absence of target enrichment for these TFs is weak
  evidence against.
- **β-catenin / TCF evidence comes from targets, not from the TFs' mRNA**, as expected: CTNNB1 and
  TCF7L2 mRNA are unchanged; LEF1, TCF7 and ASCL2 (TCF-family / Wnt-target TFs) are up in
  conventional.
- **MYC: opposite of the textbook expectation at the target level.** MYC mRNA is unchanged and its
  CollecTRI target activity is *negative* in conventional (Hallmark Myc targets V1 also down,
  NES −2.36 in the earlier run). This is polyp vs own healthy lining, and healthy crypts contain
  proliferating transit-amplifying cells, so "MYC targets up" is not the right expectation for this
  contrast at pseudobulk level.
- **Serrated pathway ORA terms are fragile**: none of the four Hallmark terms in serrated-up
  (complement, coagulation, cholesterol homeostasis, TNF-α/NF-κB) stays at FDR < 0.05 on the 71-gene
  core set; the serrated NF-κB / AP-1 / SREBP claims rest on GSEA and signed activity on the full
  ranking, which do not depend on the set cut-off. Serrated-down (15 genes) and its core (7) are too
  small for ORA.
- CTNNB1 target activity is also positive in serrated (t +4.3 vs +3.2 conventional, n.s. difference).
  CollecTRI's CTNNB1 regulon is broad (literature targets incl. inflammatory genes), unlike the
  intestinal-stem ChIP set, which is conventional-only.
- Methods disagree on single TFs where regulons differ: TCF7L2 is significant by DoRothEA (ORA FDR
  2.1e-5; GSEA NES +2.44) and by CollecTRI signed activity (t +3.67, FDR 0.022), but not by CollecTRI
  GSEA (NES +1.55, FDR 0.55). Quote the per-library number, not a single "TCF7L2 p".
- AP-1 complexes (`FOS_JUN`, `FOSL2_JUNB` …) share most targets in CollecTRI, so their identical t
  values are one signal, not many.

## Durable gotchas for KNOWLEDGE.md

- Gene-set libraries for G3 are cached in `/nfs-stor/yuqi.lei/HTA11/data/genesets/` with a
  `SOURCES.tsv` manifest (Enrichr text endpoint and OmniPath REST both reachable from the login node
  on 2026-12-04). decoupler is not installed; `extra_regulators.py` has a numpy ULM over CollecTRI.
- ChEA ES-cell Polycomb sets dominate any ORA of polyp-up genes; summarise them as "Polycomb-target
  developmental genes", and do not read single large ChIP sets (e.g. SOX2-SW620) as a TF claim.

## 2026-12-04 — Extra G2: design record (normal → polyp → carcinoma)

Results: [12_04_report.md](12_04_report.md). Code: `scripts/extra_progression.{py,sh}`, `scripts/make_extra_g2_figure.py`.
Outputs: `/nfs-stor/yuqi.lei/HTA11/derived/extra_g2/`. Figure: `figures/fig40_progression.png`.

### Jobs

- **456475**: `sbatch --time=00:30:00 scripts/extra_progression.sh all --test`. The DE and classify
  steps passed. The run crashed in `visium_check` because the DESeq results index had no name, so
  `carcinoma_only_genes.tsv` had no `gene_id` column. Fixed by setting `res.index.name = "gene_id"`.
- **456478**: `sbatch scripts/extra_progression.sh all`, about 6 min, completed. The stderr log holds
  only PyDESeq2 progress lines.
- Login node, about 6 s: `extra_progression.py classify` rerun after adding the Visium split by set
  ("continues / reverses, shared / route-specific").
  - `class_counts.tsv` is byte-identical to the job's version (fixed seed).
  - Only `visium_direction_check.tsv` gained rows.
- `squeue` was checked after each run; nothing of G2 is left in the queue.

### Design choices and reasons

1. **Step 1 is taken as given:** the Core C1 pooled paired fit, per route, whole epithelium. The
   brief asked for it, and it is the stable set (KNOWLEDGE: pooled, not DIS-only). It is not refit
   on lesion cells.
2. **Typed carcinomas come from the abnormal object** (MSS 5, MSI 2), including F2's two specimens
   typed through the non-epithelial object. The 7 DIS/VAL carcinomas are untyped, so they are only a
   same-object check (UNC fits). They are not split by F2's route call, because that call is made on
   the same route genes and would be circular.
3. **Lesion cells on both sides.**
   - The abnormal object holds only CSC / ASC / SSC cells.
   - Comparing it with whole polyp epithelium would mostly measure "normal-like cells removed",
     which would inflate "continues".
   - So polyps use the DIS/VAL cells labelled ASC or SSC, from the specimen × state pseudobulk.
   - Both labels are used in both routes, because the abnormal object pools its carcinoma lesion
     cells regardless of label.
4. **Same count definition, verified before use.**
   - The abnormal object's 7 polyp specimens (MAP01938, MAP06134, MAP07862, MPP00309-A1 = HTA11_10711,
     MAP08622_A/B, MAP07663) are the same barcodes as the DIS/VAL cells of those people.
   - The abnormal object's barcode is `SEQ-<n>-<batch>`; DIS/VAL use `SEQ-<n>`. Match on the sequence
     within the person.
   - For 5 HTA11_6134 cells, abnormal `X` equals DIS `raw/X` on the shared genes, to within 2 UMI.
   - So the cross-object comparison is not confounded by count processing, only by library batch and
     handling.
   - The abnormal object's polyp cells were **not** reused, to avoid counting them twice.
5. **Unit of analysis.**
   - Polyps: one pseudobulk per person and route. Two-polyp people are summed: HTA11_6818, 11156,
     8622, and 866 across DIS and VAL, the latter assigned to the object with more cells.
   - Carcinoma: one per specimen.
   - Minimum 30 lesion cells, as `MIN_CELLS`. This drops UNC 7956 (6 lesion cells), 6 conventional
     people and 4 serrated people.
6. **Gene universe.**
   - Typed fits use DIS ∩ VAL ∩ abnormal ids (16,400); UNC fits use DIS ∩ VAL (30,032).
   - Size factors come from the fit's own genes on both sides.
   - Model: PyDESeq2 `~condition` (UNC: `~object + condition`), with the Core expression filter
     (≥ 10 counts in ≥ 3 units).
7. **Shared polyp noise.**
   - Step 1 and step 2 use mostly the same polyp people. A gene picked as "up" partly through
     high-by-chance polyp values will look "down" in step 2. That is the classic shared-reference
     negative bias, and it inflates "reverses".
   - Check added: **MSS_indep**, which uses only the 6 conventional-polyp people never used in step 1.
   - No serrated equivalent is possible: only 2 serrated people are outside step 1.
8. **Classes.**
   - Significance rule: padj < 0.05 and |log2FC| > 1. This matches the Core hit definition.
   - Effect-size rule: the same without padj. It is the only rule for MSI, because 2 tumours means
     descriptive only, as the brief says.
   - "Holds" = tested but not a change. It is reported as "no further change detected", given the power.
9. **Baseline.**
   - Expression-matched random genes: 20 quantile bins of the step-2 baseMean, so the null has the
     same step-2 power as the set.
   - Drawn only from genes that are *not* step-1 hits in the route.
   - Each drawn gene inherits its set gene's direction, so the up/down mix of the set is preserved.
   - 1,000 draws. p = share of draws ≥ the observed share.
10. **Carcinoma-only.**
    - Definition: step-2 hit with step-1 padj ≥ 0.05 in that route. Genes not tested in step 1 also
      count (67 in MSS_all) and are flagged in the `step1_tested` column.
    - Hallmark over-representation with `gseapy.enrich` on the offline GMT, background = genes tested
      in step 2. The brief named "the libraries in data/genesets", which holds only
      `MSigDB_Hallmark_2020.gmt`, so Hallmark is the only library.
11. **Visium, sanity check only.**
    - Pseudobulk per capture × compartment (≥ 30 spots), log2 CPM, genes with mean CPM ≥ 10.
    - Two contrasts:
      - between captures: carcinoma people vs polyp captures of the matching route;
      - within section: carcinoma vs `adenoma` spots of the same carcinoma section. This is the
        better-matched one, with tissue mix closer, and it covers 8 MSS sections / 7 people.
    - The capture list and labels are F2's `visium_capture_scores.tsv`, so the normal-only capture
      and the two smooth-muscle-only captures fall out (no lesion spots).

### Caveats (also in the report)

- Different people; unpaired. No scRNA person has both a polyp and a typed carcinoma.
- Batch: the carcinoma libraries are spatial-cohort `*Cancer-2021` / `MSS_*-2020` / `MSI_1-2020`;
  the polyp libraries are polyp batches.
  - Handling also differs (resection vs endoscopy), which is a likely source of the immediate-early
    genes (FOS, JUNB, EGR1, ATF3, IER2) in "continues" and "carcinoma-only".
  - Immune genes (PRF1, GZMB, HLA class II) in lesion-cell pseudobulks suggest carry-over.
- The carcinoma-only list replicates poorly in the same-object untyped carcinomas: 57–62 % same
  sign, ≤ 4 % hits. Some of that comes from UNC being an MSS/MSI-like mix and having low power
  (only 252 hits), but batch cannot be excluded.
- The conventional-only "reverses" call (36 genes) fails in tissue: within sections only 7 / 22
  move the same way. Treat it as unreliable.
- 4 / 5 scRNA MSS people are also Visium people, so Visium is another assay, not new people.
- In the Visium SSL/HP reference, HTA11_08622's two captures have different patient strings
  (`HTA11_08622_A` / `_B`) and were averaged as two units: 4 units, 3 people. This is minor and
  descriptive only.
- WD79442 (MSS) and WD69753 (MSI) have no patient ID in the abnormal object. They are assumed to be
  distinct people from the four PAT IDs.

### Durable gotchas for KNOWLEDGE.md (proposed)

- **The abnormal-epithelium object's polyp cells are the same cells as in DIS/VAL.**
  - Barcode `SEQ-<n>-<batch>` vs `SEQ-<n>`.
  - Counts are identical on shared genes (≤ 2 UMI).
  - So it can be compared with DIS/VAL pseudobulks on the same count definition. Never pool its
    polyp cells with DIS/VAL; that double-counts them.
- **Its 16,464-gene list drops mito, ribosomal, most lncRNAs / unnamed ENSG IDs and recently
  renamed genes.**
  - It holds about 44 % of DIS UMIs.
  - 66 / 358 shared, 43 / 211 conventional-only and 15 / 155 serrated-only set genes are missing
    there; any typed-carcinoma test is blind to them.
- **The typed carcinoma cells are mostly labelled CSC** (MSS 4 / 5 specimens > 95 % CSC; WD86056 is
  63 % ASC). DIS/VAL has no CSC label.
- **Polyp → carcinoma is unpaired; step 1 and step 2 share polyp people.** Use polyps outside the
  step-1 fit (6 conventional people: HTA11_1391, 10623, 10711, 11156, 11167, 7128) to check
  "reverses" calls.

## 2026-12-04 — G1 record: expanding the driver × route test

Week 2026-12-04 (2026-11-27 18:00 to 2026-12-04 18:00, Asia/Dubai). Results are in `G1_report.md`.

### Plan and why

- F1 tested driver × route on only 7 polyp people, because the OSF WES on disk holds only 12 polyp
  samples.
- The HTAN manifest lists 253 open Level-3 HTA11 VCFs on Synapse that were never used.
- Plan (a): get them anonymously and rerun driver × route on everyone with a route label.
- Plan (b), the fallback: use what is on disk. That is the 22 OSF carcinoma people with driver
  calls (F1), linked to carcinoma expression (F2). Question: does APC track the conventional
  score, and BRAF/RNF43 the serrated score, *beyond* MSS/MSI?
- Rules followed: no account, no token or key, no personal or project identifiers sent anywhere
  (User-Agent `generic-client`), about 20 minutes of probing.

### Access attempt log (all anonymous; reproducible with `extra_drivers_expanded.py access`)

Outputs are `derived/extra_g1/g1_access_attempts.tsv` and `g1_synapse_vcf_inventory.tsv`; the run
log is `g1_access_run.log`.

| Route | Request | Result |
|---|---|---|
| Synapse entity metadata | `GET /repo/v1/entity/{syn}` | 200: readable anonymously |
| Synapse versions | `GET /entity/{syn}/version` | 200: md5, size, version comment |
| Synapse access requirements | `GET /entity/{syn}/accessRequirement` | 200, **none** (no click-wrap or ACT terms on the entity) |
| Synapse permissions | `GET /entity/{syn}/permissions` | `canDownload` false, `isEntityOpenData` false, `isCertificationRequired` true (253/253) |
| Synapse ACL | `GET /entity/{syn}/acl` | PUBLIC (273949) = READ on 253/253. AUTHENTICATED_USERS (273948) = READ+DOWNLOAD on 209 (all version 2), READ only on 44 (all version 1) |
| Synapse download | `GET /entity/{syn}/file?redirect=false`, and the versioned form | 403 "Anonymous users have only READ access permission" |
| Synapse presigned URL | `POST /file/v1/fileHandle/batch` | 201, but `failureCode: UNAUTHORIZED` |
| Synapse parent folder (syn26969447) and the source entity named in the version comment (syn77628067) | `GET /entity/{id}` | 403 "You lack READ access" |
| CRDC indexd by md5 (Synapse md5 of 2 entities) | `GET nci-crdc.datacommons.io/index/index?hash=md5:…` | 200, **0 records**: not mirrored in CRDC under these checksums |
| CRDC indexd by file name | `?file_name=…` | timed out (40 s, and 100 s by hand) |
| CRDC fence signed URL (HTAN DRS example) | `/user/data/download/dg.4DFC/…` | 401 |
| HTAN manifest CRDC viewer for these VCFs | `viewers.crdcGc` in `processed_syn_data.json` | empty for all 253 (no DRS id; the DRS ids in the manifest are only on Level 1/2 files) |
| HTAN DCC buckets | `htan-dcc-vanderbilt` S3 listing / GCS | 403 / bucket does not exist |
| CDS bucket `cds-243-phs002371` | S3 listing | 403 |
| ISB-CGC BigQuery | not tried | needs a Google account |

**Verdict: blocked.**
- No anonymous route exists.
- A free Synapse account (with certification, `isCertificationRequired` true) would open 209
  files / 124 people.
- The 44 version-1 files (WD 33, MPP 11; mostly carcinoma) need more than an ordinary
  logged-in account.
- Whether the owner's "governance block" is the certification step or something else is unknown.

The per-entity metadata sweep took about 13 minutes: 3 requests × 253 entities with a 0.1 s pause.

### What the metadata says about the files (worth knowing before anyone gets access)

- **Not all are `MAP.*_polyp`.** Prefixes: WD 102, MPP 78, MAP 29, S 20, SG 16. Tissue: 92 files
  / 54 people are primary carcinoma, 53 are NOS, about 108 are polyps. The audit line in
  `record/005_open_access_audit/README.md` ("named MAP.*_polyp…") came from the first manifest
  rows and is wrong.
- The 209 version-2 entities carry the version comment "Vanderbilt WES Level 3: germline-filtered
  (PASS-only, tumor-only) re-upload from syn77628067, 2026". They were modified on 2026-11-20.
- The manifest says Mutect2 with 2 primary parents (likely tumour + normal FASTQ). The comment says
  tumour-only. So, if obtained, treat them as tumour-only calls with germline filtering, as the
  brief assumed. Restrict them to the hotspot / truncating driver list; filtering does not remove
  rare germline truncations (APC, MUTYH, MMR).
- Synapse entity names can differ from the manifest file names. Example: syn27079499 is named
  `WD84215_freq0.001_filtered.vcf` on Synapse.
- What access would add:
  - 35 people with an scRNA polyp route (21 conventional, 13 serrated, 1 both), against 6 in F1;
  - 76 people with a histology route (56 conventional, 19 serrated, 1 both);
  - 2 DIS/VAL scRNA carcinoma people (HTA11_6298, HTA11_7179).

### Fallback (b): design decisions, fixed before looking at expression

- **Unit = person.** Genotype = a driver call (F1 definition, ≥ 4 alt reads, VAF ≥ 0.05) in any of
  the person's samples.
- **Genotype groups:**
  - Wnt-on = APC truncating or CTNNB1 exon-3 hotspot. No carcinoma has CTNNB1, so this is APC.
  - Serrated genotype = BRAF V600E or RNF43 truncating.
  - BRAF, RNF43 and KRAS are also tested alone, as secondary.
- **Primary scores:** F2's Visium route score, conventional-only and serrated-only, on carcinoma
  spots. They are already computed and were not re-tuned.
- **"Beyond MSI" test:** exact permutation with genotype labels permuted within MSS and within MSI
  (van Elteren-like weighted mean difference), plus the within-group exact tests. Unstratified
  AUROCs are reported but restate MSI.
- **Added scores** (Slurm job 456508; exploratory):
  - Hallmark Wnt-beta-catenin.
  - A 14-gene Wnt-target set, and the 6 of those genes not in conventional-only. 8 / 14 overlap
    conventional-only, so the 14-gene score is not independent of it.
  - MAPK Pathway Activity Score (MPAS, 10 genes, Wagle 2018) as a BRAF/KRAS output readout.
  - Hallmark KRAS-up.
  - Single genes.
  - The authors' NMF programme means per capture and per LCM ROI.
- **scRNA:** the OSF abnormal-epithelium object has 5 WES-linked typed carcinoma specimens, used
  descriptively. DIS/VAL scRNA has no carcinoma people with OSF WES, so the planned link to
  "Wnt score / ASC share / SSC share in pseudobulk" is not possible on disk.
- **Multiple testing:** 95 genotype × score rows in `g1_tests.tsv`, uncorrected. Only 4 are primary
  (APC × route score / conventional-only; BRAF-or-RNF43 × route score / serrated-only).

### Caveats

- **n.** 20 people overlap (11 MSS / 9 MSI). The positive APC-within-MSI result rests on 2 people.
  With 2 of 9, the smallest possible two-sided exact p is 1/36 = 0.028, which is what we got.
- **Confounding with MSI.** BRAF, RNF43 and KRAS each occur in only one MSI group, so their
  association with route cannot be separated from MSI. This is a property of the cohort, not of
  the method.
- **APC in MSI.** Both MSI APC people have two APC hits, called in several WES samples, so these
  are not obvious subclonal passengers.
  - Frameshifts in MSI tumours can be repeat-slippage passengers, but PAT40364 carries a nonsense
    R226X.
  - Lynch status is unknown.
  - The calls are matched-normal somatic calls, so germline APC or MMR variants would not appear.
- **Missed calls.** The 2 APC-negative MSS people are the two lowest-burden MSS people (19 and 43).
  Low tumour purity could hide an APC call.
- **Germline contamination** is not an issue for the OSF calls used here: tumour vs matched-normal
  Mutect2, NALOD/NLOD present (F1). It would be an issue for the Synapse tumour-only VCFs.
- **ROI-level genotype differences** are mostly detection limits: ROI depth at driver sites 9–73,
  bulk 75–201. Not interpreted.
- **Unexpected exploratory results**, not to be quoted as findings:
  - KRAS-mutant MSS cancers (all APC too) have higher Wnt scores (AUROC 1.00, 4 vs 7);
  - MLH1 RNA is higher in BRAF/RNF43 MSI people (AUROC 0.90, p 0.04), the opposite of the sporadic
    expectation; Visium MLH1 is low-count.
- **Same cohort as F2's MSS-vs-MSI result**, so this is not an independent replication of F2.

### Process notes

- The first full Visium job (456497) crashed on capture `8270_12_WD84216`, which has no `LCM_ROI`
  column. Fixed and resubmitted as 456508, which completed: 37 carcinoma captures, 80 ROI rows.
- The ROI to WES-sample join had to handle labels that already include the block (`WD33476_ROI1`).
  Fixed in both modes; 75 / 80 ROI rows now match. The 4 unmatched WD86056 ROIs (ROI5–8) have no
  WES sample, and neither does one WD33475 ROI.
- The exact permutation was vectorised. A Python loop over 168k subsets × 95 tests was too slow
  for the login node.

### Durable gotchas for KNOWLEDGE.md (coordinator to merge)

- **The Synapse HTA11 Level-3 VCFs are not anonymously downloadable** (checked 2026-12-04,
  253/253):
  - PUBLIC = READ only; certification required.
  - 209 (version 2) are downloadable by any logged-in account; 44 (version 1) are not, even when
    logged in.
  - They are not in CRDC indexd by md5, and have no DRS id in the manifest.
  - The version-2 files are "germline-filtered, PASS-only, tumor-only" re-uploads (2026-11-20).
- **The 253 VCFs are not all polyps:**
  - prefixes WD 102 / MPP 78 / MAP 29 / S 20 / SG 16;
  - 92 files / 54 people are primary carcinoma.
  This corrects the `record/005` wording.
- **The hta11 venv cannot verify HTTPS certificates.** Its OpenSSL looks for
  `/l/users/.../ssl/cert.pem`, so `urllib` fails with CERTIFICATE_VERIFY_FAILED. Pass
  `cafile=/etc/ssl/certs/ca-certificates.crt` (or set `SSL_CERT_FILE`), or use the system
  `python3`. curl is unaffected.
- **Shell traps on this host:**
  - The shell has `noclobber` set: overwrite a log with `>|`.
  - `pkill -f <pattern>` also kills the calling shell when the pattern appears in its own command
    line.
- **Some ST_master carcinoma captures lack `obs["LCM_ROI"]`, and ROI labels are not uniform**
  (`ROI1` vs `WD33476_ROI1`). The WES sample is `<block>_<ROIn>` in both cases.

## 2026-12-04 16:10 — Coordinator: follow-up round G1–G3 merged

- All three part files merged into this pair (report: "Extra G1/G2/G3"; record: the three agent
  records above); `report/followup_parts/` removed. Queue empty.
- Verdict labels chosen by the coordinator: G3 "holds" (Wnt mechanism confirmed; serrated reads as
  NF-κB / AP-1 / SREBP, not interferon), G2 "partly" (shared genes continue; reversal and
  carcinoma-only lists do not replicate; 5 + 2 tumours), G1 "partly, small n" (Synapse blocked
  without a login; APC beyond MSI rests on 2 people).
- Four cells of the G3 table on the report page were filled by the coordinator from
  `derived/extra_g3/tf_activity_collectri.tsv` and `ora_all.tsv.gz` (serrated TCF7L2 t +1.84,
  FDR 0.29; serrated MYC t −1.12, FDR 0.60; conventional JUN / NFKB1 / SREBF2 −0.66 / −1.39 /
  −2.96, none significant; KEGG Wnt 11 genes in conventional-only up, 0 in serrated-only up).
- Report page republished with a "Follow-up round" section and fig39–41
  (https://claude.ai/artifact/CqBeLodsiLGc3CZYRr7Q7f); console republished with entry S6.
- KNOWLEDGE.md, ONGOING.md, PLAN.md, CLAUDE.md updated. Nothing committed.
- Open owner decision: Synapse login for the exome VCFs.

## Relocation note (written 2026-12-04 21:40)

The plan for the second follow-up round H1–H3 was first appended here by mistake at 21:40, after
this week closed at 18:00. It was moved unchanged to [12_11_record.md](12_11_record.md).
