# Current status

Live board of every arm: [HTA11 Arms Console](https://claude.ai/artifact/EAd4sS1nSVmPepYoRBhZpF)
(source `console/index.html`, republish after each change).

## Deadlines

- **Midterm talk, 3–5 min:** Thu 2026-10-22. Deck (13 slides; slides 5+ simplified 2026-10-22: idea, first-test design, label-free
  look, person fingerprint + explorer, textbook agreement, single cell vs tissue, next steps, spatial plan): https://claude.ai/artifact/VVPjMSC6a5dnFAbnEYHG7G
- **Progress report, ≤1500 words, ≤5 figures:** Sat 2026-10-24. Each student writes
  their own text; numbers and figures from `report/10_23_report.md` and `figures/`.
  Draft v1 (owner revises by hand): `presentation/progress_report/draft_v1.md`; framing notes in
  [10_30_record.md](report/10_30_record.md).
  10-25: positive results only; five figures from `scripts/make_report_figures.py` are in the draft.
  Open: body ≈1,600 words (limit 1,500), 3–5 page limit, final export format, references check.
- Instructors asked the team to meet one of them about feasibility.

## Just finished, still being analysed (2026-10-19)

- First end-to-end paired run (jobs 325071, 325099, 325107, 325109 — all completed).
  Composition, PyDESeq2 per route, shared-vs-specific split, DIS→VAL replication,
  Hallmark GSEA, Visium scoring. Results in [10_23_report.md](report/10_23_report.md);
  provenance in [record 006](record/006_feasibility/README.md).
- Open analysis items before the progress report:
  - Marker check of the published `Cell_Type` labels (slide says "next").
  - High mito fraction in DIS (median 37–44 % per specimen) — decide whether to filter.
  - Why 2/9 DIS serrated donors show ~0 SSC (not HP vs SSL: HP carries SSC too).
  - Pooled DIS+VAL fit (19 / 15 donors).

## Just finished, still being analysed (2026-10-20)

- Hypothesis checks X1–X6 (jobs 327343, 327354), results in the report's 10-20 section.
  X1/X4/X5 on slides; X2 negative (delta does not sharpen coarse route calls); X6 modest
  (pairing: more hits in 3/4 fits, ~16 % smaller SE, same replication).
- Open: HTA11_6801's TA scores as high on the serrated signature as its SSL — mixed lesion,
  donor field, or label issue?
- Step 4 first run done (jobs 327373 test, 327374 full): same-person unbalanced OT.
  ASC → own STM 11/14, SSC → own ABS 9/10, stable over 5 settings; positive control 0.81–0.94;
  lesion states least matched in 23/24. Slide 9 updated. Open: shuffled-label null and
  leave-one-donor-out for the matching; own-vs-other cost is weak (10/33).
- Marker check done: labels supported; stem markers peak in ASC, then STM.

## Just finished, still being analysed (2026-10-22)

- Label-free map (job 332524) and stem/mature gene scores (job 332647); results in the report's
  10-22 section, figures fig10–14, deck slides `look`, `person`, `newcells`, `genes`.
  Open: polyp cells cluster by person without correction (clonal outgrowth vs handling?);
  serrated no-look-alike cells lean on one person (52–58 %).

## Just finished, still being analysed (2026-10-23): the four next-step models

Jobs 338312–338316 all completed; results in the report's 10-23 sections, figs 18–21, design in the
record. Scripts `scripts/{person_free,polyp_anomaly,polyp_flow,visium_mapping}.{py,sh}` (GPU).
- Person-free scVI: healthy same-person share halved, ASC/SSC stay apart; still 4× chance.
- Anomaly (held out): median AUROC 0.66 / 0.73; SSC most anomalous, ASC not.
- Flow: negative vs "other people's polyps" baseline; open whether to rerun in the person-free latent.
- DestVI: route 6/7 with own cells; no spread signal (only 2 slices usable).
Open: owner to pick follow-ups (PLAN.md, "Four next-step models"); none submitted.

## Just finished, still being analysed (2026-10-24): anomaly v2 (jobs 341132, 341133)

Healthy-only VAE reconstruction error; results in [10_30_report.md](report/10_30_report.md).
Raw error is depth-driven (ρ −0.94); depth-adjusted from saved tables. Error finds ASC (0.78),
hidden-layer distance finds SSC (0.85). Open: build the depth calibration into the script
(simulated-count expected deviance) and redraw fig22; decide whether to mask ambient genes.

## Just finished, still being analysed (2026-12-04): final sprint, 10 experiment groups

All jobs done, queue empty. Results in [12_04_report.md](report/12_04_report.md), plan and decisions in
[12_04_record.md](report/12_04_record.md), figures fig23–fig38. The 10-26 recon / query runs were
analysed as D1. One line each:
- Core: pooled sets 358 / 211 / 155 hold under leave-one-person-out; DIS-only route sets (53 / 68) do not.
- Detect: own-person healthy reference gives AUROC 0.95 / 0.90, level with the supervised ceiling;
  two healthy specimens of one person also separate (0.55–0.67).
- Predict: own lining adds only a little (an offset, exploratory); the polyp change is not predictable.
- Map: purity vs pathologist AUC 0.67–0.95 smoothed; no single best signal; no field effect.
- E1 route from healthy lining: no. E2 healthy-reference anomaly on spots: no.
- F1 drivers follow the route (4 / 4 conventional APC or CTNNB1; n = 7 people). F2 MSS cancers look
  conventional, MSI serrated (Visium AUROC 1.00, 11 vs 9 people). F3 serrated more cytotoxic, partly.
  F4 ordinary cells change too; about half of the change is cell mix.
Open (owner): which claims go into the final talk / report; whether to follow up the 40 % own-offset
predictor in other people; a specimen-level detection call; commit and push (nothing committed yet).
Final report page: https://claude.ai/artifact/CqBeLodsiLGc3CZYRr7Q7f (source `presentation/final_report/`).

## Just finished, still being analysed (2026-12-04): follow-up round G1–G3

Results in `report/12_04_report.md` (sections "Extra G1/G2/G3"), decisions in
`report/12_04_record.md`; figures fig39–41; on the report page under "Follow-up round".
- **G3 regulators (holds):** conventional = Wnt / β-catenin–TCF (KEGG Wnt FDR 1.6e-7, survives
  leave-one-out; LEF1, TCF7, ASCL2 up). Serrated = NF-κB, AP-1, SREBP target activity plus gastric
  regulators (PDX1, ONECUT2, GATA4) up; interferon n.s.; MYC targets down in conventional.
- **G2 polyp → carcinoma (partly):** shared genes continue in MSS carcinoma 50 / 267 (18.7 % vs
  8.5 % random); conventional-only genes hold (Wnt targets ≈ 0 change). Reversal and
  carcinoma-only lists do not replicate. 5 MSS and 2 MSI tumours, unpaired.
- **G1 drivers (partly, small n; Synapse blocked):** the 253 Synapse VCFs need a login (209 open
  to any logged-in user). Fallback on 20 carcinoma people: APC tracks the conventional side beyond
  MSI on 2 people (p 0.023, not Bonferroni-significant); BRAF / RNF43 adds nothing beyond MSI.
- **Owner decision open:** whether to log in to Synapse for the exome files (would give 35 people
  with a single-cell route instead of 6).

## Just finished, still being analysed (2026-12-04 evening): second follow-up round H1–H3

Results in `report/12_11_report.md`, decisions in `report/12_11_record.md`; figures fig42–44.
- **H1 specimen-level call (partly):** one biopsy against other people's healthy cells: specimen
  AUROC 0.88 (26 / 35 polyps called, 46 / 49 healthy kept); route 29 / 35 with held-out gene sets.
  The own reference does not help once the healthy comparison is fair (0.77). Polyps with < 5 %
  new cells are missed (1 / 8) and routed at chance (3 / 8).
- **H2 dose-response (partly):** conventional change grows with polyp size (ρ 0.61–0.74), mostly
  through ASC share; serrated shows none; no grade recorded anywhere.
- **H3 immune (partly, narrower than F3):** the epithelial cytotoxic signal is T-cell RNA load;
  inside T/NK cells no cytotoxic shift is shown; serrated leans to more CD8 and exhaustion
  (6 / 6, not significant after correction); candidate pair NECTIN2/PVR → CD226.
- **Final report draft:** `presentation/final_paper/draft_v2.md` (2026-12-10, restructured to the talk's order: gene map, Detect, Predict as direction field, Map + tissue, DNA, new people; 8 pages + 12-page supplement). v1 kept. **v3 (2026-12-16):** `draft_v3.md` / `supplement_v3.md` → `final_report_draft_v3.pdf` (8 pages, 2,915 words abstract to discussion) and `final_report_supplement_v3.pdf` (10 pages); fixes from the 12-15 check, see [12_18_record](report/12_18_record.md). Open: owner's read-through; reference 19 (Cuturi, NeurIPS) not machine-checked.

## Just finished, still being analysed (2026-12-08): held-out cohort NEWCo

Synapse login works. Exome VCFs (HTAN governance hold): owner decided to download; 208 / 209 fetched from the
owner's shell (`WD33469_3` failed on DNS, no route, not needed; rerun the same command to fetch it). G1a driver
genotypes (job 466410, fig46): conventional people 21 / 21 Wnt break, serrated 8 / 13 BRAF V600E, no crossover;
deck slide `mutations` added.
The three scRNA objects were downloaded. NEWCo (44 new people; +7 / +7 paired) was tested with
frozen DIS/VAL fits (jobs 465741–465745): 3 / 7 pre-registered tests pass (fig45). Gene map, biopsy route
call and frozen-reference biopsy call pass; the cell-level ASC/SSC claims fail.
Results: [12_11_report.md](report/12_11_report.md); reading: [12_11_record.md](report/12_11_record.md).
Final talk deck cut to 11 slides for 7 min (2026-12-08; record entry "Final talk cut to 7 minutes").
Predict on NEWCo done 2026-12-08: negative (own guess beats the plain average in 5 / 14; own beats a swapped lining 11 / 14); deck left unchanged by owner rule. See report/12_11_report.md.
Open (owner): pool NEWCo into a three-cohort fit? Revise the paper's Detect section? Write to the HTAN Help Desk about the VCF hold (needed for the data statement)?

## Just finished, still being analysed (2026-12-10): direction field (job 472650, fig47)

Owner's reframing of Predict: a network gives each 50-PC point a direction; score = cosine with the
same-person OT direction. Cosine 0.67 (ceiling 0.95) but level with "point at the average polyp of
the route" (0.68); route named from directions 30 / 35 (simpler rules 29); TA/TVA/HP/SSL 17 / 35
(= always TA); forecast from healthy cells alone 15 / 35. Results: [12_11_report.md](report/12_11_report.md).
Round 2 (job 472687, fig48): centred space, residual field and polyp size do not raise it (0.66–0.69);
frozen on NEWCo it holds (0.69, route 11 / 13); knowing the polyp's own centre gives 0.85, its cell mix
only 0.68. On tissue (job 473936, fig49): the direction score finds the existing polyp only in some sections
(AUROC 0.37–0.93) and shows no clean gradient in lining next to a polyp. Shown in the deck as an exploratory slide (`tissue`, section 8270_5) by owner decision.
Deck: Predict slide rebuilt on the field, Map slide explains DestVI (12-10; record). Avoid gpu-51 and gpu-52 (NFS hangs 12-10).

## Blocked / parked

- Synapse Level-4 objects (governance issue; no credentials on host).
- Genotype extension: Synapse VCFs under an HTAN governance hold (checked 2026-12-08).

## Current reporting interval

Week ending 2026-12-18: [record](report/12_18_record.md), [results](report/12_18_report.md). Previous: [12_11 record](report/12_11_record.md), [12_11 results](report/12_11_report.md).
Select again with `bash scripts/ensure_week.sh` before each weekly update.
Forward actions are in [PLAN.md](PLAN.md).
