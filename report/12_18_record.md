# HTA11 — Weekly Record, week ending Friday 2026-12-18

Reporting interval: [2026-12-11T18:00:00+04:00, 2026-12-18T18:00:00+04:00) — Asia/Dubai.

Plans, discussion, decisions, reasoning, and corrections (Chinese or English).

## 2026-12-15 — Final check of draft_v2 (word count and consistency; no edits to the draft)

Word count of `presentation/final_paper/draft_v2.md` (HTML comments, image lines, figure legends and
references removed; whitespace tokens, bold markers stripped):

| part | words |
|---|---|
| Abstract | 278 |
| 1 Introduction | 355 |
| 2 Methods | 734 |
| 3 Results | 1,702 |
| 4 Discussion | 296 |
| **Main text, Intro–Discussion** | **3,087** |
| **Main text + Abstract** | **3,365** |
| title 17, authors 4, headings 10 | 31 |
| figure legends (7) | 639 (excluded) |
| references (22) | 437 (excluded) |

- Over 3,000 either way: by 87 words if the abstract is not counted, by 365 if it is. Cut candidates
  listed for the owner (none applied): Results 3.2 "Cell by cell" paragraph (100), Predict-on-tissue
  paragraph (227, could halve), Discussion paragraph 1 (91, restates results), Intro paragraph 2 (80),
  3.3 earlier predictor (46), Methods VAE comparison (45), 3.3 three method changes (43), Methods
  reference points (40), 3.6 shared genes into carcinoma (37), 3.1 ordinary states (37), 3.2
  own-biopsy sentences (36), 3.4 copy-number (30).
- Numbers spot-checked against `12_04_report.md`, `12_11_report.md` and `12_11_record.md` (tissue
  counts 74/86, 116/147, 61/64, AUROCs 0.77/0.81/0.94 vs 0.69/0.57/0.93, 50 of 60 spots): all match.
- Other findings: ref 15 (flow matching) is never cited; refs are not numbered in order of first
  citation (11 before 10; 17–19 before 12–16); ref 22 now checked against Crossref
  (10.1016/j.cell.2019.01.006, matches), ref 21 (NeurIPS 2013) has no Crossref record and was not
  machine-checked. Supplementary Figs S7, S10, S13, S14 are not cited from the main text, and S13 is
  the same image and caption as main Fig. 3. S-figures are cited out of order. Text says 33 paired
  people but Detect/Predict use 35 polyps from 32 people (Fig. 4 caption says 32) without saying why.
  The 8270_3 failure (AUROC 0.37) cites S20, which does not show 8270_3; `report_panel_tissue_weak.png`
  (2026-12-14) does. PDF (8 pages) is in step with the markdown.

## 2026-12-16 — Draft v3: cut under 3,000 words and the check's seven fixes (owner asked)

Owner asked for v3 under 3,000 words **including the abstract** (figure legends and references not
counted) and for fixes 1–7 from the 12-15 check. `draft_v2.md` and `supplement_v2.md` are kept
unchanged; new files `presentation/final_paper/draft_v3.md` → `final_report_draft_v3.pdf` (8 pages,
references on p. 8) and `supplement_v3.md` → `final_report_supplement_v3.pdf` (10 pages).

| part | v2 | v3 |
|---|---|---|
| Abstract | 278 | 249 |
| Introduction | 355 | 315 |
| Methods | 734 | 695 |
| Results | 1,702 | 1,433 |
| Discussion | 296 | 223 |
| **Abstract to Discussion** | **3,365** | **2,915** |
| + title, authors, headings | 3,396 | 2,946 |

No number changed. What was cut or shortened (all still in the weekly reports):
- Abstract: "nearest-neighbour beats a neural network" clause (kept in 3.2 and Discussion).
- Introduction: the list of earlier atlases compressed to one sentence.
- Methods: genome lift-over check (99.99 %), baselines listed in one sentence.
- 3.2: own-biopsy reference result (0.77) dropped; cell-level paragraph cut to one sentence.
- 3.3: opening restatement of the method, "other people's data give the route's direction" sentence.
- 3.4: Predict-on-tissue opening question; copy-number merged into the purity sentence.
- 3.5: the person whose adenoma scores serrated-like next to a BRAF polyp.
- 3.6: Wnt targets already at carcinoma level in the polyp.
- Discussion: first paragraph merged with the Predict paragraph.

Fixes 1–7:
1. Old reference 15 (Lipman, flow matching) dropped: never cited.
2. References renumbered 1–21 in order of first citation (Squair now 10, PyDESeq2 11, Hallmark/GSEA
   12–13, CollecTRI 14, scVI 15, Dann 16, scArches 17, Chizat 18, Cuturi 19, Schiebinger 20, DestVI 21).
3. Ref 20 (Schiebinger) matches Crossref; ref 19 (Cuturi) has no Crossref record, left as is.
4. Supplementary figures renumbered S1–S20 by first citation; all are now cited from the main text.
   Old S13 (copy of main Fig. 3) removed. Old S14 (polyp size) is cited in 3.1 with the H2 result
   (conventional change grows with size, ρ 0.61–0.74, `12_11_report.md`); old S7/S17 with the earlier
   predictor in 3.3; old S10 (title now "polyps and carcinomas") with the carcinoma APC calls in 3.6.
   The old→new map is in the supplement header comment.
5. 8270_3: new Supplementary Fig. S14 = `figures/report_panel_tissue_weak.png`, caption from the
   12-14 entry of `12_18_report.md`; the lining-gradient sentence keeps pointing to the old S20 (now S15).
6. Methods now say one person has only 50 healthy cells, so Detect and Predict use 35 polyps from 32
   people. Checked: the gene-map conventional people minus the Detect people (`derived/extra_h1/h1_units.tsv`
   vs `derived/core/pooled/meta_POOL_conventional.tsv`) is exactly HTA11_6182 (50 healthy cells;
   `cell_direction.py` needs ≥ 100).
7. 3.6 now lists the four failing tests: T2b (0.79) and the three cell-level tests T4a (SSC 0.72 vs
   ASC 0.75), T4b (serrated 0.748 vs mark 0.75; missing from v2's text) and T4c (0 / 6).

## 2026-12-16 — ICME 2027 conversion: sanity check and proposals (no decision yet)

Owner wants to turn the project into an ICME 2027 paper (multimedia venue, CS reviewers). Deadline
found by web search: regular papers **2026-12-30** (time zone unstated; confirm on
https://2027.ieeeicme.org/), 6 pages including references. Checks run today, all on data in hand:

- **No sample has all four modalities.** scRNA paired people: 33 (DIS/VAL) + 14 (NEWCo). Visium
  (`ST_master`): 48 captures, 116,425 spots, each with its H&E image and per-spot pathology label;
  only 7 polyp captures (6 of our people); 4 sections hold normal mucosa, adenoma and carcinoma
  together (6723_3, 7003_8, 8270_6, 8899_5); one capture is all normal (8578_4). HTAN H&E WSIs
  (Level 2, CRDC/SB-CGC, not downloaded): 50 specimens (20 CRC, 25 polyp, 2 normal), 26 of them the
  same specimen as an scRNA L4 sample, 21 of the 54 full-release paired people. DNA: 208 exome
  VCFs (HTAN governance hold) and the open OSF WES MAF (97 samples, all 7 Visium polyps).
- **H&E resolution in hand is coarse:** Visium `hires` images are 3.4–3.9 µm/px, one spot ≈ 15 px.
  Pathology foundation models expect ~0.5 µm/px. The authors' "fullres" scale factors imply
  0.9–1.9 µm/px originals (Synapse Visium auxiliary TIFs, 47 files, not downloaded).
- **Foundation models reachable from the login node:** owkin/phikon-v2 open; UNI2-h, CONCH,
  H-optimus-0 gated (HF token + accept terms).
- Known negatives that constrain the design: expression-only anomaly on Visium spots failed (E2);
  DNA as an input is a few driver bits almost equal to the route label, so it serves as a judge, not
  a fused modality.

Proposals given to the owner (chat 2026-12-16): P1 normal-referenced *directional* anomaly
detection across cells and H&E patches (recommended; reuses Detect/Predict, adds an H&E arm on the
48 Visium captures); P2 single-cell → Visium → H&E distillation of route programs, judged by DNA;
P3 which modality closes the Predict gap (image / DNA as the condition); P4 multimodal
normal→adenoma→carcinoma spot segmentation. Waiting for the owner's choice.

## 2026-12-16 — ICME: owner chose P3; data pulled, and one finding that reshapes P3

Owner (2026-12-16): go with P3 ("which modality closes the Predict gap"), download whatever Synapse
serves, HF read token at `HF.token`. Token set to mode 600 and added to `.gitignore` (`/HF.token`).

**Synapse downloads now work from this host.** The KNOWLEDGE.md note that S3 bytes are unreachable
from the Claude Code sandbox is stale — `synapse_get.py` fetched files with md5 verification today.
Caution: two copies of the script writing the same `.part` file collide (one renames, the other
fails); run one at a time.

Downloaded / inventoried:
- **Full-resolution H&E for all 7 Visium polyp captures** (Visium auxiliary TIFs, ~2.5–4 GB each,
  ~22 GB total) → `/nfs-stor/$USER/HTA11/data/synapse/visium_aux/`. Mapping capture → synID:
  7319_2 (8622 A) syn51156747, 7319_3 (8622 B) syn51156748, 7319_4 (1938) syn51156749,
  8270_1 (7862) syn51156755, 8270_2 (10711) syn51156756, 8270_3 (7663) syn51156757,
  8270_5 (6134) syn51156758. The remaining 40 auxiliary TIFs (121 GB) are carcinoma captures.
  This matters because the `ST_master` H5ADs only carry `hires` images at **3.4–3.9 µm/px**
  (one spot ≈ 15 px); the auxiliary TIFs are the ~0.25–0.5 µm/px originals.
- **HTAN H&E and MxIF Level 2 are NOT on Synapse**: all 50 H&E synIDs answer 403 with a valid
  registered-user token. Per HTAN docs they live in the NCI General Commons (ex-CDS) and reach
  SB-CGC; the only documented command-line route is `gen3-client` with an API key from
  https://nci-crdc.datacommons.io (profile → credentials.json), or a DRS manifest imported into a
  CGC project. `gen3` installs from PyPI here. Request table written:
  `derived/icme/crdc_image_request.tsv` (50 H&E + 240 MxIF rows, with participant, biospecimen,
  pathology group, pixel size). 20 of the 50 H&E files carry real whole-slide dimensions
  (18k–64k px at 0.25 µm/px); 30 carry a placeholder 1616×4668. MxIF files are real
  (e.g. 7540×5702 at 0.325 µm/px). **Blocked on the owner's CRDC/SB-CGC login.**
- Image inventory from the portal manifest: `derived/icme/image_inventory.tsv`
  (`scripts/icme_image_inventory.py`, run under `srun --mem=20G`).

**Finding that reshapes P3: the DNA condition is collinear with the route label.** Over the 24
DIS+VAL paired people who have an exome VCF (`derived/extra_g1a/g1a_route.tsv`), driver prevalence
by route is: `wnt_on` 1.00 / 0.00, `APC_trunc` 0.92 / 0.00, `BRAF_V600E` 0.00 / 0.55,
`CTNNB1_hot` 0.15 / 0.00; `KRAS_hot` 0.31 / 0.00 (4 people) and `AMER1_trunc`, `FBXW7_any`
(1 each) are the only features adding anything beyond route; `TP53_any`, `SMAD4_trunc`,
`RNF43_trunc`, `ZNRF3_trunc`, `PIK3CA_hot` are all zero (these are polyps, and the 209 VCFs are
germline-filtered tumour-only re-uploads). **So "DNA as the condition" cannot be P3's positive
result** — at best it yields a clean negative ("DNA adds nothing the route label does not already
give"). No NEWCo person has a VCF (0 / 13).

Gap being targeted, from `derived/direction/dir2_summary.tsv` (raw space, LOPO, 35 polyps):
route-conditioned field 0.664 → real cell-state mix 0.684 → the person's own polyp centre 0.846 →
split-half ceiling 0.952. P3 measures `gap_closed = (cos − 0.664) / (0.846 − 0.664)`.

**P3a submitted** (job 492754, `--test`): `scripts/icme_p3_condition.{py,sh}`, leave-one-person-out
over the 32 DIS+VAL people, residual field with an extra conditioning vector; conditions route
(baseline), size, hist (subtype one-hot), dna (6 driver bits), normal (the person's own healthy
lining: 9 state shares + 8 PCs), all. Controls: `--perm` shuffles the condition across training
people within route, plus a paired signed-rank test per polyp. Output `derived/icme/p3/`.

**P3b, the reframing worth taking:** evaluating an image condition at *person* level gives n = 6
(Visium) or 21 (CRDC H&E) — too few. At **spot** level the 7 polyp captures give 2,542 spots
(`derived/direction_spatial/dirsp_spots.tsv.gz`) each with an H&E patch from the full-resolution TIF
and a measured expression direction, and the 40 carcinoma captures would add ~114k more. The
question becomes "does the H&E patch predict the direction at that spot, beyond the route-only
field?" — same quantity, thousands of samples, within-person, and image-native. Not yet started.

### P3a pipeline validated, full run submitted (2026-12-16)

Test job 492754 ran end to end (3 people, 450 steps — numbers meaningless, pipeline proven).
Two observations carried into the full run: (1) with extra conditioning dimensions the early stop
sometimes picks step 0, i.e. the network never beats its own residual initialisation and the score
collapses onto `cos_centre` — the summary now counts these as `fallback_to_centre`, and a condition
whose "gain" is really a fallback must not be read as a result; (2) 26 of 48 polyp pairs carry DNA
(24 DIS+VAL people), 0 in NEWCo.

Full run **492827**, permutation control **492828** (condition shuffled across training people
within route). Both LOPO over 32 people, 3000 steps, conditions route/size/hist/dna/normal/all,
frozen NEWCo for route/hist/normal. Output `derived/icme/p3/p3_{pairs,summary}{,_perm}.tsv`.

All 7 polyp-capture H&E TIFs are down and md5-verified (16 GB incl. the two CytAssist test files).

## 2026-12-18 — Pushed everything to GitHub; Muhammed asked to audit and rewrite the paper

Committed all uncommitted work since `ee4e744` (paper v2/v3 + supplements and PDFs, final-talk
deck edits, direction-field scripts and fig45–49, tissue panel, ICME P3 scripts, report pages) and
pushed `midterm-feasibility` and `main` to the same commit. Owner then asked Muhammed Bah to
audit the full manuscript (`presentation/final_paper/draft_v3.md`, `supplement_v3.md`) against the
repo's results and to rewrite the paper himself. Reason: the course rules (KNOWLEDGE.md) require
submission prose to be written by the students; the v3 draft is AI-assisted and needs a human
author's rewrite plus an independent check of every number. Derived data stay on `/nfs-stor` and
are not in git; every number in the draft points to a script and a `report/` entry.
