# Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

## Abstract

Colorectal cancer caused an estimated 918,000 deaths worldwide in 2024 (1) and develops mainly
through two kinds of polyp, conventional adenomas and serrated lesions. Because gene expression
differs between people, we read each polyp against healthy colon lining from the same person, in 33
participants of the HTAN Vanderbilt single-cell study. A paired gene map separates the two routes:
358 genes change in both, 211 only in conventional and 155 only in serrated polyps by our criteria.
**Detect:** scored against other participants' healthy cells, a biopsy was called polyp or healthy
with an AUROC of 0.88 (26 of 35 polyps found, 46 of 49 healthy biopsies correctly called).
**Predict:** a network trained on other participants predicted each healthy cell's inferred
direction of change as well as a simple arrow to the route's average polyp (median cosine 0.67 and
0.68); these directions named the route of 30 of 35 polyps, but healthy lining alone did not (15 of
35, chance). **Map:** with the participant's own single cells as reference, polyp-associated cells
matched the pathologist's outline better in 3 of 4 sections. **Check with DNA:** the expression-based
route matched the same polyp's mutations in 12 of 14 Wnt-altered and 8 of 8 BRAF V600E polyps. In 44
further participants from the same centre, three of seven prespecified tests passed: the gene map,
the frozen biopsy detector and the route call. The study compares existing tissue and cannot show
whether healthy lining forecasts future polyps.

## 1. Introduction

Most colorectal cancers begin as polyps, which follow one of two main routes. Conventional adenomas
usually start with loss of APC and accumulate further mutations in a well-described sequence (2).
Serrated lesions usually start with BRAF activation and widespread gene silencing (3) and are
estimated to give rise to 15–30% of colorectal cancers (4). Many are flat and pale, so they are
easier to miss at colonoscopy. Telling the two routes apart, cell by cell and in the tissue itself,
matters for early detection.

Single-cell atlases have mapped both routes. Chen et al. (5) defined an adenoma-specific cell (ASC)
that arises from crypt stem cells and a serrated-specific cell (SSC) that arises from differentiated
cells through metaplasia. Later work followed polyps into cancer (6) and through space (7), and
traced the clonal origins of precancer by lineage recording in mice and clonal analysis of human
polyps (8). Even healthy crypts carry cancer-gene mutations (9).

People differ in genetics, age, colon site and sample handling, sometimes as much as a disease
effect. The Vanderbilt cohort of Chen et al. (5) includes healthy lining from most people who gave a
polyp. We make that pairing the centre of every analysis: each polyp is read against the same
person's lining, results are checked with each person left out, and frozen models are tested in a
further cohort.

We ask whether healthy lining is enough of a reference to answer four questions about a polyp
(Fig. 1). **(a) Detect:** is this biopsy a polyp? **(b) Predict:** in which direction does a healthy
cell's expression differ from the same person's polyp, and does that direction name the route?
**(c) Map:** where is the polyp in the tissue? **(d) Check with DNA:** does the route read from gene
activity match the polyp's own mutations? Under all four sits a paired gene map of the two routes.

![Figure 1|0.85](../../figures/talk_recap_v5.png)

**Figure 1. The four tasks.** (a) Detect: cells are placed by their genes; a cell far from the
healthy cells of other participants is flagged. (b) Predict: a healthy cell, its inferred direction
(toward the cells of the same person's polyp it is matched to) and our predicted direction. (c) Map:
a tissue spot of about ten cells is split into cell types with single cells as reference. (d) Check
with DNA: a polyp called conventional is expected to carry a Wnt pathway alteration, one called
serrated BRAF V600E. Schematic, not data.

## 2. Methods

**Data.** HTAN Vanderbilt epithelial single-cell data (5) comprise a discovery set (DIS; 65,088 cells)
and a validation set (VAL; 57,723 cells), with nine cell-state labels. Thirty-three
participants gave both healthy lining and a polyp: 19 with a conventional polyp (tubular or
tubulovillous adenoma) and 15 with a serrated one (hyperplastic polyp or sessile serrated lesion),
one of them with both (Supplementary Fig. S1). One participant had only 50 healthy cells, too few for
Detect and Predict, which therefore use the other 32. A third cohort from the same centre (NEWCo;
70,296 cells, 44 new participants) was held out; its cells carry a median of 2,500–3,600
transcripts, against 5,300–9,600. Tissue comprised seven Visium
polyp sections from six of the 33 participants and carcinoma sections from 20 patients (11
microsatellite stable, MSS; 9 unstable, MSI) (7). DNA comprised 208 exome variant files from 124
participants, downloadable after registration; they cover polyps, carcinomas and other tissue.

**Gene map.** Counts were summed per specimen (10). For each route we fitted a paired PyDESeq2 model
(11) over DIS and VAL with the participant in the design, so that every polyp is compared with the
same person's lining. A gene is a hit at adjusted p < 0.05 and an absolute log2 fold change above 1.
Shared genes are hits in both routes with the same sign; route-specific genes are hits in one route
whose fold changes also differ between routes (adjusted p < 0.05). Models were refitted with each
participant left out. Pathways were tested on Hallmark sets (12, 13) and by KEGG over-representation,
transcription factors by CollecTRI target activity (14).

**Detect.** For each held-out participant, gene selection, scaling and 50 principal components were
fitted on other participants' healthy and polyp cells. Each biopsy cell was scored by its mean
distance to its 15 nearest healthy cells of other participants and flagged above the 95th percentile
of healthy calibration cells; a biopsy was called polyp when its share of flagged cells exceeded the
95th percentile of other participants' healthy biopsies. Variational autoencoders (15) trained on the
same healthy cells gave a comparison reference (16), also with scArches mapping (17). A biopsy's
route is the sign of the conventional-specific minus serrated-specific gene score, with gene sets
refitted without that participant; ten published markers (5) served as a comparator.

**Predict.** In the first run, one set of 50 principal components was fitted on all DIS and VAL
cells, including held-out participants (an unsupervised step). Within each participant, healthy cells
were matched to that person's polyp cells by entropic optimal transport (18, 19), reaching every
polyp cell, as used to link snapshots in time (20). A healthy cell's inferred direction is the unit
vector to the mean of its matched polyp cells. A small network v(x, route), trained
leave-one-participant-out on 1 − cosine, predicts a direction at any point. Baselines were one arrow
per route, the mean direction of the 50 nearest training cells, and an arrow to the centre of other
participants' polyps of that route (route average). Split-half agreement, from matching two random
halves of the polyp, measures how repeatable the matching is. A polyp was assigned the route whose
learned directions fit its inferred ones better. A second run used genes shared with NEWCo, fitted components on DIS and VAL and projected
NEWCo; it added a learned correction to the route average and, as reference points, the polyp's
observed cell-state mix and centre. NEWCo networks were frozen.

**Map.** DestVI (21) splits each Visium spot into cell types, with the participant's own or other
participants' single cells as reference. Purity, the share of ASC and SSC in a spot, was compared with
the pathologist's annotation before and after averaging each spot with its six neighbours. Each
section's route was also called by published markers (5) in annotated lesion spots. Exploratorily,
each spot was placed in the Predict components, given a baseline (the mean of its 15 most similar
normal spots) and scored by its displacement along the predicted direction, from a network trained
without the six participants with sections.

**Check with DNA.** Files on older genome builds were lifted to GRCh38. A Wnt pathway alteration is a
truncating APC variant or a CTNNB1 hotspot; the serrated marker is BRAF V600E. Expectations were
recorded before calls were made. Results are reported per file, per participant and per distinct
matched specimen.

**Validation and carcinoma.** Seven tests and pass marks were fixed before NEWCo was opened
(Fig. 7C): gene-set sign agreement; the frozen detector, and the same recipe refitted within NEWCo
(each AUROC ≥ 0.80 with ≥ 85% of healthy biopsies correctly called); the route call; and three
single-cell tests. The NEWCo direction analysis and the carcinoma comparison (scored with the route
gene sets) were added later.

## 3. Results

**3.1 A gene map of the two routes.** The paired models found 1,122 genes that change in
conventional polyps and 846 in serrated polyps: 358 shared, 211 conventional-specific and 155
serrated-specific (Fig. 2). The conventional-specific set is led by Wnt targets (APCDD1, NKD1, ASCL2,
AXIN2, LGR5) and the serrated-specific set by gastric genes (TFF1, TFF2, CTSE, ANXA10); shared genes
include MUC5AC and REG4, consistent with earlier work (2, 3, 5). "Route-specific" means passing in
one route and differing between routes, not absence from the other. With any one participant
removed, the sets overlapped the full sets with a median Jaccard index of 0.81 to 0.93, and
hyperplastic polyps and sessile serrated lesions changed similarly (r = 0.88 across 716 hits;
Supplementary Fig. S2). In four of seven conventional summaries the change grew with polyp size
(ρ = 0.61 to 0.74; Supplementary Fig. S3).

The regulators agree with the genes. In conventional polyps the KEGG Wnt pathway was
over-represented (FDR 1.6e-7), TCF7L2 target activity was inferred to be higher, and RNA of the
stem-cell regulators LEF1, TCF7 and ASCL2 rose 2.4- to 4.9-fold. In serrated polyps the targets of
AP-1, NF-κB and the cholesterol regulators SREBF1 and SREBF2 were active (all FDR ≤ 0.0003), and RNA
of the gastric regulator PDX1 rose (Supplementary Fig. S4). Within absorptive, goblet and
transit-amplifying cells, 122 to 851 genes changed per comparison, 96 to 100% of them in the same
direction as in the whole specimen; stem cells were too sparse to test (three hits per route;
Supplementary Fig. S5).

![Figure 2|0.9](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-specific and
serrated-specific sets in each cohort and in the pooled fit. (b) Each dot is a gene: change in
conventional (x) and serrated (y) polyps against the person's own lining (log2). Wnt targets lie
along the x-axis, gastric genes along the y-axis and shared genes on the diagonal. (c) Where the
discovery-only sets fall in the pooled fit.

**3.2 Detect: a polyp biopsy has many cells far from healthy ones.** Scored against other
participants' healthy cells only, a biopsy was called polyp or healthy with an AUROC of 0.88 (95% CI
0.79–0.95): 26 of 35 polyps were found and 46 of 49 healthy biopsies correctly called healthy (Fig. 3). Detection
depended on the share of polyp-specific cells: 25 of 27 polyps with at least 5% were found but only
1 of 8 below, which holds seven of the nine misses. A variational
autoencoder found 18 of 35 polyps with the same specificity (AUROC 0.82, 0.73–0.91); a classifier
trained on labelled cells reached 0.95. A matched
healthy sample is not needed: with a second healthy biopsy of the same person as the control (17
participants), other participants' cells as reference gave 0.87 and the person's own healthy
biopsy 0.77.

With gene sets held out from the tested participant, the route of 29 of 35 polyps was right (26 of
27 with at least 5% polyp-specific cells); ten published markers gave 30 of 35. Within a person,
cell-level AUROCs were 0.84 and 0.87 with the person's own healthy cells as reference and 0.82 and
0.74 with other participants', against 0.94 and 0.92 for the trained classifier; genes a healthy
model reconstructs worst overlap partly with the route genes (Supplementary Figs. S6–S8).

![Figure 3|0.8](../../figures/fig42_specimen_call.png)

**Figure 3. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference. (B) The same with other participants' healthy
cells as reference; the dashed line is the median cut set on other participants. (C) Specimen AUROC
per reference and model; filled = against a second healthy specimen. (D) Specimen score against the
share of polyp-specific ("new") cells in the polyp; open = polyp not called. (E) Route score per
polyp with gene sets held out from the person; cross = wrong route. (F) Route accuracy for polyps
with at least 5% polyp-specific cells and with fewer.

**3.3 Predict: a route-level direction of change.** Over 35 participant–subtype comparisons (32
participants), the predicted and inferred directions agreed at a median cosine of 0.67, against 0.40
for one arrow per route and 0.60 for the 50 nearest training cells. The network did not beat the
route average (0.68); it learned something close to an arrow to the route's average polyp.
Split-half matching gave 0.95, a measure of how stable the inferred directions are (Supplementary
Fig. S9). Given the wrong route, agreement fell to 0.54, and inferred directions fit the correct
route's field better in 30 of 35 comparisons, level with simpler rules (29 of 35). Healthy cells
alone named the route in 15 of 35, which is chance.

In the second run (Fig. 4) the route average gave 0.66; centring each person's cells, a learned
correction or polyp size gave 0.63 to 0.69, none improving on it consistently. The polyp's observed
cell-state mix raised agreement to 0.68 and its observed centre to 0.85; both use the polyp itself,
so they show what information is missing, not what can be predicted. Agreement was higher in polyps
with more polyp-specific cells (ρ = 0.67). An earlier predictor of the whole polyp profile from the
person's own lining beat the route average in 24 of 33 participant–route comparisons in DIS and VAL
but in only 5 of 14 in NEWCo (Supplementary Figs. S10, S11).

![Figure 4](../../figures/fig48_direction_ladder.png)

**Figure 4. How well the direction is predicted, and what limits it.** One dot per participant–subtype
comparison (blue conventional, orange serrated); bar = median cosine between predicted and inferred
direction (axis label "real direction"). Left: the 32 training participants, each left out in turn.
Middle: 12 NEWCo participants, networks frozen. From left to right the predictor is given more about
the polyp: its route only (arrow to the average polyp; learned network), its observed cell mix, its
observed centre; the last column ("best possible") is the split-half agreement of the matching, not
an upper bound on prediction. Right: agreement against the share of polyp-specific cells. This run
uses the genes shared with NEWCo, which moves values by about 0.01.

**3.4 Map: the polyp in tissue.** Published markers called the route of all 7 sections correctly
within the pathologist's lesion regions; DestVI called 6 of 7 with the participant's own reference
and 5 of 7 with others'. With the own reference, DestVI found ASC in two adenomas where other
participants' cells found none (shares 0.19 and 0.08, against 0.00). In the four sections that also
hold normal tissue, the own reference separated polyp from normal spots better in three. Purity
followed the annotation with an AUROC of 0.62 to 0.85 (0.67 to 0.95 after neighbour averaging),
while the supplied copy-number score stayed near chance (0.44 to 0.54; Supplementary Figs. S12,
S13).

*Direction on tissue (exploratory).* Against the annotation, the direction score gave AUROCs of
0.69, 0.57, 0.93 and 0.37 in the four sections. In the strongest, a serrated section, 74 of 86 polyp
spots scored above 90% of lining spots, and 7 of the 15 top-scoring lining spots lay within three
spots of the polyp, against 4.1 expected (Fig. 5). The score agreed more with the gene-map labelling
than with the annotation, but both come from the same RNA. Lining near a polyp showed no clear
gradient with distance (Supplementary Figs. S14, S15). No tissue was followed in time, so this
cannot speak to future progression.

![Figure 5|0.85](../../figures/report_panel_tissue.png)

**Figure 5. The polyp in tissue.** Three Visium sections (rows), one dot per spot; for 8270_1 only
the tissue piece that holds the polyp is drawn, turned a quarter turn. Columns: the H&E image; the
pathologist's annotation; the gene map, coloured by which route's genes are higher (orange
serrated, blue conventional; darker = more, relative to the section's healthy lining); the share of
polyp-specific cells (ASC + SSC) with the person's own single cells as reference (in 8270_5 the
person's own cells hold almost no polyp-specific cells, so this map stays empty; all seven sections
are in Supplementary Fig. S12); and each spot's expression difference from its matched
healthy-lining baseline along the direction predicted for each route, in the same colours. Rings:
the 15 healthy-lining spots with the highest scores for the section's own route.

**3.5 Check with DNA: the mutations match the route.** No model used DNA. By file, a Wnt pathway
alteration was present in 53 of 62 adenoma and 2 of 22 serrated files, and BRAF V600E in 17 of 22
serrated and 0 of 62 adenoma files (one-sided Fisher p = 1.6e-10 and 1.0e-13; Fig. 6); some
participants contribute several files. All 21 participants in the conventional group carry a Wnt
alteration and none BRAF V600E; 8 of 13 in the serrated group carry BRAF V600E and none a Wnt
alteration. In the same specimen, the expression score called 12 of 14 Wnt-altered adenomas
conventional (the two misses have under 1% ASC) and all 8 BRAF V600E lesions serrated. One tubular
adenoma scored serrated-like in a participant whose BRAF V600E came from another lesion; it is not
counted as a same-lesion match. Concordance supports the expression-based routes but does not
establish the origin of every polyp.

![Figure 6|0.8](../../figures/fig46_vcf_drivers.png)

**Figure 6. Driver mutations against the route.** (A) Polyp exome files by histology (counts are
files). (B) Participants with a single-cell route. (C) Driver mutations per participant; filled =
present. (D) Route score from gene activity against the share of polyp-specific cells, marked by
genotype; the title counts files (13 of 15), which is 12 of 14 distinct polyps.

**3.6 New participants, and carcinoma.** In NEWCo, three of seven prespecified tests passed (Fig. 7).
Of the frozen gene-set genes present, 95 to 100% changed in the same direction (about 70% for all
genes; r = 0.89 to 0.94 with the original fold changes). The frozen detector reached an AUROC of 0.83
(0.70–0.93), finding 39 of 57 polyps and correctly calling 18 of 21 healthy biopsies, and the route
was right in 48 of 57 polyps, 41 of 42 with at least 5% polyp-specific cells. Four tests failed. The
detector refitted within NEWCo reached 0.79 against a mark of 0.80. SSC no longer stood further from
other polyp cells than ASC (0.72 against 0.75); serrated polyp cells separated from the person's
healthy cells at 0.748 against a mark of 0.750; and ASC no longer matched healthy stem cells best (0
of 6, against 11 of 14 before; three of the six had at most 16 healthy stem cells; Supplementary
Fig. S16). In the later direction analysis the frozen networks gave 0.69 and named the route in 11
of 13 comparisons, but early stopping kept no learned correction, so this is the route-average
result (Fig. 4).

Among 20 carcinoma patients with tissue, the route score placed all 11 MSS tumours above all 9 MSI
tumours (AUROC 1.00, exact p ≈ 0.000012; none of 1,000 random gene-set pairs reached it), although
the predefined cutoff placed only 6 of 9 MSI tumours on the serrated side (Supplementary Fig. S17).
The outcome is microsatellite status; precursor routes are unknown. Of 22 patients with genotypes,
APC truncations were found in 10 of 12 MSS and 2 of 10 MSI tumours (Supplementary Figs. S18, S19).
Exploratorily, 50 of 267 shared polyp genes changed further in MSS carcinoma (18.7%, against 8.5% for
matched random genes), in different people (Supplementary Fig. S20).

![Figure 7|0.85](../../figures/fig45_newco_validation.png)

**Figure 7. The test in new participants.** (A, B) Each gene of the frozen gene map: fold change in
the original cohorts (x) and in NEWCo (y). (C) The seven prespecified tests: open = original cohorts,
filled = NEWCo (dark = passed, red = failed), line = pass mark set before looking; the original route
value uses the full gene sets (31 of 35), not the held-out sets of Section 3.2. (D) Route score per
biopsy in NEWCo against its share of polyp-specific cells; cross = wrong route.

## 4. Discussion

Healthy lining is a usable reference for reading a polyp. Detect needs only other participants'
healthy cells, so a single biopsy can be scored with a simple model; it fails mainly when the biopsy holds few polyp-specific cells. The paired gene map recovers the known biology
of both routes within each person and keeps its direction in new participants. Map gains from the
person's own cells, which find adenoma cells that other participants' cells miss, and the route read
from expression agrees with the polyp's own mutations.

Predict is the weakest step. The learned directions are a property of the route and do no better
than an arrow to the route's average polyp, and healthy lining alone does not reveal the route.
Knowing where this person's polyp sits would help most (0.85), so a polyp biopsy, not more modelling
of healthy cells, is what would improve it. No cell or tissue was followed in time, so an inferred
direction describes a match between two samples from one person, not a cell's history or future.

In the held-out cohort the gene- and biopsy-level results replicated, while the refitted detector and
the three single-cell tests did not; roughly half the transcripts per cell may explain this, but its
role was not isolated. The study draws on one centre. Next steps are to test the frozen models at
another centre, fit one gene map on all three cohorts after reporting the held-out results, and
collect deeper single-cell data to settle where polyp-specific cells come from.

## References

1. Sung H, et al. Global cancer statistics 2024: GLOBOCAN estimates of incidence and mortality
   worldwide for 34 cancers in 186 countries. *CA Cancer J Clin* 76(4), e70090 (2026).
2. Fearon ER, Vogelstein B. A genetic model for colorectal tumorigenesis. *Cell* 61, 759–767 (1990).
3. Snover DC. Update on the serrated pathway to colorectal carcinoma. *Hum Pathol* 42, 1–10 (2011).
4. Crockett SD, Nagtegaal ID. Terminology, molecular features, epidemiology, and management of
   serrated colorectal neoplasia. *Gastroenterology* 157, 949–966.e4 (2019).
5. Chen B, et al. Differential pre-malignant programs and microenvironment chart distinct paths to
   malignancy in human colorectal polyps. *Cell* 184, 6262–6280.e26 (2021).
6. Becker WR, et al. Single-cell analyses define a continuum of cell state and composition changes
   in the malignant transformation of polyps to colorectal cancer. *Nat Genet* 54, 985–995 (2022).
7. Heiser CN, et al. Molecular cartography uncovers evolutionary and microenvironmental dynamics in
   sporadic colorectal tumors. *Cell* 186, 5620–5637.e16 (2023).
8. Islam M, et al. Temporal recording of mammalian development and precancer. *Nature* 634,
   1187–1195 (2024).
9. Lee-Six H, et al. The landscape of somatic mutation in normal colorectal epithelial cells.
   *Nature* 574, 532–537 (2019).
10. Squair JW, et al. Confronting false discoveries in single-cell differential expression.
    *Nat Commun* 12, 5692 (2021).
11. Muzellec B, et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis.
    *Bioinformatics* 39, btad547 (2023).
12. Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 1,
    417–425 (2015).
13. Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting
    genome-wide expression profiles. *Proc Natl Acad Sci USA* 102, 15545–15550 (2005).
14. Müller-Dott S, et al. Expanding the coverage of regulons from high-confidence prior knowledge
    for accurate estimation of transcription factor activities. *Nucleic Acids Res* 51, 10934–10949
    (2023).
15. Lopez R, et al. Deep generative modeling for single-cell transcriptomics. *Nat Methods* 15,
    1053–1058 (2018).
16. Dann E, et al. Precise identification of cell states altered in disease using healthy
    single-cell references. *Nat Genet* 55, 1998–2008 (2023).
17. Lotfollahi M, et al. Mapping single-cell data to reference atlases by transfer learning.
    *Nat Biotechnol* 40, 121–130 (2022).
18. Chizat L, et al. Scaling algorithms for unbalanced optimal transport problems. *Math Comput* 87,
    2563–2609 (2018).
19. Cuturi M. Sinkhorn distances: lightspeed computation of optimal transport. *Adv Neural Inf
    Process Syst* 26, 2292–2300 (2013).
20. Schiebinger G, et al. Optimal-transport analysis of single-cell gene expression identifies
    developmental trajectories in reprogramming. *Cell* 176, 928–943.e22 (2019).
21. Lopez R, et al. DestVI identifies continuums of cell types in spatial transcriptomics data.
    *Nat Biotechnol* 40, 1360–1369 (2022).
