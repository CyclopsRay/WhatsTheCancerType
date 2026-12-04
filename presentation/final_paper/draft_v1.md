# Reading Each Polyp Against Its Own Healthy Lining: Detecting, Predicting and Mapping the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

<!-- First draft, 2026-12-04. Every number comes from report/12_04_report.md; sections named in
     the note at the end. Rendered with scripts/report_to_pdf.py; target 8 pages. -->

## Abstract

Colorectal cancer grows out of two kinds of polyp, conventional adenomas and serrated lesions, and
it causes about 900,000 deaths a year (1). Single-cell atlases describe both kinds, but they pool
cells from many people, so they cannot say how one person's polyp differs from that person's own
healthy tissue. We read every polyp against the healthy lining of the same person, in 33 people
from two independent cohorts. This paired reading gives three results. First, it yields a stable
gene map of the two routes: 358 genes change in both, 211 only in conventional and 155 only in
serrated polyps, and the regulators behind them are Wnt / β-catenin for the conventional route and
NF-κB, AP-1 and a gastric programme for the serrated route. Second, healthy lining is enough to find polyp cells without any labels: within a person, a
label-free score separates polyp cells from healthy cells with a median AUROC of 0.95 for
conventional and 0.90 for serrated polyps, level with a classifier trained on labelled cells, and
a single biopsy scored against other people's healthy cells is called polyp or healthy with an
AUROC of 0.88 and assigned its route in 29 of 35 cases. Third, the healthy lining carries a personal baseline that the polyp keeps, and the person's
own cells sharpen the map of the polyp in tissue. The same gene map carries over to cancer: it
orders microsatellite-stable and unstable carcinomas by route, and the shared polyp genes keep
rising in carcinoma.

## 1. Introduction

Most colorectal cancers begin as polyps, and polyps follow one of two routes. Conventional adenomas
start with loss of APC, climb a well-known ladder of mutations (2), and give rise to most
colorectal cancers. Serrated lesions start with BRAF activation and widespread gene silencing (3),
and give rise to about a quarter of colorectal cancers (4). Serrated lesions are flat and pale, so
they are easier to miss at colonoscopy. Telling the two routes apart, cell by cell and in the
tissue itself, matters for early detection.

Single-cell atlases have mapped both routes. Chen et al. (5) defined an adenoma-specific cell (ASC)
that grows from crypt stem cells and a serrated-specific cell (SSC) that arises from mature cells
through metaplasia. Becker et al. (6) described a stem-like continuum from polyp to cancer, Heiser
et al. (7) followed tumour evolution in space, and Islam et al. (8) showed that some polyps start
from several founder cells. Healthy crypts already carry cancer-gene mutations long before a polyp
appears (9).

These atlases share one design: cells from many people are pooled, and a polyp is compared with
healthy tissue in general. People differ, however, in genetics, age, site and sample handling, and
these differences are as large as many disease effects. A pooled comparison therefore mixes "this
is a polyp" with "this is a different person". Marker genes avoid the problem for typical polyps,
but they need to be chosen in advance and they give one label per lesion.

The data offer a direct way around this. Most people in the Vanderbilt cohort gave both a polyp and
a piece of their own healthy lining. We use the healthy lining as each person's own reference and
ask three questions (Fig. 1). **Detect:** can a model of healthy lining find the polyp cells,
without labels? **Predict:** what does a person's healthy lining tell us about their polyp?
**Map:** where is the polyp in tissue, and which route is it? Under all three sits a paired gene
map of the two routes, which we then follow into carcinoma.

![Figure 1](../../figures/report_fig1.png)

**Figure 1. The three questions.** (a) Detect: a model that knows only healthy lining rebuilds
healthy cells well and polyp cells badly. (b) Predict: healthy cells are matched to polyp cells of
the same person, and a predictor learns the step from lining to polyp on other people. (c) Map:
each tissue spot holds about ten cells; it is split into cell types with the person's own single
cells as reference. Schematic, not data.

## 2. Methods

**Data.** HTAN Vanderbilt epithelial single-cell objects (5): a discovery set (DIS; 65,088 cells,
62 specimens) and an independent validation set (VAL; 57,723 cells, 59 specimens), with the
authors' nine cell-state labels. 33 people have both healthy lining and a polyp: 19 with a
conventional polyp (tubular or tubulovillous adenoma) and 15 with a serrated one (hyperplastic
polyp, HP, or sessile serrated lesion, SSL); one person has both (Supplementary Fig. S1). Seven Visium polyp sections come
from six people who also have single-cell data (7). For the carcinoma extension we used the
published carcinoma single cells, Visium sections of 20 carcinoma patients (11 microsatellite
stable, MSS; 9 unstable, MSI) and matched-normal exome calls from the same study (7).

**Paired gene map.** Counts were summed per specimen (pseudobulk) (11). One PyDESeq2 model (10) was
fitted over both cohorts, with each person as a block, so that every polyp is compared with the
same person's lining. A gene is a hit at adjusted p < 0.05 and more than two-fold change. Shared
genes are hits in both routes with the same sign; route-only genes are hits in one route and differ
significantly between routes. For stability we refitted the model with each person left out in
turn. Pathways were tested by ranked enrichment on Hallmark sets (17, 18), and transcription
factors by the signed activity of their targets in the CollecTRI network (19): activated targets up
and repressed targets down.

**Detect.** Every test leaves one person out, so the model never saw the person it scores. We
trained variational autoencoders (12) on healthy cells of the other people, as a healthy reference
(13), and compared three kinds of score: how badly a cell is rebuilt (negative-binomial deviance,
adjusted for sequencing depth), its distance to healthy cells in the hidden layer, and its distance
after the held-out person is mapped onto the reference with scArches (20). Each score was computed
against other people's healthy cells and against the person's own healthy cells. Two benchmarks
frame the result: plain principal components with nearest neighbours, and a classifier trained on
the labelled cells of other people. Per-cell p-values come from a held-out half of the person's own healthy cells, and cells are
flagged at a false discovery rate of 10 %. For a whole biopsy, the score is the share of its cells
beyond the 95th percentile of healthy cells, with other people's healthy cells as the only
reference and the threshold set without the held-out person; its route is the sign of the
conventional-only minus serrated-only score, with gene sets refitted without that person.

**Predict.** A ladder of predictors, each scored by the energy distance between predicted and real
polyp cells in 30 principal components, with four people held out per fold: the person's healthy
cells unchanged; the average polyp of other people on the same route; that average plus a share λ
of the person's own healthy offset; and a flow-matching network (15) trained on healthy and polyp
cells paired by unbalanced optimal transport (14). Each predictor was also run from another
person's healthy lining (a swap) to test whether the person matters.

**Map.** DestVI (16) splits each Visium spot into cell types, with the person's own single cells
or other people's cells as reference. Purity is the share of polyp-only cells (ASC + SSC) in a
spot. The route of a section is called from marker genes (Wnt targets against MUC5AC, TFF1,
ANXA10). Purity is compared with the pathologist's outline by AUC, raw and after averaging each
spot with its six neighbours.

**Carcinoma.** Each carcinoma was scored by the conventional-only minus the serrated-only gene set.
For the step from polyp to carcinoma, lesion cells of MSS carcinomas were compared with lesion
cells of conventional polyps (specimen pseudobulks), and set genes were classed as continuing
(significant, more than two-fold, same direction) or holding; random gene sets of the same size
give the chance rate.

## 3. Results

**3.1 A stable gene map of the two routes.** The pooled paired model finds 1,122 genes that change
in conventional polyps and 846 in serrated polyps. They fall into three sets: 358 shared, 211
conventional-only and 155 serrated-only (Fig. 2). Shared genes include MUC5AC and REG4 (up) and
AQP8 and CLCA4 (down). The conventional-only set is led by Wnt targets (APCDD1, NKD1, ASCL2, AXIN2,
LGR5) and the serrated-only set by gastric genes (TFF1, TFF2, CTSE, ANXA10). The sets are stable:
when any one person is removed and the model refitted, the sets overlap the full ones with a median
Jaccard index of 0.81 to 0.93, and 214, 105 and 80 genes stay in their set in every refit. Every
named textbook gene stays a hit in every refit (Supplementary Fig. S2). Pooling matters here: sets defined on the discovery
cohort alone are two to four times smaller for the route-only genes (53 and 68), and the pooled
fit is what makes them stable.

The serrated route is one programme. Fitting hyperplastic polyps and sessile serrated lesions
separately gives fold changes that agree closely (r = 0.88 over 716 serrated hits), no gene differs
significantly between them, and hyperplastic polyps carry as many new SSC as sessile serrated
lesions (median +21 and +15 percentage points; Supplementary Fig. S2). In conventional polyps the
paired change grows with the size of the polyp (shared-gene score ρ = 0.69, share of ASC ρ = 0.73,
both significant after correction; Supplementary Fig. S14), mostly because larger adenomas hold
more adenoma cells.

![Figure 2](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-only and serrated-only sets
in each cohort and in the pooled fit. (b) Each dot is a gene: change in conventional (x) and
serrated (y) polyps against the person's own lining (log2). Wnt targets lie along the x-axis,
gastric genes along the y-axis and shared genes on the diagonal. (c) Where the discovery-only sets
go in the pooled fit.

**3.2 The regulators behind each route.** In conventional polyps the Wnt pathway is enriched among
the route-only genes (KEGG, FDR 1.6e-7; 8.0e-8 on the genes kept in every refit), the
targets of TCF7L2 are active (t = +3.67, FDR 0.022), and the stem-cell regulators LEF1, TCF7 and
ASCL2 are themselves raised 2.4- to 4.9-fold (Fig. 3). In serrated polyps the active regulators are
AP-1 (JUN t = +6.49, JUNB +6.00), ETS1 (+6.46), NF-κB (NFKB1 +4.61) and the cholesterol regulators
SREBF1 and SREBF2 (+4.47, +4.98), all at FDR ≤ 0.0003 and all significantly stronger than in
conventional polyps. Ranked enrichment agrees: TNF-α signalling through NF-κB (NES +1.94) and
cholesterol homeostasis (+2.16) are up only in serrated polyps, and Wnt (+1.95) only in
conventional ones. The serrated route also switches on gastric and pyloric regulators (PDX1 +2.79,
ONECUT2 +1.07, GATA4 +1.01, log2) while the intestinal identity factor CDX2 falls in both routes.
Both routes share an inflammatory rise, a fall in bile and steroid metabolism, and the switching-on
of developmental genes that are silent in adult lining (PITX1, MSX1, MSX2). Read against the
person's own lining, the conventional route is a Wnt and stem-cell programme, and the serrated
route is an inflammatory and gastric programme.

The change is not confined to the new cells. Refitting the model inside each ordinary cell state
gives 122 to 851 hits per state, with the same sign as the whole-specimen change for 97 to 100 % of
them; about half of the whole-specimen change comes from the changed cell mix and half from change
inside cells. Serrated goblet cells, for example, raise TFF1 from 309 to 4,017 counts per million
(Supplementary Fig. S3).

![Figure 3](../../figures/fig41_regulators.png)

**Figure 3. Regulators and pathways.** (a) Pathways and transcription-factor target sets
over-represented in each gene set, split by direction; larger and darker = stronger. (b, c) Each
transcription factor by its own change (x) and the activity of its targets (y) in conventional and
serrated polyps. Outlined dots: targets significant and the factor itself changed the same way.

**3.3 Healthy lining is enough to find polyp cells.** Without labels, a score built from healthy
cells separates a person's polyp cells from their healthy cells with a median AUROC of 0.95 in
conventional and 0.90 in serrated polyps, when the healthy reference includes the person's own
lining (Fig. 4). A classifier trained on the labelled cells of other people reaches 0.94 and 0.92,
so the label-free score is level with the supervised one. A model trained on the discovery cohort
transfers to validation people within about 0.05 AUROC. Each specimen is processed separately, and
two healthy specimens of one person are already separated at 0.55 to 0.67, so we also tested the
whole biopsy, which is the clinical unit. Scored against other people's healthy cells only, a
biopsy is called polyp or healthy with an AUROC of 0.88: 26 of 35 polyps are called and 46 of 49
healthy specimens are kept (Supplementary Fig. S13). A pooled healthy reference does as well here
as a reference built from one healthy biopsy of the same person (0.77 against a second healthy
specimen), so detection does not require a matched biopsy. The same biopsy gives its route in 29
of 35 cases with gene sets held out from the person, and in 26 of 27 polyps with at least 5 % new
cells; the polyps with fewer new cells (8 of 35) are the ones that are missed.

Inside a polyp, the two routes are found by different scores, which fits their origins. SSC lie far
from healthy cells in the hidden layer (AUROC 0.81 to 0.89 against the other polyp cells): they are
a state that healthy lining does not contain. ASC sit close to healthy stem cells but their genes
cannot be rebuilt (0.76 to 0.80): they are an existing state pushed off course. A direct match
supports this: ASC resemble the person's own healthy stem cells most in 11 of 14 people, far above
shuffled controls (expected 2.4; Supplementary Fig. S4).

The score can be used as a per-cell test. With p-values from the person's own healthy cells, a
false discovery rate of 10 % flags a median of 95 % of SSC and 59 % of ASC, and 3 to 4 % of
held-out healthy cells (Supplementary Fig. S5). The genes the healthy model fails to rebuild are the route genes: Wnt
targets such as NKD1 in conventional polyps and TFF1, MUC5AC and CTSE in serrated polyps; 32 to
59 % of a person's top 30 such genes are hits in the other cohort, against 3 to 9 % by chance (Supplementary Fig. S6).

![Figure 4](../../figures/fig23_detect_benchmark.png)

**Figure 4. Finding polyp cells from healthy lining.** One dot per person (blue conventional,
orange serrated), bar = median. Left: polyp cells against the same person's healthy cells. The
shaded band is the separation of two healthy specimens of one person. Scores with the person's own
reference reach the classifier to the right of the divider. Right: new cells (ASC or SSC) against
the other polyp cells.

**3.4 The healthy lining sets the baseline of the polyp.** A polyp is closer to predictions started
from its own person's lining than from another person's lining in 27 of 33 tests, so the lining
carries information about the person that the polyp keeps. The best predictor of a person's polyp
is the average polyp of other people on the same route, moved by about 40 % of the person's own
healthy offset. It beats the route average in 23 of 33 tests at the cell level and 24 of 33 at the
pseudobulk level, while the same predictor with another person's offset wins 5 of 33 (Fig. 5). The
share λ was estimated on these data and should be confirmed in a new cohort. For conventional
polyps the whole polyp profile is partly predictable from the lining alone (skill 0.16 against the
route average, p = 0.002 against shuffled pairings). The picture is simple: the route sets what a
polyp becomes, and the person sets where it starts. A flow model trained on other people did not
improve on this two-part predictor, which says that the step from lining to polyp is shared across
people of a route (Supplementary Fig. S7).

![Figure 5](../../figures/fig27_predict_direct.png)

**Figure 5. What the healthy lining predicts.** (a) New-cell share predicted from the lining
(filled) and by the average of other people (open) against the real share. (b) Skill per target
against the route average; the black line is the 95th percentile of 500 shuffled pairings. (c)
Route average plus part of the person's own offset against the same with another person's offset.

**3.5 The polyp in tissue.** Marker genes from the gene map call the route of all 7 Visium sections
correctly. With the person's own cells as reference, DestVI finds ASC in two adenomas where a
reference of other people finds none (share 0.19 against 0.00, and 0.08 against 0.00), and the own
reference separates polyp from normal spots better in 3 of 4 sections (Fig. 6). Purity follows the
pathologist's outline with an AUC of 0.62 to 0.85, and 0.67 to 0.95 once each spot is averaged with
its neighbours; a label-free cut on purity overlaps the drawn polyp with a Dice score of 0.42 to
0.79. In the adenomas the cut finds the core of the lesion. The copy-number score supplied with the
data stays at chance (0.44 to 0.54) in these precancers, so expression of the route programme is
the informative signal at this stage (Supplementary Figs. S8, S9).

![Figure 6](../../figures/report_panel_visium.png)

**Figure 6. Route and purity in tissue.** Three Visium sections with normal spots (rows):
pathologist's annotation, route call from marker genes, and the share of polyp-only cells per spot
with the person's own cells or other people's cells as reference.

**3.6 From polyp to carcinoma.** The gene map carries over to cancer. On Visium sections of 20
carcinoma patients, the route score places all 11 MSS patients above all 9 MSI patients (AUROC
1.00, exact p = 0.000012; Fig. 7). It stays at 1.00 in proximal tumours alone and with interferon
and mismatch-repair genes removed, and none of 1,000 random gene-set pairs matched for expression
reaches it. At the cut that separates the polyp routes, 11 of 11 MSS carcinomas look conventional
and 6 of 9 MSI carcinomas look serrated, in line with the two-route model (5, 7). Driver mutations
agree. In polyps with exome calls, a Wnt-pathway hit (APC or CTNNB1) is present in 4 of 4
conventional and 0 of 3 serrated people (p = 0.029), and the one BRAF V600E is in a serrated polyp.
In carcinomas, APC truncations are found in 10 of 12 MSS and 2 of 10 MSI patients (p = 0.008), and
those two MSI patients are the two MSI carcinomas that look most conventional by expression (Supplementary Figs. S10, S11).

The two parts of the gene map behave differently on the way to carcinoma. Shared polyp genes keep
moving in the same direction: 50 of 267 continue in MSS carcinoma (18.7 %, against 8.5 % for random
genes, p = 0.001), among them GAL, PDX1, LY6E, FOSL1 and RUNX3, and 41 of 46 move the same way in
tissue sections. Conventional route genes are already at their carcinoma level in the polyp: the
Wnt targets APCDD1, NKD1 and ASCL2 change by about zero between polyp and carcinoma (Supplementary Fig. S12). The route is
set early, and what continues to change is the programme the two routes share.

![Figure 7](../../figures/fig36_cancer_routes.png)

**Figure 7. Carcinomas on the polyp gene map.** Carcinomas scored by the conventional-only and
serrated-only gene sets: single-cell carcinomas on the two gene sets, typed single-cell specimens
by route score, and Visium patients by route score, MSS against MSI.

## 4. Discussion

Reading each polyp against the same person's healthy lining turns a cohort of 33 people into 33
controlled experiments. Three things follow. The gene map of the two routes becomes stable enough
to survive the removal of any person, and it names its regulators: Wnt / β-catenin with LEF1, TCF7
and ASCL2 for the conventional route, and NF-κB, AP-1 and a gastric switch for the serrated route.
Polyp cells can be found without labels, as well as a supervised classifier finds them, and a
whole biopsy can be called and assigned its route against a pooled healthy reference. And the person shows up twice more: as a baseline that the polyp keeps, and
as the reference that finds adenoma cells in tissue which other people's cells miss.

The two routes differ in kind as well as in genes. Serrated cells are a state that healthy lining
does not contain, and they are found by their distance from it. Adenoma cells are a stem-like state
pushed off course, and they are found by the genes that can no longer be rebuilt. This matches the
"top-down" and "bottom-up" origins proposed by Chen et al. (5), reached here without using cell
labels. The carcinoma results extend the same map: route identity is fixed by the polyp stage, MSS
and MSI carcinomas inherit it, and the shared programme is what continues to rise.

For practice, two uses separate. Detection needs only a pooled healthy reference, so it can run on
a single biopsy. The paired gene map, the personal baseline and the tissue maps need the person's
own lining, which argues for sampling healthy lining together with every polyp in research
cohorts.

The study rests on one centre, 33 paired people and seven tissue sections, and each specimen was
processed separately, so the natural next step is a second paired cohort. Three extensions are
ready: testing the 40 % baseline share in new people, using the open exome calls of the full cohort
to tie each polyp's mutations to its position on the gene map, and following the shared programme
across more carcinomas.

## References

<!-- 1–16 checked against Crossref on 2026-10-25; 17–20 checked on 2026-12-04. -->

1. Bray F, et al. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality
   worldwide for 36 cancers in 185 countries. *CA Cancer J Clin* 74, 229–263 (2024).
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
10. Muzellec B, et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis.
    *Bioinformatics* 39, btad547 (2023).
11. Squair JW, et al. Confronting false discoveries in single-cell differential expression.
    *Nat Commun* 12, 5692 (2021).
12. Lopez R, et al. Deep generative modeling for single-cell transcriptomics. *Nat Methods* 15,
    1053–1058 (2018).
13. Dann E, et al. Precise identification of cell states altered in disease using healthy
    single-cell references. *Nat Genet* 55, 1998–2008 (2023).
14. Chizat L, et al. Scaling algorithms for unbalanced optimal transport problems. *Math Comput* 87,
    2563–2609 (2018).
15. Lipman Y, et al. Flow matching for generative modeling. *ICLR* (2023).
16. Lopez R, et al. DestVI identifies continuums of cell types in spatial transcriptomics data.
    *Nat Biotechnol* 40, 1360–1369 (2022).
17. Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 1,
    417–425 (2015).
18. Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting
    genome-wide expression profiles. *Proc Natl Acad Sci USA* 102, 15545–15550 (2005).
19. Müller-Dott S, et al. Expanding the coverage of regulons from high-confidence prior knowledge
    for accurate estimation of transcription factor activities. *Nucleic Acids Res* 51, 10934–10949
    (2023).
20. Lotfollahi M, et al. Mapping single-cell data to reference atlases by transfer learning.
    *Nat Biotechnol* 40, 121–130 (2022).
