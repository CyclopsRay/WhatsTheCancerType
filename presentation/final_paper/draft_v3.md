# Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

<!-- Third draft, 2026-12-16. draft_v2.md cut to under 3,000 words (abstract to discussion, figure
     legends and references not counted), with the 2026-12-15 check fixed: uncited reference
     (flow matching) dropped, references renumbered by first citation, supplementary figures
     renumbered by first citation (supplement_v3.md), duplicate of Fig. 3 removed from the supplement,
     8270_3 panel added, 33 vs 32 people explained, failing NEWCo tests listed in full.
     Numbers unchanged from report/12_04_report.md, report/12_11_report.md and report/12_11_record.md.
     Rendered with scripts/report_to_pdf.py. -->

## Abstract

Colorectal cancer grows out of two kinds of polyp, conventional adenomas and serrated lesions, and
causes about 900,000 deaths a year (1). Single-cell atlases describe both, but they pool cells from
many people, so they cannot say how one person's polyp differs from that person's healthy tissue.
We use healthy colon lining as the reference for four steps, in 33 people who gave both a polyp and
their own healthy lining. A paired gene map separates the two
routes: 358 genes change in both, 211 only in conventional and 155 only in serrated polyps.
**Detect:** a biopsy is called polyp or healthy from the share of its cells that lie far from other
people's healthy cells (26 of 35 polyps found, 46 of 49 healthy biopsies kept). **Predict:** a
network trained on other people gives every healthy cell a direction of change; it agrees with the
real direction at a cosine of 0.67, against 0.40 for one common arrow and a ceiling of 0.95, and
names the route of 30 of 35 polyps. **Map:** with the person's own single cells as reference,
tissue spots rich in polyp cells fall inside the pathologist's outline. **Check with DNA:** the
route read from gene activity matches the polyp's own mutations in 12 of 14 polyps with a broken
Wnt gene and 8 of 8 with BRAF V600E. In 44 new people the gene map, the biopsy and route calls and
the directions hold, and the gene map also orders carcinomas by route.

## 1. Introduction

Most colorectal cancers begin as polyps, and polyps follow one of two routes. Conventional adenomas
start with loss of APC, climb a well-known ladder of mutations (2) and give rise to most colorectal
cancers. Serrated lesions start with BRAF activation and widespread gene silencing (3) and give
rise to about a quarter of them (4); they are flat and pale, so they are easier to miss at
colonoscopy. Telling the two routes apart, cell by cell and in the tissue itself, matters for early
detection.

Single-cell atlases have mapped both routes. Chen et al. (5) defined an adenoma-specific cell (ASC)
that grows from crypt stem cells and a serrated-specific cell (SSC) that arises from mature cells
through metaplasia. Later atlases followed polyps into cancer (6), through space (7) and back to
their founder cells (8), and healthy crypts already carry cancer-gene mutations (9).

These atlases pool cells from many people and compare a polyp with healthy tissue in general.
People differ in genetics, age, site and sample handling, often as much as a disease effect, so a
pooled comparison mixes "this is a polyp" with "this is a different person".

The Vanderbilt cohort offers a way around this: most people gave both a polyp and a piece of their
own healthy lining. We ask whether healthy lining is enough of a reference to answer four questions
about a polyp (Fig. 1). **(a) Detect:** is this biopsy a polyp? **(b) Predict:** which way does a
healthy cell change when its tissue becomes a polyp, and which route does that direction name?
**(c) Map:** where is the polyp in the tissue? **(d) Check with DNA:** does the route read from gene
activity match the polyp's own mutations? Under all four sits a gene map of the two routes, each
polyp read against the same person's lining, and everything is repeated in people that no model
had seen.

![Figure 1|0.85](../../figures/talk_recap.png)

**Figure 1. The four steps.** (a) Detect: cells are placed by their genes; a cell far from every
healthy cell of other people is flagged. (b) Predict: a healthy cell, its real direction (toward
the cells of the same person's polyp it is matched to) and our predicted direction. (c) Map: a
tissue spot of about ten cells is split into cell types with single cells as reference. (d) Check
with DNA: a polyp called conventional should carry a broken Wnt gene, one called serrated the BRAF
mutation. Schematic, not data.

## 2. Methods

**Data.** HTAN Vanderbilt epithelial single-cell objects (5): a discovery set (DIS; 65,088 cells)
and a validation set (VAL; 57,723 cells), with the authors' nine cell-state labels. 33 people have
both healthy lining and a polyp: 19 with a conventional polyp (tubular or tubulovillous adenoma)
and 15 with a serrated one (hyperplastic polyp, HP, or sessile serrated lesion, SSL); one person
has both (Supplementary Fig. S1). One person has only 50 healthy cells, too few for Detect and
Predict, which therefore use 35 polyps from the other 32 people. A third set from the same centre
(NEWCo; 70,296 cells, 44 people, none in DIS or VAL) was kept as a test; its cells carry about
3,000 transcripts against 5,000 to 10,000. Tissue: seven Visium polyp sections from six of the 33
people, and sections of 20 carcinoma patients (11 microsatellite stable, MSS; 9 unstable, MSI) (7).
DNA: 208 open exome variant files of polyps from 124 people.

**Gene map.** Counts were summed per specimen (10). One PyDESeq2 model (11) was fitted over DIS and
VAL with each person as a block, so that every polyp is compared with the same person's lining. A
gene is a hit at adjusted p < 0.05 and more than two-fold change. Shared genes are hits in both
routes with the same sign; route-only genes are hits in one route and differ significantly between
routes. The model was refitted with each person left out in turn. Pathways were tested on Hallmark
sets (12, 13) and transcription factors by the activity of their CollecTRI targets (14).

**Detect.** Healthy cells of other people form the atlas: 50 principal components of the variable
genes, with the tested person left out. Each cell of a biopsy is scored by its distance to its 15
nearest atlas cells and flagged beyond the 95th percentile of healthy cells. A biopsy is called a
polyp when its share of flagged cells passes a cut set without the tested person. For comparison,
variational autoencoders (15) were trained on the same healthy cells as a healthy reference (16),
also after mapping the person onto it with scArches (17). The route of a biopsy is the sign of the
conventional-only minus the serrated-only gene score, with gene sets refitted without that person.

**Predict.** All cells are placed in 50 principal components. For each person, healthy cells are
matched to the cells of the person's own polyp by entropic optimal transport (18, 19), with every
polyp cell reached, as is done to link snapshots in time (20). The real direction of a healthy cell
is the unit vector from the cell to the mean of its matched polyp cells. A small network
v(x, route), trained on other people, gives a direction at any point, with the loss 1 − cosine to
the real direction. Baselines are one common arrow, the mean direction of the 50 nearest training
cells and an arrow to the route's average polyp; the ceiling matches two random halves of the
person's polyp separately. A polyp is named by the route whose learned directions fit its real
ones better. For the new people the networks were trained on DIS and VAL and frozen.

**Map.** DestVI (21) learns each cell type's genes from single cells and splits each Visium spot
into cell types, with the person's own cells or other people's cells as reference. Purity is the
share of polyp-only cells (ASC + SSC) in a spot, compared with the pathologist's outline. To carry
Predict onto tissue, each spot is placed in the same 50 components, starts from the mean of its 15
most similar normal-lining spots, and is scored by how far it lies from that point along the
direction predicted there, by a network trained without the six people who have sections.

**Check with DNA.** Variant files were lifted to GRCh38. A Wnt break is a truncating APC variant or a CTNNB1 hotspot; the
serrated mutation is BRAF V600E. Expectations were written down before the calls were made.

**New people and carcinoma.** Seven tests with pass marks were fixed before NEWCo was opened;
nothing was refitted. Each carcinoma was scored by the conventional-only minus the serrated-only
gene set.

## 3. Results

**3.1 A gene map of the two routes.** The paired model finds 1,122 genes that change in
conventional polyps and 846 in serrated polyps: 358 shared, 211 conventional-only and 155
serrated-only (Fig. 2). The conventional-only set is led by Wnt targets (APCDD1, NKD1, ASCL2, AXIN2,
LGR5) and the serrated-only set by stomach genes (TFF1, TFF2, CTSE, ANXA10); shared genes include
MUC5AC and REG4. This is the textbook picture of the two routes (2, 3, 5), now measured inside each
person. With any one person removed, the sets overlap the full sets with a median Jaccard index of
0.81 to 0.93, every named textbook gene stays a hit in every refit, and hyperplastic polyps and
sessile serrated lesions follow one programme (fold changes agree at r = 0.88; Supplementary
Fig. S2). In conventional polyps the change grows with polyp size (ρ = 0.61 to 0.74; Supplementary
Fig. S3).

The regulators agree with the genes. In conventional polyps the Wnt pathway is enriched (FDR
1.6e-7), TCF7L2 targets are active, and the stem-cell regulators LEF1, TCF7 and ASCL2 rise 2.4- to
4.9-fold. In serrated polyps AP-1, NF-κB and the cholesterol regulators SREBF1 and SREBF2 are active
(all FDR ≤ 0.0003), and stomach regulators such as PDX1 are switched on (Supplementary Fig. S4).
The change also reaches the ordinary cell states: inside each, 122 to 851 genes change, 97 to 100 %
of them in the same direction as the whole specimen (Supplementary Fig. S5).

![Figure 2|0.9](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-only and serrated-only sets
in each cohort and in the pooled fit. (b) Each dot is a gene: change in conventional (x) and
serrated (y) polyps against the person's own lining (log2). Wnt targets lie along the x-axis,
stomach genes along the y-axis and shared genes on the diagonal. (c) Where the discovery-only sets
go in the pooled fit.

**3.2 Detect: a polyp biopsy has many cells far from healthy ones.** Scored against other people's
healthy cells only, a biopsy is called polyp or healthy with an AUROC of 0.88: 26 of 35 polyps are
found and 46 of 49 healthy biopsies are kept (Fig. 3). Most missed polyps have almost no polyp
cells in the sample (8 of 35 have under 5 % new cells). The simple model is the better one: a
variational autoencoder on the same healthy cells keeps the same 46 healthy biopsies but finds only
18 of 35 polyps (AUROC 0.82). The same biopsy gives its route in 29 of 35 cases with gene sets held
out from the person, and in 26 of 27 polyps with at least 5 % new cells. Cell by cell, distance to
healthy cells separates polyp from healthy cells within a person at a median AUROC of 0.84 to 0.95,
level with a classifier trained on labelled cells (0.94 and 0.92), and the genes a healthy model
cannot rebuild are the route genes of the gene map (Supplementary Figs. S6–S8).

![Figure 3|0.8](../../figures/fig42_specimen_call.png)

**Figure 3. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference. (B) The same with other people's healthy cells
as reference; the dashed line is the cut set on other people. (C) Specimen AUROC per reference and
model; filled = against a second healthy specimen. (D) Specimen score against the share of new
cells in the polyp; open = polyp not called. (E) Route score per polyp with gene sets held out
from the person; cross = wrong route. (F) Route accuracy for polyps with at least 5 % new cells
and with fewer.

**3.3 Predict: every healthy cell gets a direction of change.** Over 35 polyps, the direction
predicted by the network and the real direction agree at a median cosine of 0.67. One common arrow for all cells reaches 0.40, copying the 50 nearest training cells
0.60, and repeating the matching itself 0.95, the best any predictor could do (Supplementary
Fig. S9). The direction carries the route: given the wrong route the agreement falls to 0.54, in 30
of 35 polyps, and a polyp's real directions fit those learned for its own route better in 30 of 35
polyps, so the direction names the route.

The learned direction is a property of the route, shared across people, and lies close to the
arrow to the route's average polyp; a person-centred space, a learned correction on top of that
arrow, or polyp size as an input all give 0.66 to 0.69. An information ladder shows what the
remaining distance to the ceiling consists of (Fig. 4). Knowing the polyp's real mix of cell states
adds little (0.68); knowing where this person's polyp sits adds most (0.85); the last step to 0.95
is which healthy cell goes to which part of the polyp. Prediction is better in polyps with
more new cells (ρ = 0.67). The route is an input here, since healthy lining alone does not reveal
it; an earlier predictor of the whole polyp profile from the person's own lining did not carry over
to new people (5 of 14; Supplementary Figs. S10, S11).

![Figure 4](../../figures/fig48_direction_ladder.png)

**Figure 4. How well the direction is predicted, and what limits it.** One dot per polyp (blue
conventional, orange serrated), bar = median agreement (cosine) between predicted and real
direction. Left: the 32 training people, each left out in turn. Middle: 12 new people, networks
frozen. From left to right the predictor is told more about the polyp: its route only (arrow to
the average polyp; learned network), its real cell mix, its real centre; the last column is the
ceiling. Right: agreement against the share of polyp-only cells in the polyp. This run uses the
genes shared with the new cohort, which moves the values by about 0.01.

**3.4 Map: the polyp in tissue.** Marker genes from the gene map call the route of all 7 Visium
sections correctly. With the person's own cells as reference, DestVI finds ASC in two adenomas
where a reference of other people finds none (share 0.19 against 0.00, and 0.08 against 0.00), and
the own reference separates polyp from normal spots better in 3 of 4 sections. On one conventional
section, 50 of the 60 spots with more than 20 % polyp-only cells lie inside the pathologist's
outline. Purity follows the outline with an AUC of 0.62 to 0.85, and 0.67 to 0.95 once each spot is
averaged with its neighbours, while the copy-number score supplied with the data stays at chance
(0.44 to 0.54) at this stage (Supplementary Figs. S12, S13).

**Predict on tissue (exploratory).** In the serrated section, 74 of 86 polyp spots lie further
along the serrated direction than nine in ten lining spots, and 7 of the 15 lining spots furthest along lie within three spots
of the polyp, where chance would put about 4 (Fig. 5, top). In the two conventional sections the
spots that moved clearly follow the conventional direction (116 of 147 and 61 of 64 polyp spots)
and form the same band that the route genes and the polyp-only cells mark. The direction score
follows the gene-map call of the polyp (AUROC 0.77, 0.81 and 0.94) more closely than the coarser
pathologist outline (0.69, 0.57 and 0.93); all three readouts come from gene activity, so this is
agreement, not an independent truth. In a fourth section, 8270_3, the score does not follow the
polyp (0.37; Supplementary Fig. S14), and lining near a polyp scores only slightly higher than
lining far away (Supplementary Fig. S15). No tissue was followed in time, so this shows where the
lining leans, not a tested forecast.

![Figure 5|0.85](../../figures/report_panel_tissue.png)

**Figure 5. The polyp in tissue.** Three Visium sections (rows), one dot per spot; for 8270_1 only
the tissue piece that holds the polyp is drawn, turned a quarter turn. Columns: the H&E image; the
pathologist's annotation; the gene map, coloured by which route's genes are higher (orange
serrated, blue conventional; darker = more, relative to the section's healthy lining); the share of
polyp-only cells (ASC + SSC) with the person's own single cells as reference (in 8270_5 the
person's own cells hold almost no polyp-only cells, so this map stays empty; all seven sections are
in Supplementary Fig. S12); and how far each spot has moved from its matched healthy lining along
the direction predicted for each route, in the same colours. Rings: the 15 healthy-lining spots
furthest along the section's own route.

**3.5 Check with DNA: the mutations match the route.** DNA is a truth that none of the models saw.
By histology, a Wnt break is present in 53 of 62 adenoma files and 2 of 22 serrated files, and
BRAF V600E in 17 of 22 serrated files and 0 of 62 adenoma files (p = 1.6e-10 and 1.0e-13; Fig. 6).
Among people with single-cell data, all 21 conventional people carry a Wnt break and none BRAF
V600E; 8 of 13 serrated people carry BRAF V600E and none a Wnt break. The route read from gene
activity agrees with the same polyp's DNA: of 14 polyps with a Wnt break we call 12 conventional,
and the two misses have under 1 % new cells; all 8 polyps with BRAF V600E we call serrated.

![Figure 6|0.8](../../figures/fig46_vcf_drivers.png)

**Figure 6. Driver mutations against the route.** (A) Polyp exome files by histology. (B) People
with a single-cell route. (C) Driver mutations per person; filled = present. (D) Route score from
gene activity against the share of new cells, marked by genotype; the title counts files (13 of
15), which is 12 of 14 polyps.

**3.6 New people, and carcinoma.** In the 44 new people, three of seven
pre-set tests pass, all at the level of genes and biopsies (Fig. 7). Of the gene-map genes, 95 to
100 % change in the same direction (chance about 70 %; r = 0.89 to 0.94 with the original fold
changes). With the frozen healthy atlas a biopsy is called at an AUROC of 0.83 (39 of 57 polyps
found, 18 of 21 healthy kept), and its route is right in 48 of 57, or 41 of 42 with at least 5 %
new cells. The directions of step (b) are predicted as well as before (0.69, ceiling 0.95) and name
the route of 11 of 13 polyps (Fig. 4). Four tests fall short. Re-fitting the biopsy recipe inside
the smaller new cohort gives 0.79, just under its mark. Three are at the level of single cells, in
a cohort with about half the depth per cell: SSC no longer stand out more than ASC (0.72 against
0.75), serrated polyp cells separate from the person's healthy cells at 0.748 against a mark of
0.75, and ASC no longer match the person's healthy stem cells best (0 of 6, against 11 of 14
before; three of the six people have almost no healthy stem cells sampled; Supplementary Fig. S16).

The gene map also carries over to cancer. On Visium sections of 20 carcinoma patients the route
score places all 11 MSS patients above all 9 MSI patients (AUROC 1.00, exact p = 0.000012); none of
1,000 random gene-set pairs reaches it (Supplementary Fig. S17). APC truncations are found in 10 of
12 MSS and 2 of 10 MSI patients, and those two are the MSI carcinomas that look most conventional
by expression (Supplementary Figs. S18, S19). Shared polyp genes keep moving in carcinoma (50 of
267 continue, 18.7 % against 8.5 % for random genes; Supplementary Fig. S20).

![Figure 7|0.85](../../figures/fig45_newco_validation.png)

**Figure 7. The test in new people.** (A, B) Each gene of the frozen gene map: fold change in the
original cohorts (x) and in the new people (y). (C) The seven pre-set tests: open = original
cohorts, filled = new people (dark = passed, red = failed), line = pass mark set before looking.
(D) Route score per biopsy in new people against its share of new cells; cross = wrong route.

## 4. Discussion

Healthy lining is a usable reference for reading a polyp, and each step uses it in its own way.
Detect needs only other people's healthy cells, so it runs on a single biopsy with a simple
nearest-neighbour model. Predict turns "what will this lining become" into a quantity that can be
scored: a direction learned from other people agrees with a new person's real direction well above
a common arrow, holds unchanged in a third group of people, and names the route. The ladder shows
that where this person's own polyp sits would raise it most, so one polyp biopsy per person is the
most valuable thing to add. Map gains from the person's own lining, which finds adenoma cells
that other people's cells miss. The check with DNA closes the loop: the route read from gene activity is the route written
in the polyp's mutations.

What holds in new people is the part built on genes and biopsies; the finer single-cell picture
needs deeper data than the new cohort's. The study rests on one centre and no polyp was followed in
time, so a "direction" here is a matching between two samples of one person. Two next steps are
ready: one gene map fitted on all three groups of people, and deeper single-cell data to settle
where the new cells come from.

## References

<!-- Numbered by first citation (2026-12-16). Old 15 (Lipman, flow matching) dropped: never cited.
     1–14 and 15–18, 21 checked against Crossref earlier (2026-10-25, 2026-12-04); 20 (Schiebinger)
     checked against Crossref 2026-12-15 (10.1016/j.cell.2019.01.006); 19 (Cuturi, NeurIPS 2013) has
     no Crossref record, not machine-checked. -->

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
