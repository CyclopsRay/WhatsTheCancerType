# Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

## Abstract

Colorectal cancer caused more than 900,000 deaths in 2024 (1), and most cases begin as one of two
kinds of polyp, conventional adenomas or serrated lesions. People differ so much in gene expression
that a polyp compared with someone else's healthy tissue is hard to read. We therefore compared each
polyp with healthy colon lining from the same person, in 33 people from the HTAN Vanderbilt study,
and asked how far that lining can take us. Read this way, the two routes separate cleanly: 358
genes change in both, 211 only in conventional and 155 only in serrated polyps. Building on this
gene map, we asked four questions. Can a biopsy be recognised as a polyp? A simple nearest-neighbour
detector does so with an AUROC of 0.88 and outperforms learned autoencoder models. Can healthy cells
tell us how they differ in the polyp? A network predicts a direction of change that names the route
of 30 of 35 polyps, but this direction belongs to the route rather than the person. Where is the
polyp in the tissue? The person's own single cells find polyp cells that other people's cells miss.
Is the route real? It matches the polyp's own mutations in 20 of 22 polyps. In 44 new people, the
gene map, the detector and the route call held up, while the finer single-cell results did not.
Healthy lining is therefore a practical reference for reading a polyp today, though not, from this
data, a forecast of tomorrow's.

## 1. Introduction

Most colorectal cancers begin as polyps, and polyps follow one of two main routes. Conventional
adenomas usually start with loss of APC and gather further mutations along a well-known path (2).
Serrated lesions usually start with BRAF activation and widespread gene silencing (3) and are
thought to give rise to roughly 15–30% of colorectal cancers (4). Many are flat and pale, which
makes them easier to miss at colonoscopy. Telling the two routes apart, cell by cell and in the
tissue itself, matters for early detection.

Single-cell atlases have mapped both routes. Chen et al. (5) described an adenoma-specific cell
(ASC) that grows from crypt stem cells and a serrated-specific cell (SSC) that arises from mature
cells through metaplasia. Later studies followed polyps into cancer (6) and across tissue (7), and
traced the clonal origins of precancer with lineage recording in mice and clonal analysis of human
polyps (8). Even healthy crypts already carry cancer-gene mutations (9).

People differ in genetics, age, colon site and sample handling, sometimes as much as a disease
changes them. Comparing a polyp with healthy tissue from other people therefore mixes "this is a
polyp" with "this is a different person". The Vanderbilt cohort (5) offers a way around this,
because most people gave both a polyp and a piece of their own healthy lining. We build every
analysis on this pairing, check it with each person left out in turn, and then test the frozen
models on people no model has seen.

We ask whether healthy lining is a good enough reference to answer four questions about a polyp
(Fig. 1). **(a) Detect:** is this biopsy a polyp? **(b) Predict:** in which direction does a
healthy cell differ from the same person's polyp, and does that direction name the route? **(c)
Map:** where is the polyp in the tissue? **(d) Check with DNA:** does the route read from gene
activity match the polyp's own mutations? Beneath all four lies a paired gene map of the two routes.

![Figure 1|0.85](../../figures/talk_recap_v5.png)

**Figure 1. The four tasks.** (a) Detect: cells are placed by their genes, and a cell far from the
healthy cells of other people is flagged. (b) Predict: a healthy cell, its inferred direction
(toward the cells of the same person's polyp it is matched to) and our predicted direction. (c)
Map: a tissue spot of about ten cells is split into cell types, with single cells as reference. (d)
Check with DNA: a polyp called conventional is expected to carry a broken Wnt gene, and one called
serrated the BRAF mutation. Schematic, not data.

## 2. Methods

**Data.** We used the HTAN Vanderbilt epithelial single-cell data (5): a discovery set (DIS, 65,088
cells) and a validation set (VAL, 57,723 cells). Thirty-three people gave both healthy lining and a
polyp, 19 with a conventional polyp and 15 with a serrated one; one person had both (Supplementary
Fig. S1). One of them had too few healthy cells for Detect and Predict, which therefore use 32
people. A third set from the same centre (NEWCo, 44 new people) was kept aside as a test; its cells
were sequenced about half as deeply. We also used seven Visium sections of polyps from six of the
33 people, Visium sections of carcinomas from 20 patients (7) and exome variant files from 124
people.

**Gene map.** We summed counts per specimen (10) and, for each route, fitted a paired PyDESeq2
model (11) over DIS and VAL, so that each polyp is compared with the same person's lining. A gene
counts as changed at an adjusted p below 0.05 and at least a two-fold change. Shared genes change in
both routes in the same direction; route-specific genes change in one route and differ
significantly between the two. We refitted the models with each person left out, and read pathways
and regulators with Hallmark gene sets (12, 13), KEGG and the targets of CollecTRI regulators (14).

**Detect.** For each tested person we built a healthy reference from other people: 50 principal
components fitted on their cells, with their healthy cells as neighbours. A cell is flagged when its
mean distance to its 15 nearest healthy neighbours is larger than for 95% of healthy cells, and a
biopsy is called a polyp when its share of flagged cells is higher than in 95% of other people's
healthy biopsies. As benchmarks we used learned models on the same healthy cells: variational autoencoders scored by
reconstruction error or by latent distance (15–17), and, as a ceiling, a classifier trained on
labelled polyp cells. The route of a biopsy is read from whether its conventional-specific or serrated-specific
genes are higher, using gene sets refitted without that person.

**Predict.** We placed all cells in 50 principal components. Within each person, we matched healthy
cells to the cells of that person's polyp by optimal transport (18, 19), a method used to link
snapshots taken at different times (20). The inferred direction of a healthy cell points from the
cell to the polyp cells it is matched to. A small neural network, trained on other people and told
the route, predicts this direction, and we score it by the cosine between predicted and inferred
directions. As simpler baselines we used one fixed arrow per route and an arrow from each cell to
the average polyp of its route. A polyp's route is the one whose predicted directions fit its
inferred directions better. The principal components were fitted once on all cells, including the
person left out; for the new cohort they were fitted on DIS and VAL only, and the networks were
frozen.

**Map.** DestVI (21) splits each Visium spot into cell types, using either the person's own single
cells or other people's cells as reference. We compared the share of polyp-specific cells (ASC and
SSC) in each spot with the pathologist's annotation, and called each section's route from published
marker genes inside the annotated lesion. As an exploratory step, we also scored each spot along the
predicted direction, relative to similar normal spots in the same section.

**Check with DNA.** A truncating APC variant or a CTNNB1 hotspot mutation counted as the
conventional signature, and BRAF V600E as the serrated one. We wrote down the expectations before
making the calls.

**Validation.** Before opening NEWCo we fixed seven tests and their pass marks (Fig. 7C): one for
the gene map, two for the biopsy call (the frozen detector, and the same recipe refitted inside
NEWCo), one for the route call and three at the level of single cells. The direction analysis in
NEWCo and the carcinoma comparison came later and are not among these tests.

## 3. Results

**3.1 What changes when lining becomes a polyp.** Before asking anything of single biopsies, we
needed to know how each route differs from healthy lining within the same person. The paired gene
map answers this (Fig. 2). Of the genes that change, 358 change in both routes, 211 only in
conventional polyps and 155 only in serrated polyps. The conventional genes are led by Wnt targets
such as AXIN2, ASCL2 and LGR5, and the serrated genes by stomach genes such as TFF1, CTSE and ANXA10,
which is the textbook picture of the two routes (2, 3, 5), now seen inside each person. The sets
change little when any one person is left out, hyperplastic polyps and sessile serrated lesions
change in much the same way (Supplementary Fig. S2), and in conventional polyps the change tends to
grow with polyp size (Supplementary Fig. S3).

The regulators tell the same story. Conventional polyps switch on the Wnt pathway and the stem-cell
regulators LEF1, TCF7 and ASCL2, while serrated polyps activate the targets of AP-1 and NF-κB and
express the gastric regulator PDX1 (Supplementary Fig. S4). Nor is this simply a change in which
cells are present: inside absorptive, goblet and transit-amplifying cells, almost every changed gene
moves the same way as in the whole specimen (Supplementary Fig. S5). This gene map is the backbone
of what follows, supplying the route genes we use to read biopsies, tissue spots and carcinomas.

![Figure 2|0.9](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-specific and
serrated-specific sets in each cohort and in the pooled fit. (b) Each dot is a gene: its change in
conventional (x) and serrated (y) polyps against the person's own lining (log2). Wnt targets lie
along the x-axis, stomach genes along the y-axis and shared genes on the diagonal. (c) Where the
discovery-only sets fall in the pooled fit.

**3.2 Detect: telling a polyp biopsy from a healthy one.** The first practical question is whether a
biopsy contains a polyp at all. Our detector asks a simple thing of each cell: how far is it from
the nearest healthy cells? Because those healthy cells come from a shared bank, a new biopsy can be
scored on its own, without a matched healthy sample. The approach works well. Polyp and healthy
biopsies separate with an AUROC of 0.88; the detector finds 26 of 35 polyps while correctly leaving
46 of 49 healthy biopsies alone (Fig. 3). Most of the polyps it misses are biopsies that contain
very few polyp-specific cells, so there is little polyp to find.

We also benchmarked this simple approach against learned models trained on the same healthy cells.
Two variational-autoencoder scores, one based on how badly a cell is reconstructed and one on its
distance in the learned space, found only 17 and 18 polyps at the same specificity (AUROC 0.78 and
0.82). The simple linear embedding with a nearest-neighbour distance outperformed both. Only a
classifier trained on labelled polyp cells did better (29 polyps), and such labels are exactly what
a new biopsy lacks.

Once a biopsy is flagged, the gene map tells its route. With gene sets learned without the tested
person, the route is right for 29 of 35 polyps, and for nearly all polyps with a fair share of
polyp-specific cells. The same distance also picks out polyp cells one by one within each biopsy
(Supplementary Figs. S6–S8).

![Figure 3|0.8](../../figures/fig42_specimen_call.png)

**Figure 3. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference. (B) The same with other people's healthy cells as
reference; the dashed line is the cut set on other people. (C) Specimen AUROC per reference and
model; filled = against a second healthy specimen. (D) Specimen score against the share of
polyp-specific cells; open = polyp not called. (E) Route score per polyp with gene sets held out
from the person; cross = wrong route. (F) Route accuracy for polyps with at least 5% polyp-specific
cells and with fewer.

**3.3 Predict: which way does a healthy cell change?** Detection tells us that a biopsy is a polyp.
We next asked whether healthy cells themselves carry information about how they differ in the
polyp. For each healthy cell we inferred a direction toward the matched cells of the same person's
polyp and trained a network on other people to predict it. The predicted and inferred directions
agree at a median cosine of 0.67, well above one fixed arrow per route (0.40; Supplementary
Fig. S9), and the directions carry the route: a polyp's inferred directions fit those predicted for
its own route better in 30 of 35 polyps.

The benchmark, however, showed where the signal comes from. Simply pointing every healthy cell at
the average polyp of its route does just as well (0.68), and without being told the route, the
lining cannot tell the two routes apart. What the network learns is a direction shared by everyone
with that route, rather than one specific to the person. Figure 4 shows what is missing. Knowing the
polyp's mix of cell types adds little, whereas knowing where this person's polyp actually sits
raises agreement to 0.85. That information lives in the polyp, not in the lining, and an earlier
attempt to predict the whole polyp profile from the person's own lining likewise failed in new
people (Supplementary Figs. S10, S11).

![Figure 4](../../figures/fig48_direction_ladder.png)

**Figure 4. How well the direction is predicted, and what limits it.** One dot per polyp (blue
conventional, orange serrated); bar = median agreement (cosine) between the predicted and the
inferred direction (labelled "real" in the plot). Left: the 32 original people, each left out in
turn. Middle: 12 new people, networks frozen. From left to right the predictor is told more about
the polyp: its route (arrow to the average polyp, or the network), its cell-type mix and where it
sits. The last column shows how repeatable the matching itself is. Right: agreement against the
share of polyp-specific cells in the polyp.

**3.4 Map: finding the polyp in tissue.** Single cells lose their place in the tissue, so we turned
to Visium sections to ask where the polyp sits. The route itself is easy to read: published marker
genes give the right route for all seven sections inside the region the pathologist marked as
lesion. Locating polyp cells is harder, and here the person's own single cells make a better
reference than other people's. In two adenomas they reveal adenoma-specific cells that other
people's cells miss entirely, and in three of the four sections that also contain normal lining,
the share of polyp-specific cells follows the pathologist's outline more closely (Fig. 5;
Supplementary Figs. S12, S13).

We also tried projecting the predicted directions onto tissue. In the clearest section, a serrated
polyp, the polyp stands out along the serrated direction, but in another section the score fails,
and lining next to a polyp does not score clearly higher than lining further away (Supplementary
Figs. S14, S15). Because no tissue was followed over time, this exploratory map cannot say which
lining will become a polyp.

![Figure 5|0.85](../../figures/report_panel_tissue.png)

**Figure 5. The polyp in tissue.** Three Visium sections (rows), one dot per spot; for 8270_1 only
the tissue piece that holds the polyp is drawn, turned a quarter turn. Columns: the H&E image; the
pathologist's annotation; the gene map, coloured by which route's genes are higher (orange
serrated, blue conventional; darker = more, relative to the section's healthy lining); the share of
polyp-specific cells (ASC + SSC) with the person's own single cells as reference (in 8270_5 the
person's own cells contain almost no polyp-specific cells, so this map stays empty; all seven
sections are in Supplementary Fig. S12); and each spot's score along the direction predicted for
each route, in the same colours. Rings: the 15 healthy-lining spots with the highest scores.

**3.5 Check with DNA: do the mutations agree?** Everything so far rests on gene expression. To check
that the routes we read are real, we turned to DNA, which none of our models had seen. By histology,
Wnt alterations appear almost only in adenomas and BRAF V600E almost only in serrated lesions
(Fig. 6), and among the people with single-cell data, all 21 in the conventional group carry a Wnt
alteration and 8 of 13 in the serrated group carry BRAF V600E. The decisive test is the same polyp.
Twelve of 14 polyps with a Wnt alteration are called conventional from their gene expression, and
the two misses contain almost no adenoma-specific cells; all 8 polyps with BRAF V600E are called
serrated.

![Figure 6|0.8](../../figures/fig46_vcf_drivers.png)

**Figure 6. Driver mutations against the route.** (A) Polyp exome files by histology. (B) People
with a single-cell route. (C) Driver mutations per person; filled = present. (D) Route score from
gene activity against the share of polyp-specific cells, marked by genotype; the title counts files
(13 of 15), which is 12 of 14 distinct polyps.

**3.6 Does it hold in new people?** Finally, we froze everything and tested it on 44 people that no
model had seen, against seven tests fixed in advance. Three passed, all built on genes and whole
biopsies (Fig. 7). Nearly every gene in the gene map changed the same way as before, the frozen
detector called biopsies with an AUROC of 0.83, and the route was right for 48 of 57 polyps. The
detector refitted inside the smaller new cohort fell just short of its pass mark, and the three
single-cell tests failed (Supplementary Fig. S16). The new cells were sequenced about half as
deeply, which may explain part of this. The predicted directions also carried over (Fig. 4), again
no better than the arrow to the route's average polyp.

The gene map even carries over to cancer. On Visium sections from 20 carcinoma patients, the route
score placed every microsatellite-stable tumour above every microsatellite-unstable one
(Supplementary Fig. S17). Microsatellite-unstable cancers often arise through the serrated route
(3, 4), but the precursors of these tumours are unknown, so this is an indirect check. APC
truncations were more common in the stable tumours (Supplementary Figs. S18, S19), and some shared
polyp genes keep changing in carcinoma (Supplementary Fig. S20).

![Figure 7|0.85](../../figures/fig45_newco_validation.png)

**Figure 7. The test in new people.** (A, B) Each gene of the frozen gene map: fold change in the
original cohorts (x) and in the new people (y). (C) The seven tests: open = original cohorts,
filled = new people (dark = passed, red = failed), line = pass mark set before looking; the original
route value uses the full gene sets. (D) Route score per biopsy in new people against its share of
polyp-specific cells; cross = wrong route.

## 4. Discussion

We set out to see how far a person's own healthy lining can go as a reference for reading their
polyp. Read against that lining, the two routes separate into a clear gene map that recovers their
known biology. A biopsy can be recognised as a polyp with a simple detector that beats learned
models and needs no matched healthy sample; it struggles only when the biopsy holds few polyp
cells. In tissue, the person's own cells are the better reference, and the route read from
expression agrees with the polyp's own mutations.

Predict is where the lining ran out. A direction learned from other people describes the route,
and the lining alone does not reveal which route a polyp follows. The ladder in Figure 4 points to
the remedy: one polyp biopsy would add far more than further modelling of healthy cells. And since
nothing was followed over time, a direction here is a match between two samples from the same
person, not a forecast.

The test in new people drew the same line. What held was built on genes and whole biopsies; the
single-cell results need deeper data than the new cohort had. The study comes from a single centre.
The next steps are to test the frozen models at another centre, to fit one gene map on all three
cohorts, and to collect deeper single-cell data to learn where the polyp-specific cells come from.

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
