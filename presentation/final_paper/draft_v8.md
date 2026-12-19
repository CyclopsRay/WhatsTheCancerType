# Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

## Abstract

Colorectal cancer caused more than 900,000 deaths in 2024 (1). Most cases begin as a conventional
adenoma or a serrated lesion, two kinds of polyp that follow different routes to cancer. Gene
expression varies a lot between people, which makes a polyp hard to read against someone else's
healthy tissue. We therefore compared each polyp with healthy colon lining from the same person, in
33 people from the HTAN Vanderbilt study. This paired comparison gives a gene map of the two routes:
358 genes change in both, 211 only in conventional polyps and 155 only in serrated ones. We then used
healthy lining as the reference for four tasks. A simple nearest-neighbour detector told polyp
biopsies from healthy ones with an AUROC of 0.88 and found more polyps than learned autoencoder
models. A network trained on other people predicted how each healthy cell's expression differs in
the polyp and named the route of 30 of 35 polyps, although it did no better than an arrow pointing
to the route's average polyp. In tissue, the person's own single cells found polyp cells that other
people's cells missed. The route read from expression matched the polyp's own mutations in 20 of 22
polyps. In 44 new people, the gene map, the detector and the route call held up, but the single-cell
tests did not. Because no polyp was followed over time, the study cannot tell whether healthy lining
forecasts future polyps.

## 1. Introduction

Most colorectal cancers begin as polyps, and polyps follow one of two main routes. Conventional
adenomas usually start with loss of APC and gather further mutations along a well-known path
(2). Serrated lesions usually start with BRAF activation and widespread gene silencing
(3), and they are thought to give rise to about a quarter of colorectal cancers (4).
Many serrated lesions are flat and pale, which makes them easier to miss at colonoscopy. Being able
to tell the two routes apart, both in single cells and in tissue, would help early detection.

Single-cell atlases have mapped both routes. Chen et al. (5) described an adenoma-specific cell
(ASC) that grows from crypt stem cells and a serrated-specific cell (SSC) that arises from mature
cells through metaplasia. Later studies followed polyps into cancer (6) and across tissue
(7), and traced the clonal origins of precancer with lineage recording in mice and clonal
analysis of human polyps (8). About 1% of healthy crypts in middle-aged adults already carry
likely driver mutations (9).

People differ in genetics, age, colon site and sample handling, and these differences can be as
large as the changes a disease causes. A polyp compared with other people's healthy tissue shows
both at once. The Vanderbilt cohort (5) avoids this problem, because most people in it gave a
polyp and a piece of their own healthy lining. We built every analysis on this pairing, checked each
result with one person left out at a time, and tested the frozen models on people no model had seen.

We asked whether healthy lining is a good enough reference to answer four questions about a polyp
(Fig. 1). **(a) Detect:** is this biopsy a polyp? **(b) Predict:** in which direction does a healthy
cell differ from the same person's polyp, and does that direction name the route? **(c) Map:** where
is the polyp in the tissue? **(d) Check with DNA:** does the route read from gene activity match the
polyp's own mutations? All four rely on a paired gene map of the two routes, which we built first.

![Figure 1|0.85](../../figures/talk_recap_v5.png)

**Figure 1. The four tasks.** (a) Detect: cells are placed by their genes, and a cell far from the
healthy cells of other people is flagged. (b) Predict: a healthy cell, its inferred direction
(toward the cells of the same person's polyp it is matched to) and our predicted direction. (c)
Map: a tissue spot of about ten cells is split into cell types, with single cells as reference. (d)
Check with DNA: a polyp called conventional is expected to carry a broken Wnt gene, and one called
serrated the BRAF mutation. Schematic, not data.

## 2. Results

We analysed single-cell data from 33 people who gave both a polyp and healthy lining
(Supplementary Fig. S1) and held back a third cohort of 44 people for testing. Visium sections and
exome variants of the polyps were used for mapping and for the DNA check.

**2.1 Inferring a paired gene map of the two routes.** For each route we compared every polyp with
the same person's lining, pooling the two cohorts (Fig. 2). The comparison found 358 genes that
changed in both routes, 211 that changed only in conventional polyps and 155 only in serrated
polyps. Wnt targets such as AXIN2, ASCL2 and LGR5 lead the conventional list, and stomach genes such
as TFF1, CTSE and ANXA10 lead the serrated list. This agrees with what is known about the two routes
(2, 3, 5), and here it holds within each person. Leaving out any one person changed the lists
little. Hyperplastic polyps and sessile serrated lesions changed in much the same way
(Supplementary Fig. S2), and in conventional polyps the change tended to be larger in bigger polyps
(Supplementary Fig. S3).

The regulators point the same way. Conventional polyps turn on the Wnt pathway and the stem-cell
regulators LEF1, TCF7 and ASCL2. Serrated polyps activate the targets of AP-1 and NF-κB and express
the gastric regulator PDX1 (Supplementary Fig. S4). The change also appears inside individual cell
types. In absorptive, goblet and transit-amplifying cells, almost every changed gene moves in the
same direction as in the whole specimen (Supplementary Fig. S5), so the gene map reflects more than
a shift in which cells are present. We use these route genes in the rest of the paper to read
biopsies, tissue spots and carcinomas.

![Figure 2|0.9](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-specific and
serrated-specific sets in each cohort and in the pooled fit. (b) Each dot is a gene: its change in
conventional (x) and serrated (y) polyps against the person's own lining (log2). Wnt targets lie
along the x-axis, stomach genes along the y-axis and shared genes on the diagonal. (c) Where the
discovery-only sets fall in the pooled fit.

**2.2 Detect: telling polyp biopsies from healthy ones.** Our detector scores each cell in a biopsy
by its distance to the nearest healthy cells in a reference bank. The bank comes from other people,
so a new biopsy can be scored without a matched healthy sample. Polyp and healthy biopsies separated
with an AUROC of 0.88. The detector found 26 of 35 polyps and wrongly flagged only 3 of 49 healthy
biopsies (Fig. 3). Most of the polyps it missed were biopsies with very few polyp-specific cells.

We benchmarked this simple approach against learned models trained on the same healthy cells. Two
variational-autoencoder scores, one based on reconstruction error and one on distance in the learned
space, found 17 and 18 polyps at about the same specificity (AUROC 0.78 and 0.82). The linear
embedding with a nearest-neighbour distance beat both. A classifier trained on labelled polyp cells
found 29 polyps, but it needs labels that a new biopsy does not have, so we treat it as a ceiling.

The gene map can then assign a flagged biopsy to a route. With gene sets learned without the tested
person, the route was right for 29 of 35 polyps, including nearly all polyps with a fair share of
polyp-specific cells. The same distance also picks out individual polyp cells within a biopsy
(Supplementary Figs. S6–S8).

![Figure 3|0.8](../../figures/fig42_specimen_call.png)

**Figure 3. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference. (B) The same with other people's healthy cells as
reference; the dashed line is the cut set on other people. (C) Specimen AUROC per reference and
model; filled = against a second healthy specimen. (D) Specimen score against the share of
polyp-specific cells; open = polyp not called. (E) Route score per polyp with gene sets held out
from the person; cross = wrong route. (F) Route accuracy for polyps with at least 5% polyp-specific
cells and with fewer.

**2.3 Predict: which way a healthy cell changes.** We next asked whether healthy cells carry
information about how they differ in the polyp. Within each person we matched healthy cells to polyp
cells and took, for each healthy cell, the direction toward its matched polyp cells. A small network
trained on other people then predicted this direction from the healthy cell and the route. Predicted
and inferred directions agreed at a median cosine of 0.67, well above a single fixed arrow per route
(0.40; Supplementary Fig. S9). The directions also carry the route: a polyp's inferred directions
matched the predictions for its own route better than those for the other route in 30 of 35 polyps.

A simpler baseline did just as well, however. An arrow from each healthy cell to the average polyp
of its route reached 0.68, and without the route as an input the lining could not separate the two
routes. The network had learned a direction shared by everyone with the same route. Figure 4 shows
what it lacked. Adding the polyp's mix of cell types helped little, while adding the position of
this person's own polyp raised agreement to 0.85, and that information comes from the polyp itself.
An earlier attempt to predict the whole polyp profile from the person's lining also failed in new
people (Supplementary Figs. S10, S11).

![Figure 4](../../figures/fig48_direction_ladder.png)

**Figure 4. Direction prediction performance.** One dot per polyp (blue
conventional, orange serrated); bar = median agreement (cosine) between the predicted and the
inferred direction (labelled "real" in the plot). Left: the 32 original people, each left out in
turn. Middle: 12 new people, networks frozen. From left to right the predictor is told more about
the polyp: its route (arrow to the average polyp, or the network), its cell-type mix and where it
sits. The last column shows how repeatable the matching itself is. Right: agreement against the
share of polyp-specific cells in the polyp.

**2.4 Map: finding the polyp in tissue.** Single-cell data lose the position of each cell, so we used
Visium sections to locate the polyp. Published marker genes gave the right route for all seven
sections when read inside the region the pathologist marked as lesion. To locate polyp cells spot by
spot, we split each spot into cell types with DestVI, and here the person's own single cells worked
better as a reference than other people's. In two adenomas they revealed adenoma-specific cells that
other people's cells missed entirely. In three of the four sections that also contain normal lining,
the share of polyp-specific cells followed the pathologist's outline more closely (Fig. 5;
Supplementary Figs. S12, S13).

As an exploratory step, we also projected the predicted directions onto tissue. In one serrated
section the polyp stood out along the serrated direction, but the score failed in another section,
and lining next to a polyp did not score clearly higher than lining further away (Supplementary
Figs. S14, S15).

![Figure 5|0.85](../../figures/report_panel_tissue.png)

**Figure 5. The polyp in tissue.** Three Visium sections (rows), one dot per spot; for 8270_1 only
the tissue piece that holds the polyp is drawn, turned a quarter turn. Columns: the H&E image; the
pathologist's annotation; the gene map, coloured by which route's genes are higher (orange
serrated, blue conventional; darker = more, relative to the section's healthy lining); the share of
polyp-specific cells (ASC + SSC) with the person's own single cells as reference (in 8270_5 the
person's own cells contain almost no polyp-specific cells, so this map stays empty; all seven
sections are in Supplementary Fig. S12); and each spot's score along the direction predicted for
each route, in the same colours. Rings: the 15 healthy-lining spots with the highest scores.

**2.5 Check with DNA: do the mutations agree?** All of the results above come from gene expression.
DNA gives an independent check, because none of our models used it. By histology, Wnt alterations
appeared almost only in adenomas and BRAF V600E almost only in serrated lesions (Fig. 6). Among the
people with single-cell data, all 21 in the conventional group carried a Wnt alteration and 8 of 13
in the serrated group carried BRAF V600E. Within the same polyp, expression and DNA agreed. Twelve
of 14 polyps with a Wnt alteration were called conventional, and both misses contained almost no
adenoma-specific cells. All 8 polyps with BRAF V600E were called serrated.

![Figure 6|0.8](../../figures/fig46_vcf_drivers.png)

**Figure 6. Driver mutations against the route.** (A) Polyp exome files by histology. (B) People
with a single-cell route. (C) Driver mutations per person; filled = present. (D) Route score from
gene activity against the share of polyp-specific cells, marked by genotype; the title counts files
(13 of 15), which is 12 of 14 distinct polyps.

**2.6 Testing in new people.** Last, we froze every model and tested it on the 44 held-out people,
using seven tests with pass marks fixed in advance. Three tests passed, all based on genes or whole
biopsies (Fig. 7). Nearly every gene in the gene map changed in the same direction as before, the
frozen detector reached an AUROC of 0.83, and the route was right for 48 of 57 polyps. The detector
refitted inside the new cohort fell just short of its pass mark, and the three single-cell tests
failed (Supplementary Fig. S16). The new cells were sequenced about half as deeply, which may
explain part of this. The predicted directions carried over too (Fig. 4), and again did no better
than the arrow to the route's average polyp.

We also scored Visium sections from 20 carcinoma patients with the gene map. Every
microsatellite-stable tumour scored as more conventional than every microsatellite-unstable tumour
(Supplementary Fig. S17). Microsatellite-unstable cancers often arise through the serrated route
(3, 4), but the precursors of these tumours are unknown, so this check is indirect. APC truncations
were more common in the stable tumours (Supplementary Figs. S18, S19), and some shared polyp genes
kept changing in carcinoma (Supplementary Fig. S20).

![Figure 7|0.85](../../figures/fig45_newco_validation.png)

**Figure 7. The test in new people.** (A, B) Each gene of the frozen gene map: fold change in the
original cohorts (x) and in the new people (y). (C) The seven tests: open = original cohorts,
filled = new people (dark = passed, red = failed), line = pass mark set before looking; the original
route value uses the full gene sets. (D) Route score per biopsy in new people against its share of
polyp-specific cells; cross = wrong route.

## 3. Discussion

We asked how far a person's own healthy lining could go as a reference for reading their polyp, and
for detection and mapping it worked well. A simple detector recognises polyp biopsies without a
matched healthy sample and beats learned models, although it misses biopsies with few polyp cells.
In tissue the person's own cells were the better reference, and the route read from expression
agreed with the polyp's mutations.

Prediction is where the lining fell short. The direction learned from other people describes the
route, and the lining alone does not reveal which route a polyp follows. Figure 4 suggests that one
polyp biopsy would add more than further modelling of healthy cells. Because nothing was followed
over time, each direction describes a match between two samples from the same person and cannot be
read as a forecast.

The test in new people drew the same line. Results built on genes and whole biopsies held, and the
single-cell results did not, perhaps partly because the new data were shallower. All three cohorts
come from one centre. The next steps are to test the frozen models at another centre, fit one gene
map on all three cohorts, and collect deeper single-cell data to learn where the polyp-specific
cells come from.

## 4. Conclusion

Reading each polyp against the same person's healthy lining separates the two routes of colorectal
precancer and supports three practical tasks: recognising a polyp biopsy with a simple detector,
locating polyp cells in tissue, and naming the route in agreement with the polyp's mutations. The
gene- and biopsy-level results held in a held-out cohort from the same centre. Healthy lining alone
could not tell which route a person's polyp follows, so predicting a polyp from the lining will need
a polyp sample, deeper single-cell data or follow-up over time.

## 5. STAR Methods

**Key resources**

*Data.* HTAN Vanderbilt epithelial single-cell RNA-seq, discovery (DIS) and validation (VAL) sets
(5, 10): CZ CELLxGENE Discover (11), collection a48f5033-3438-4550-8574-cdff3263fdfd.
Held-out cohort (NEWCo), VUMC_HTAN_NEWCo_EPI_V2.h5ad: Synapse syn51069188. Visium sections of
polyps and carcinomas with pathologist annotations (7): OSF, osf.io/hftq2. Exome variant
files, HTAN Bulk DNA Level 3 for HTA11: Synapse. Gene sets: MSigDB Hallmark (12, 13) and KEGG (14) as Enrichr libraries (15); CollecTRI regulons (16).
UCSC hg19-to-hg38 chain file (17).

*Software.* Python 3.10 with scanpy 1.11.5 (18), anndata 0.11.4 (19), PyDESeq2 0.5.2
(20), scvi-tools 1.3.3 (21), PyTorch 2.1.2 (22), scikit-learn 1.7.2
(23), SciPy 1.15.2 (24), statsmodels 0.15.0 (25), NumPy 1.26.4 (26),
pandas 2.3.3 (27), GSEApy 1.3.1 (28) and matplotlib 3.10.9 (29). Our analysis
code: https://github.com/CyclopsRay/WhatsTheCancerType.

**Resource availability**

*Lead contact.* Requests for further information should be directed to the lead contact, Yuqi Lei,
through the project's GitHub repository.

*Materials availability.* This study generated no new materials or data.

*Data and code availability.* All data are public and listed under Key resources; the exome
variant files need a free Synapse account and are subject to HTAN data-use terms. All code is at
https://github.com/CyclopsRay/WhatsTheCancerType. Its README lists the dependencies, the data
downloads and the scripts that produce each figure, in the order they are run.

**Experimental model and study participant details**

We used only de-identified public data from the HTAN Vanderbilt colorectal precancer study (5, 10), where consent and ethics approval are described. DIS and VAL hold 65,088 and 57,723
epithelial cells. Thirty-three people gave both healthy lining and a polyp: 19 a conventional polyp
(tubular or tubulovillous adenoma) and 15 a serrated one (hyperplastic polyp or sessile serrated
lesion), one person both (Supplementary Fig. S1). One had only 50 healthy cells, so Detect and
Predict use 32 people. NEWCo holds 70,296 epithelial cells from 44 further people, with a median of
2,500–3,600 transcripts per cell against 5,300–9,600. The exome files cover 124 people and include
carcinomas.

**Method details**

*Gene map.* Counts were summed per specimen (30), and for each route a paired PyDESeq2 model
(20) over DIS and VAL compared each polyp with the same person's lining. A gene counts as
changed at a Benjamini–Hochberg-adjusted p below 0.05 and an absolute log2 fold change above 1.
Shared genes change in both routes in the same direction; route-specific genes change in one route
and differ between routes (z-test on the two fold changes, adjusted p < 0.05). Models were refitted
with each person left out and within absorptive, goblet and transit-amplifying cells. Pathways were
tested by over-representation with GSEApy (28) and regulators by CollecTRI target activity
(16).

*Detect.* For each tested person, 50 principal components of log-normalised variable genes were
fitted on other people's cells (18, 23). A cell is flagged when its mean distance to its
15 nearest healthy cells from other people exceeds that of 95% of healthy calibration cells, and a
biopsy is called a polyp when its share of flagged cells exceeds that of 95% of other people's
healthy biopsies. The benchmarks were variational autoencoders (31, 32) trained on the same
healthy cells with scvi-tools (21) and scored by reconstruction error or latent distance,
and, as a ceiling, a logistic-regression classifier trained on labelled polyp cells. A biopsy's
route is read from whether its conventional-specific or serrated-specific genes are higher, using
gene sets refitted without that person.

*Predict.* Cells were placed in 50 principal components fitted once on all DIS and VAL cells,
including the person left out. Within each person and polyp type, healthy cells were matched to that
person's polyp cells by entropic optimal transport (33, 34) (ε = 0.05, ρ = 1, healthy side
relaxed, at most 1,500 cells per side), as used to link snapshots in time (35). A healthy
cell's inferred direction is the unit vector to the weighted mean of its matched polyp cells. A
multilayer perceptron with three hidden layers of 256 units, given the cell and the route, was
trained leave-one-person-out in PyTorch (22) on the loss 1 − cosine. Baselines were one fixed
arrow per route, the mean direction of the 50 nearest training cells and an arrow to the route's
average polyp; split-half agreement matched two random halves of the polyp separately. A polyp's
route is the one whose predictions fit its inferred directions better. A second run, with
components fitted on DIS and VAL and NEWCo projected onto them, added a learned correction to the
route average and two reference points that use the polyp itself (its cell-state mix and centre);
NEWCo networks were frozen.

*Map.* CondSCVI was trained on a single-cell reference and DestVI (36) on each section's spots,
with scvi-tools (21) and 2,000 shared variable genes. The reference was either the person's
own epithelial cells, topped up from other people for rare states, or other people's epithelial
cells, with non-epithelial cells in both. The share of ASC and SSC per spot was compared with the
pathologist's annotation by AUROC, raw and averaged with six neighbours, and each section's route was
called from published markers (5) inside the annotated lesion. Exploratorily, spots were scored
by their displacement along the predicted direction from the mean of their 15 most similar normal
spots, with a network trained without the six people who have sections.

*Check with DNA.* Files on hg19 were lifted to GRCh38 with the UCSC chain (17). A truncating APC
variant or a CTNNB1 hotspot counted as the conventional signature and BRAF V600E as the serrated
one, with expectations written down beforehand. Duplicate files of one specimen were counted once.

*Validation and carcinoma.* Seven tests and pass marks were fixed before NEWCo was opened (Fig. 7C):
sign agreement of the gene-map genes (at least 80% per set); the frozen detector and the same recipe
refitted inside NEWCo (each AUROC at least 0.80, with at least 85% of healthy biopsies correctly
called); the route call (at least 75% overall and 90% with at least 5% polyp-specific cells); and
three single-cell tests. The NEWCo direction analysis and the carcinoma comparison came later.
Carcinoma sections were scored with the route gene sets in scanpy (18), as carcinoma spots
minus normal mucosa.

**Quantification and statistical analysis**

The unit is the specimen for Detect, the person–polyp-type comparison for Predict, the spot for Map,
and the file, person or distinct specimen for DNA. Differential expression
used PyDESeq2 Wald tests with Benjamini–Hochberg correction. AUROC confidence intervals come from
resampling people, with thresholds set without the tested person. We used one-sided Fisher's exact
tests for mutation against histology, an exact Mann–Whitney test with 1,000 random gene-set pairs for
the carcinoma ranking, and Spearman correlations, in SciPy (24) and statsmodels (25).

## Author Contributions

**Yuqi Lei:** Conceptualization, Methodology, Software, Formal analysis, Investigation, Data
curation, Visualization, Writing – original draft, Writing – review & editing. **Muhammed Bah:**
Methodology, Validation, Writing – review & editing.

## Acknowledgements

We thank the HTAN Vanderbilt investigators and the people who donated samples to their study
(5, 7).

## References

1. Sung H, et al. Global cancer statistics 2024: GLOBOCAN estimates of incidence and mortality worldwide for 34 cancers in 186 countries. *CA Cancer J Clin* 76(4), e70090 (2026).
2. Fearon ER, Vogelstein B. A genetic model for colorectal tumorigenesis. *Cell* 61, 759–767 (1990).
3. Snover DC. Update on the serrated pathway to colorectal carcinoma. *Hum Pathol* 42, 1–10 (2011).
4. Crockett SD, Nagtegaal ID. Terminology, molecular features, epidemiology, and management of serrated colorectal neoplasia. *Gastroenterology* 157, 949–966.e4 (2019).
5. Chen B, et al. Differential pre-malignant programs and microenvironment chart distinct paths to malignancy in human colorectal polyps. *Cell* 184, 6262–6280.e26 (2021).
6. Becker WR, et al. Single-cell analyses define a continuum of cell state and composition changes in the malignant transformation of polyps to colorectal cancer. *Nat Genet* 54, 985–995 (2022).
7. Heiser CN, et al. Molecular cartography uncovers evolutionary and microenvironmental dynamics in sporadic colorectal tumors. *Cell* 186, 5620–5637.e16 (2023).
8. Islam M, et al. Temporal recording of mammalian development and precancer. *Nature* 634, 1187–1195 (2024).
9. Lee-Six H, et al. The landscape of somatic mutation in normal colorectal epithelial cells. *Nature* 574, 532–537 (2019).
10. Rozenblatt-Rosen O, et al. The Human Tumor Atlas Network: charting tumor transitions across space and time at single-cell resolution. *Cell* 181, 236–249 (2020).
11. CZI Cell Science Program, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res* 53, D886–D900 (2025).
12. Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 1, 417–425 (2015).
13. Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proc Natl Acad Sci USA* 102, 15545–15550 (2005).
14. Kanehisa M, Goto S. KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Res* 28, 27–30 (2000).
15. Kuleshov MV, et al. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. *Nucleic Acids Res* 44, W90–W97 (2016).
16. Müller-Dott S, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res* 51, 10934–10949 (2023).
17. Kent WJ, et al. The human genome browser at UCSC. *Genome Res* 12, 996–1006 (2002).
18. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19, 15 (2018).
19. Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: access and store annotated data matrices. *J Open Source Softw* 9, 4371 (2024).
20. Muzellec B, et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39, btad547 (2023).
21. Gayoso A, et al. A Python library for probabilistic analysis of single-cell omics data. *Nat Biotechnol* 40, 163–166 (2022).
22. Paszke A, et al. PyTorch: an imperative style, high-performance deep learning library. *Adv Neural Inf Process Syst* 32, 8024–8035 (2019).
23. Pedregosa F, et al. Scikit-learn: machine learning in Python. *J Mach Learn Res* 12, 2825–2830 (2011).
24. Virtanen P, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat Methods* 17, 261–272 (2020).
25. Seabold S, Perktold J. Statsmodels: econometric and statistical modeling with Python. *Proceedings of the 9th Python in Science Conference*, 92–96 (2010).
26. Harris CR, et al. Array programming with NumPy. *Nature* 585, 357–362 (2020).
27. McKinney W. Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61 (2010).
28. Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics* 39, btac757 (2023).
29. Hunter JD. Matplotlib: a 2D graphics environment. *Comput Sci Eng* 9, 90–95 (2007).
30. Squair JW, et al. Confronting false discoveries in single-cell differential expression. *Nat Commun* 12, 5692 (2021).
31. Lopez R, et al. Deep generative modeling for single-cell transcriptomics. *Nat Methods* 15, 1053–1058 (2018).
32. Dann E, et al. Precise identification of cell states altered in disease using healthy single-cell references. *Nat Genet* 55, 1998–2008 (2023).
33. Chizat L, et al. Scaling algorithms for unbalanced optimal transport problems. *Math Comput* 87, 2563–2609 (2018).
34. Cuturi M. Sinkhorn distances: lightspeed computation of optimal transport. *Adv Neural Inf Process Syst* 26, 2292–2300 (2013).
35. Schiebinger G, et al. Optimal-transport analysis of single-cell gene expression identifies developmental trajectories in reprogramming. *Cell* 176, 928–943.e22 (2019).
36. Lopez R, et al. DestVI identifies continuums of cell types in spatial transcriptomics data. *Nat Biotechnol* 40, 1360–1369 (2022).
