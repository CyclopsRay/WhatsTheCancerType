# Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

## Abstract

Colorectal cancer caused an estimated 918,000 deaths worldwide in 2024 (1). Conventional adenomas and serrated lesions are two major precursors. Differences in gene expression between people can obscure changes associated with polyps. We therefore compared single-cell gene expression in polyps and matched healthy colon tissue from 33 participants. We identified 358 genes with concordant changes in both routes. A further 211 met the criteria for conventional-specific changes and 155 for serrated-specific changes. We mapped polyp-associated cells in tissue and compared expression-based classifications with DNA mutations. A nearest-neighbour model distinguished polyp from healthy biopsies with an AUROC of 0.88. The neural network and a simpler route-average model showed similar agreement with inferred expression shifts (median cosine similarity 0.67 and 0.68, respectively). Route classification was correct in 30 of 35 comparisons using paired samples and 15 of 35 using healthy tissue alone. In 44 additional participants from the same centre, three of seven prespecified tests passed, covering gene expression, biopsy detection and polyp classification. The study assessed existing lesions and could not establish whether healthy tissue predicts future polyps.

## 1. Introduction

Colorectal cancer can originate from a polyp, an abnormal growth on the inner lining of the colon. Two common types of colorectal polyps are conventional adenomas and serrated lesions. Some serrated lesions are flat and pale, making them difficult to find during colonoscopy (2–4).

Gene expression differs between people. Comparing polyp tissue with normal tissue from different people can blur the differences in expression associated with a polyp. Comparing each person’s polyp with their own normal tissue helps account for biological differences between people.

[REVIEW Introduction · Muhammed’s rough draft with spelling and terminology edits. The 2024 mortality estimate is now cited in the Abstract. Summarise prior work (5–9), explain how earlier detection matters and give the study questions (Fig. 1). Avoid assuming that all previous studies pooled participants.]

![Figure 1|0.85](../../figures/talk_recap.png)

**Figure 1. The four steps.** (a) Detect: cells are placed by their genes; a cell far from every
healthy cell of other people is flagged. (b) Predict: a healthy cell, its real direction (toward
the cells of the same person's polyp it is matched to) and our predicted direction. (c) Map: a
tissue spot of about ten cells is split into cell types with single cells as reference. (d) Check
with DNA: a polyp called conventional should carry a broken Wnt gene, one called serrated the BRAF
mutation. Schematic, not data.

## 2. Methods

**Data.** We used single-cell RNA sequencing data from the HTAN Vanderbilt study (5). The discovery (DIS) and validation (VAL) datasets contained 65,088 and 57,723 epithelial cells, respectively. Our paired analysis included 33 participants who provided both healthy colon tissue and at least one polyp. Nineteen had conventional adenomas and 15 had serrated lesions, including one participant with both (Supplementary Fig. S1). We also analysed seven spatial tissue sections from six participants with polyps and a separate set of carcinoma sections from 20 patients (7).

**Gene map.** We summed gene counts for each specimen (10) and used PyDESeq2 (11) to compare polyps with healthy tissue from the same participant. We combined DIS and VAL and fitted separate paired models for conventional and serrated lesions to identify shared and route-specific changes in expression.

[REVIEW Gene map · Add the selection rules in your own words. Adjusted p < 0.05 and absolute log2 fold change > 1. Shared genes passed in both routes in the same direction. Route-specific genes passed in one route and had a significant between-route difference (adjusted p < 0.05). Mention the leave-one-person-out stability check, Hallmark (12, 13), KEGG and CollecTRI (14).]

**Detect.** To distinguish polyp from healthy biopsies, we measured the mean distance from each cell to its 15 nearest healthy cells from other participants. We evaluated 35 polyp and 49 healthy biopsies from 32 participants.

[REVIEW Detect · Explain how the team held out each person. Variable genes, scaling and 50 principal components used healthy and polyp training cells. The cell cutoff was the 95th percentile of healthy calibration distances. The biopsy score was the fraction of flagged cells, with a separate cutoff based on other participants’ healthy biopsies. Include the autoencoder comparison (15–17) and separate route score using gene sets derived without the tested participant.]

**Predict.** We used optimal transport (18–20) to match each participant’s healthy cells to their own polyp cells. We trained a small neural network on other participants to predict the direction of the inferred expression difference. This analysis included 35 participant–subtype comparisons across 32 people.

[REVIEW Predict · Explain the route input and cosine similarity, the average-polyp comparison, split-half matching and the separate healthy-only test. The first run fitted principal components once across DIS and VAL, including the held-out participants. The second run projected NEWCo onto components fitted in DIS and VAL.]

**Map.** We used DestVI (21) to estimate cell-type proportions in each spot on the tissue sections. We compared estimates obtained using each participant’s own single cells as a reference with those obtained using cells from other participants.

[REVIEW Map · Describe the comparison with pathology labels, averaging neighbouring spots and projecting expression directions onto tissue. The 7/7 route result used published markers in annotated lesion regions, separate from DestVI.]

**DNA.** We analysed 208 exome variant files from 124 participants. We checked whether the polyp route assigned from gene expression agreed with Wnt pathway alterations (truncating APC variants or CTNNB1 hotspot mutations) and BRAF V600E in the same polyp.

[REVIEW DNA · Separate comparisons by file, participant and matched specimen. Only older genome builds required conversion to GRCh38. The full file collection included carcinoma samples.]

**Validation.** We tested our findings in a separate group of 44 participants from the same centre (NEWCo, 70,296 epithelial cells). These samples had fewer unique molecular identifiers per cell than DIS and VAL. We evaluated the original detector without refitting it and assessed a separate version fitted within NEWCo.

[REVIEW Validation · Explain the seven prespecified tests, the later direction analysis and the separate carcinoma comparison by microsatellite status. Review the wording of all Methods subsections before submission.]

## 3. Results

**3.1 Gene map.** The paired analyses identified 1,122 differentially expressed genes in conventional polyps and 846 in serrated polyps. Among these were 358 shared genes, 211 conventional-specific genes and 155 serrated-specific genes (Fig. 2). The conventional-specific set included Wnt targets and the serrated-specific set included gastric genes. Shared genes included MUC5AC and REG4.

In conventional polyps, the Wnt pathway was enriched among upregulated conventional-specific genes (KEGG FDR 1.6 × 10⁻⁷). Expression of LEF1, TCF7 and ASCL2 was 2.4- to 4.9-fold higher than in matched healthy tissue. In serrated polyps, target gene expression suggested increased AP-1 and NF-κB activity (Supplementary Fig. S4).

Within absorptive, goblet and transit-amplifying cells, 122 to 851 genes were differentially expressed per comparison. Of these genes, 96–100% changed in the same direction as in the whole specimen (Supplementary Fig. S5).

[REVIEW §3.1 · Working text from Muhammed’s notes with corrections. Revisit wording close to v3. Before S4, add the gene set stability result (median Jaccard 0.81–0.93) and the subtype comparison (r = 0.88 across 716 selected genes, S2). For S3, four of seven conventional summaries correlated with size (ρ = 0.61–0.74). Check the distinction between inferred TCF7L2 activity and RNA levels. Stem cells had only three hits per route.]

![Figure 2|0.9](../../figures/fig30_core_pooled.png)

**Figure 2. The paired gene map.** (a) Size of the shared, conventional-only and serrated-only sets
in each cohort and in the pooled fit. (b) Each dot is a gene: change in conventional (x) and
serrated (y) polyps against the person's own lining (log2). Wnt targets lie along the x-axis,
stomach genes along the y-axis and shared genes on the diagonal. (c) Where the discovery-only sets
go in the pooled fit.

**3.2 Detect.** Biopsies were scored against healthy cells from other people. The model distinguished polyps from healthy tissue with an AUROC of 0.88 (95% CI 0.79–0.95). It detected 26 of 35 polyps and correctly classified 46 of 49 healthy biopsies (Fig. 3). Eight of the 35 polyps had fewer than 5% polyp-associated cells. Seven of the nine missed polyps were in this group.

The variational autoencoder detected 18 of 35 polyps and correctly classified 46 of 49 healthy biopsies (AUROC 0.82). Using the same 17 second healthy biopsies as controls, the AUROC was 0.77 with the person’s own reference and 0.87 with the pooled reference.

In a separate analysis, gene sets derived without the participant being tested identified the route in 29 of 35 known polyps, including 26 of 27 with at least 5% polyp-associated cells.

[REVIEW §3.2 · Working text from Muhammed’s notes with numerical and terminology edits. Consider the ten-marker result (30/35) and add a short account of the separate cell-level analyses (S6–S8). Verify the wording in your own voice.]

![Figure 3|0.8](../../figures/fig42_specimen_call.png)

**Figure 3. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference. (B) The same with other people's healthy cells
as reference; the dashed line is the cut set on other people. (C) Specimen AUROC per reference and
model; filled = against a second healthy specimen. (D) Specimen score against the share of new
cells in the polyp; open = polyp not called. (E) Route score per polyp with gene sets held out
from the person; cross = wrong route. (F) Route accuracy for polyps with at least 5 % new cells
and with fewer.

**3.3 Predict.** We matched each participant’s healthy cells to cells from their own polyp to estimate the direction of the difference in gene expression. We then trained a small neural network on other participants to predict this direction. With the polyp route supplied, the network achieved a median cosine similarity of 0.67 across 35 participant–subtype comparisons involving 32 people. A single direction per route gave 0.40, while pointing each healthy cell towards the average polyp profile for that route gave 0.68. Repeating the matching with two halves of the polyp cells gave an agreement of 0.95 (Supplementary Fig. S9).

Comparing the two possible routes against the paired samples identified the correct route in 30 of 35 comparisons. Using healthy tissue alone, the model identified the correct route in 15 of 35. In a separate analysis, using the measured average expression profile of each participant’s own polyp increased median agreement from 0.66 to 0.85 (Fig. 4).

[REVIEW §3.3 · Edited from Muhammed’s paragraph. No cells were followed through time. The 0.95 measures matching repeatability. The 0.85 requires observed polyp data. Fig. 4 used a different gene set from S9. For S10–S11, address the separate whole-profile test (own lining improved on the NEWCo route average in 5 of 14 participant–route comparisons).]

![Figure 4](../../figures/fig48_direction_ladder.png)

**Figure 4. How well the direction is predicted, and what limits it.** One dot per polyp (blue
conventional, orange serrated), bar = median agreement (cosine) between predicted and real
direction. Left: the 32 training people, each left out in turn. Middle: 12 new people, networks
frozen. From left to right the predictor is told more about the polyp: its route only (arrow to
the average polyp; learned network), its real cell mix, its real centre; the last column is the
ceiling. Right: agreement against the share of polyp-only cells in the polyp. This run uses the
genes shared with the new cohort, which moves the values by about 0.01.

**3.4 Map.** We mapped our single-cell findings onto tissue sections. Using DestVI with each participant’s own single cells as a reference, we estimated the proportion of polyp-associated cells in each spot. In two adenomas, the estimated proportions of adenoma-specific cells were 18.9% and 7.6%, compared with approximately zero using other participants’ cells.

In three of the four sections containing both polyp and normal tissue, the participant’s own reference gave a higher AUROC for distinguishing spots labelled as polyp or normal by the pathologist. With this reference, AUROCs ranged from 0.62 to 0.85 before averaging with neighbouring spots and from 0.67 to 0.95 after averaging (Supplementary Figs. S12–S13).

We also projected the inferred directions of expression change onto the tissue sections (Fig. 5). Agreement with the gene map varied across sections. Scores in nearby normal tissue showed no consistent gradient with distance from the polyp (Supplementary Figs. S14–S15).

[REVIEW §3.4 · Edited from Muhammed’s draft. Add the separate published-marker finding in your own words (7/7 routes in previously annotated lesions). For the direction scores versus pathology, the four AUROCs were 0.69, 0.57, 0.37 and 0.93. The gene map and direction score share RNA measurements. These sections provide no follow-up of future lesions.]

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

**3.5 DNA.** We checked whether our gene expression classifications agreed with DNA mutations that the models had not used (Fig. 6). In the participant-level analysis, all 21 participants in the conventional group had a polyp with a Wnt pathway alteration (a truncating APC variant or a CTNNB1 hotspot mutation). In the serrated group, 8 of 13 participants had a polyp with BRAF V600E.

When we compared gene expression and DNA from the same polyp, the expression score classified 12 of 14 Wnt-altered adenomas as conventional and all 8 BRAF V600E-positive serrated lesions as serrated. Both misclassified adenomas contained fewer than 1% adenoma-specific cells.

[REVIEW §3.5 · Edited from Muhammed’s draft. The tubular adenoma with a serrated-like score was misclassified. The BRAF V600E result came from another lesion in that participant, so it cannot validate the adenoma score. In the Figure 6 caption, distinguish file counts (Wnt 53/62 adenoma vs 2/22 serrated, BRAF V600E 0/62 vs 17/22) from participant and matched-specimen counts. Panel D includes a duplicate file for one Wnt-altered adenoma.]

![Figure 6|0.8](../../figures/fig46_vcf_drivers.png)

**Figure 6. Driver mutations against the route.** (A) Polyp exome files by histology. (B) People
with a single-cell route. (C) Driver mutations per person; filled = present. (D) Route score from
gene activity against the share of new cells, marked by genotype; the title counts files (13 of
15), which is 12 of 14 polyps.

**3.6 Validation and carcinoma.** We tested our findings in 44 new participants from the same centre (NEWCo). Three of seven prespecified tests passed (Fig. 7). Across the gene sets, 95–100% of evaluable genes showed the same direction of expression change as before. The frozen detector achieved an AUROC of 0.83 (95% CI 0.70–0.93), detecting 39 of 57 polyps and correctly classifying 18 of 21 healthy biopsies. The gene score assigned the correct route to 48 of 57 polyps, including 41 of 42 with at least 5% polyp-associated cells.

The detector refitted within NEWCo fell below its AUROC threshold (0.79 versus 0.80), and three single-cell tests missed their targets. Fewer transcripts were detected per cell in NEWCo, which may have contributed to these results.

In a separate analysis, the model retained no correction to the route average. Both gave a median cosine similarity of 0.69 and identified the correct route in 11 of 13 comparisons (Fig. 4).

Among 20 patients with colorectal carcinoma, all 11 microsatellite-stable tumours scored higher than all 9 microsatellite-unstable tumours (AUROC 1.00, Supplementary Fig. S17). Their precursor routes were unknown.

[REVIEW §3.6 · Edited from Muhammed’s draft. Describe the three single-cell failures before S17. The serrated cell AUROC was 0.72 versus 0.75 for adenoma cells, the serrated-versus-healthy AUROC was 0.748 against a target of 0.750, and 0/6 adenoma comparisons favoured stem cells. S16 shows the original matching analysis. Fig. 7 shows the retest. Distinguish the 20 scored carcinoma patients from the 22 with genotypes (S18–S19) and the exploratory cross-sectional comparison in S20. Consider moving the depth explanation to the Discussion.]

![Figure 7|0.85](../../figures/fig45_newco_validation.png)

**Figure 7. The test in new people.** (A, B) Each gene of the frozen gene map: fold change in the
original cohorts (x) and in the new people (y). (C) The seven pre-set tests: open = original
cohorts, filled = new people (dark = passed, red = failed), line = pass mark set before looking.
(D) Route score per biopsy in new people against its share of new cells; cross = wrong route.

## 4. Discussion

Healthy colon lining provided a reference for understanding how conventional and serrated polyps differ. Comparing each polyp with the same participant’s healthy lining helped account for differences in gene expression between people. For detection, we could score a single biopsy against healthy cells from other participants without requiring a matched healthy sample. The detector missed seven of eight polyps with fewer than 5% polyp-associated cells.

For spatial mapping, using the participant’s own single cells improved discrimination between polyp and normal tissue in three of four evaluable sections. Agreement with DNA mutations supported the expression-based route assignments. The neural network and the simpler route-average approach performed similarly. Because we did not follow cells over time, we could not determine how individual healthy cells became polyp cells.

In 44 additional participants from the same centre, the gene map, frozen biopsy detector and route classification met their prespecified criteria. The refitted detector and three single-cell tests fell short. Lower sequencing depth may have contributed to these findings. Future work could combine the cohorts to build a larger gene map, evaluate it at another centre and collect deeper single-cell data over time.

## References

1. Sung H, et al. Global cancer statistics 2024: GLOBOCAN estimates of incidence and mortality
   worldwide for 34 cancers in 186 countries. *CA Cancer J Clin* 76(4), e70090 (2026). https://doi.org/10.3322/caac.70090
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
