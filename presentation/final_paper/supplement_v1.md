# Supplementary Figures

Reading Each Polyp Against Its Own Healthy Lining: Detecting, Predicting and Mapping the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

<!-- Supplement to draft_v1.md. Figures are the script outputs in figures/; captions follow
     report/12_04_report.md. -->

![Figure S1](../../figures/report_fig2.png)

**Figure S1. The data at a glance.** (a) UMAP of discovery-cohort healthy-lining and polyp cells
from genes alone, coloured afterwards by tissue, by person, and by the share of each cell's 30
nearest neighbours that come from healthy lining. (b) Two people highlighted: each polyp lies next
to the same person's healthy lining. (c) Share of ASC (conventional) and SSC (serrated) cells in
healthy lining and polyp; one line per person.

![Figure S2](../../figures/fig31_core_stability.png)

**Figure S2. Stability of the gene map, and the two serrated subtypes.** (a) One dot per left-out
person: overlap (Jaccard index) of the refitted gene set with the all-people set. Pooled sets keep
medians of 0.81 to 0.93; sets from the discovery cohort alone are less stable. (b) Pooled set sizes
with all people (light) and the genes kept in all 33 refits (dark). (c) Fold changes fitted on
sessile serrated lesions only against hyperplastic polyps only, over 716 serrated hits (r = 0.88).
(d) Share of each pooled set that keeps its category when one subtype replaces the pooled serrated
group. (e) Change in SSC share, polyp minus own healthy lining, per person.

![Figure S3](../../figures/fig38_within_state.png)

**Figure S3. Change inside the ordinary cell states.** (A) Genes changed, polyp against own healthy
lining, in the whole specimen and inside absorptive (ABS), goblet (GOB), transit-amplifying (TAC)
and stem (STM) cells; numbers on bars = people. (B) Share of each gene's change that comes from the
changed cell mix: about half for shared up-genes. (C) Textbook genes inside each state (log2 fold;
bold = significant). Wnt genes rise inside GOB and TAC; gastric genes rise inside every state. (D)
The 30 published expression programmes by their change in conventional (x) and serrated (y) polyps;
only the gastric programme (circled) rises in serrated and falls in conventional polyps.

![Figure S4](../../figures/fig32_matching_null.png)

**Figure S4. Which healthy state the new cells resemble.** (a, c) Number of people whose new cells
best match healthy stem cells (ASC) or absorptive cells (SSC), under 1,000 shuffles of the healthy
labels (gray) and for random groups of the same person's polyp cells (outline); the coloured line
is the observed count, 11 of 14 and 9 of 10. (b, d) Per person, enrichment of the new cells on the
healthy state (1 = as expected from its share), with bootstrap 95 % range. The resemblance of ASC
to stem cells is strong (1.7 to 9.4); that of SSC to absorptive cells is weak (1.1 to 1.4).

![Figure S5](../../figures/fig24_detect_fdr.png)

**Figure S5. Flagging polyp cells at a false discovery rate of 10 %.** Left: rebuild error with the
person's own healthy reference. Held-out healthy cells (gray) stay under the dashed 10 % line; new
cells are flagged most (median 0.59 of ASC, 0.95 of SSC). Right: median share of new cells flagged
by each score; gray numbers under the bars give the share of held-out healthy cells flagged.

![Figure S6](../../figures/fig25_detect_genes.png)

**Figure S6. Genes the healthy model cannot rebuild.** Left and middle: number of people with each
gene among their top 30 (filled = hit in the paired gene map, outline = not a hit, gray = ambient,
housekeeping or unnamed). Conventional lists carry Wnt targets (NKD1); serrated lists carry gastric
genes (TFF1, MUC5AC, CTSE, AQP5). Right: share of a person's top genes that are hits in the other
cohort; the black tick is the random rate.

![Figure S7](../../figures/fig26_predict_ladder.png)

**Figure S7. The predictor ladder.** Top row: gene space. Bottom row: scVI space with the person
effect removed. (a, d) Distance of each predictor to the real polyp relative to the average polyp
of other people (log2; below 0 = closer); numbers on top = people below 0. (b, e) Each predictor
started from the person's own lining against the same predictor started from another person's
lining; below 0 = the own lining does better. (c, f) Predicted against real new-cell share.

![Figure S8](figS8_map_borders_padded.png)

**Figure S8. Purity maps of all seven sections.** One row per section. Columns: the pathologist's
annotation; purity (share of ASC + SSC) with the person's own cells as reference; purity with other
people's cells; and the polyp predicted by a label-free cut on own-reference purity. Maps are
averaged over neighbouring spots; the black line is the pathologist's outline. In the two
conventional sections of the validation cohort only the own reference finds ASC. In section 8270_5
the own reference for this person held few of the person's own cells, and other people's cells
mark the polyp.

![Figure S9](../../figures/fig29_map_signals.png)

**Figure S9. Signals that locate the polyp in tissue.** (a) AUC of each signal against the
pathologist's outline; shapes = sections, filled = raw, open = averaged with neighbours, dotted
line = chance. Marker genes, own-reference purity and the route gene set perform alike; the
copy-number score sits at chance. (b) Purity against distance to the polyp boundary in the two
sections where normal lining touches the polyp. (c) Mean own-reference purity in normal, edge and
polyp spots. (d) Share of the route's new cell type in polyp spots, own (filled) against other
(open) reference.

![Figure S10](../../figures/fig35_drivers.png)

**Figure S10. Driver mutations in polyps.** (A) Driver calls per polyp; the number is the variant
allele fraction; dark = truncating, gray = hotspot. (B) The same calls in carcinomas: BRAF V600E
only in MSI, KRAS hotspots only in MSS, APC truncations mostly in MSS. (C) Each person with exome
calls on the expression route scores (polyp minus own healthy lining); faint dots are paired people
without exome data. (D) Strongest driver allele fraction against the share of new route cells in
the single-cell polyp (4 people).

![Figure S11](../../figures/fig39_drivers_expanded.png)

**Figure S11. Driver genotype and route score in carcinomas.** One dot per patient (11 MSS, 9 MSI);
blue = APC truncated, orange = BRAF V600E or RNF43 truncated, gray = neither. (A) Route score
(conventional minus serrated gene set). The two MSI carcinomas with APC truncations have the
highest route scores among MSI. (B) The two gene sets separately. (C) Hallmark Wnt score.

![Figure S12](../../figures/fig40_progression.png)

**Figure S12. Polyp genes on the way to carcinoma.** (A, B) Each gene of the polyp gene map by its
change from normal to polyp (x) and from polyp to carcinoma (y), for MSS carcinomas against
conventional polyps (5 and 20 people) and MSI carcinomas against serrated polyps (2 and 14;
descriptive). Orange = continues, green = reverses, gray = holds. (C) Share of set genes that
continue or reverse, against random gene sets (black line, 95 % range). (D) Hallmark sets among
genes that rise only in MSS carcinoma.

![Figure S13](../../figures/fig42_specimen_call.png)

**Figure S13. Calling a whole biopsy.** (A) Share of a specimen's cells unlike healthy, with one
healthy specimen of the same person as reference; a second healthy specimen of that person is the
fair comparison. (B) The same with other people's healthy cells as reference; the dashed line is
the threshold set on other people. (C) Specimen AUROC per reference; filled = against a second
healthy specimen, open = against the reference specimen itself or all healthy specimens. (D)
Specimen score against the share of new cells in the polyp; open = polyp not called. (E) Route
score per polyp with gene sets held out from the person; cross = wrong route. (F) Route accuracy
for polyps with at least 5 % new cells and with fewer.

![Figure S14](../../figures/fig43_histology.png)

**Figure S14. The paired change and polyp size.** (A) Polyps with a recorded value per clinical
variable; no dysplasia grade is recorded. (B, C) Paired change (polyp minus own healthy lining)
against polyp size in conventional and serrated polyps. (D) Spearman correlation with size for
seven summaries, with bootstrap 95 % intervals; star = significant after correction. (E) Genes
that differ between tubulovillous and tubular adenomas.
