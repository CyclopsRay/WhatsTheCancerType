# Supplementary Figures

Reading Each Polyp Against Healthy Lining: Detecting, Predicting, Mapping and Checking the Two Routes of Colorectal Precancer

Yuqi Lei, Muhammed Bah

<!-- Supplement to draft_v3.md (2026-12-16). Figures renumbered in order of first citation in the
     main text; the copy of main Fig. 3 (old S13) removed; S14 (section 8270_3) added. Old → new:
     S1→1, S2→2, S14→3, S15→4, S3→5, S16→6, S5→7, S6→8, S19→9, S7→10, S17→11, S8→12, S9→13,
     new 14, S20→15, S4→16, S18→17, S10→18, S11→19, S12→20. Captions otherwise as in v2. -->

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

![Figure S3](../../figures/fig43_histology.png)

**Figure S3. The paired change and polyp size.** (A) Polyps with a recorded value per clinical
variable; no dysplasia grade is recorded. (B, C) Paired change (polyp minus own healthy lining)
against polyp size in conventional and serrated polyps. (D) Spearman correlation with size for
seven summaries, with bootstrap 95 % intervals; star = significant after correction. (E) Genes
that differ between tubulovillous and tubular adenomas.

![Figure S4](../../figures/fig41_regulators.png)

**Figure S4. Regulators and pathways.** (a) Pathways and transcription-factor target sets
over-represented in each gene set, split by direction; larger and darker = stronger. (b, c) Each
transcription factor by its own change (x) and the activity of its targets (y) in conventional and
serrated polyps. Outlined dots: targets significant and the factor itself changed the same way.

![Figure S5](../../figures/fig38_within_state.png)

**Figure S5. Change inside the ordinary cell states.** (A) Genes changed, polyp against own healthy
lining, in the whole specimen and inside absorptive (ABS), goblet (GOB), transit-amplifying (TAC)
and stem (STM) cells; numbers on bars = people. (B) Share of each gene's change that comes from the
changed cell mix: about half for shared up-genes. (C) Textbook genes inside each state (log2 fold;
bold = significant). Wnt genes rise inside GOB and TAC; gastric genes rise inside every state. (D)
The 30 published expression programmes by their change in conventional (x) and serrated (y) polyps;
only the gastric programme (circled) rises in serrated and falls in conventional polyps.

![Figure S6](../../figures/fig23_detect_benchmark.png)

**Figure S6. Finding polyp cells, cell by cell.** One dot per person (blue conventional, orange
serrated), bar = median. Left: polyp cells against the same person's healthy cells. The shaded
band is the separation of two healthy specimens of one person. Scores with the person's own
reference reach the classifier to the right of the divider. Right: new cells (ASC or SSC) against
the other polyp cells.

![Figure S7](../../figures/fig24_detect_fdr.png)

**Figure S7. Flagging polyp cells at a false discovery rate of 10 %.** Left: rebuild error with the
person's own healthy reference. Held-out healthy cells (gray) stay under the dashed 10 % line; new
cells are flagged most (median 0.59 of ASC, 0.95 of SSC). Right: median share of new cells flagged
by each score; gray numbers under the bars give the share of held-out healthy cells flagged.

![Figure S8](../../figures/fig25_detect_genes.png)

**Figure S8. Genes the healthy model cannot rebuild.** Left and middle: number of people with each
gene among their top 30 (filled = hit in the paired gene map, outline = not a hit, gray = ambient,
housekeeping or unnamed). Conventional lists carry Wnt targets (NKD1); serrated lists carry gastric
genes (TFF1, MUC5AC, CTSE, AQP5). Right: share of a person's top genes that are hits in the other
cohort; the black tick is the random rate.

![Figure S9](../../figures/fig47_direction.png)

**Figure S9. The direction of change, first run.** Left: agreement (cosine) between predicted and
real direction for 35 polyps, each person left out in turn: one arrow for every cell, the 50
nearest training cells, an arrow to the average polyp of the route, the learned network, and the
ceiling from repeating the matching. Middle: each polyp by how well its real directions fit the
conventional (x) and serrated (y) directions; the diagonal is the call, 30 of 35 right. Right: one
left-out person's healthy cells in the first two components, with real (gray) and predicted (blue)
directions.

![Figure S10](../../figures/fig26_predict_ladder.png)

**Figure S10. The predictor ladder.** Top row: gene space. Bottom row: scVI space with the person
effect removed. (a, d) Distance of each predictor to the real polyp relative to the average polyp
of other people (log2; below 0 = closer); numbers on top = people below 0. (b, e) Each predictor
started from the person's own lining against the same predictor started from another person's
lining; below 0 = the own lining does better. (c, f) Predicted against real new-cell share.

![Figure S11](../../figures/fig27_predict_direct.png)

**Figure S11. The earlier predictor of the whole polyp profile.** (a) New-cell share predicted
from the lining (filled) and by the average of other people (open) against the real share. (b)
Skill per target against the route average; the black line is the 95th percentile of 500 shuffled
pairings. (c) Route average plus part of the person's own healthy offset against the same with
another person's offset. In the original cohorts the own offset beats the route average in 24 of
33 people; in the new people it does so in 5 of 14, so this predictor is not carried forward.

![Figure S12](figS8_map_borders_padded.png)

**Figure S12. Purity maps of all seven sections.** One row per section. Columns: the pathologist's
annotation; purity (share of ASC + SSC) with the person's own cells as reference; purity with other
people's cells; and the polyp predicted by a label-free cut on own-reference purity. Maps are
averaged over neighbouring spots; the black line is the pathologist's outline. In the two
conventional sections of the validation cohort only the own reference finds ASC. In section 8270_5
the own reference for this person held few of the person's own cells, and other people's cells
mark the polyp.

![Figure S13](../../figures/fig29_map_signals.png)

**Figure S13. Signals that locate the polyp in tissue.** (a) AUC of each signal against the
pathologist's outline; shapes = sections, filled = raw, open = averaged with neighbours, dotted
line = chance. Marker genes, own-reference purity and the route gene set perform alike; the
copy-number score sits at chance. (b) Purity against distance to the polyp boundary in the two
sections where normal lining touches the polyp. (c) Mean own-reference purity in normal, edge and
polyp spots. (d) Share of the route's new cell type in polyp spots, own (filled) against other
(open) reference.

![Figure S14|0.85](../../figures/report_panel_tissue_weak.png)

**Figure S14. The section where the direction score fails (8270_3).** Same columns and colour
scales as Fig. 5. The healthy lining (gray in the annotation) is a separate piece of tissue. Over
most of the polyp the direction score is near flat (polyp against lining AUROC 0.37); the spots
that do move form a thin band in the upper part of the polyp, mixed between the two routes, where
the gene map also leans conventional. The ringed lining spots sit at the far tip of the lining
piece, not next to the polyp. The purity map lights up the healthy lining as well, so this section
is weak for Map too.

![Figure S15](../../figures/fig49_direction_spatial.png)

**Figure S15. The predicted direction on tissue, two sections.** Rows: a conventional and a
serrated section in which normal lining touches the polyp. Left: the pathologist's annotation.
Middle: how far each spot has moved along its predicted direction (neighbours averaged). Right:
the score of normal-lining spots by distance from the polyp, with the right route's directions
(colour) and the wrong route's (gray). Neither profile is a clean gradient.

![Figure S16](../../figures/fig32_matching_null.png)

**Figure S16. Which healthy state the new cells resemble.** (a, c) Number of people whose new cells
best match healthy stem cells (ASC) or absorptive cells (SSC), under 1,000 shuffles of the healthy
labels (gray) and for random groups of the same person's polyp cells (outline); the coloured line
is the observed count, 11 of 14 and 9 of 10. (b, d) Per person, enrichment of the new cells on the
healthy state (1 = as expected from its share), with bootstrap 95 % range. The resemblance of ASC
to stem cells is strong (1.7 to 9.4); that of SSC to absorptive cells is weak (1.1 to 1.4).

![Figure S17](../../figures/fig36_cancer_routes.png)

**Figure S17. Carcinomas on the polyp gene map.** Carcinomas scored by the conventional-only and
serrated-only gene sets: single-cell carcinomas on the two gene sets, typed single-cell specimens
by route score, and Visium patients by route score, MSS against MSI.

![Figure S18](../../figures/fig35_drivers.png)

**Figure S18. Driver mutations in polyps and carcinomas.** (A) Driver calls per polyp; the number is the variant
allele fraction; dark = truncating, gray = hotspot. (B) The same calls in carcinomas: BRAF V600E
only in MSI, KRAS hotspots only in MSS, APC truncations mostly in MSS. (C) Each person with exome
calls on the expression route scores (polyp minus own healthy lining); faint dots are paired people
without exome data. (D) Strongest driver allele fraction against the share of new route cells in
the single-cell polyp (4 people).

![Figure S19](../../figures/fig39_drivers_expanded.png)

**Figure S19. Driver genotype and route score in carcinomas.** One dot per patient (11 MSS, 9 MSI);
blue = APC truncated, orange = BRAF V600E or RNF43 truncated, gray = neither. (A) Route score
(conventional minus serrated gene set). The two MSI carcinomas with APC truncations have the
highest route scores among MSI. (B) The two gene sets separately. (C) Hallmark Wnt score.

![Figure S20](../../figures/fig40_progression.png)

**Figure S20. Polyp genes on the way to carcinoma.** (A, B) Each gene of the polyp gene map by its
change from normal to polyp (x) and from polyp to carcinoma (y), for MSS carcinomas against
conventional polyps (5 and 20 people) and MSI carcinomas against serrated polyps (2 and 14;
descriptive). Orange = continues, green = reverses, gray = holds. (C) Share of set genes that
continue or reverse, against random gene sets (black line, 95 % range). (D) Hallmark sets among
genes that rise only in MSS carcinoma.
