# HTA11 — Weekly Report, week ending Friday 2026-12-18

Reporting interval: [2026-12-11T18:00:00+04:00, 2026-12-18T18:00:00+04:00) — Asia/Dubai.

Measured results only, with provenance; include positive and negative findings.

## 2026-12-14 — The tissue section where the direction map fails (8270_3; figure only, no new run)

`scripts/make_tissue_panel.py D ST_master figures weak` → `figures/report_panel_tissue_weak.png`. It has the same five
columns and scales as the paper's Fig. 5 (`report_panel_tissue.png`). That panel left 8270_3 out. Numbers come from
`D/direction_spatial/dirsp_{spots.tsv.gz,metrics.tsv}` (job 473936) and `D/visium_mapping/props_8270_3_HTA11_07663_same.tsv.gz`.

| 8270_3 (person 07663, serrated; 539 polyp / 253 lining spots) | value |
|---|---|
| Direction score, polyp vs lining, AUROC (smoothed; wrong route) | 0.37 (0.35) |
| Polyp spots that lean toward the serrated direction | 23 % |
| Polyp spots that lean toward the serrated route by the gene map | 67 % |
| Of the 15 lining spots furthest along, number within 3 spots of the polyp | 0 (the lining is a separate piece of tissue) |
| Polyp-only cell share (own reference), median polyp / lining | 0.27 / 0.18 |

- Over most of the polyp the direction score is near flat. The 112 polyp spots that do move strongly are 71 % on the
  serrated side, but they form a thin band in the upper part of the polyp, mixed with conventional-leaning spots. The
  gene map leans conventional in that same part. The lining spots furthest along sit at the far tip of the separate
  lining piece, not next to the polyp.
- The gene map still calls the section serrated, though one part of the polyp leans conventional. The DestVI purity map
  also lights up the healthy lining, so this section is weak for Map as well, not just for the direction score.
