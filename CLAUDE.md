# HTA11 operating guide

## Project setup

Initial work reviews the HTAN Vanderbilt colorectal precancer study by Islam
et al. (2024). Start at `record/001_temporal_recording/README.md` for the paper,
assays, source links, and reproducible inspection commands.
Scope was fixed on 2026-09-18: HTA11 only, within-donor polyp versus matched
normal mucosa, conditioned on conventional/serrated route, with driver genotype
as a droppable extension. See [ROADMAP.md](ROADMAP.md) and `PLAN.md`. Access and
cohort evidence is in `record/005_open_access_audit/README.md`; earlier Stanford
primary recommendations and the three-stage normal/adenoma/CRC framing in
`record/002_dataset_choice/` and `record/004_roadmap_scope/` are historical.
**HTA11 Bulk DNA Level 3 (253 exome VCFs) is open on Synapse** — the earlier
"DNA unavailable" note was wrong and is corrected in `KNOWLEDGE.md`. Only Level
1/2 raw sequencing needs a dbGaP request, and the project does not use it.
Internal planning files are AI-assisted notes, not prose for either student's
manually written submission. Assignment writing constraints are recorded in
`KNOWLEDGE.md`; `ROADMAP_WORKSHEET.md` is a planning aid, not a submission.

## Layout and commands

- `record/`: numbered research topics and small provenance outputs.
- `scripts/`: lightweight source retrieval and metadata inspection utilities.
- `report/`: weekly decisions and measured results, eligible for git tracking.
- `python3 scripts/fetch_paper_sources.py --download`: retrieve public supplements.
- `python3 scripts/audit_table4.py`: recount downloaded Supplementary Table 4.
- `python3 scripts/audit_stanford_access.py --help`: inventory and bounded
  per-file access checks; see `record/003_stanford_access/README.md` for inputs.
- `bash scripts/ensure_week.sh`: select/create this week's report pair before writing.
- Analysis pipeline (Slurm, `cscc-cpu-p` / `cscc-cpu-qos`): `sbatch scripts/build_pseudobulk.sh`,
  `sbatch scripts/paired_analysis.sh`, `sbatch scripts/visium_scoring.sh`; marker-gene spot calls `sbatch scripts/visium_marker_calls.sh`; figures with
  `/nfs-stor/$USER/venvs/hta11/bin/python scripts/make_figures.py /nfs-stor/$USER/HTA11/derived figures`.
  Order and outputs: [record 006](record/006_feasibility/README.md).
  Hypothesis checks: `sbatch scripts/hypothesis_checks.sh` (X1–X5), `sbatch scripts/pairing_benefit.sh`
  (X6) → `derived/hypothesis/`; step-4 matching `sbatch scripts/cell_matching.sh [--test]` →
  `derived/cell_matching/`; label-free UMAP/PCA `sbatch scripts/label_free_view.sh` → `derived/label_free/`, `figures/fig10_*`; stem/mature scores `sbatch scripts/crypt_axis_scores.sh` (same dir); label check `scripts/marker_check.py PB_DIR OUT_DIR` (seconds); anomaly v2 `sbatch scripts/polyp_recon.sh {hvg,detected,hvg_all,all} [--test]` → `derived/anomaly/recon_*`, fig22; HVG reach check `sbatch scripts/hvg_check_all.sh`; person-corrected scArches query `sbatch scripts/polyp_query.sh {healthy,all} [--test]` → `derived/query/`; talk figures (fig8, fig11–14, fig17): `scripts/make_story_figures.py DERIVED figures`; progress-report figures (report_fig1–5): `scripts/make_report_figures.py DERIVED figures` (seconds); report PDF with figures: `/nfs-stor/$USER/venvs/hta11-doc/bin/python scripts/report_to_pdf.py presentation/progress_report/draft_v1.md presentation/progress_report/progress_report.pdf` (prints page count); person explorer page: `scripts/make_person_explorer.py DERIVED presentation/person_explorer/template.html OUT.html` → https://claude.ai/artifact/Xi6uWPxrpUKZcgz9LL3YDH;
  four next-step models (GPU, each takes `--test`): `sbatch scripts/person_free.sh` (fig18), `scripts/polyp_anomaly.sh` (fig19),
  `scripts/polyp_flow.sh` (fig20), `scripts/visium_mapping.sh` (fig21) → `derived/{person_free,anomaly,flow,visium_mapping}/`;
  H&E polyp panels (slide 2): `scripts/make_he_panels.py /nfs-stor/$USER/HTA11/data/osf_hftq2/ST_master figures` (seconds); add `/nfs-stor/$USER/HTA11/derived/visium/marker_calls_spots.tsv.gz` as a third argument for fig16 (route genes on the same slices).
- Final sprint (2026-12-04; fig23–fig38; details and usage in `report/12_04_report.md`). `D` =
  `/nfs-stor/$USER/HTA11/derived`. Core: `sbatch scripts/core_de.sh {pooled | lopo POOL | lopo DIS | mito} [--test]`,
  `sbatch scripts/core_matching_null.sh [--test]`, `scripts/core_summary.py D`, `scripts/make_core_figures.py D figures`.
  Detect: `sbatch scripts/detect_supervised.sh [--test]`, then `scripts/detect_{tables,conformal,genes}.py D D/detect`,
  `scripts/make_detect_figures.py D/detect figures`. Predict: `sbatch scripts/predict_ladder.sh pca|scvi [--test]` (GPU),
  `sbatch scripts/predict_direct.sh [--test]`, `scripts/predict_summary.py D/predict`, `scripts/make_predict_figures.py D/predict figures`.
  Map: `sbatch scripts/map_analysis.sh [--test]`, `scripts/make_map_figures.py D/map figures`.
  Extras: `sbatch scripts/extra_route_from_healthy.sh` (E1), `extra_spot_anomaly.sh` (E2), `scripts/extra_drivers.py` (F1, login node),
  `sbatch scripts/extra_cancer_routes.sh {download|scrna|abnormal|visium|genes|mlh1|all}` (F2), `extra_neighbourhood.sh` (F3),
  `extra_within_state.sh {de primary | cells | de trim | summary}` (F4); each has `scripts/make_extra_*_figure.py`.
  Follow-up (fig39–41): `sbatch scripts/extra_drivers_expanded.sh [--test]` (G1; `extra_drivers_expanded.py access` re-probes Synapse anonymously),
  `sbatch scripts/extra_progression.sh [--test]` (G2), `sbatch scripts/extra_regulators.sh [--test]` then `scripts/extra_regulators.py ora|summary D` (G3);
  figures `scripts/make_extra_g{1,2,3}_figure.py` → `D/extra_g{1,2,3}/`.
  Second follow-up (fig42–44; `report/12_11_report.md`): `sbatch scripts/extra_specimen_call.sh [--test]` (H1), `sbatch scripts/extra_histology.sh {portal | deseq [--test]}` (H2),
  `sbatch scripts/extra_immune.sh [--test]` (H3); figures `scripts/make_extra_h{1,2,3}_figure.py` → `D/extra_h{1,2,3}/`.
  Held-out cohort (NEWCo, Synapse syn51069188; data in `/nfs-stor/$USER/HTA11/data/synapse/`, fetched with `scripts/synapse_get.py OUT synID...`,
  token in `~/.synapseConfig`): `sbatch scripts/newco_prep.sh`, then `sbatch scripts/newco_validate.sh {de | cells [--test] | match}`, then
  `scripts/newco_validate.py analyse D D/newco/validate` (login node) → `verdict.tsv`. Exome VCFs: HTAN governance hold; owner decided to download the 209 allowed ones (KNOWLEDGE.md), run from the owner's shell. Validation figure: `scripts/make_newco_figure.py D figures` → fig45. Exome drivers (G1a): `sbatch scripts/vcf_drivers.sh`, then `scripts/vcf_drivers.py analyse D/extra_g1a D` (login node), figure `scripts/make_g1a_figure.py D/extra_g1a figures` → fig46; Predict on NEWCo: `scripts/newco_predict.py D D/newco/predict` (login node, seconds); VCFs in `/nfs-stor/$USER/HTA11/data/synapse/exome_vcf/` (never in git).
  Direction field (per-cell direction in 50 PCs, cosine + polyp naming): `sbatch scripts/cell_direction.sh [--test]` (GPU, ~5 min) → `D/direction/`, figure `scripts/make_direction_figure.py D/direction figures` → fig47. Round 2 (centred space, residual field, oracle ladder, frozen NEWCo test): `sbatch scripts/cell_direction2.sh [--test]`, figure `scripts/make_direction2_figure.py D/direction figures` → fig48. On Visium spots: `sbatch scripts/direction_spatial.sh [--test]` → `D/direction_spatial/`, figure `scripts/make_direction_spatial_figure.py` → fig49. Exclude gpu-51 and gpu-52 (`sbatch --exclude=gpu-51,gpu-52`): jobs hang on `/nfs-stor` there (2026-12-10).
  Final report draft: `scripts/report_to_pdf.py presentation/final_paper/draft_v3.md presentation/final_paper/final_report_draft_v3.pdf` (8 pages) and the same for `supplement_v3.md` (v3 = v2 cut under 3,000 words, abstract to discussion, legends and references not counted; supplementary figures numbered by first citation; v2 and v1 kept; `![alt|0.7](path)` sets a figure's width; Fig. 5 tissue panel is `scripts/make_tissue_panel.py /nfs-stor/$USER/HTA11/derived /nfs-stor/$USER/HTA11/data/osf_hftq2/ST_master figures`, seconds; add `weak` for the failing section 8270_3 → `figures/report_panel_tissue_weak.png`, Supplementary Fig. S14).
  `ST_master` now also holds carcinoma captures: see KNOWLEDGE.md before rerunning the older Visium scripts.
  Final report page: `presentation/final_report/index.html` (+ figure copies) → https://claude.ai/artifact/CqBeLodsiLGc3CZYRr7Q7f (publish from files; republish after edits).
- Slides follow the global `slide-storytelling` skill (story order, plain words, gray term lines).
- Project analysis env: `/nfs-stor/$USER/venvs/hta11` (scanpy + PyDESeq2 + gseapy). No R, no node.
  Exported specs and rebuild steps: [env/README.md](env/README.md); re-export after installing anything.
- Arms console artifact: `console/index.html` → https://claude.ai/artifact/EAd4sS1nSVmPepYoRBhZpF.
  Update the data arrays at the top and republish after every project change.
  Midterm deck: https://claude.ai/artifact/VVPjMSC6a5dnFAbnEYHG7G (sources in `presentation/`).
  Final talk deck (7 min): https://claude.ai/artifact/AvpT9jKMz8eTbYskeg3oqu (sources in `presentation/final_talk/`).
  Talk figures with plain labels: `scripts/make_talk_figures.py /nfs-stor/$USER/HTA11/derived figures` → `figures/talk_{predict,biopsy,cancer,recap,recap_tissue,detect}.png` (seconds; `recap_tissue` is the deck data slide, `recap` the paper Fig. 1); `talk_detect` needs `sbatch scripts/talk_detect_umap.sh [OBJ DONOR]` first (→ `derived/talk/`).
- `/nfs-stor/$USER/venvs/hta11-doc/bin/python scripts/md_to_pdf.py FILE.md`: render a
  planning document to PDF. Handles headings, paragraphs and lists only, not
  tables. The venv holds `fpdf2` and `pypdf`; the analysis env is `/nfs-stor/$USER/venvs/hta11`.

Utilities use Python 3 standard library and curl; the reporting wrapper calls
`/home/yuqi.lei/.local/bin/research-week`. Download caches under `record/*/sources/`
are excluded from git. Keep large sequencing data outside the home directory.
Git is initialized on branch `main`. The GitHub repository is
`https://github.com/CyclopsRay/WhatsTheCancerType`; `origin` uses
`git@github.com:CyclopsRay/WhatsTheCancerType.git` with the host's existing SSH
authentication. Git metadata writes and network operations may require sandbox
approval. Keep `report/`, research notes, scripts, and small audit outputs tracked.

## Working conventions

- Read `ONGOING.md`, `KNOWLEDGE.md`, and `PLAN.md` before making project changes.
- Keep `ONGOING.md` limited to active or newly finished work that remains under
  analysis.
- Record durable findings in `KNOWLEDGE.md`, forward work in `PLAN.md`, and dated
  decisions with their reasoning in the current weekly record.
- Record experiments and results in the current weekly files under `report/`.

## Compute and storage

This is an HPC login node. Keep local checks small; submit substantive compute
through Slurm. Keep source and configuration in the project directory and place
large datasets, checkpoints, and caches under `/nfs-stor/$USER`.
