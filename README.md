# WhatsTheCancerType

Code and notes for a course project that reads each colorectal polyp against healthy lining from
the same person (HTAN Vanderbilt), and research notes on the datasets it uses. To reproduce the
final paper, see [Reproduce the final paper](#reproduce-the-final-paper).

The first review covers **Temporal recording of mammalian development and
precancer**, Islam et al., Nature (2024),
[DOI: 10.1038/s41586-024-07954-4](https://www.nature.com/articles/s41586-024-07954-4).
It distinguishes mouse lineage-tracing experiments from human colorectal
precancer profiling and audits the published supplementary sample counts.

## Start here

- [Working roadmap](ROADMAP.md), [short version](ROADMAP_CONCISE.md) and [ten-week plan](PLAN.md)
- [Open-access audit: what HTA11 data is obtainable, and the cohort it supports](record/005_open_access_audit/README.md)
- [Earlier scope and spatial feasibility notes](record/004_roadmap_scope/README.md) — historical
- [Personal writing worksheet](ROADMAP_WORKSHEET.md) — planning prompts; each
  student independently writes and types their course submission
- [First paper review](record/001_temporal_recording/README.md)
- [Research record index](record/README.md)
- [Weekly results](report/09_18_report.md) and [discussion](report/09_18_record.md)
- [Project operating guide](CLAUDE.md) and [forward plan](PLAN.md)

## Reproduce the final paper

The final report is [`presentation/final_paper/draft_v8.md`](presentation/final_paper/draft_v8.md)
(PDF: `final_report_draft_v8.pdf`); its supplement is `supplement_v3.md`. Every number in the paper
is recorded, with the command that produced it, in the weekly results files
[`report/12_04_report.md`](report/12_04_report.md), [`report/12_11_report.md`](report/12_11_report.md)
and [`report/12_18_report.md`](report/12_18_report.md).

### 1. Dependencies

- Python 3.10 analysis environment: scanpy 1.11.5, anndata 0.11.4, PyDESeq2 0.5.2, scvi-tools 1.3.3,
  PyTorch 2.1.2 (CUDA 11.8), scikit-learn 1.7.2, SciPy 1.15.2, statsmodels 0.15.0, NumPy 1.26.4,
  pandas 2.3.3, GSEApy 1.3.1, matplotlib 3.10.9. Exact conda and pip exports and rebuild steps are in
  [`env/README.md`](env/README.md).
- PDF rendering: `fpdf2`, `pypdf`, `pillow` and `matplotlib` (for its bundled STIX fonts), listed in
  `env/hta11_doc_requirements.txt`.
- Compute: the analyses were run on a Slurm cluster (partition `cscc-cpu-p`, plus a GPU for the
  direction networks and DestVI). The `.sh` wrappers hard-code the author's paths
  (`/nfs-stor/yuqi.lei/...`, including the venv `/nfs-stor/yuqi.lei/venvs/hta11`) and Slurm
  settings; change them before running elsewhere. Below, `D=/nfs-stor/$USER/HTA11/derived`.

### 2. Data

| Data | Source | How to fetch |
|---|---|---|
| Discovery (DIS) and validation (VAL) epithelial scRNA-seq, plus non-epithelial cells (Chen et al. 2021) | CZ CELLxGENE collection `a48f5033-3438-4550-8574-cdff3263fdfd` | `sbatch scripts/download_vanderbilt_cellxgene.sh` |
| Visium polyp and carcinoma sections with pathologist annotations (Heiser et al. 2023) | OSF [osf.io/hftq2](https://osf.io/hftq2/) | `sbatch scripts/download_osf_subset.sh` (file list and md5s in `record/006_feasibility/osf_download_list.tsv`) |
| Held-out cohort NEWCo, `VUMC_HTAN_NEWCo_EPI_V2.h5ad` | Synapse `syn51069188` | `python3 scripts/synapse_get.py OUT syn51069188` (free Synapse account; token in `~/.synapseConfig`) |
| Exome variant files, HTAN Bulk DNA Level 3, HTA11 | Synapse (registered access, HTAN data-use terms) | download to `/nfs-stor/$USER/HTA11/data/synapse/exome_vcf/`; never commit them |
| hg19-to-hg38 liftover chain | UCSC (`hg19ToHg38.over.chain.gz`) | place under `/nfs-stor/$USER/HTA11/data/ref/` |
| Gene sets | Enrichr libraries `MSigDB_Hallmark_2020` and `KEGG_2021_Human`; CollecTRI regulons from OmniPath | stored in `/nfs-stor/$USER/HTA11/data/genesets/` with a `SOURCES.tsv` |

### 3. Run the analyses

Run in this order; each step's outputs, test mode (`--test`) and runtime are described in the
script's docstring and in the weekly report cited.

1. Pseudobulk per specimen: `sbatch scripts/build_pseudobulk.sh`.
2. Gene map (Fig. 2, S2, S16): `sbatch scripts/core_de.sh pooled`, `sbatch scripts/core_de.sh lopo POOL`,
   `sbatch scripts/core_matching_null.sh`, then `python scripts/core_summary.py $D`.
   Regulators and within-state change (S4, S5): `sbatch scripts/extra_regulators.sh`, then
   `python scripts/extra_regulators.py ora $D` and `... summary $D`; `sbatch scripts/extra_within_state.sh de primary`,
   `... cells`, `... summary`. Polyp size and subtype (S3): `sbatch scripts/extra_histology.sh portal`, then `... deseq`.
3. Detect (Fig. 3, S6–S8): `sbatch scripts/detect_supervised.sh`, then `python scripts/detect_tables.py $D $D/detect`
   (and `detect_conformal.py`, `detect_genes.py` with the same arguments); biopsy calls
   `sbatch scripts/extra_specimen_call.sh`.
4. Predict (Fig. 4, S9–S11): `sbatch --exclude=gpu-51,gpu-52 scripts/cell_direction.sh`, then
   `sbatch --exclude=gpu-51,gpu-52 scripts/cell_direction2.sh`; whole-profile predictor
   `sbatch scripts/predict_ladder.sh pca`, `sbatch scripts/predict_direct.sh`,
   `python scripts/predict_summary.py $D/predict` and `python scripts/newco_predict.py $D $D/newco/predict`.
5. Map (Fig. 5, S12–S15): `sbatch scripts/visium_mapping.sh`, `sbatch scripts/map_analysis.sh`,
   `sbatch scripts/direction_spatial.sh`.
6. Check with DNA (Fig. 6, S18, S19): `sbatch scripts/vcf_drivers.sh`, then
   `python scripts/vcf_drivers.py analyse $D/extra_g1a $D`; `python scripts/extra_drivers.py` and
   `sbatch scripts/extra_drivers_expanded.sh`.
7. New people (Fig. 7): `sbatch scripts/newco_prep.sh`, `sbatch scripts/newco_validate.sh de`,
   `... cells`, `... match`, then `python scripts/newco_validate.py analyse $D $D/newco/validate`
   (writes `verdict.tsv`).
8. Carcinoma (S17, S20): `sbatch scripts/extra_cancer_routes.sh all`, `sbatch scripts/extra_progression.sh`.

### 4. Figures

| Figure | File in `figures/` | Command |
|---|---|---|
| Graphical abstract | `graphical_abstract.png` | generated with GPT (OpenAI) from the authors' prompt; not made by code |
| 1 | `talk_recap_v5.png` | `python scripts/make_paper_fig1.py figures` (schematic, no data) |
| 2 | `fig30_core_pooled.png` | `python scripts/make_core_figures.py $D figures` |
| 3 | `fig42_specimen_call.png` | `python scripts/make_extra_h1_figure.py $D/extra_h1 figures` |
| 4 | `fig48_direction_ladder.png` | `python scripts/make_direction2_figure.py $D/direction figures` |
| 5 | `report_panel_tissue.png` | `python scripts/make_tissue_panel.py $D /nfs-stor/$USER/HTA11/data/osf_hftq2/ST_master figures` |
| 6 | `fig46_vcf_drivers.png` | `python scripts/make_g1a_figure.py $D/extra_g1a figures` |
| 7 | `fig45_newco_validation.png` | `python scripts/make_newco_figure.py $D figures` |
| S1 | `report_fig2.png` | `make_report_figures.py` |
| S2, S16 | `fig31_core_stability.png`, `fig32_matching_null.png` | `make_core_figures.py` |
| S3 | `fig43_histology.png` | `make_extra_h2_figure.py` |
| S4 | `fig41_regulators.png` | `make_extra_g3_figure.py` |
| S5 | `fig38_within_state.png` | `make_extra_f4_figure.py` |
| S6–S8 | `fig23_detect_benchmark.png`, `fig24_detect_fdr.png`, `fig25_detect_genes.png` | `make_detect_figures.py` |
| S9 | `fig47_direction.png` | `make_direction_figure.py` |
| S10, S11 | `fig26_predict_ladder.png`, `fig27_predict_direct.png` | `make_predict_figures.py` |
| S12 | `presentation/final_paper/figS8_map_borders_padded.png` | purity maps of all seven sections (Map figures) |
| S13 | `fig29_map_signals.png` | `make_map_figures.py` |
| S14 | `report_panel_tissue_weak.png` | `make_tissue_panel.py ... figures weak` |
| S15 | `fig49_direction_spatial.png` | `make_direction_spatial_figure.py` |
| S17 | `fig36_cancer_routes.png` | `make_extra_f2_figure.py` |
| S18 | `fig35_drivers.png` | `make_extra_f1_figure.py` |
| S19 | `fig39_drivers_expanded.png` | `make_extra_g1_figure.py` |
| S20 | `fig40_progression.png` | `make_extra_g2_figure.py` |

Each `make_*` script prints its usage when run without arguments.

### 5. Render the report

```bash
python scripts/report_to_pdf.py presentation/final_paper/draft_v8.md presentation/final_paper/final_report_draft_v8.pdf
python scripts/report_to_pdf.py presentation/final_paper/supplement_v3.md presentation/final_paper/final_report_supplement_v3.pdf
```

## Reproduce the supplementary-table audit

Requirements: Python 3 and curl. No third-party Python packages are required.

```bash
git clone https://github.com/CyclopsRay/WhatsTheCancerType.git
cd WhatsTheCancerType
python3 scripts/fetch_paper_sources.py --download
python3 scripts/audit_table4.py
```

The download script retrieves two small public supplements and prints their
SHA-256 hashes. The audit recounts supplied metadata; it does not reprocess raw
sequencing reads. Downloaded supplements, Python caches, and logs are excluded
from version control. The saved audit includes the original host path for
provenance; scripts locate the project relative to their own files.

Weekly records use the ending Friday and roll over at 18:00 Asia/Dubai.
`scripts/ensure_week.sh` depends on the research-week helper installed on the
author's HPC host; it is not needed to download or audit the supplements.

Besides the analysis code for the final paper, the repository keeps the project's research
notes and early inspection utilities. See the paper review for source links and unresolved
specimen-count differences.
