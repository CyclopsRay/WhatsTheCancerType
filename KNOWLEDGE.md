# Project knowledge

## Second follow-up round facts (2026-12-04, H1–H3)

- **The own-reference detection AUROC (0.95 / 0.90) is not a specimen-level result.** The saved
  own references contain half of every healthy specimen of the person, so no saved own-reference
  score has a healthy specimen outside its reference. The fair version (one healthy specimen as
  reference, a second healthy specimen as the negative; `derived/extra_h1/h1_own1_cells.tsv.gz`)
  gives specimen AUROC 0.77, against 0.87–0.88 for a pooled reference of other people's healthy
  cells. Do not say "the own reference is what makes detection work" at the specimen level.
- A second healthy specimen of the same person, scored against one healthy specimen, has a median
  8 % of cells beyond the 95th percentile (0.37 SD; up to 34 % / 1.1 SD in HTA11_7663). A pooled
  other-people reference absorbs this better (median 3.6 %).
- **Detection and route calls both need new cells.** Polyps with < 5 % ASC / SSC (8 / 35:
  HTA11_7469, 7862, 83, 5216, 5212, 10167, 5363, 7663) are mostly missed (1 / 8) and routed at
  chance (3 / 8); at ≥ 5 % it is 25 / 27 and 26 / 27.
- **Polyp size exists:** portal biospecimen `BiospecimenDimension1` (cm), filled for 35 / 36 paired
  polyps (missing HTA11_411), empty on normals. HTA11_8920's HP is recorded as 8.8 cm
  (implausible). Tables: `derived/extra_h2/h2_polyp_meta.tsv`, `portal_hta11_biospecimen.tsv`.
- **No dysplasia grade anywhere** (portal, Table 4, h5ad). Age is in h5ad `development_stage` and
  Supplementary Table 4 (they agree); Table 4 also has `SEGMENT`, `SIDE`, `familyhistory`, `RACE`.
  The portal morphology code is missing for 8 / 9 paired HPs and wrong for HTA11_6310; use h5ad
  `Polyp_Type`.
- **Immune transcripts in the epithelial objects travel with T-cell reads** (ρ 0.80 over 66
  specimens). Read any immune gene "up in polyp epithelium" (e.g. serrated-only GZMA, GNLY) as
  T-cell RNA load unless it survives a T-read residual. Non-epithelial object: CCR6 and GZMK
  absent, CD27 has 0 UMIs, no NK / CD8 labels. T/NK pseudobulk at ≥ 10 cells pairs 8 conventional
  / 6 serrated people.
- **Reusable caches:** `derived/extra_h1/h1_panel_{DIS,VAL}.npz` (per-cell counts, 632 route-set and
  marker genes) and `derived/extra_h3/h3_epi_cells.npz` (72 immune / ligand genes, 122,811
  epithelial cells).
- Loading the portal `processed_syn_data.json` (388 MB) needs a compute node (`srun --mem=16G`).
  The session scratchpad under `/scratch` is node-local: `srun` jobs cannot see it.

## Follow-up round facts (2026-12-04, G1–G3)

- **Synapse Level-3 exome VCFs need a login.** Anonymous download returns 403 for all 253;
  209 (124 people) open to any logged-in user, 44 stay read-only. No CRDC mirror. They are not
  all polyps: prefixes WD 102, MPP 78, MAP 29, S 20, SG 16; 92 files (54 people) are primary
  carcinoma (corrects the "all `MAP.*_polyp`" note in record 005). The 209 newer files are
  tumour-only, germline-filtered re-uploads (2026-11-20), so restrict to hotspot / truncating
  drivers if they are ever used. Inventory: `derived/extra_g1/g1_synapse_vcf_inventory.tsv`.
  The 209 registered-user files cover 35 people with a single-cell route (21 conventional, 13
  serrated, 1 both); 0.19 GB in total. All are under a governance hold (next entry).
- **Checked 2026-12-08 (logged in): all 253 exome VCFs are under an HTAN governance hold.** Each
  file's wiki carries `htan-governance-hold` ("temporarily unavailable to download due to a data
  governance review", added 2026-06-13). The API still returns a download URL for the 209 with
  registered-user DOWNLOAD. This is the owner's "governance issue" of 2026-09-18. Probe table:
  `derived/extra_g1/g1_synapse_auth_probe_2026-12-08.tsv`. **Owner decision 2026-12-08: download the
  209 anyway** (record 12_11, with the obligations: /nfs-stor only, never in git or a shared page,
  delete if HTAN asks, still write to the HTAN Help Desk). The other 44 answer 403: do not try.
  Owner 2026-12-09: person-level driver calls in the reports may be public in git until the repo goes
  private at project end; the VCF files themselves never go into git.
- **The exome VCF batches mix genome builds**: MAP / SG / WD files are hg19 (contigs `1`, chr1
  249,250,621), MPP / S files are hg38 (`chr1`, 248,956,422). All are Mutect2 tumour vs matched blood,
  FilterMutectCalls, PASS only, normal column removed, no annotation. Read the build from each file;
  `scripts/vcf_drivers.py` does, and checks every REF allele against GRCh38.
- **G1a (2026-12-08, 208 VCFs, 124 people):** conventional single-cell people 21 / 21 carry a Wnt break
  (APC truncating or CTNNB1 exon-3), serrated 8 / 13 BRAF V600E, nobody crosses over; histology agrees
  (Wnt break 53 / 62 adenomas, BRAF V600E 17 / 22 serrated lesions). Route score disagrees with genotype
  only in polyps with < 1 % new cells. Details: report/12_11_report.md.
- Synapse file bytes are served from `s3.amazonaws.com`; the Claude Code sandbox on this host cannot
  reach it (TLS reset), and running outside the sandbox was refused, so Synapse downloads have to be
  run from the owner's own shell. The API itself (`repo-prod.prod.sagebase.org`) is reachable.
- **The three Synapse-only Level-4 scRNA objects carry no hold and were downloaded 2026-12-08**
  (md5 checked) to `/nfs-stor/$USER/HTA11/data/synapse/` with `scripts/synapse_get.py` (token read
  from `~/.synapseConfig`, mode 600; never on argv). Account is not Certified; not needed.
  - `VUMC_HTAN_NEWCo_EPI_V2.h5ad` (syn51069188 v2, 271 MB): **a third cohort**, 71,612 epithelial
    cells, 44 donors, 79 specimens, **no donor or specimen overlap with DIS/VAL**. Old anndata
    layout (`obs/__categories`; columns `STUDYID.htan` = donor, `SPECID.htan`, `Sample_Classification`,
    `Tumor_Type`, `Cell Type`, `Cells`); `X` is a **dense float32 matrix of integer counts**
    (71,612 × 35,465, ~10 GB in memory: read in row blocks, Slurm only); no `raw`. Same nine cell-state
    labels plus a numeric cluster "20" (561 cells). New paired donors: **7 NL+AD (all TA), 7 NL+SER
    (4 HP, 3 SSL, 1 TS), 2 of them both**; plus 17 AD-only and 14 SER-only donors (unpaired).
  - NEWCo cells are shallow (median 2.5–3.6k UMI, 1.1–1.5k genes; DIS/VAL 5.3–9.6k UMI) and use an
    older gene annotation (RP11-…, TCEB1): 21,327 / 35,465 names map to DIS/VAL ids; 632 / 724 frozen
    set genes present. Prepared files: `derived/newco/` (`scripts/newco_prep.sh`).
  - **Held-out test 2026-12-08 (`scripts/newco_validate.*`, `derived/newco/validate/verdict.tsv`):**
    gene map, biopsy route call and frozen-reference biopsy call replicate; cell-level claims
    (SSC further than ASC from healthy; ASC → own STM) do not. Several NEWCo healthy specimens
    hold almost no STM cells.
  - `VUMC_HTAN_All_NonEPI_V2.h5ad` (syn51069186, 93 MB): 15,892 immune/stromal cells; `batch`
    `dis_val` 10,700 (≈ our existing non-epithelial object) + `cohort3` 5,192 new.
  - `VUMC_ABNORMALS_EPI_V2.h5ad` (syn27056096, 133 MB): 23,635 cells, integer counts; its 48 polyp
    specimens are all DIS/VAL specimens (never pool), plus 5 MSS and 2 MSI-H carcinomas.
- **The OSF abnormal-epithelium object's polyp cells are the same barcodes as DIS/VAL** (counts
  within 2 UMI). Never pool it with DIS/VAL. Its gene list drops mito, ribosomal and most lncRNA
  genes (about 44 % of UMIs); its typed carcinoma cells are mostly labelled CSC; typed
  carcinomas there: 5 MSS, 2 MSI specimens.
- **Six conventional polyp people are outside the pooled paired fit** (HTA11_1391, 10623, 10711,
  11156, 11167, 7128): use them to check any "reverses in carcinoma" call, which otherwise shares
  polyp noise with step 1.
- **Regulator libraries are on disk** in `/nfs-stor/$USER/HTA11/data/genesets/` (TRRUST, ChEA,
  ENCODE/ChEA consensus, KEGG, Reactome, GO BP, CollecTRI, DoRothEA; `SOURCES.tsv` has URL and
  md5). decoupler is not installed; signed TF activity is done in numpy in
  `scripts/extra_regulators.py`. Single-TF results depend on the library; AP-1 dimers share
  targets and count as one signal.
- **Serrated set-based enrichment terms do not survive leave-one-person-out** (3 / 43); use the
  full-ranking results (GSEA, TF activity) for serrated claims.
- **Shell/env gotchas:** the hta11 venv cannot verify HTTPS certificates (it looks under the old
  `/l/users` path): set `SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt`. The shell has
  `noclobber` set: overwrite logs with `>|`. `pkill -f PATTERN` kills the calling shell when the
  pattern is in its own command line. Some `ST_master` captures lack the `LCM_ROI` column.

## Durable facts

- **2026-12-04: `ST_master` now holds 45 captures, not only the 7 HTA11 polyp captures.** F2
  downloaded the carcinoma captures (4.9 GB) and one non-HTA11 polyp (`6723_4_WD86055`). The older
  scripts glob `*_master.h5ad` (`visium_scoring.py`, `visium_mapping.py`, `visium_marker_calls.py`,
  `map_analysis.py`): before rerunning any of them, restrict the glob to the polyp captures
  (`7319_*`, `8270_*` with `HTA11`), or they will pull in carcinoma sections. Two carcinoma
  captures are smooth muscle only.
- **2026-12-04: detection works because of the person's own healthy reference, not the deep model.**
  PCA distance with an own-person reference gives 0.84 / 0.87 (scArches adds 0.06–0.09). Two healthy
  specimens of one person separate at AUROC 0.55–0.67, so any "polyp vs own healthy" AUROC is partly a
  specimen effect; only new cells vs other polyp cells is free of it. The same healthy-reference
  idea does not work on Visium spots (E2), even with the section's own normal spots as reference.
- **2026-12-04: use the pooled DIS+VAL gene sets (358 shared / 211 conventional-only / 155
  serrated-only), not the DIS-only route sets (53 / 68).** Only 14 / 12 of the DIS-only route-specific
  genes survive every leave-one-person-out refit. Two-polyp people (HTA11_8622, HTA11_6818) are the
  most influential in the pooled fit.
- **2026-12-04: OSF WES calls are tumour vs matched normal (Mutect2), 97 samples = 85 carcinoma +
  12 polyp; the polyps come from 7 people, 6 of them HTA11 and in our scRNA; all 7 Visium polyps
  are covered.** HTA11_6801 has no WES. HTA11_6134's median depth is 27.
- **Corrected 2026-12-04: `scRNA/abnormal_epithelium.h5ad` X is integer counts on a filtered list of
  16,464 genes** (the note below saying X is not raw counts is wrong). The MSS / MSI-H people in the
  non-epithelial object belong to the spatial cancer cohort and cannot type the 7 untyped carcinomas
  in DIS / VAL.
- **2026-12-04: route is not confounded with site once HP and SSL are pooled** (proximal 11
  conventional / 6 serrated, distal 7 / 8): HP sits distal, SSL proximal. Site separates HP from
  SSL (odds ratio 14, p 0.09), not conventional from serrated.
- `rm` is aliased to interactive on this host and hangs a non-interactive shell; use `\rm`.

- **2026-10-23: in only two Visium captures does normal mucosa touch the polyp.** Distance from
  each `normal_mucosa` spot to the nearest `adenoma` spot, in spot spacings (44.8 px): 8270_2
  (10711) min 1 / median 11.5 and 8270_5 (06134) min 1 / median 4.7 are contiguous; 8270_1 (07862)
  min 10.7 and 8270_3 (07663) min 11.3 are separate tissue pieces; the 7319 captures have no
  normal spots. Any "does the lining next to a polyp carry its change" claim rests on 2 sections.
- **GPU jobs:** `cscc-gpu-p` + `cscc-gpu-qos`, `--gres=gpu:1`; at most 2 running and 4 submitted
  per user. scvi-tools 1.3.3 (incl. CondSCVI/DestVI) and torch 2.1.2/CUDA 11.8 are in the hta11 venv;
  no POT, Tangram or cell2location. `sacct` was down on 2026-10-23 (slurmdbd refused); use `squeue`.

- **Corrected 2026-10-22: all 6 Visium polyp donors (7 captures) are in our scRNA.** Visium IDs are
  zero-padded (`HTA11_07862`), scRNA IDs are not (`HTA11_7862`); the earlier "only HTA11_10711
  overlaps" was a string-matching error. Same person in scRNA: 08622 (VAL, SSL + normal; captures
  7319_2/3), 01938 (DIS, TVA + 202 normal cells; 7319_4), 07862 (VAL, TA + normal; 8270_1), 10711
  (VAL, TA only, no normal; 8270_2), 07663 (VAL, SSL + normal; 8270_3), 06134 (DIS, HP + normal;
  8270_5). Strip leading zeros before joining.

- **2026-10-22: Visium is fresh frozen, 3' poly-A (`chemistry_description` = "Spatial 3' v1"),
  not FFPE.** Median ~1,300 UMIs / ~640 genes per spot. scRNA is TruDrop (inDrop-style 3' tags),
  median ~2,000–2,400 genes per cell. We hold count matrices only — no reads — so SNV calling in
  cells or spots is impossible without dbGaP Level 1/2. The OSF WES MAF covers all 7 Visium polyps
  (`MAP.<donor>_polyp`, 100–3,584 variants each) as bulk calls; `obs["Variants"]` in ST_master is
  that per-section count, constant across spots. The authors' per-spot `cnv_score` and their
  scRNA-derived NMF program scores do not separate lesion from normal spots well (cnv_score AUC
  0.44–0.54; SSC program 0.48–0.85). Data and code map: [START.md](START.md).

- **2026-10-22: what Chen et al. 2021 (Cell, PMC8941949) already claims — do not present as ours.**
  Checked against the full text. (1) Adenomas arise from WNT-driven stem-cell expansion
  ("bottom-up"); serrated polyps from differentiated cells via gastric/pyloric-type metaplasia
  ("top-down"). Evidence they used: p-Creode trajectories (stem branch shared with ASC), MxIF
  (OLFM4/SOX9 high in ADs; MUC5AC+ cells at the crypt top over normal-looking crypt bases in
  serrated lesions), DENDRO genetic phylogeny from scRNA variants (ASC genetically closer to
  crypt-base stem cells than SSC), CDX2 loss and a fetal program in SSC. (2) WES on FFPE (APC in
  85 % of TAs). (3) Cytotoxic immune microenvironment in serrated polyps, independent of
  hypermutation, tied to differentiation status; mouse Lrig1- vs Mist1-driven Apc and Braf models.
  (4) MSI-H CRCs hold non-metaplastic stem-like regions depleted of cytotoxic cells. (5) Signatures
  validated by bulk RNA-seq (58 ADs, 8 SSLs). They collected matching normal biopsies but did not
  build the analysis on within-person pairing. Our ASC→stem / SSC→mature results are therefore
  **within-person confirmations**, not discoveries. Heiser et al. 2023 (Cell,
  10.1016/j.cell.2023.11.006) already did spatial "phylogeographic" progression trajectories
  (CIN+ / hypermutated) on 31 specimens; Becker et al. 2022 (Nat Genet) already did a scATAC +
  snRNA stem-like continuum from normal to polyp to CRC (Stanford, FAP and non-FAP).
- **ATAC is not in HTA11.** The only chromatin data in reach is Stanford GSE201348 (Becker 2022),
  different people from HTA11. HTA11 MxIF exists only as Level-2 images (240 files / 46 specimens /
  45 people, 32 shared with scRNA; CRDC-GC/SB-CGC free account); the OSF quantification tables
  are 0 bytes.

- **2026-10-20: only one donor in the held data carries both routes, HTA11_6801 (VAL,
  sigmoid):** a TA and an SSL, each with its own adjacent normal. Its TA scores as high on
  the DIS serrated-up signature as its SSL. Subtracting a donor's normal removes a strong
  donor fingerprint (polyp closest to own normal in 21/36) but does **not** improve coarse
  route classification (X2); see `report/10_23_report.md`, 10-20 section.

- **2026-10-19: OSF `MxIF/quantification/` is empty.** All 16 `*_threshold_quantification.csv`
  files are 0 bytes (md5 `d41d8cd98f00b204e9800998ecf8427e`). The "pre-segmented MxIF
  shortcut" noted below does not exist; MxIF would need segmentation from Level-2
  images. Spatial uses the OSF `ST_master` Visium H5ADs instead: raw int counts,
  `pathology_annotation` per spot (adenoma / adenoma_border / normal_mucosa /
  smooth_muscle / lymphoid_follicle), CNV clone, and the published NMF scores. Only
  4 polyp captures have normal-mucosa spots (8270_1, 8270_2 TA; 8270_3, 8270_5 SSL/HP),
  and only HTA11_10711 overlaps our scRNA donors. **Wrong — all six overlap; see the 2026-10-22 correction above.**
  [Inventory](record/006_feasibility/osf_hftq2_inventory.tsv).
- **The CELLxGENE epithelial H5ADs carry raw integer counts in `raw/X`**; `X` is a
  dense, gzip-chunked normalized float matrix (~9 GB in memory) — read `raw/X` with
  h5py, never `sc.read_h5ad` the whole object on the login node. `Cell_Type` has nine
  states incl. lesion states ASC (adenoma-specific) and SSC (serrated-specific).
- **Per-object paired donors:** DIS conventional 11, serrated 9; VAL 8 and 6. The
  19 / 15 held-data figures are these summed. Any per-cohort fit runs on 6–11 donors;
  with 6 donors the minimum two-sided signed-rank p is 0.031.
- **HP polyps carry SSC like SSL** (median 17–22 % vs 16–23 % of epithelium), so
  pooling HP with SSL as "serrated" is compositionally supported.
- No R on this host. DESeq2 runs through PyDESeq2 0.5.2 in
  `/nfs-stor/yuqi.lei/venvs/hta11` (venv over the promotervi env, adds pydeseq2, gseapy).
  No node.js either. Hallmark GMT cached at `/nfs-stor/yuqi.lei/HTA11/data/genesets/`.
- **Storage moved from `/l/users/yuqi.lei` to `/nfs-stor/yuqi.lei` on 2026-10-25** (HPC
  Phase 2; `/l` cleared after 10-26). The envs were copied, not rebuilt. Their text prefixes were
  rewritten, but about 200 conda `.so`/tools still carry `/l/users` defaults compiled in (openssl,
  terminfo, tcl, Qt). If an env fails on a missing `/l/users/...` path, rebuild it rather than
  patching the binary: the new prefix is one character longer. A first relink pass missed 16
  symlinks, the `venvs/hta11/bin/python` interpreter among them, so jobs still ran Python from /l.
  They were fixed 10-26. To check: `find /nfs-stor/$USER -type l -lname '/l/*'` should print nothing.
- OSF `scRNA/abnormal_epithelium.h5ad` (42 MB) has MSS/MSI labels on malignant
  epithelium (`Tumor_Type` MSS 2,434 / MSI 272 cells) but `X` is not raw counts.

- **Corrected 2026-09-18.** The earlier claim that Vanderbilt provides no usable
  DNA-sequencing result files including Level 3 is wrong. The HTAN release
  manifest lists 253 open Bulk DNA **Level 3 VCFs** on Synapse over 153
  participants, 85 of them shared with the scRNA Level-4 participants, plus
  maftools-ready somatic calls on OSF. Whether those calls are usable somatic
  calls is a separate, open question — the filenames are GATK germline-style.
  Treat DNA as *available but unvalidated*, and as an optional axis, never a
  dependency. [Access audit](record/005_open_access_audit/README.md). The Stanford
  part of the original claim is untouched. Portal counts are files, not specimen
  or donor counts. Three public Vanderbilt CELLxGENE RNA objects have been
  downloaded; the exact analysis cohort is still an unresolved check.
- The normal-to-polyp-to-cancer project remains feasible as a cross-sectional,
  stage-associated cell-state and spatial-architecture study using RNA, MxIF and
  10x Visium where their pathology metadata and access support the contrasts. It
  cannot claim somatic mutations, founder clonality, phylogeny, or observed
  longitudinal progression without DNA/lineage data.
- **Superseded 2026-09-18** by a machine audit of the HTAN release manifest; the
  manually browsed counts of 2026-09-17 (scRNA L3 224, Visium L3 160, MxIF 126,
  H&E 18) were from an older release. Current open-access HTA11 inventory, in
  files / biospecimens / participants: scRNA L3 364/245/130, scRNA L4 6/210/106,
  Visium L3 170/32/31, Visium L4 43/32/31, Visium auxiliary TIF 47, MxIF L2
  240/46/45, H&E L2 50/50/50, CODEX L2 20/20/20, GeoMx DSP L2 20/20/20, Bulk DNA
  L3 VCF 253/174/153. The portal header now reports 192 cases and 429
  biospecimens. Only Level 1/2 raw sequencing sits behind dbGaP.
  [Audit and derived tables](record/005_open_access_audit/README.md).
- The public CELLxGENE Vanderbilt collection has three no-login H5AD assets,
  verified HTTP 200 on 2026-09-17: DIS epithelial (65,088 cells, 1.52 GB, 30
  donors), VAL epithelial (57,723 cells, 1.15 GB, 26 donors), and combined
  non-epithelial (10,696 cells, 144 MB). The published collection description
  specifies 128 independent scRNA-seq datasets on 62 tumours and includes two
  MSI-H plus five MSS fresh CRC specimens in the abnormal-cell data.
- Project duration: ten weeks. User's chosen direction: normal-to-adenoma-to-cancer
  cell-state changes. Course roadmap is due the evening of 2026-09-17; two members
  each write their own version manually. AI brainstorming is allowed, but generated
  submission prose is not. Team: Yuqi Lei and Muhammed Bah. Course-required
  modalities remain unspecified; the user's proposed question includes spatial patterns.
- Current primary candidate: Vanderbilt/Chen RNA; Stanford GSE201348 and GSE132465
  remain external-support options. All 216 Stanford processed RNA components
  (72 libraries) and 178 processed ATAC components (89 libraries) passed anonymous
  two-byte GET checks on 2026-09-17. Representative file contents also passed
  format checks. Full matrix integrity and exact analysis cohort remain unaudited.
  See `record/003_stanford_access/`. Bulk WGS access and complete original 10x
  barcode/technical reads remain unverified. Healthy normal and
  unaffected FAP tissue must be distinguished; repeated polyps share donors.
- The exhaustive Stanford GEO/ENA audit checked 644 URLs. All 72 exported RNA
  FASTQs passed access/content-metadata checks; only 175/178 ATAC FASTQs passed:
  SRR18899349_2 had a size mismatch, and SRR18899351_2 / SRR18899357_2 returned HTML.
  These exceptions persisted on recheck, while initial timeouts/403s cleared.
  HTTP 206 alone is insufficient evidence of a valid sequencing download.
  See [final access audit](record/003_stanford_access/README.md); processed files
  remain fully reachable, but neither whole-file integrity nor bulk DNA access
  was established.
- User clarified on 2026-09-17 that “race types” means disease/polyp subtypes.
  Proposed main route: normal/non-neoplastic mucosa, conventional TA/TVA, and
  documented MSS colorectal adenocarcinoma; exact analytical subset remains open.
- Heiser et al. 2023 spatial cohort contains 31 specimens: 12 MSS CRC, 10 MSI-H
  CRC, four TA/TVA, four SSL/HP and one normal. A single normal is a descriptive
  spatial reference, not replicated control evidence. Actual accessible spatial
  files and matching remain unaudited. See [scope evidence](record/004_roadmap_scope/README.md).
- CELLxGENE's collection description mentions a CRC-containing “Abnormal” object,
  but its API currently exposes three other titled assets. Disease vocabularies
  alone do not verify the CRC/MSS analytical cohort.
- **Measured 2026-09-18.** DIS and VAL share exactly **one** donor and zero
  specimens (DIS 62 specimens / 30 donors, VAL 59 / 26). They are effectively
  donor-disjoint and usable as discovery and validation. The earlier note that
  "DIS/VAL donor lists overlap" was wrong.
- **HTA11 pathology lives on the biospecimen record, not the diagnosis record.**
  HTA11 diagnosis entries are almost entirely "Not Reported". Use
  `TumorTissueType` plus the ICD-O-3 `HistologicMorphologyCode`: M82110 tubular
  adenoma, M82630 tubulovillous adenoma, M82130 serrated adenoma/SSL. 161 HTA11
  biospecimens are "Not Otherwise Specified" — unresolved, not normal.
- **The decisive design fact.** In the open scRNA Level-4 release: normal 90
  specimens / 59 donors, TA 59/49, TVA 7/7, SSL 23/21, HP-atypia 17/17, CRC
  primary 7/7. Within-donor pairs: normal+conventional **28 donors**,
  normal+serrated **21 donors**, normal+CRC only **3**. Normal-to-polyp is a
  paired donor-replicated design; polyp-to-carcinoma is not. Do not plan a
  three-stage main contrast on this release.
- Spatial: Visium Level 4 has 43 captures over 31 participants but only **7 polyp
  captures** and 10 participants shared with scRNA. MxIF Level 2 has 46
  biospecimens / 45 participants including 28 polyps, and **32** participants
  shared with scRNA. For a polyp question MxIF is the better-matched assay
  despite being released as images.
- `https://osf.io/hftq2/` is fully anonymous and carries the authors' processed
  derivatives: per-capture Visium H5ADs (`ST/`, `ST_master/`), the published k=30
  NMF gene spectra (`scRNA/VUMC_NMF/`), and — critically —
  `MxIF/quantification/`, 16 per-specimen segmented threshold cell tables. That
  removes whole-slide segmentation from any MxIF arm's critical path. **Wrong — the files are empty; see 2026-10-19 entry above.**
- Three Level-4 scRNA H5ADs exist on Synapse but not in the CELLxGENE collection:
  `VUMC_ABNORMALS_EPI_V2.h5ad` (syn27056096), `VUMC_HTAN_NEWCo_EPI_V2.h5ad`
  (syn51069188), `VUMC_HTAN_All_NonEPI_V2.h5ad` (syn51069186). This resolves the
  missing-"Abnormal"-object question. Each also mirrors to ISB-CGC BigQuery.
- Access tiers for HTA11: anonymous (OSF, CELLxGENE, MxIF Minerva viewers);
  free account with no review (Synapse Level 3/4, CRDC-GC/SB-CGC open-access
  imaging); dbGaP Data Access Request (every Level 1/2 raw sequencing file).
  Nothing the project needs is in the third tier.
- HTA11 has four linked publications: Chen 2021 Cell, Heiser 2023 Cell, Islam
  2024 Nature, and Cottam 2025 Nature Communications.

- **What we actually hold versus the full release.** The three downloaded
  CELLxGENE objects are 121 specimens / 55 donors (DIS+VAL epithelial), not the
  210 / 106 of the full six-object Level-4 release. Paired within-donor counts in
  the held data: **normal+conventional 19 donors, normal+serrated 15 donors**,
  normal+CRC 5, both routes 1. The 28 / 21 figures quoted in earlier planning are
  full-release numbers and require the three Synapse-only objects. User reports
  2026-09-18 that Synapse access is blocked by a governance issue; unverified
  from this host.
- **H5AD `obs` carries the join and the labels.** `HTAN Specimen ID`, `donor_id`,
  `Sample_Classification` (NL / AD / SER / UNC, and MSS / MSI-H in the
  non-epithelial object), `Polyp_Type` or `Tumor_Type`, `disease`, `tissue`,
  `Cell_Type`, `sex`, `self_reported_ethnicity`. The Week-1 cohort gate is
  passed: the within-donor paired design is constructible.
- **Carcinoma subtype is not annotated in the epithelial objects.** All malignant
  specimens are a single `UNC` bucket: 7 donors, 5,514 cells, `disease` reading
  "colorectal neoplasm" (DIS, 2 specimens) or "colorectal cancer" (VAL, 5). MSS
  and MSI-H appear only in the non-epithelial object, at **5 and 2 donors**.
  Subtyped malignant epithelium is presumably in `VUMC_ABNORMALS_EPI_V2.h5ad`,
  which we do not hold. Any "across cancer types" question is unsupported in the
  scRNA data we can currently obtain.
- The only well-powered MSS/MSI material found is the spatial atlas on OSF:
  `WES/master_depth15_clinicalData.txt` types 97 samples MSS 48 / MSI 37, and the
  `ST_master/` Visium captures are joinable to those barcodes. Different donors
  from the scRNA cohort, and carcinoma-versus-carcinoma, not polyp-to-carcinoma.
- **Anatomical site is confounded with donor.** `tissue` resolves seven colorectal
  sites, but every donor carries exactly one site label, so the matched normal is
  site-matched to its polyp by construction and site can only be tested between
  donors.
- `Polyp_Type` vocabulary differs across objects: DIS writes `TVA`, VAL writes
  `TV`. Harmonize before pooling.

- The project directory was empty when initialized on 2026-09-17.
- The source study is Islam et al. (2024), DOI 10.1038/s41586-024-07954-4.
  Its main disease is colorectal precancer; mouse engineered lineage tracing and
  human endogenous-variant inference are distinct assay arms.
- Sample counts have different units and subsets. Do not interpret the headline
  418 polyps as 418 matched single-cell/exome specimens. See the first
  [research record](record/001_temporal_recording/README.md) for the audit and open discrepancies.
- Supplementary Table 4 contains multiple tables in the mouse sheet; counting
  every populated row as a tumour overcounts specimens. Use `scripts/audit_table4.py`.
- `rg` is unavailable on this host; use `find` and `grep` as fallbacks.
- GitHub repository: `CyclopsRay/WhatsTheCancerType`, local default branch `main`.
  Existing host SSH authentication can access it; HTTPS Git access had no usable
  credentials during setup. Use the SSH `origin` for host-side fetch/push.
- The initial read-only `.git` seen inside the sandbox was a placeholder: an
  approved host-side check found no actual directory. Approved `git init` created
  normal metadata without replacing an existing repository.

- **QC provenance (2026-10-22).** The CELLxGENE Vanderbilt objects are post-QC: the authors
  kept high-quality barcodes with dropkick (collection description, Chen et al. 2021). We add
  no cell filter. Cell counts: 122,811 epithelial cells over 55 people in DIS + VAL; the 33
  normal-plus-polyp paired people hold 93,071 of them — do not quote 122,811 as the paired
  cohort.
