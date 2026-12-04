#!/usr/bin/env bash
# Extra H3: is the serrated cytotoxic signal (F3) real? T/NK-only programmes, ambient / doublet
# check of the epithelial cytotoxic reads, curated ligand-receptor candidates, Visium polyp vs
# normal. Submit from the project root:
#   sbatch scripts/extra_immune.sh [--test]
#SBATCH --job-name=hta11-h3
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_h3_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_h3_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/extra_immune.py \
  $D/data/vanderbilt_cellxgene $D/derived/core/pooled $D/data/osf_hftq2/ST_master $D/derived/extra_h3 "$@"
