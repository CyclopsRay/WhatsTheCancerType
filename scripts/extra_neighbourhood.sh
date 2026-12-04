#!/usr/bin/env bash
# Extra F3: neighbourhood around the epithelium by route (non-epithelial cells, epithelial
# pseudobulk, Visium programme scores). Submit from the project root:
#   sbatch scripts/extra_neighbourhood.sh [--test]
#SBATCH --job-name=hta11-f3
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_f3_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_f3_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/extra_neighbourhood.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/core/pooled \
  $D/data/osf_hftq2/ST_master $D/derived/extra_f3 "$@"
