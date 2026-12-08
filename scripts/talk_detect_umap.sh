#!/usr/bin/env bash
# UMAP picture of the PCA-kNN detect score for one held-out person (final talk, slide "Detect").
# Submit from the project root: sbatch scripts/talk_detect_umap.sh [OBJECT DONOR]
#SBATCH --job-name=hta11-talk-umap
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/talk_umap_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/talk_umap_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4
/nfs-stor/yuqi.lei/venvs/hta11/bin/python talk_detect_umap.py $D/data/vanderbilt_cellxgene $D/derived/pseudobulk \
  $D/derived $D/derived/talk "${1:-DIS}" "${2:-HTA11_3410}"
