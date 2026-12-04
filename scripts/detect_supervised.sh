#!/usr/bin/env bash
# Detect D3: leave-one-person-out supervised ceiling (logistic regression on 50 PCs) and PCA-kNN.
# Submit from the project root: sbatch scripts/detect_supervised.sh [--test]
#SBATCH --job-name=hta11-detect-sup
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/detect_supervised_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/detect_supervised_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
/nfs-stor/yuqi.lei/venvs/hta11/bin/python detect_supervised.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/detect "$@"
