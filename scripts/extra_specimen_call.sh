#!/usr/bin/env bash
# Extra H1, stage 1: per-cell gene-panel counts + one-specimen own-reference PCA kNN.
# Submit from the project root: sbatch scripts/extra_specimen_call.sh [--test]
# Stage 2 (login node, ~1 min): python scripts/extra_specimen_call.py analyse DERIVED DERIVED/extra_h1 [--test]
#SBATCH --job-name=hta11-h1-cells
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_h1_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_h1_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
/nfs-stor/yuqi.lei/venvs/hta11/bin/python extra_specimen_call.py cells \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/extra_h1 "$@"
