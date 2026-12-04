#!/usr/bin/env bash
# C4: shuffled-label nulls and cell bootstrap for the same-person cell matching.
# Submit from the project root: sbatch scripts/core_matching_null.sh [--test]
#SBATCH --job-name=hta11-core-otnull
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/core_otnull_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/core_otnull_%j.err

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/core_matching_null.py \
  /nfs-stor/yuqi.lei/HTA11/data/vanderbilt_cellxgene \
  /nfs-stor/yuqi.lei/HTA11/derived/pseudobulk \
  /nfs-stor/yuqi.lei/HTA11/derived/core/matching \
  16 "$@"
