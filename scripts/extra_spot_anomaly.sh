#!/usr/bin/env bash
# Extra E2: label-free healthy-reference anomaly score on Visium spots (R1 other sections' normal
# spots, R2 healthy scRNA pseudo-spots, R3 within-section control). CPU only.
# Submit from the project root: sbatch scripts/extra_spot_anomaly.sh [--test]
#SBATCH --job-name=hta11-e2
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_spot_anomaly_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_spot_anomaly_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/nfs-stor not mounted on $(hostname)"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
/nfs-stor/yuqi.lei/venvs/hta11/bin/python extra_spot_anomaly.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/data/osf_hftq2/ST_master $D/derived/map \
  $D/derived/extra_e2 "$@"
