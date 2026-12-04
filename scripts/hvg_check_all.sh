#!/usr/bin/env bash
# Label-free HVG on all cells vs healthy-only: do polyp DE genes make the cut? Submit from the project root.
#SBATCH --job-name=hta11-hvgcheck
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/hvg_check_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/hvg_check_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
mkdir -p $D/derived/anomaly
for OBJ in DIS VAL; do
  /nfs-stor/yuqi.lei/venvs/hta11/bin/python hvg_check_all.py $D/data/vanderbilt_cellxgene $D/derived/pseudobulk \
    $D/derived/paired $D/derived/anomaly/hvg_check_all_$OBJ.tsv --obj $OBJ "$@"
done
