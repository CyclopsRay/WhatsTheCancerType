#!/usr/bin/env bash
# Extra E1: classify polyp route from the person's healthy lining only, against site-only baselines,
# a global and a within-site label-permutation null. CPU only.
# Submit from the project root: sbatch scripts/extra_route_from_healthy.sh [--test]
#SBATCH --job-name=hta11-e1-route
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_e1_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_e1_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/derived ] || { echo "/nfs-stor not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python extra_route_from_healthy.py $D/derived/pseudobulk \
    $D/derived/core/pooled $D/derived/extra_e1 "$@"
