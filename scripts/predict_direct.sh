#!/usr/bin/env bash
# Predict arm P4: leave-one-out ridge from healthy pseudobulk / composition to the polyp, with a
# pairing-permutation null, pseudobulk ladder with swapped people, DIS -> VAL. CPU only.
# Submit from the project root: sbatch scripts/predict_direct.sh [--test]
#SBATCH --job-name=hta11-predict-direct
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/predict_direct_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/predict_direct_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/derived ] || { echo "/nfs-stor not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python predict_direct.py $D/derived/pseudobulk $D/derived/predict "$@"
