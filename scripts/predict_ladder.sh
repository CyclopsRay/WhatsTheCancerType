#!/usr/bin/env bash
# Predict arm P1-P3: baseline ladder + swapped-person null + flows (plain / conditioned) per space.
# Submit from the project root: sbatch scripts/predict_ladder.sh SPACE[,SPACE] [--test]
#   SPACE: pca | scvi | scvi_saved   (scvi refits a person-corrected scVI per fold; ~1-2 h)
#SBATCH --job-name=hta11-predict
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/predict_ladder_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/predict_ladder_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/nfs-stor not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python predict_ladder.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/person_free $D/derived/predict "$@"
