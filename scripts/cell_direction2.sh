#!/usr/bin/env bash
# Direction field round 2: centred space, residual field, oracle ladder, frozen test on NEWCo.
# Submit from the project root: sbatch scripts/cell_direction2.sh [--test]
#SBATCH --job-name=hta11-direction2
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/cell_direction2_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/cell_direction2_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/l not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python cell_direction2.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/newco $D/derived/extra_h2/h2_polyp_meta.tsv $D/derived/direction "$@"
