#!/usr/bin/env bash
# Direction field: OT pairs -> unit directions -> MLP v(x), leave-one-person-out (50 PCs, DIS+VAL pooled).
# Submit from the project root: sbatch scripts/cell_direction.sh [--test]
#SBATCH --job-name=hta11-direction
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/cell_direction_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/cell_direction_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/l not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python cell_direction.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/direction "$@"
