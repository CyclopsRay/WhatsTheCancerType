#!/usr/bin/env bash
# Direction field carried onto the Visium polyp sections: has a spot already moved along its predicted direction?
# Submit from the project root: sbatch scripts/direction_spatial.sh [--test]
#SBATCH --job-name=hta11-dirspatial
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/direction_spatial_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/direction_spatial_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/l not mounted on $(hostname); resubmit with --exclude"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python direction_spatial.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/data/osf_hftq2/ST_master $D/derived/direction_spatial "$@"
