#!/usr/bin/env bash
# Person-corrected scVI + scArches query for a held-out person. Arg: healthy | all.
# Submit from the project root: sbatch scripts/polyp_query.sh {healthy,all} [--test]
#SBATCH --job-name=hta11-query
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/polyp_query_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/polyp_query_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python polyp_query.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/query "$@"
