#!/usr/bin/env bash
# P3: which side information closes the route-field -> oracle gap?
# Submit from the project root: sbatch scripts/icme_p3_condition.sh [--test] [--perm]
#SBATCH --job-name=hta11-p3cond
#SBATCH --partition=cscc-gpu-p
#SBATCH --qos=cscc-gpu-qos
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/icme_p3_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/icme_p3_%j.err

set -euo pipefail
[ -d /nfs-stor/yuqi.lei/HTA11/data ] || { echo "/nfs-stor not mounted on $(hostname)"; exit 1; }
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python icme_p3_condition.py \
  $D/data/vanderbilt_cellxgene $D/derived/pseudobulk $D/derived/newco \
  $D/derived/extra_h2/h2_polyp_meta.tsv $D/derived/extra_g1a/g1a_route.tsv \
  $D/derived/icme/p3 "$@"
