#!/usr/bin/env bash
# Extra G2: normal -> polyp -> carcinoma. Which polyp genes continue, hold or reverse in carcinoma,
# and which genes change only in carcinoma (PyDESeq2 on lesion-cell pseudobulks, unpaired step 2;
# Visium direction check). Submit from the project root:
#   sbatch scripts/extra_progression.sh all [--test]
#   sbatch scripts/extra_progression.sh {de,classify,visium} [--test]
# Outputs: /nfs-stor/yuqi.lei/HTA11/derived/extra_g2/ (--test: .../extra_g2/test/)
#SBATCH --job-name=hta11-g2
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_g2_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_g2_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
mode=${1:-all}; shift || true
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/extra_progression.py \
  "$mode" --data $D/data --derived $D/derived --out $D/derived/extra_g2 --cpus 4 "$@"
