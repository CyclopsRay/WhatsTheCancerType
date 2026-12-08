#!/usr/bin/env bash
# Held-out cohort (NEWCo): dense H5AD -> sparse counts, cell table, pseudobulk. Submit from project root:
#   sbatch scripts/newco_prep.sh
#SBATCH --job-name=hta11-newco-prep
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/newco_prep_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/newco_prep_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python newco_prep.py \
  $D/data/synapse/VUMC_HTAN_NEWCo_EPI_V2.h5ad $D/derived/pseudobulk $D/derived/newco
