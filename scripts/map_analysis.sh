#!/usr/bin/env bash
# Map arm M1/M2: per-section polyp maps from saved DestVI, marker, gene-set, CNV and NMF spot values.
# Submit from the project root: sbatch scripts/map_analysis.sh [--test]
#SBATCH --job-name=hta11-map
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/map_analysis_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/map_analysis_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/map_analysis.py \
  $D/data/osf_hftq2/ST_master $D/derived/visium $D/derived/visium_mapping $D/derived/map "$@"
