#!/usr/bin/env bash
# Extra G1: Wnt / MAPK programme scores on the carcinoma Visium captures (the one step that reads
# the ST_master H5ADs). The other modes (access, analyze) run on the login node:
#   /nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/extra_drivers_expanded.py access
#   /nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/extra_drivers_expanded.py analyze
# Submit from the project root:
#   sbatch scripts/extra_drivers_expanded.sh [--test]
# Outputs: /nfs-stor/yuqi.lei/HTA11/derived/extra_g1/g1_visium_programmes_{capture,roi}.tsv
#SBATCH --job-name=hta11-g1
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_g1_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_g1_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/extra_drivers_expanded.py \
  visium --data $D/data --derived $D/derived --out $D/derived/extra_g1 "$@"
