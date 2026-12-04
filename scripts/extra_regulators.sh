#!/usr/bin/env bash
# Extra G3: regulators and pathways behind the pooled gene sets. Submit from the project root:
#   sbatch scripts/extra_regulators.sh [--test]      preranked GSEA (1,000 permutations; --test: 100, 2 libraries)
# ORA and the summary are seconds-scale and run on the login node:
#   $PY scripts/extra_regulators.py ora     /nfs-stor/yuqi.lei/HTA11/derived
#   $PY scripts/extra_regulators.py summary /nfs-stor/yuqi.lei/HTA11/derived   (after this job)
#SBATCH --job-name=hta11-g3-gsea
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_g3_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_g3_%j.err

set -euo pipefail
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
S=/home/yuqi.lei/HTA11/scripts
$PY $S/extra_regulators.py gsea /nfs-stor/yuqi.lei/HTA11/derived "$@"
