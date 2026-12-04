#!/usr/bin/env bash
# Extra F4: within-state paired DE, composition/expression split, label-leakage trimming, NMF k=30.
# Submit from the project root, in this order:
#   sbatch scripts/extra_within_state.sh de primary [--test]   pooled within-state fits (ABS/GOB/TAC/STM)
#   sbatch scripts/extra_within_state.sh cells                 new-cell scores, trimmed pseudobulk
#   sbatch scripts/extra_within_state.sh de trim               refits after trimming (needs `cells`)
#   sbatch scripts/extra_within_state.sh summary               all tables -> derived/extra_f4/summary
# Figure (login node, seconds): python scripts/make_extra_f4_figure.py DERIVED figures
#SBATCH --job-name=hta11-f4
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_f4_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_f4_%j.err

set -euo pipefail
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
S=/home/yuqi.lei/HTA11/scripts
OUT=/nfs-stor/yuqi.lei/HTA11/derived/extra_f4
mode=$1; shift
case "$mode" in
  de)      $PY $S/extra_within_state.py de $OUT 8 "$@" ;;
  cells)   $PY $S/extra_within_state.py cells $OUT ;;
  summary) $PY $S/extra_within_state.py summary $OUT ;;
  *) echo "unknown mode $mode"; exit 1 ;;
esac
