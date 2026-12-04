#!/usr/bin/env bash
# Extra H2 (dose-response vs polyp histology / size). Submit from the project root:
#   sbatch scripts/extra_histology.sh portal          dump HTA11 records from the 388 MB portal JSON
#   sbatch scripts/extra_histology.sh deseq [--test]  paired PyDESeq2 TA-vs-TVA / HP-vs-SSL interaction fits
# The meta / summaries / tests steps run on the login node in seconds:
#   $PY scripts/extra_histology.py {meta|summaries|tests} /nfs-stor/yuqi.lei/HTA11/derived/extra_h2
#SBATCH --job-name=hta11-h2
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_h2_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_h2_%j.err

set -euo pipefail
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
S=/home/yuqi.lei/HTA11/scripts
OUT=/nfs-stor/yuqi.lei/HTA11/derived/extra_h2
mode=$1; shift
case "$mode" in
  portal) $PY $S/extra_histology.py portal $OUT ;;
  deseq)  $PY $S/extra_histology.py deseq $OUT 8 "$@" ;;
  *) echo "unknown mode $mode"; exit 1 ;;
esac
