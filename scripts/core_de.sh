#!/usr/bin/env bash
# Core robustness arm: paired PyDESeq2 refits (C1 pooled + C3 subtypes, C2 leave-one-person-out,
# mito sensitivity). Submit from the project root:
#   sbatch scripts/core_de.sh pooled [--test]
#   sbatch scripts/core_de.sh lopo POOL [--test]      (or lopo DIS)
#   sbatch scripts/core_de.sh mito                    (rebuilds DIS pseudobulk at mito <= 50 %, then refits)
#SBATCH --job-name=hta11-core-de
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/core_de_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/core_de_%j.err

set -euo pipefail
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
S=/home/yuqi.lei/HTA11/scripts
OUT=/nfs-stor/yuqi.lei/HTA11/derived/core
mode=$1; shift
case "$mode" in
  pooled) $PY $S/core_de.py pooled $OUT 8 "$@" ;;
  lopo)   $PY $S/core_de.py lopo $OUT 8 "$@" ;;
  mito)
    $PY $S/core_mito_pb.py /nfs-stor/yuqi.lei/HTA11/data/vanderbilt_cellxgene \
      /nfs-stor/yuqi.lei/HTA11/derived/pseudobulk $OUT/mito/pb 50
    $PY $S/core_de.py mito $OUT 8 $OUT/mito/pb ;;
  *) echo "unknown mode $mode"; exit 1 ;;
esac
