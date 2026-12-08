#!/usr/bin/env bash
# Held-out cohort test on NEWCo (pre-registered in report/12_11_record.md, 2026-12-08).
# Submit from the project root after newco_prep.sh:
#   sbatch scripts/newco_validate.sh de            T1 paired DESeq2 (~10 min)
#   sbatch scripts/newco_validate.sh cells [--test] T2 / T4a / T4b / T4d (~2-4 h)
#   sbatch scripts/newco_validate.sh match         T4c same-person OT (~30 min)
# Then on the login node: python scripts/newco_validate.py analyse DERIVED DERIVED/newco/validate
#SBATCH --job-name=hta11-newco-val
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/newco_val_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/newco_val_%j.err

set -euo pipefail
cd /home/yuqi.lei/HTA11/scripts
D=/nfs-stor/yuqi.lei/HTA11
PY=/nfs-stor/yuqi.lei/venvs/hta11/bin/python
OUT=$D/derived/newco/validate
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
mode=$1; shift
case $mode in
  de)    $PY newco_validate.py de $D/derived $OUT 8 ;;
  cells) $PY newco_validate.py cells $D/data/vanderbilt_cellxgene $D/derived $OUT "$@" ;;
  match) export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
         $PY newco_validate.py match $D/derived $OUT 8 ;;
  *) echo "mode: de | cells | match"; exit 1 ;;
esac
