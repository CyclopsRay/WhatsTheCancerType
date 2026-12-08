#!/usr/bin/env bash
# G1a: annotate the HTA11 exome VCFs (driver genes) offline; then analyse on the login node:
#   /nfs-stor/yuqi.lei/venvs/hta11/bin/python scripts/vcf_drivers.py analyse $D/derived/extra_g1a $D/derived
# Submit from the project root:  sbatch scripts/vcf_drivers.sh
#SBATCH --job-name=hta11-g1a
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/g1a_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/g1a_%j.err
set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
/nfs-stor/yuqi.lei/venvs/hta11/bin/python -I /home/yuqi.lei/HTA11/scripts/vcf_drivers.py annotate \
  $D/data/synapse/exome_vcf $D/derived/extra_g1/g1_synapse_vcf_inventory.tsv \
  $D/derived/extra_g1/g1_synapse_auth_probe_2026-12-08.tsv ${OUT:-$D/derived/extra_g1a}
