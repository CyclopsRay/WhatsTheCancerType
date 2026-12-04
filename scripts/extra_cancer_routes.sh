#!/usr/bin/env bash
# Extra F2: does carcinoma look like either polyp route? (conventional / serrated gene sets
# scored on carcinoma scRNA, the OSF abnormal-epithelium object and carcinoma Visium captures).
# Submit from the project root:
#   sbatch scripts/extra_cancer_routes.sh download          # 41 carcinoma ST_master captures from OSF (~4.9 GB, md5-checked)
#   sbatch scripts/extra_cancer_routes.sh all [--test]      # scRNA + abnormal object + Visium scoring
#   sbatch scripts/extra_cancer_routes.sh {scrna,abnormal,visium,genes,mlh1} [--test]
# Outputs: /nfs-stor/yuqi.lei/HTA11/derived/extra_f2/
#SBATCH --job-name=hta11-f2
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs-stor/yuqi.lei/HTA11/logs/extra_f2_%j.out
#SBATCH --error=/nfs-stor/yuqi.lei/HTA11/logs/extra_f2_%j.err

set -euo pipefail
D=/nfs-stor/yuqi.lei/HTA11
mode=${1:-all}; shift || true

if [[ "$mode" == "download" ]]; then
  dest=$D/data/osf_hftq2
  while IFS=$'\t' read -r path size md5 url; do
    out="$dest$path"; mkdir -p "$(dirname "$out")"
    if [[ -f "$out" ]] && [[ $(md5sum "$out" | cut -d' ' -f1) == "$md5" ]]; then echo "ok (cached) $path"; continue; fi
    curl -sSL --retry 3 -o "$out.part" "$url"
    got=$(md5sum "$out.part" | cut -d' ' -f1)
    if [[ "$got" != "$md5" ]]; then echo "MD5 MISMATCH $path $got != $md5"; exit 1; fi
    mv "$out.part" "$out"; echo "ok $path $size"
  done < $D/derived/extra_f2/osf_carcinoma_download_list.tsv
  exit 0
fi

/nfs-stor/yuqi.lei/venvs/hta11/bin/python /home/yuqi.lei/HTA11/scripts/extra_cancer_routes.py \
  "$mode" --data $D/data --derived $D/derived --out $D/derived/extra_f2 "$@"
