#!/bin/bash
# Downloads the open-access GDC EPIC beta-value files listed in cptac3/manifest.tsv into cptac3/betas/ (resumes; finished files are skipped).
# Run from ~/Desktop/tcga_methyl:  bash scripts/cptac3_download.sh
cd "$(dirname "$0")/.." || exit 1
get() { out="cptac3/betas/$1.txt"; [ -s "$out" ] && exit 0; curl -fsL --retry 5 --retry-all-errors --retry-delay 3 -o "$out.part" "https://api.gdc.cancer.gov/data/$2" && mv "$out.part" "$out" || echo "FAILED $1"; }
export -f get
tail -n +2 cptac3/manifest.tsv | cut -f1,3 | xargs -P 24 -n 2 bash -c 'get "$0" "$1"'
echo "files: $(ls cptac3/betas/*.txt 2>/dev/null | wc -l | tr -d ' ') of $(($(wc -l < cptac3/manifest.tsv) - 1))"
