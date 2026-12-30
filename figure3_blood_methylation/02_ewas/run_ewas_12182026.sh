#!/bin/bash
# One chromosome of a metastasis EWAS on the 12182026 objects. usage: run_ewas_12182026.sh <set> <chr> <covars>
# <set> names both the keep column (disc_<set>) and the output folder (results_12182026/<set>).
cd "$(dirname "$0")/.." && export PATH=$HOME/mamba/envs/ewas/bin:$PATH TMPDIR=$HOME/tmp
s=$1; c=$2; cov=$3; mkdir -p results_12182026/$s
[ -s results_12182026/$s/chr$c.dml.tsv.gz ] && exit 0
Rscript scripts/dss_ewas_chr.R --bsseq ../12182026_with_controls/chr${c}_bsseq.tar --pheno pheno_analysis_12182026.tsv \
  --sample_col meth_sample_id --outcome met_event --covars $cov --keep_col disc_$s --max_mean_cov 144 \
  --targets reference/twist_methylome_targets_hg38_annotated.bed.gz --cores 4 --out results_12182026/$s/chr$c \
  > logs/dss12182026_${s}_chr$c.log 2>&1
