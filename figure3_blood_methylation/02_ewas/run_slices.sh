#!/bin/bash
# Resumable genome-wide DSS discovery in slices. Each invocation works for about BUDGET seconds, then exits; rerun until it prints ALL_DONE.
# Slices go to $HOME/work (scratch); finished chromosomes go to results/<set>/.
BUDGET=${1:-100}; SLICE=${2:-150000}; T0=$(date +%s)
cd "$(dirname "$0")/.." && export PATH=$HOME/mamba/envs/ewas/bin:$PATH TMPDIR=$HOME/tmp
COV=age_at_draw,stage,receptor,Bcell,CD4T,CD8T,Eosinophil,Mono,NK,top_vaf
for c in 21 18 13 X 22 20 15 14 9 4 8 12 3 5 10 6 16 19 11 17 7 2 1; do
  [ -s results/all/chr$c.dmr.tsv ] && [ -s results/dnmt3a/chr$c.dmr.tsv ] && [ -s results/tet2/chr$c.dmr.tsv ] && continue
  n=$(cut -f5 qc/chr$c.summary.txt | cut -d= -f2)
  if [ ! -f $HOME/ex/chr$c/.ok ]; then [ $(( $(date +%s)-T0 )) -gt $BUDGET ] && exit 0; rm -rf $HOME/ex; mkdir -p $HOME/ex/chr$c && tar -xf ../12182026_with_controls/chr${c}_bsseq.tar -C $HOME/ex/chr$c && touch $HOME/ex/chr$c/.ok; fi
  d=$(dirname $(find $HOME/ex/chr$c -name se.rds))
  for s in all dnmt3a tet2; do
    [ -s results/$s/chr$c.dmr.tsv ] && continue
    mkdir -p $HOME/work/$s results/$s; k=0
    for from in $(seq 1 $SLICE $n); do k=$((k+1)); p=$HOME/work/$s/chr$c.part_$k
      [ -s $p.dml.tsv.gz ] && continue
      [ $(( $(date +%s)-T0 )) -gt $BUDGET ] && exit 0
      Rscript scripts/dss_ewas_chr.R --bsseq $d --pheno pheno_analysis.tsv --sample_col meth_sample_id --outcome met_event --covars $COV --keep_col disc_$s \
        --max_mean_cov 144 --targets reference/twist_methylome_targets_hg38_annotated.bed.gz --from $from --to $((from+SLICE-1)) --skip_dmr --cores 4 --out $p.tmp > logs/dss_${s}_chr${c}_$k.log 2>&1 && mv $p.tmp.dml.tsv.gz $p.dml.tsv.gz || { echo "FAILED $s chr$c slice $k"; tail -3 logs/dss_${s}_chr${c}_$k.log; exit 1; }
    done
    Rscript scripts/dmr_from_parts.R $HOME/work/$s chr$c results/$s/chr$c 1e-3 || exit 1
  done
done
echo ALL_DONE
