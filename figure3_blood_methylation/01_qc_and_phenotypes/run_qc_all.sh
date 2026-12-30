#!/bin/bash
# QC every chromosome tar (3 at a time); skips chromosomes already done.
cd "$(dirname "$0")/.." && export PATH=$HOME/mamba/envs/ewas/bin:$PATH TMPDIR=$HOME/tmp
for c in 21 18 13 X 22 20 15 14 9 4 8 12 3 5 10 6 16 19 11 17 7 2 1; do echo $c; done | xargs -P 3 -I{} bash -c '[ -s qc/chr{}.summary.txt ] || Rscript scripts/qc_bsseq_chr.R ../12182026_with_controls/chr{}_bsseq.tar qc/chr{} > logs/qc_chr{}.log 2>&1'
echo ALL_DONE > logs/qc_all.done
