#!/bin/bash
# C4：一个 (序列, 链) 的基因级后验（m33_posterior.py，τ = 1；与面板 m34_panel_post.py 同一内核）。配置：JOB TAG SEQ STRAND
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g15; export HOME=$G/home; source "$1"
R=$HOME/coding-rna-reorg; S=$R/experiments/M33-NTV2-FOLLOWUP/scripts; PY=$G/env/bin/python
E=$R/outputs/HOMOLOGY-FOLLOWUP/$TAG
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1 NUMBA_CACHE_DIR=$G/tc/nb
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
[ -s $E/pot/${SEQ}_${STRAND}.npy ] || { st missing_pot; exit 4; }
cd $S; st post start
$PY m33_posterior.py $E $SEQ $STRAND 1 $E/post >> $E/post_${SEQ}_${STRAND}.log 2>&1
[ -s $E/post/tau1/${SEQ}_${STRAND}.json ] || { st post fail; exit 1; }
st post end; echo POST_DONE
