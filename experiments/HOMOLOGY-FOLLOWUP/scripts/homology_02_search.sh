#!/bin/bash
# 协议 42 D0：面板参考蛋白 vs 拟南芥+水稻库的 MMseqs2 检索（ont，nice 19，<=4 线程）。
# 用法：homology_02_search.sh <库名: full|trainchrom> [threads]
# 检索参数宽松（-s 7.5 --max-seqs 1000 -e 1e-5），覆盖度与一致度的阈值在 homology_03_labels.py 里按协议 §3.2 D0 行施加。
set -euo pipefail
LIB=${1:-full}; T=${2:-4}
R=$HOME/coding-rna/data/homology_followup; P=$R/proteins; M=$HOME/envs/mmseqs/bin/mmseqs
mkdir -p $R/mmseqs
cat $P/train_$LIB/arabidopsis_thaliana.faa $P/train_$LIB/oryza_sativa.faa > $R/mmseqs/lib_T2_$LIB.faa
cat $P/panel/*.faa > $R/mmseqs/query_panel.faa
OUT=$R/mmseqs/panel_vs_T2_$LIB.m8
[ -s $OUT ] || nice -n 19 $M easy-search $R/mmseqs/query_panel.faa $R/mmseqs/lib_T2_$LIB.faa $OUT $R/mmseqs/tmp_$LIB \
  --threads $T -s 7.5 -e 1e-5 --max-seqs 1000 \
  --format-output query,target,pident,alnlen,qlen,tlen,qstart,qend,tstart,tend,evalue,bits
rm -rf $R/mmseqs/tmp_$LIB
echo done $OUT $(wc -l < $OUT)
