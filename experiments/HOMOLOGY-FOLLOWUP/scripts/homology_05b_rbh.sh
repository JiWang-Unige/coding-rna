#!/bin/bash
# D1：面板参考蛋白 <-> 拟南芥/水稻 primary 蛋白的互为最佳命中（RBH）检索（-s 5.7；直系同源判定不需要 D0 的高灵敏度），带比对串（ont，nice 19，<=4 线程）。
set -euo pipefail
T=${1:-4}
R=$HOME/coding-rna/data/homology_followup; P=$R/proteins; M=$HOME/envs/mmseqs/bin/mmseqs
mkdir -p $R/rbh
cat $P/train_primary/arabidopsis_thaliana.faa $P/train_primary/oryza_sativa.faa > $R/rbh/lib_AO_primary.faa
cat $P/panel/*.faa > $R/rbh/panel_all.faa
F='query,target,pident,alnlen,qlen,tlen,qstart,qend,tstart,tend,evalue,bits,qaln,taln'
[ -s $R/rbh/fwd.m8 ] || nice -n 19 $M easy-search $R/rbh/panel_all.faa $R/rbh/lib_AO_primary.faa $R/rbh/fwd.m8 $R/rbh/tmp_f --threads $T -s 5.7 -e 1e-5 --max-seqs 50 --format-output $F
rm -rf $R/rbh/tmp_f
[ -s $R/rbh/rev.m8 ] || nice -n 19 $M easy-search $R/rbh/lib_AO_primary.faa $R/rbh/panel_all.faa $R/rbh/rev.m8 $R/rbh/tmp_r --threads $T -s 5.7 -e 1e-5 --max-seqs 50 --format-output $F
rm -rf $R/rbh/tmp_r
wc -l $R/rbh/fwd.m8 $R/rbh/rev.m8
