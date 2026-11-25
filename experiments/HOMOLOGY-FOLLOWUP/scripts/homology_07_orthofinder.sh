#!/bin/bash
# 协议 42 C8a：20 物种 OrthoFinder 聚类（T10 的 10 个训练物种 + 10 个面板物种；不含 testset2）。ont，nice 19。
# 用法：homology_07_orthofinder.sh <threads_search> <threads_analysis> [extra orthofinder args]
# 输入：proteins/train_primary/*.faa（每基因最长蛋白）+ proteins/panel/*.faa（面板参考蛋白，每基因一条）；序列 id 已带 "<物种>|" 前缀。
set -euo pipefail
TS=${1:-8}; TA=${2:-4}; shift 2 || true
R=$HOME/coding-rna/data/homology_followup
IN=$R/orthofinder_input; OUT=$R/orthofinder_out
mkdir -p $IN
for f in $R/proteins/train_primary/*.faa $R/proteins/panel/*.faa; do ln -sf $f $IN/$(basename $f); done
test $(ls $IN/*.faa | wc -l) -eq 20
rm -rf $OUT
nice -n 19 $HOME/envs/orthofinder/bin/orthofinder -f $IN -o $OUT -t $TS -a $TA "$@"
