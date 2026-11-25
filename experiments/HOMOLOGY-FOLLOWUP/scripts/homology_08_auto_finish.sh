#!/bin/bash
# ont 上无人值守收尾：等 D0 检索和 RBH 检索结束后依次跑 标签 -> D0 -> D1。结果写到 $R/results/。
R=$HOME/coding-rna/data/homology_followup; S=$R/scripts; PY=$HOME/envs/ctx18/bin/python
mkdir -p $R/results
cd $R
until grep -q '^done ' logs/search_full.log; do sleep 120; done      # 检索脚本最后一行 'done <路径> <行数>'
nice -n 19 $PY $S/homology_03_labels.py mmseqs/panel_vs_T2_full.m8 proteins/panel results/d0 full > results/d0_labels.log 2>&1
nice -n 19 $PY $S/homology_04b_d0.py results/d0_labels_full.tsv . $HOME/coding-rna/outputs/PANEL-P6/runs/ANNEVO $HOME/coding-rna/outputs/M34-NTV2-SCALEUP/panel/post_T2 $HOME/coding-rna/outputs/PANEL-P6/_refcache results/d0_result.json > results/d0_run.log 2>&1
until grep -q 'rev.m8' logs/rbh.log && grep -q ' total' logs/rbh.log; do sleep 120; done
nice -n 19 $PY $S/homology_06_d1.py rbh src_structures.json $HOME/coding-rna/outputs/PANEL-P6/_refcache results/d1_result.json > results/d1_run.log 2>&1
echo finished > results/AUTO_DONE
