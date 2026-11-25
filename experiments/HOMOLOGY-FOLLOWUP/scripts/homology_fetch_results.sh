#!/bin/bash
# 把 ont 上的小结果拉回本地 results/homology/（大文件不拉）。
D=$(cd "$(dirname "$0")/../results/homology" && pwd)
scp -q ont:coding-rna/data/homology_followup/results/'*' $D/ 2>/dev/null
scp -q ont:coding-rna/data/homology_followup/proteins/manifest_'*'.json $D/ 2>/dev/null
ls $D
