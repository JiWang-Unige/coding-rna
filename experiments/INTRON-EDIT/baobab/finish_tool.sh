#!/bin/bash
# on the Mac: bring a finished Baobab tool output to ont and score it (CPU, nice 19, cores 25-31).   usage: finish_tool.sh TOOL      TOOL = Tiberius | ANNEVO | CarbonA_unf | Vipsania_ft | T2
T=$1
case $T in Tiberius|ANNEVO) D=native/$T;; CarbonA_unf) D=carbonA;; Vipsania_ft) D=vipsania;; T2) D=T2;; *) echo bad tool; exit 2;; esac
ssh baobab "cd ~/coding-rna/outputs/INTRON-EDIT && ssh lab 'mkdir -p ~/coding-rna/outputs/INTRON-EDIT/$D' && rsync -a -e ssh --exclude pot --exclude in $D/ lab:coding-rna/outputs/INTRON-EDIT/$D/"
ssh ont "cat > /tmp/ie_score_bb.sh <<'EOS'
cd ~/coding-rna-reorg/experiments/INTRON-EDIT/scripts
PY=\$HOME/envs/generanno/bin/python
for T in \"\$@\"; do for S in hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala; do
 [ \$T = T2 ] || nice -n 19 taskset -c 25-31 \$PY ie_score.py convert \$T \$S
 nice -n 19 taskset -c 25-31 \$PY ie_score.py rows \$T \$S
done; nice -n 19 taskset -c 25-31 \$PY ie_junction.py \$T; done
EOS
IE_OUT=\$HOME/coding-rna/outputs/INTRON-EDIT bash /tmp/ie_score_bb.sh $T"
