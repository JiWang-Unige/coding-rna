#!/bin/bash
# on the Mac: bring a finished Baobab section-8 output to ont, score it (CPU, nice 19, cores 25-31) and copy the rows back.
# usage: finish2.sh ROOT TOOL TAG SPECIES...     ROOT = INTRON-EDIT_FAIR | INTRON-EDIT_CONFIRM ; TOOL = Helixer|Tiberius|ANNEVO|CarbonA_unf|Vipsania_ft|Vipsania_fz|Vipsania_pre|T2 ; TAG = window dir suffix
ROOT=$1 T=$2 TAG=$3; shift 3
case $T in Helixer|Tiberius|ANNEVO) D=native/$T;; CarbonA_unf) D=carbonA;; Vipsania_ft|Vipsania_fz|Vipsania_pre) D=vipsania;; T2) D=T2;; *) echo bad tool; exit 2;; esac
ssh baobab "cd ~/coding-rna/outputs/$ROOT && tar cf - --exclude=in --exclude=temporary --exclude='finetuning_*' $D" 2>/dev/null | ssh ont "mkdir -p ~/coding-rna/outputs/$ROOT && cd ~/coding-rna/outputs/$ROOT && tar xf - 2>/dev/null"
ssh ont "cat > ~/ie_score_s8_$$.sh <<'EOS'
cd ~/coding-rna-reorg/experiments/INTRON-EDIT/scripts
PY=\$HOME/envs/generanno/bin/python
export IE_OUT=\$HOME/coding-rna/outputs/$ROOT IE_ROWS_DIR=\$HOME/coding-rna/outputs/$ROOT/rows
T=$T; TAG=$TAG
for S in \"\$@\"; do
 [ \$T = T2 ] || nice -n 19 taskset -c 25-31 \$PY ie_score.py convert \$T \$S --tag \$TAG
 nice -n 19 taskset -c 25-31 \$PY ie_score.py rows \$T \$S --tag \$TAG
done
EOS
bash ~/ie_score_s8_$$.sh $*" 2>&1 | grep -v -e 8890 -e channel_setup -e "Could not request"
case $ROOT in INTRON-EDIT_FAIR) L=fair;; *) L=confirm;; esac
mkdir -p /Users/jiwang/Desktop/coding-rna-reorg/experiments/INTRON-EDIT/results/$L/rows
ssh ont "cd ~/coding-rna/outputs/$ROOT/rows && tar cf - rows_${T}_*${TAG}.tsv" 2>/dev/null | tar xf - -C /Users/jiwang/Desktop/coding-rna-reorg/experiments/INTRON-EDIT/results/$L/rows
ls /Users/jiwang/Desktop/coding-rna-reorg/experiments/INTRON-EDIT/results/$L/rows | grep "rows_${T}_" | head -8
