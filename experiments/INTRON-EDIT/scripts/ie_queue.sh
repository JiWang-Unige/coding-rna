#!/bin/bash
# INTRON-EDIT queue (detached on ont): tools one at a time over the 4 species; after each tool convert + score on CPU 25-31.
# usage: ie_queue.sh [TOOL ...]   (default order: Helixer Tiberius T2 CarbonA_unf ANNEVO Vipsania_ft)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export IE_OUT=${IE_OUT:-$HOME/coding-rna/outputs/INTRON-EDIT}
SP="hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala"
TOOLS=${*:-Helixer Tiberius T2 CarbonA_unf ANNEVO Vipsania_ft}
PYG=$HOME/envs/generanno/bin/python
exec 9>$IE_OUT/.queue.lock; flock -n 9 || { echo "queue already running"; exit 3; }
for T in $TOOLS; do
  echo "$(date -Is) start $T" >> $IE_OUT/queue.log
  bash $HERE/ie_run.sh $T $SP; rc=$?
  echo "$(date -Is) $T run rc=$rc" >> $IE_OUT/queue.log
  [ $rc -eq 0 ] || continue
  for S in $SP; do
    [ $T = T2 ] || nice -n 10 taskset -c 25-31 $PYG $HERE/ie_score.py convert $T $S >> $IE_OUT/queue.log 2>&1
    nice -n 10 taskset -c 25-31 $PYG $HERE/ie_score.py rows $T $S >> $IE_OUT/queue.log 2>&1
  done
  echo "$(date -Is) $T scored" >> $IE_OUT/queue.log
  touch $IE_OUT/DONE_$T
done
echo "$(date -Is) queue end" >> $IE_OUT/queue.log
