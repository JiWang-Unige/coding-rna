#!/bin/bash
# ont driver (light CPU: one serial download stream, one Python process, nice 19): download -> prep -> stats(+Q5) -> genomes -> refcache.
# Log: ~/coding-rna-reorg/data/testset2/run.log.   No annotator / model is run (testset2 is sealed, protocol 40 §1).
set -o pipefail
HERE=$(cd "$(dirname "$0")" && pwd); PY=$HOME/envs/generanno/bin/python
cd $HERE
echo "[$(date -Is)] START download"; bash ts2_download.sh "$@" || { echo "[$(date -Is)] DOWNLOAD_FAILED"; exit 1; }
for STEP in prep stats genomes refcache; do
  echo "[$(date -Is)] START $STEP"
  nice -n 19 $PY ts2_prep.py $STEP "$@" || { echo "[$(date -Is)] ${STEP^^}_FAILED"; exit 1; }
done
du -sh $HOME/coding-rna-reorg/data/testset2/* ; echo "[$(date -Is)] TS2_RUN_DONE"
