#!/bin/bash
#SBATCH --job-name=IEMECHBETA
#SBATCH --partition=shared-cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.out
#SBATCH --error=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.err
# INTRON-EDIT helixer_mech_beta (protocol 46 section 7.8): CPU only. For each key K (species or real_hakea) with kept h5 under out/K/tmp: transform predictions with beta, run helixer_post_bin (100 / 0.1 / 0.8 / 60).
set -uo pipefail
ROOT=/home/users/j/jwang/coding-rna/outputs; PR=$ROOT/M28-NATIVE-BASELINE-PREP-R2/assets; SIF=$PR/Helixer-0.3.7.sif
OUT=$ROOT/INTRON-EDIT-MECH/out; SC=$ROOT/INTRON-EDIT-MECH/scripts
APPT=$(command -v apptainer || command -v singularity)
run() {
  K=$1; D=$OUT/$K; mkdir -p $D/beta
  T=$(ls -d $D/tmp/tmp*/ | head -1); T=/out/$K/tmp/$(basename $T)
  for b in 0 0.1 0.25 0.5 1.0; do
    [ -s $D/beta/b$b.gff3 ] && continue
    $APPT exec --cleanenv --bind $OUT:/out --bind $SC:/scripts:ro $SIF python3 /scripts/helixer_mech_beta.py transform $T/tmp_predictions_$K.h5 /out/$K/beta/pred_b$b.h5 $b >> $D/beta/log.txt 2>&1 || { echo FAILED transform $K $b; return 1; }
    $APPT exec --cleanenv --bind $OUT:/out $SIF helixer_post_bin $T/tmp_species_$K.h5 /out/$K/beta/pred_b$b.h5 100 0.1 0.8 60 /out/$K/beta/b$b.gff3 >> $D/beta/log.txt 2>&1 || { echo FAILED post $K $b; return 1; }
    rm -f $D/beta/pred_b$b.h5
    echo "$K beta $b done $(date)"
  done
}
for K in ${MECH_KEYS:-hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala}; do run $K & done
wait
echo finished
