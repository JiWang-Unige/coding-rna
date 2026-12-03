#!/bin/bash
#SBATCH --job-name=IEDECOMP
#SBATCH --partition=shared-cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.out
#SBATCH --error=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.err
# INTRON-EDIT helixer_mech_cls (protocol 46 section 10.2): CPU only, reads the h5 kept by job 14733059
set -uo pipefail
ROOT=/home/users/j/jwang/coding-rna/outputs; PR=$ROOT/M28-NATIVE-BASELINE-PREP-R2/assets; SIF=$PR/Helixer-0.3.7.sif
IN=${MECH_IN:-$ROOT/INTRON-EDIT-MECH/in}; OUT=${MECH_OUT:-$ROOT/INTRON-EDIT-MECH/out}; SC=$ROOT/INTRON-EDIT-MECH/scripts
APPT=$(command -v apptainer || command -v singularity)
for K in ${MECH_SPECIES:-hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala}; do
  T=$(ls -d $OUT/$K/tmp/tmp*/ | head -1); T=/out/$K/tmp/$(basename $T)
  $APPT exec --cleanenv --bind $IN:/in:ro --bind $OUT:/out --bind $SC:/scripts:ro $SIF python3 /scripts/helixer_decomp.py probs $T/tmp_species_$K.h5 $T/tmp_predictions_$K.h5 /in/decomp_regions.json $K /out/$K/decomp_probs.tsv || { echo FAILED $K; exit 1; }
done
echo finished
