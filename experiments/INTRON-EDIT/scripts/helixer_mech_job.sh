#!/bin/bash
#SBATCH --job-name=IEMECH
#SBATCH --partition=private-teodoro-gpu,shared-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:30:00
#SBATCH --output=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.out
#SBATCH --error=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.err
# INTRON-EDIT helixer_mech (protocol 46 section 7): HelixerBW inference with kept h5 (same SIF / model / arguments as ie_run.sh), plus-strand genic probability metrics, and
# HelixerPost re-runs with edge-threshold in {0.1, 0.05, 0.02, 0.01}.   env: MECH_IN (dir with <species>.fa + intervals.json), MECH_OUT, MECH_SPECIES (default: all four)
set -uo pipefail
ROOT=/home/users/j/jwang/coding-rna/outputs
PR=$ROOT/M28-NATIVE-BASELINE-PREP-R2/assets
SIF=$PR/Helixer-0.3.7.sif
IN=${MECH_IN:-$ROOT/INTRON-EDIT-MECH/in}; OUT=${MECH_OUT:-$ROOT/INTRON-EDIT-MECH/out}; SC=$ROOT/INTRON-EDIT-MECH/scripts
SPECIES=${MECH_SPECIES:-"hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala"}
mkdir -p $OUT $ROOT/INTRON-EDIT-MECH/logs
module load GCCcore 2>/dev/null; APPT=$(command -v apptainer || command -v singularity)
echo "host $(hostname) $(date) job ${SLURM_JOB_ID:-none}"; nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader
sha256sum $SIF $PR/land_plant_v0.3_a_0080.h5
BIND=(--bind $PR:/m28-prep:ro --bind $IN:/in:ro --bind $OUT:/out --bind $SC:/scripts:ro)
APP="$APPT exec --nv --cleanenv --env CUDA_VISIBLE_DEVICES=0 --env OMP_NUM_THREADS=4 --env TF_NUM_INTRAOP_THREADS=4 --env TF_NUM_INTEROP_THREADS=1 --env TF_FORCE_GPU_ALLOW_GROWTH=true ${BIND[*]} --pwd /home/helixer_user/Helixer $SIF"
$APP sha256sum /usr/local/bin/helixer_post_bin
for K in $SPECIES; do
  D=$OUT/$K; [ -e $D/DONE ] && { echo skip $K; continue; }
  rm -rf $D; mkdir -p $D/tmp $D/post
  t0=$(date +%s)
  $APP python3 /scripts/helixer_mech_infer.py --fasta-path /in/$K.fa --gff-output-path /out/$K/post/edge_0.1_main.gff3 --species $K --model-filepath /m28-prep/land_plant_v0.3_a_0080.h5 \
      --subsequence-length 64152 --batch-size 16 --temporary-dir /out/$K/tmp --deterministic --no-multiprocess > $D/helixer.out 2> $D/helixer.err || { echo "FAILED infer $K"; tail -5 $D/helixer.err; exit 1; }
  echo "$K inference+default post $(( $(date +%s) - t0 )) s"
  T=$(ls -d $D/tmp/tmp*/ | head -1); T=/out/$K/tmp/$(basename $T)
  for e in 0.1 0.05 0.02 0.01; do
    $APP helixer_post_bin $T/tmp_species_$K.h5 $T/tmp_predictions_$K.h5 100 $e 0.8 60 /out/$K/post/edge_$e.gff3 > $D/post_$e.out 2>&1 || { echo "FAILED post $K $e"; exit 1; }
  done
  $APP python3 /scripts/helixer_mech_probs.py $T/tmp_species_$K.h5 $T/tmp_predictions_$K.h5 /in/intervals.json $K /out/$K/probs.tsv /out/$K/genic.npz || { echo "FAILED probs $K"; exit 1; }
  # keep the (genome, prediction) h5 files for later re-post-processing; record hashes
  sha256sum $D/tmp/tmp*/*.h5 > $D/h5.sha256
  touch $D/DONE; echo "$K done $(( $(date +%s) - t0 )) s"
done
echo finished $(date)
