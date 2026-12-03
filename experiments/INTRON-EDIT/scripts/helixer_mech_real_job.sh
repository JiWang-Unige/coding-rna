#!/bin/bash
#SBATCH --job-name=IEMECHREAL
#SBATCH --partition=private-teodoro-gpu,shared-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --output=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.out
#SBATCH --error=/home/users/j/jwang/coding-rna/outputs/INTRON-EDIT-MECH/logs/%x_%j.err
# INTRON-EDIT helixer_mech_beta real scenario (protocol 46 section 7.8.3): HelixerBW inference (same SIF / arguments as ie_run.sh) on 5 x 1 Mb hakea segments, h5 kept. then submit the CPU beta job for key real_hakea.
set -uo pipefail
ROOT=/home/users/j/jwang/coding-rna/outputs; PR=$ROOT/M28-NATIVE-BASELINE-PREP-R2/assets; SIF=$PR/Helixer-0.3.7.sif
IN=$ROOT/INTRON-EDIT-MECH/in; OUT=$ROOT/INTRON-EDIT-MECH/out; SC=$ROOT/INTRON-EDIT-MECH/scripts
APPT=$(command -v apptainer || command -v singularity); K=real_hakea
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
D=$OUT/$K; rm -rf $D; mkdir -p $D/tmp $D/post
APP="$APPT exec --nv --cleanenv --env CUDA_VISIBLE_DEVICES=0 --env OMP_NUM_THREADS=4 --env TF_NUM_INTRAOP_THREADS=4 --env TF_NUM_INTEROP_THREADS=1 --env TF_FORCE_GPU_ALLOW_GROWTH=true --bind $PR:/m28-prep:ro --bind $IN:/in:ro --bind $OUT:/out --bind $SC:/scripts:ro --pwd /home/helixer_user/Helixer $SIF"
t0=$(date +%s)
$APP python3 /scripts/helixer_mech_infer.py --fasta-path /in/$K.fa --gff-output-path /out/$K/post/edge_0.1_main.gff3 --species $K --model-filepath /m28-prep/land_plant_v0.3_a_0080.h5 \
  --subsequence-length 64152 --batch-size 16 --temporary-dir /out/$K/tmp --deterministic --no-multiprocess > $D/helixer.out 2> $D/helixer.err || { echo FAILED; tail -5 $D/helixer.err; exit 1; }
echo "inference $(( $(date +%s) - t0 )) s"; sha256sum $D/tmp/tmp*/*.h5; touch $D/DONE
