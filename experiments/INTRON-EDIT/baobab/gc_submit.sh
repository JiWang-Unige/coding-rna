#!/bin/bash
# on Baobab login node:  gc_submit.sh MEM_GB TIME IE_OUT TAG SPECIES...   (one 24-40 GB Ampere card, 4 CPUs; env GC_MAXREC for smoke; prints the job id)
MEM=$1 TM=$2 IEOUT=$3 TAG=$4; shift 4
mkdir -p $IEOUT/bb_logs
sbatch --parsable --job-name=gc_${TAG:-ie} --partition=private-teodoro-gpu,shared-gpu --gres=gpu:1 --constraint="nvidia_geforce_rtx_3090|nvidia_rtx_a5000|nvidia_rtx_a5500|nvidia_a100-pcie-40gb" --cpus-per-task=4 --mem=${MEM}G --time=$TM \
  --exclude=gpu023,gpu024,gpu036,gpu037,gpu038,gpu039,gpu040,gpu041,gpu042,gpu043 --output=$IEOUT/bb_logs/%x-%j.out --error=$IEOUT/bb_logs/%x-%j.out \
  --export=ALL,IE_OUT=$IEOUT,IE_TAG=$TAG,GC_MAXREC=${GC_MAXREC:-} --wrap "bash \$HOME/ie_root/coding-rna-reorg/experiments/INTRON-EDIT/baobab/gc_run.sh $*"
