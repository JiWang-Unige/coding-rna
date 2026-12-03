#!/bin/bash
# on Baobab login node:  [EXTRA="VIP_MODE=fz,HX_B=8"] submit2.sh TOOL MEM_GB TIME IE_OUT TAG SPECIES...     (one Ampere 24-40 GB card: 3090 / A5000 / A5500 / A100-40G, 4 CPUs; prints the job id)
# differs from submit.sh: runs ie_bb2.sh, passes IE_TAG (window dir suffix, e.g. _C, _W45, _F, _FO, _FZ) and optional extra env.  CONSTRAINT env overrides the card list.
TOOL=$1 MEM=$2 TM=$3 IEOUT=$4 TAG=$5; shift 5
mkdir -p $IEOUT/bb_logs
CON=${CONSTRAINT:-"nvidia_geforce_rtx_3090|nvidia_rtx_a5000|nvidia_rtx_a5500|nvidia_a100-pcie-40gb"}
EX=${EXTRA:+,$EXTRA}
sbatch --parsable --job-name=ie_${TOOL}${TAG}${VIP_NAME} --partition=${PART:-private-teodoro-gpu,shared-gpu} --gres=gpu:1 --constraint="$CON" --cpus-per-task=4 --mem=${MEM}G --time=$TM \
  --exclude=gpu023,gpu024,gpu036,gpu037,gpu038,gpu039,gpu040,gpu041,gpu042,gpu043 --output=$IEOUT/bb_logs/%x-%j.out --error=$IEOUT/bb_logs/%x-%j.out \
  --export=ALL,IE_OUT=$IEOUT,IE_TAG=$TAG$EX --wrap "bash \$HOME/ie_root/coding-rna-reorg/experiments/INTRON-EDIT/baobab/ie_bb2.sh $TOOL $*"
