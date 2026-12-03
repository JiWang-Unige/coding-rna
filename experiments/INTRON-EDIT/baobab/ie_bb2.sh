#!/bin/bash
# INTRON-EDIT section 8 driver (copy of ie_bb.sh with: Helixer; Vipsania modes ft | fz (frozen panel checkpoint, annotation only) | pre; IE_TAG per tool).  ie_bb.sh is unchanged.
# INTRON-EDIT on Baobab (Slurm job body): one tool over the given species (sequentially, resumable by DONE markers).
# Commands, models, versions and arguments are those of ie_run.sh / PANEL-P6 p6_native.sh / p6_carbona.sh / p6_vipsania.sh and the T2 pc2 inference; what differs from ont:
# no TE-GPU gate / taskset / guard (Slurm allocates the card and the cores), thread counts follow the allocated CPUs, Vipsania finetune_B follows the card's free memory (as on ont).
# NOTE Carbon-A: post_processing.py skips records < 100,000 bp by default (--min_record_length); the windows are 40-60 kb, so the first smoke gave 0 genes; --min_record_length 0 is the only change.
# usage:  ie_bb2.sh TOOL SPECIES...         TOOL = Helixer | Tiberius | ANNEVO | CarbonA_unf | Vipsania_ft | T2     (Vipsania_ft: VIP_MODE=ft (default) | fz | pre)
# Helixer: command of ie_run.sh / p6_native.sh (0.3.7 SIF d17bb496, land_plant_v0.3_a_0080.h5, --subsequence-length 64152, batch 16, --deterministic --no-multiprocess).
# Vipsania fz: `vipsania annotate finetuning_1 FASTA --model_dir $VIP_CKPT/<species>` with the checkpoint kept by the PANEL-P6 whole-genome ft run (VIP_CKPT, default ~/coding-rna/outputs/PANEL-P6-vipsania-ft); no finetuning.
# env: IE_OUT (root with windows/<species><TAG>/, default ~/coding-rna/outputs/INTRON-EDIT), IE_TAG (window dir suffix), NCPU (default $SLURM_CPUS_PER_TASK)
TOOL=$1; shift
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export IE_OUT=${IE_OUT:-$HOME/coding-rna/outputs/INTRON-EDIT}
OUTB=$HOME/coding-rna/outputs
W=$IE_OUT/windows; TAG=${IE_TAG:-}; NCPU=${NCPU:-${SLURM_CPUS_PER_TASK:-4}}
PR=$OUTB/M28-NATIVE-BASELINE-PREP-R2; RT=$OUTB/M28-NATIVE-RUNTIME208
APPT=/usr/bin/apptainer
KEYS="$*"
RC=$(cd "$HERE/../../.." && pwd -P)    # code tree (~/ie_root/coding-rna-reorg on Baobab; NOT under a path starting with ~/coding-rna: a1_common.repoint() would remap it)
ts() { date -Is; }
echo "$(ts) tool=$TOOL keys=$KEYS host=$(hostname) job=${SLURM_JOB_ID:-} cpus=$NCPU gpu=$(nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader 2>/dev/null | head -1)"
TFENV=(--env CUDA_VISIBLE_DEVICES=0 --env OMP_NUM_THREADS=$NCPU --env TF_NUM_INTRAOP_THREADS=$NCPU --env TF_NUM_INTEROP_THREADS=1 --env TF_FORCE_GPU_ALLOW_GROWTH=true)
oom_since() { tail -c +$(( $2 + 1 )) "$1" 2>/dev/null | grep -qiE 'ResourceExhausted|out of memory|OOM when allocating|CUDA_ERROR_OUT_OF_MEMORY|CUDA out of memory'; }
fsize() { stat -c %s "$1" 2>/dev/null || echo 0; }

timed() {   # NAME CMD... : run, record seconds and peak RSS (sampled) in $IE_OUT/bb_steps/NAME.json
  local name=$1; shift; mkdir -p $IE_OUT/bb_steps
  local t0=$(date +%s)
  /usr/bin/time -f '{"seconds":%e,"max_rss_kb":%M,"rc_time":%x}' -o $IE_OUT/bb_steps/$name.time "$@"; local rc=$?
  echo "{\"name\":\"$name\",\"rc\":$rc,\"wall_s\":$(( $(date +%s) - t0 )),\"time\":\"$(cat $IE_OUT/bb_steps/$name.time | tail -1 | tr -d '\n' | sed 's/"/\\"/g')\",\"job\":\"${SLURM_JOB_ID:-}\",\"node\":\"$(hostname)\",\"gpu\":\"$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)\"}" > $IE_OUT/bb_steps/$name.json
  return $rc
}

native_one() {   # KEY
  local K=$1 FD=$W/$1$TAG FN=records.upper.fa D=$IE_OUT/native/$TOOL/$1 B MARK a rc o0 e0 NAME=IE_${TOOL}_$1$TAG
  case $TOOL in
    ANNEVO)   B=32; MARK='The gene annotation took ';;
    Tiberius) B=4;  MARK='Tiberius took ';;
    Helixer)  B=${HX_B:-16}; MARK='Helixer successfully finished the annotation';;
  esac
  [ -e $D/DONE ] && { echo "$(ts) skip $NAME"; return 0; }
  mkdir -p $IE_OUT/logs
  for a in 1 2 3; do
    rm -rf $D; mkdir -p $D/temporary
    local LOG=$IE_OUT/logs/$NAME.log; : > $LOG
    case $TOOL in
      ANNEVO) timed $NAME $HOME/envs/annevo_p6/bin/python $PR/assets/ANNEVO/annotation.py -g $FD/$FN -m $PR/assets/ANNEVO/saved_model/ANNEVO_Magnoliopsida.pt -l Magnoliopsida \
              -o $D/prediction.gff3 --batch_size $B -t $NCPU --num_workers $NCPU --tmp_path $D/temporary --show_log >> $LOG 2>&1; rc=$?;;
      Helixer) timed $NAME $APPT exec --nv --cleanenv "${TFENV[@]}" --bind $PR:/m28-prep:ro --bind $D:/PANEL-P6-run --pwd /home/helixer_user/Helixer --bind $FD:/PANEL-P6-genomes:ro \
              $PR/assets/Helixer-0.3.7.sif python3 /home/helixer_user/Helixer/Helixer.py --fasta-path /PANEL-P6-genomes/$FN --gff-output-path /PANEL-P6-run/prediction.gff3 \
              --species $K --model-filepath /m28-prep/assets/land_plant_v0.3_a_0080.h5 --subsequence-length 64152 --batch-size $B --temporary-dir /PANEL-P6-run/temporary \
              --deterministic --no-multiprocess >> $LOG 2>&1; rc=$?;;
      Tiberius) timed $NAME $APPT exec --nv --cleanenv "${TFENV[@]}" --bind $PR:/m28-prep:ro --bind $D:/PANEL-P6-run --pwd /PANEL-P6-run --bind $RT:/m28-runtime:ro \
              --env PYTHONPATH=/m28-runtime/site --bind $PR/assets/Tiberius-model-weights:/m28-runtime/site/model_weights:ro --bind $FD:/PANEL-P6-genomes:ro \
              $PR/assets/Tiberius-2.0.8.sif python3 -m tiberius.main --genome /PANEL-P6-genomes/$FN --model_cfg /m28-prep/assets/angiosperms.yaml \
              --out /PANEL-P6-run/prediction.gff3 --batch_size $B --seq_len 200070 --no_softmasking >> $LOG 2>&1; rc=$?;;
    esac
    if [ $rc -eq 0 ] && grep -qF "$MARK" $LOG && [ -s $D/prediction.gff3 ]; then
      echo "{\"tool\":\"$TOOL\",\"key\":\"$K\",\"batch\":$B,\"fasta\":\"$FD/$FN\",\"fasta_sha256\":\"$(sha256sum $FD/$FN | cut -d' ' -f1)\",\"gff_sha256\":\"$(sha256sum $D/prediction.gff3 | cut -d' ' -f1)\"}" > $D/run.json
      cp $LOG $D/prediction.log; rm -rf $D/temporary; touch $D/DONE; echo "$(ts) done $NAME batch=$B"; return 0
    fi
    echo "$(ts) FAILED $NAME attempt=$a rc=$rc"; tail -5 $LOG
    if oom_since $LOG 0; then [ $B -le 1 ] && return 1; B=$(( B / 2 )); echo "oom_retry batch=$B"; else return 1; fi
  done
  return 1
}

carbon_one() {   # KEY: same model / arguments as p6_carbona.sh; input = the window records as one multi-record FASTA
  local K=$1 D=$IE_OUT/carbonA/$1 NAME=IE_carbon_$1$TAG IN O PQ CA_SRC=$RC/experiments/M29-CARBON-A-GAP/carbon_a_pipeline_copy/src MODEL=$HOME/coding-rna/refs/carbon-a-local
  IN=$D/in; O=$D/records
  export PYTHONPATH=$HOME/envs/m29_extra HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1
  local PYG=$HOME/envs/generanno/bin/python
  [ -e $D/DONE ] && { echo "$(ts) skip $NAME"; return 0; }
  mkdir -p $IN $IE_OUT/logs; [ -e $IN/records.fasta ] || cp $W/$K$TAG/records.upper.fa $IN/records.fasta
  cd $CA_SRC || return 1
  rm -rf $O; mkdir -p $O
  timed $NAME $PYG model_inference.py --input $IN/records.fasta --output_path $O --model_name $MODEL --gpu_count 1 --batch_size 4 --dispatch_chunk_size 1 --attn_implementation sdpa >> $IE_OUT/logs/$NAME.log 2>&1
  PQ=$(ls $O/*.raw_probs.parquet 2>/dev/null | head -1); [ -n "$PQ" ] || { echo "$(ts) FAILED $NAME inference"; tail -5 $IE_OUT/logs/$NAME.log; return 1; }
  timed ${NAME}_post $PYG post_processing.py --input $PQ --output $O/prediction --viterbi_backend numba --device cpu --min_record_length 0 >> $IE_OUT/logs/$NAME-post.log 2>&1
  if [ ! -e $O ] && [ -s ${O}_WARNING/prediction.gff ]; then mv ${O}_WARNING $O; echo "post_codon_warning"; PQ=$O/$(basename $PQ); fi
  [ -s $O/prediction.gff ] || { echo "$(ts) FAILED $NAME post"; tail -5 $IE_OUT/logs/$NAME-post.log; return 1; }
  rm -f $PQ; touch $D/DONE; echo "$(ts) done $NAME"
}

vip_one() {   # KEY: Vipsania ft on the soft-masked windows, settings of p6_vipsania.sh
  local K=$1 D=$IE_OUT/vipsania/$1/ft NAME=IE_vip_$1_ft$TAG B f a rc e0
  local M38=$OUTB/M38-VIPSANIA VENV=$HOME/envs/vipsania_m38
  export VIPSANIA_CACHE=$M38/vipsania_cache MODEL_ID=j9m0cdmk TF_CPP_MIN_LOG_LEVEL=2 WANDB_MODE=offline WANDB_SILENT=true WANDB_DISABLED=true TF_FORCE_GPU_ALLOW_GROWTH=true
  (cd $VIPSANIA_CACHE/models/$MODEL_ID && sha256sum -c --quiet $M38/model_$MODEL_ID.sha256) >/dev/null 2>&1 || { echo "refused: vipsania model checksum"; return 11; }
  export LD_LIBRARY_PATH=$($VENV/bin/python -c "import site, glob, os; print(':'.join(sorted(glob.glob(os.path.join(site.getsitepackages()[0], 'nvidia', '*', 'lib')))))" 2>/dev/null)${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  if [ "${VIP_MODE:-ft}" = pre ] || [ "${VIP_MODE:-ft}" = fz ]; then   # no finetuning here: pre = the pretrained model, fz = the frozen PANEL-P6 whole-genome finetuned checkpoint of this species
    local MODE=$VIP_MODE MD=$MODEL_ID CK XA=()
    D=$IE_OUT/vipsania/$K/$MODE; NAME=IE_vip_${K}_$MODE$TAG; mkdir -p $D $IE_OUT/logs
    [ -e $D/${MODE}_DONE ] && { echo "$(ts) skip $NAME"; return 0; }
    if [ $MODE = fz ]; then
      CK=${VIP_CKPT:-$HOME/coding-rna/outputs/PANEL-P6-vipsania-ft}/$K
      [ -s $CK/finetuning_1/latest_checkpoint.weights.h5 ] && [ -s $CK/finetuning_1/config.json ] || { echo "refused: no panel checkpoint for $K"; return 11; }
      MD=finetuning_1; XA=(--model_dir $CK)
    fi
    for a in 1 2; do
      local LOG=$IE_OUT/logs/$NAME.log; : > $LOG; rm -f $D/vipsania.gff3
      timed $NAME $VENV/bin/vipsania annotate $MD $W/$K$TAG/records.fa -o $D/vipsania.gff3 "${XA[@]}" >> $LOG 2>&1; rc=$?
      if [ $rc -eq 0 ] && [ -s $D/vipsania.gff3 ]; then
        echo "{\"genome\":\"$K\",\"mode\":\"$MODE\",\"model\":\"$MODEL_ID\",\"checkpoint_sha256\":\"$( [ $MODE = fz ] && sha256sum $CK/finetuning_1/latest_checkpoint.weights.h5 | cut -d' ' -f1)\",\"fasta_sha256\":\"$(sha256sum $W/$K$TAG/records.fa | cut -d' ' -f1)\",\"gff_sha256\":\"$(sha256sum $D/vipsania.gff3 | cut -d' ' -f1)\"}" > $D/run.json
        touch $D/${MODE}_DONE; echo "$(ts) done $NAME"; return 0
      fi
      echo "$(ts) FAILED $NAME attempt=$a rc=$rc"; tail -5 $LOG; oom_since $LOG 0 || return 1
    done
    return 1
  fi
  [ -e $D/ft_DONE ] && { echo "$(ts) skip $NAME"; return 0; }
  mkdir -p $D $IE_OUT/logs
  for a in 1 2 3; do
    f=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1 | tr -dc 0-9); B=1; [ "${f:-0}" -ge 23040 ] && [ "${FORCE_B1:-0}" = 0 ] && B=2
    rm -rf $D/vipsania.gff3 $D/vipsania.log $D/finetuning_*
    local LOG=$IE_OUT/logs/$NAME.log; : > $LOG
    timed $NAME $VENV/bin/vipsania annotate $MODEL_ID $W/$K$TAG/records.fa -o $D/vipsania.gff3 --finetune --finetune_B $B >> $LOG 2>&1; rc=$?
    if [ $rc -eq 0 ] && [ -s $D/vipsania.gff3 ]; then
      echo "{\"genome\":\"$K\",\"mode\":\"ft\",\"model\":\"$MODEL_ID\",\"finetune_B\":$B,\"fasta_sha256\":\"$(sha256sum $W/$K$TAG/records.fa | cut -d' ' -f1)\",\"gff_sha256\":\"$(sha256sum $D/vipsania.gff3 | cut -d' ' -f1)\"}" > $D/run.json
      rm -rf $D/finetuning_*; touch $D/ft_DONE; echo "$(ts) done $NAME finetune_B=$B"; return 0
    fi
    echo "$(ts) FAILED $NAME attempt=$a rc=$rc"; tail -5 $LOG
    if oom_since $LOG 0; then FORCE_B1=1; else return 1; fi
  done
  return 1
}

t2_one() {   # KEY: M34 pc2 backend, model_002304 (argmax decoding), window records registered in the M29 helpers (ie_t2_infer.py)
  local K=$1 O=$IE_OUT/T2/$1 NAME=IE_T2_$1$TAG REG OB=$OUTB/M34-NTV2-SCALEUP M2
  M2=$OB/pc2_T2/model_002304.pt
  [ "$(head -c 20 $OB/pc2_T2/best_step.txt | tr -dc 0-9)" = 2304 ] && [ -f $M2 ] || { echo "refused: T2 model"; return 11; }
  grep -q "\"md5\":\"$(md5sum $M2 | cut -d' ' -f1)\"" $OB/panel/model_T2.json || { echo "refused: T2 md5 differs from the panel run"; return 11; }
  ls $O/DONE_*.json >/dev/null 2>&1 && { echo "$(ts) skip $NAME"; return 0; }
  mkdir -p $O $IE_OUT/logs
  REG=$(grep '^>' $W/$K$TAG/records.upper.fa | tr -d '>' | tr '\n' ',' | sed 's/,$//')
  timed $NAME env M34_BACKEND=pc2 IE_FASTA=$W/$K$TAG/records.upper.fa IE_SPECIES=$K PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 \
      TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 $HOME/envs/plantcad2/bin/python $HERE/../scripts/ie_t2_infer.py --model $M2 --regions $REG --out $O \
      --decode-workers $NCPU >> $IE_OUT/logs/$NAME.log 2>&1
  ls $O/DONE_*.json >/dev/null 2>&1 && { echo "$(ts) done $NAME"; return 0; }
  echo "$(ts) FAILED $NAME"; tail -5 $IE_OUT/logs/$NAME.log; return 1
}

for K in $KEYS; do
  case $TOOL in
    Tiberius|ANNEVO|Helixer) native_one $K;;
    CarbonA_unf) carbon_one $K;;
    Vipsania_ft) vip_one $K;;
    T2) t2_one $K;;
    *) echo unknown tool; exit 2;;
  esac || { rc=$?; echo "$(ts) tool_aborted tool=$TOOL key=$K rc=$rc"; exit $rc; }
done
echo "$(ts) tool_done $TOOL"
