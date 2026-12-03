#!/bin/bash
# INTRON-EDIT GPU driver: one tool on the edited windows of the given species (sequentially, resumable per species).  Same commands as PANEL-P6 (p6_native.sh / p6_carbona.sh /
# p6_vipsania.sh) with the window FASTA in place of the genome; T2 = M34 pc2 model_002304 argmax (ie_t2_infer.py).  GPU gate = p6_lib.sh gate (TE first).
# usage: ie_run.sh TOOL SPECIES...     TOOL = Helixer | Tiberius | ANNEVO | CarbonA_unf | Vipsania_ft | T2
# env: IE_OUT (output root, default ~/coding-rna/outputs/INTRON-EDIT), IE_TAG (window dir suffix)
TOOL=$1; shift
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export IE_OUT=${IE_OUT:-$HOME/coding-rna/outputs/INTRON-EDIT}
export P6_OUT=$IE_OUT/p6state P6_SHARE_WITH_CODING_RNA=1 P6_CPUS=${P6_CPUS:-1,3,5,7,9,11,13,15} P6_POST_CPUS=${P6_POST_CPUS:-25-31}
mkdir -p $P6_OUT
[ -e $P6_OUT/assets ] || ln -s $HOME/coding-rna/outputs/PANEL-P6/assets $P6_OUT/assets
[ -e $P6_OUT/GO ] || date > $P6_OUT/GO                                   # the P6 slot was agreed with the maintenance session; this pilot only needs a free card + the TE gate
[ -e $P6_OUT/.te_last_seen ] || cp $HOME/coding-rna/outputs/PANEL-P6/.te_last_seen $P6_OUT/.te_last_seen 2>/dev/null
source $HOME/coding-rna-reorg/experiments/PANEL-P6/scripts/p6_lib.sh
IE=$IE_OUT; W=$IE/windows; TAG=${IE_TAG:-}
PR=$A/M28-NATIVE-BASELINE-PREP-R2; RT=$A/M28-NATIVE-RUNTIME208
KEYS=${*:-hakea_prostrata akebia_trifoliata zizania_latifolia dryas_octopetala}
TO=$(( ${P6_TIMEOUT_H:-12} * 3600 ))
TFENV=(--env CUDA_VISIBLE_DEVICES=0 --env OMP_NUM_THREADS=8 --env TF_NUM_INTRAOP_THREADS=8 --env TF_NUM_INTEROP_THREADS=1 --env TF_FORCE_GPU_ALLOW_GROWTH=true)
oom_since() { tail -c +$(( $2 + 1 )) "$1" 2>/dev/null | grep -qiE 'ResourceExhausted|out of memory|OOM when allocating|CUDA_ERROR_OUT_OF_MEMORY|CUDA out of memory'; }

native_cmd() {   # KEY FASTA_DIR FASTA_NAME RUN_DIR BATCH
  local K=$1 FD=$2 FN=$3 D=$4 B=$5
  case $TOOL in
    ANNEVO)   echo $HOME/envs/annevo_p6/bin/python $PR/assets/ANNEVO/annotation.py -g $FD/$FN -m $PR/assets/ANNEVO/saved_model/ANNEVO_Magnoliopsida.pt -l Magnoliopsida \
              -o $D/prediction.gff3 --batch_size $B -t 8 --num_workers 8 --tmp_path $D/temporary --show_log;;
    Tiberius) echo $APPT exec --nv --cleanenv "${TFENV[@]}" --bind $PR:/m28-prep:ro --bind $D:/PANEL-P6-run --pwd /PANEL-P6-run --bind $RT:/m28-runtime:ro \
              --env PYTHONPATH=/m28-runtime/site --bind $PR/assets/Tiberius-model-weights:/m28-runtime/site/model_weights:ro --bind $FD:/PANEL-P6-genomes:ro \
              $PR/assets/Tiberius-2.0.8.sif python3 -m tiberius.main --genome /PANEL-P6-genomes/$FN --model_cfg /m28-prep/assets/angiosperms.yaml \
              --out /PANEL-P6-run/prediction.gff3 --batch_size $B --seq_len 200070 --no_softmasking;;
    Helixer)  echo $APPT exec --nv --cleanenv "${TFENV[@]}" --bind $PR:/m28-prep:ro --bind $D:/PANEL-P6-run --pwd /home/helixer_user/Helixer --bind $FD:/PANEL-P6-genomes:ro \
              $PR/assets/Helixer-0.3.7.sif python3 /home/helixer_user/Helixer/Helixer.py --fasta-path /PANEL-P6-genomes/$FN --gff-output-path /PANEL-P6-run/prediction.gff3 \
              --species $K --model-filepath /m28-prep/assets/land_plant_v0.3_a_0080.h5 --subsequence-length 64152 --batch-size $B --temporary-dir /PANEL-P6-run/temporary \
              --deterministic --no-multiprocess;;
  esac
}

native_one() {   # KEY
  local K=$1 FD=$W/$1$TAG FN=records.upper.fa D=$IE/native/$TOOL/$1 NAME=IE_${TOOL}_$1$TAG B MARK NEED a rc o0 e0
  case $TOOL in
    ANNEVO)   B=32; NEED=${P6_NEED_MB:-10000}; MARK='The gene annotation took ';;
    Tiberius) B=4;  NEED=${P6_NEED_MB:-12000}; MARK='Tiberius took ';;
    Helixer)  B=16; NEED=${P6_NEED_MB:-12000}; MARK='Helixer successfully finished the annotation';;
  esac
  [ -e $D/DONE ] && { ev event=step_skipped step=$NAME; return 0; }
  for a in 1 2 3 4; do
    gate $NEED $NAME || return 3
    rm -rf $D; mkdir -p $D/temporary
    o0=$(fsize $LOGS/p6-$NAME.out); e0=$(fsize $LOGS/p6-$NAME.err)
    run_step $NAME $TO ${P6_MAX_RSS_GB:-64} $(native_cmd $K $FD $FN $D $B); rc=$?
    if [ $rc -eq 0 ] && { tail -c +$((o0+1)) $LOGS/p6-$NAME.out; tail -c +$((e0+1)) $LOGS/p6-$NAME.err; } | grep -qF "$MARK" && [ -s $D/prediction.gff3 ]; then
      python3.12 -I $HOME/coding-rna-reorg/experiments/M38-VIPSANIA/scripts/vip_event.py --file $D/run.json --write --merge $P6/steps/$NAME.res.json tool=$TOOL key=$K batch=$B \
          "fasta=$FD/$FN" "gff_sha256=$(sha256sum $D/prediction.gff3 | cut -d' ' -f1)" "gpu=$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader)"
      rm -rf $D/temporary; touch $D/DONE; ev event=step_done step=$NAME batch=$B; return 0
    fi
    ev event=step_failed step=$NAME attempt=$a rc=$rc
    if oom_since $LOGS/p6-$NAME.err $e0 || oom_since $LOGS/p6-$NAME.out $o0; then
      [ $B -le 1 ] && return 1; B=$(( B / 2 )); ev event=oom_retry step=$NAME batch=$B
    else
      [ $rc -eq 137 ] && return 1; [ $a -ge 2 ] && return 1; sleep 60
    fi
  done
  return 1
}

carbon_one() {   # KEY : same model / arguments as p6_carbona.sh; input = one multi-record FASTA (the window records)
  local K=$1 D=$IE/carbonA/$1 IN=$IE/carbonA/$1/in NAME=IE_carbon_$1$TAG a PQ O
  local CA_SRC=$HOME/coding-rna-reorg/experiments/M29-CARBON-A-GAP/carbon_a_pipeline_copy/src MODEL=$HOME/coding-rna/refs/carbon-a-local
  export PYTHONPATH=$HOME/envs/m29_extra HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1
  O=$D/records
  [ -e $D/DONE ] && { ev event=step_skipped step=$NAME; return 0; }
  mkdir -p $IN; [ -e $IN/records.fasta ] || cp $W/$K$TAG/records.upper.fa $IN/records.fasta
  cd $CA_SRC || return 1
  for a in 1 2 3 4 5; do
    ls $O/*.raw_probs.parquet >/dev/null 2>&1 && break
    gate ${P6_NEED_MB:-13000} $NAME || return 3
    rm -rf $O; mkdir -p $O
    run_step $NAME $TO ${P6_MAX_RSS_GB:-48} $PYG model_inference.py --input $IN/records.fasta --output_path $O --model_name $MODEL --gpu_count 1 --batch_size 4 --dispatch_chunk_size 1 --attn_implementation sdpa
    ls $O/*.raw_probs.parquet >/dev/null 2>&1 && break
    ev event=step_failed step=$NAME attempt=$a; sleep 60
  done
  PQ=$(ls $O/*.raw_probs.parquet 2>/dev/null | head -1); [ -n "$PQ" ] || return 1
  $GUARD --max-rss-gb 40 --timeout-s 21600 --interval 15 --out $P6/steps/${NAME}_post.res.json -- nice -n 10 taskset -c $P6_POST_CPUS $PYG post_processing.py --input $PQ --output $O/prediction \
      --viterbi_backend numba --device cpu >> $LOGS/p6-$NAME-post.out 2>> $LOGS/p6-$NAME-post.err < /dev/null
  if [ ! -e $O ] && [ -s ${O}_WARNING/prediction.gff ]; then mv ${O}_WARNING $O; ev event=post_codon_warning step=$NAME; PQ=$O/$(basename $PQ); fi   # pipeline renames the dir on a codon-table warning
  [ -s $O/prediction.gff ] || { ev event=post_failed step=$NAME; return 1; }
  rm -f $PQ; touch $D/DONE; ev event=step_done step=$NAME
}

vip_one() {   # KEY : Vipsania ft (soft-masked windows), settings of p6_vipsania.sh
  local K=$1 D=$IE/vipsania/$1/ft NAME=IE_vip_$1_ft$TAG B f e0 a rc
  local M38=$HOME/coding-rna/outputs/M38-VIPSANIA VENV=$HOME/envs/vipsania_m38
  export VIPSANIA_CACHE=$M38/vipsania_cache MODEL_ID=j9m0cdmk TF_CPP_MIN_LOG_LEVEL=2 WANDB_MODE=offline WANDB_SILENT=true WANDB_DISABLED=true TF_FORCE_GPU_ALLOW_GROWTH=true
  (cd $VIPSANIA_CACHE/models/$MODEL_ID && sha256sum -c --quiet $M38/model_$MODEL_ID.sha256) >/dev/null 2>&1 || { ev event=refused reason="vipsania model checksum"; return 11; }
  export LD_LIBRARY_PATH=$($VENV/bin/python -c "import site, glob, os; print(':'.join(sorted(glob.glob(os.path.join(site.getsitepackages()[0], 'nvidia', '*', 'lib')))))" 2>/dev/null)${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  [ -e $D/ft_DONE ] && { ev event=step_skipped step=$NAME; return 0; }
  mkdir -p $D; B=2
  for a in 1 2 3 4; do
    gate 11520 $NAME || return 3
    f=$(gpu_free); B=1; [ "${f:-0}" -ge 23040 ] && [ "${FORCE_B1:-0}" = 0 ] && B=2
    rm -rf $D/vipsania.gff3 $D/vipsania.log $D/finetuning_*
    e0=$(fsize $LOGS/p6-$NAME.err)
    run_step $NAME $(( ${P6_VIP_FT_TIMEOUT_H:-16} * 3600 )) ${P6_VIP_MAX_RSS_GB:-48} $VENV/bin/vipsania annotate $MODEL_ID $W/$K$TAG/records.fa -o $D/vipsania.gff3 --finetune --finetune_B $B; rc=$?
    if [ $rc -eq 0 ] && [ -s $D/vipsania.gff3 ]; then
      python3.12 -I $HOME/coding-rna-reorg/experiments/M38-VIPSANIA/scripts/vip_event.py --file $D/run.json --write --merge $P6/steps/$NAME.res.json genome=$K mode=ft model=$MODEL_ID \
          "fasta=$W/$K$TAG/records.fa" "finetune_B=$B" "gff_sha256=$(sha256sum $D/vipsania.gff3 | cut -d' ' -f1)"
      rm -rf $D/finetuning_*; touch $D/ft_DONE; ev event=step_done step=$NAME finetune_B=$B; return 0
    fi
    ev event=step_failed step=$NAME attempt=$a rc=$rc
    if oom_since $LOGS/p6-$NAME.err $e0; then FORCE_B1=1; ev event=oom_retry step=$NAME; sleep 600; else [ $a -ge 2 ] && return 1; sleep 60; fi
  done
  return 1
}

t2_one() {   # KEY
  local K=$1 O=$IE/T2/$1 NAME=IE_T2_$1$TAG a REG M2 OB=$HOME/coding-rna/outputs/M34-NTV2-SCALEUP
  M2=$OB/pc2_T2/model_002304.pt
  [ "$(head -c 20 $OB/pc2_T2/best_step.txt | tr -dc 0-9)" = 2304 ] && [ -f $M2 ] || { ev event=refused reason="T2 model"; return 11; }
  grep -q "\"md5\":\"$(md5sum $M2 | cut -d' ' -f1)\"" $OB/panel/model_T2.json || { ev event=refused reason="T2 md5 differs from the panel run"; return 11; }
  ls $O/DONE_*.json >/dev/null 2>&1 && { ev event=step_skipped step=$NAME; return 0; }
  mkdir -p $O
  REG=$(grep '^>' $W/$K$TAG/records.upper.fa | tr -d '>' | tr '\n' ',' | sed 's/,$//')
  for a in 1 2 3 4 5; do
    gate ${P6_NEED_MB:-8000} $NAME || return 3
    run_step $NAME $TO ${P6_MAX_RSS_GB:-64} env M34_BACKEND=pc2 IE_FASTA=$W/$K$TAG/records.upper.fa IE_SPECIES=$K PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True HF_HUB_OFFLINE=1 \
        TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 $HOME/envs/plantcad2/bin/python $HERE/ie_t2_infer.py --model $M2 --regions $REG --out $O \
        --decode-workers 4 --cpus $P6_CPUS
    ls $O/DONE_*.json >/dev/null 2>&1 && { ev event=step_done step=$NAME; return 0; }
    ev event=step_failed step=$NAME attempt=$a; sleep 30
  done
  return 1
}

ev event=tool_start tool=$TOOL keys="$KEYS"
for K in $KEYS; do
  case $TOOL in
    Helixer|Tiberius|ANNEVO) native_one $K;;
    CarbonA_unf) carbon_one $K;;
    Vipsania_ft) vip_one $K;;
    T2) t2_one $K;;
    *) echo unknown tool; exit 2;;
  esac || { rc=$?; ev event=tool_aborted tool=$TOOL key=$K rc=$rc; exit $rc; }
done
ev event=tool_done tool=$TOOL
