#!/bin/bash
# Protocol 47 driver on ont (resumable by stage markers).  GPU stages hold the shared TE_GPU_LOCK (flock) and a line in TE_GPU_CLAIM.
# usage: bash run_join.sh            (from anywhere; writes $O = ~/coding-rna/outputs/GATEA-JOIN)
set -u
export M34_BACKEND=pc2
cd $HOME/coding-rna-reorg/experiments/M34-NTV2-SCALEUP/scripts
source ./m34_env.sh
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1
G=$HOME/coding-rna-reorg/experiments/GATEA-LONGGENE
S=$G/scripts
O=$HOME/coding-rna/outputs/GATEA-JOIN
MODEL=$HOME/coding-rna/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt
LOCK=$HOME/ab-initio-TE/outputs/TE_GPU_LOCK
CLAIM=$HOME/ab-initio-TE/outputs/TE_GPU_CLAIM
CPUS=2-7,10-23
mkdir -p $O/logs
ev() { echo "{\"t\":\"$(date -Is)\",\"event\":\"$1\"${2:-}}" >> $O/events.jsonl; }
gpu() {   # gpu <tag> <cmd...> : run under the shared GPU lock, with a claim line
  local tag=$1; shift
  local line="coding-rna GATEA-JOIN $tag pid$$ $(date +%Y-%m-%d_%H:%M:%S)"
  echo "$line" >> $CLAIM
  flock $LOCK taskset -c $CPUS "$@"
  local rc=$?
  grep -vxF "$line" $CLAIM > $CLAIM.tmp.$$ && cat $CLAIM.tmp.$$ > $CLAIM; rm -f $CLAIM.tmp.$$
  return $rc
}
ev start

# S1 DEV baseline inference with potentials kept (same model, same code as the M34 DEV pass)
if [ ! -f $O/S1_DONE ]; then
  gpu dev_infer $PY m34_infer.py --model $MODEL --regions NC_003074.8,NC_089041.1 --out $O/dev_base --decode-workers 4 --cpus $CPUS --keep-head \
      > $O/logs/s1_dev_infer.out 2> $O/logs/s1_dev_infer.err < /dev/null || { ev s1_failed; touch $O/FAILED_S1; exit 1; }
  touch $O/S1_DONE; ev s1_done
fi

# S2 DEV posterior log_p (tau = 1; generanno env as the panel postq, m36_cpu_queue.PY: needs numba), then drop the potentials
if [ ! -f $O/S2_DONE ]; then
  cd $HOME/coding-rna-reorg/experiments/M33-NTV2-FOLLOWUP/scripts
  for s in NC_003074.8 NC_089041.1; do for st in + -; do
    nice -n 10 taskset -c $CPUS $HOME/envs/generanno/bin/python m33_posterior.py $O/dev_base $s $st 1 $O/dev_post/dev >> $O/logs/s2_post.out 2>> $O/logs/s2_post.err < /dev/null || { ev s2_failed; touch $O/FAILED_S2; exit 1; }
  done; done
  cd $HOME/coding-rna-reorg/experiments/M34-NTV2-SCALEUP/scripts
  rm -rf $O/dev_base/pot
  touch $O/S2_DONE; ev s2_done
fi

# S3 reproduction check: re-run chains must equal the stored M34 DEV chains (protocol 47 §2)
if [ ! -f $O/S3_DONE ]; then
  $PY - > $O/logs/s3_check.out 2>&1 <<'EOF' || { ev s3_failed; touch $O/FAILED_S3; exit 1; }
import json, os, sys
O = os.path.expanduser('~/coding-rna/outputs/GATEA-JOIN')
R = os.path.expanduser('~/coding-rna/outputs/M34-NTV2-SCALEUP/pc2_T2/devM34_T2/chains')
ok = True
for s in ('NC_003074.8', 'NC_089041.1'):
    for st in '+-':
        a = [c['exons'] for c in json.load(open(f'{O}/dev_base/chains/{s}_{st}.json'))['chains']]
        b = [c['exons'] for c in json.load(open(f'{R}/{s}_{st}.json'))['chains']]
        p = [g['exons'] for g in json.load(open(f'{O}/dev_post/dev/tau1/{s}_{st}.json'))['genes']]
        same = a == b
        print(s, st, len(a), len(b), 'chains_equal', same, 'post_genes_equal', sorted(map(str, p)) == sorted(map(str, a)))
        ok &= same and sorted(map(str, p)) == sorted(map(str, a))      # post genes must match too (review R1, P1-3)
sys.exit(0 if ok else 3)
EOF
  touch $O/S3_DONE; ev s3_done
fi

# S4 DEV candidates + re-decoding
if [ ! -f $O/S4_DONE ]; then
  $PY $S/join_prep.py $O/dev_post $O/dev_runs.jsonl --lengths $G/data/contig_lengths.json --t -1 > $O/logs/s4_prep.out 2>&1 || { ev s4_failed; touch $O/FAILED_S4; exit 1; }
  gpu dev_join $PY $S/join_infer.py --model $MODEL --runs $O/dev_runs.jsonl --out $O/dev_join --decode-workers 6 --cpus $CPUS \
      > $O/logs/s4_dev_join.out 2> $O/logs/s4_dev_join.err < /dev/null || { ev s4_failed; touch $O/FAILED_S4; exit 1; }
  touch $O/S4_DONE; ev s4_done
fi

# S5 DEV selection (§4) and gate
if [ ! -f $O/S5_DONE ]; then
  nice -n 10 $PY $S/join_score.py dev $O/dev_post $G/data/dev_ref $O/dev_runs.jsonl $O/dev_join/res $G/data/dev_split_manifest_buffer.json $O/dev_result.json \
      > $O/logs/s5_dev_score.out 2>&1 || { ev s5_failed; touch $O/FAILED_S5; exit 1; }
  touch $O/S5_DONE; ev s5_done
fi
V=$($PY -c "import json;d=json.load(open('$O/dev_result.json'));print(d['verdict_dev'].split()[0])")
if [ "$V" != PASS ]; then ev dev_stop; touch $O/STOP_DEV; touch $O/DONE; exit 0; fi
T=$($PY -c "import json;d=json.load(open('$O/dev_result.json'));print(d['selected']['t'])")
D=$($PY -c "import json;d=json.load(open('$O/dev_result.json'));print(d['selected']['delta'])")

# S6 panel candidates (t = -1, widest) + re-decoding
if [ ! -f $O/S6_DONE ]; then
  $PY $S/join_prep.py $HOME/coding-rna/outputs/M34-NTV2-SCALEUP/panel/post_T2 $O/panel_runs.jsonl --lengths $G/data/contig_lengths.json --t -1 > $O/logs/s6_prep.out 2>&1 || { ev s6_failed; touch $O/FAILED_S6; exit 1; }
  gpu panel_join $PY $S/join_infer.py --model $MODEL --runs $O/panel_runs.jsonl --out $O/panel_join --decode-workers 6 --cpus $CPUS \
      > $O/logs/s6_panel_join.out 2> $O/logs/s6_panel_join.err < /dev/null || { ev s6_failed; touch $O/FAILED_S6; exit 1; }
  touch $O/S6_DONE; ev s6_done
fi

# S7 panel, once, with the DEV-selected (t, delta)  (§5) + descriptive grid (§6)
if [ ! -f $O/S7_DONE ]; then
  nice -n 10 $PY $S/join_score.py panel $HOME/coding-rna/outputs/M34-NTV2-SCALEUP/panel/post_T2 $HOME/coding-rna/outputs/PANEL-P6/_refcache $O/panel_runs.jsonl \
      $O/panel_join/res $G/data/panel_totals.json $O/panel_result.json --t $T --delta $D > $O/logs/s7_panel_score.out 2>&1 || { ev s7_failed; touch $O/FAILED_S7; exit 1; }
  touch $O/S7_DONE; ev s7_done
fi
touch $O/DONE; ev done
