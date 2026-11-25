#!/bin/bash
# 打分作业： rc.sh <配置文件>；所有参数在配置文件里（JOB TAG MODES IN_FA SAMPLE_N …）。环境 = g11/env（只读）。
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g16; G11=$HOME/.cache/fontconfig-x2/g11; source "$1"
export G11 ESM_DIR=$G/hf/e2 OUT=$G/out/$TAG IN_FA=$G/in/$FA MODES LOCAL_TASKS=$G/in/local_tasks.tsv SAMPLE_N SAMPLE_LONG EXACT_N LOCAL_N LOCAL_CTX SEED CHUNK TOK_BUDGET
export PATH=$G11/env/bin:$PATH CUDA_HOME=$G11/env LD_LIBRARY_PATH=$G11/env/lib:${LD_LIBRARY_PATH:-} HF_HOME=$G11/hf HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 \
       PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=4 TMPDIR=$G/tc
mkdir -p $OUT $G/logs; T=$G/times.tsv
st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader > $G/logs/gpu_$JOB.txt
( while :; do echo "$(date +%s) $(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)"; sleep 3; done > $G/logs/vram_$JOB.log ) &
MON=$!
python -c "import torch,xgboost,transformers;assert torch.cuda.is_available();print(torch.__version__,xgboost.__version__,transformers.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; kill $MON; exit 3; }
st score start
python $G/qc_s.py >> $OUT/score.log 2>&1; rc=$?
st score end_rc$rc; kill $MON; echo SCORE_DONE rc=$rc
