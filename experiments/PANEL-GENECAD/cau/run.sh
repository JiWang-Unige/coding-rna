#!/bin/bash
# GeneCAD end-to-end speed test on one 4090.  All parameters in cfg ($1): TAG FASTA SPECIES MODE CPUW BATCH EXTRA
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g11; source "$1"
export PATH=$G/env/bin:$PATH CUDA_HOME=$G/env HF_HOME=$G/hf HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 PYTHONUNBUFFERED=1 TMPDIR=$G/tmp \
       TRITON_CACHE_DIR=$G/tc/$TAG LD_LIBRARY_PATH=$G/env/lib:${LD_LIBRARY_PATH:-}
O=$G/out/$TAG; mkdir -p $O $G/tc/$TAG $G/logs
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader > $G/logs/gpu_$TAG.txt
( while :; do echo "$(date +%s) $(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits)"; sleep 2; done > $G/logs/vram_$TAG.log ) &
MON=$!
$G/env/bin/python -c "import torch,flash_attn,mamba_ssm,causal_conv1d,transformers;assert torch.cuda.is_available();print(torch.__version__,flash_attn.__version__,mamba_ssm.__version__,causal_conv1d.__version__,transformers.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$TAG.txt 2>&1 || { echo IMPORT_FAIL; kill $MON; exit 3; }
echo "start $(date +%s) $(date)" > $G/logs/time_$TAG.txt
$G/env/bin/genecad predict -i $G/data/$FASTA -o $O -s $SPECIES -m $MODE --cpu-workers $CPUW ${BATCH:+--batch-size $BATCH} ${EXTRA:-} > $G/logs/predict_$TAG.log 2>&1
echo "exit $? $(date +%s) $(date)" >> $G/logs/time_$TAG.txt
kill $MON
echo RUN_DONE
