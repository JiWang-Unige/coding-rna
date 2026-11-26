#!/bin/bash
# rc.sh <cfg>：特征抽取（GPU）+ 降维（CPU）。参数全在 cfg：JOB TAG IDS SHARD BATCH KEEP_RAW OMP
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g17; G15=$HOME/.cache/fontconfig-x2/g15; source "$1"
export HOME=$G/home
R=$HOME/coding-rna-reorg; PY=$G15/env/bin/python; O=$G/out/$TAG
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=${OMP:-8} PYTHONUNBUFFERED=1 \
       PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True TRITON_CACHE_DIR=$G/tc/$JOB NUMBA_CACHE_DIR=$G/tc/nb
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
for f in $G/in/g.json.gz $R/experiments/HOMOLOGY-FOLLOWUP/data/dev_windows.fa $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt $HOME/plantcad2_work/models/PlantCAD2-Small-l24-d0768/pytorch_model.bin $G/scripts/qc_ext.py; do
  [ -s $f ] || { echo "MISSING $f"; st missing_input; exit 4; }
done
mkdir -p $O $G/logs $G/tc
nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv,noheader > $G/logs/gpu_$JOB.txt
$PY -c "import torch,mamba_ssm,numba;assert torch.cuda.is_available();print(torch.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; exit 3; }
st ext start
$PY $G/scripts/qc_ext.py --repo $R --model $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt --fasta $R/experiments/HOMOLOGY-FOLLOWUP/data/dev_windows.fa \
    --groups $G/in/g.json.gz --out $O --ids "$IDS" --shard ${SHARD:-100} --batch ${BATCH:-4} >> $O/x.log 2>&1
[ -s $O/extract_summary.json ] || { st ext fail; exit 1; }
st ext end; st red start
$PY $G/scripts/qc_red.py --raw $O/raw --groups $G/in/g.json.gz --out $O --k 32 >> $O/x.log 2>&1 || { st red fail; exit 2; }
st red end
[ "${KEEP_RAW:-0}" = 1 ] || rm -rf $O/raw
du -sh $O > $O/size.txt; echo CHAIN_DONE
