#!/bin/bash
# C4：DEV 全染色体 T2 势能（pot）+ 解码链。与面板 M34 同一路径 m34_infer.py（pc2，T2 step 2304，--keep-head 保留 pot）。参数在配置文件 ($1)：JOB TAG REGIONS
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g15; export HOME=$G/home; source "$1"
R=$HOME/coding-rna-reorg; S=$R/experiments/M34-NTV2-SCALEUP/scripts; PY=$G/env/bin/python
E=$R/outputs/HOMOLOGY-FOLLOWUP/$TAG
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 \
       PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True TRITON_CACHE_DIR=$G/tc/$JOB NUMBA_CACHE_DIR=$G/tc/nb
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
for f in $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt $HOME/plantcad2_work/models/PlantCAD2-Small-l24-d0768/pytorch_model.bin $S/m34_infer.py $R/data/m1_screen/arabidopsis_thaliana/genome.fa $R/data/m1_screen/oryza_sativa/genome.fa; do
  [ -s $f ] || { echo "MISSING $f"; st missing_input; exit 4; }
done
mkdir -p $E $G/logs
nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv,noheader > $G/logs/gpu_$JOB.txt
$PY -c "import torch,mamba_ssm,numba;assert torch.cuda.is_available();print(torch.__version__,numba.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; exit 3; }
cd $S; CPUS=$(taskset -pc $$ | sed 's/.*: //')
st enc start
$PY m34_infer.py --model $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt --regions "$REGIONS" --out $E --decode-workers ${DW:-4} --cpus "$CPUS" --keep-head >> $E/infer.log 2>&1
ls $E/DONE_*.json >/dev/null 2>&1 || { st enc fail; exit 1; }
st enc end; echo ENC_DONE
