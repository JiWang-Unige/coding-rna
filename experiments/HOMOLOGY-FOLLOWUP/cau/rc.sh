#!/bin/bash
# 协议 42 G02：DEV 窗口的 Viterbi + FFBS 64 作业（CAU ChaoBaiHe）。代码与参数与关卡 C 的 rc.sh 相同，只把输入换成 DEV 窗口、去掉面板打分步骤。
# 所有参数在配置文件 ($1)：JOB 作业标签（times.tsv）  TAG 输出子目录  FASTA 窗口序列文件名  IDS 窗口 id（逗号分隔）或 all
#   K（64）  BATCH FFBS 批大小  CKPT β 检查点间隔  DW Viterbi/提取进程数
# 环境是 g10/env 的只读软链接；代码、窗口数据在 g15/home 下（HOME 指向那里）。已完成的窗口按文件断点续跑。
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g15; export HOME=$G/home; source "$1"
R=$HOME/coding-rna-reorg; S=$R/experiments/GATEC-KBEST/scripts; D=$R/experiments/HOMOLOGY-FOLLOWUP/data; PY=$G/env/bin/python
E=$R/outputs/HOMOLOGY-FOLLOWUP/${TAG:-smoke}
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 \
       PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True TRITON_CACHE_DIR=$G/tc/$JOB NUMBA_CACHE_DIR=$G/tc/nb
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
for f in $D/${FASTA} $D/dev_windows_manifest.json $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt $HOME/plantcad2_work/models/PlantCAD2-Small-l24-d0768/pytorch_model.bin \
         $S/gatec_infer.py $S/gatec_ffbs.py $R/experiments/GATEA-LONGGENE/scripts/gatea_decode.py; do
  [ -s $f ] || { echo "MISSING $f"; st missing_input; exit 4; }
done
mkdir -p $E $G/logs
nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv,noheader > $G/logs/gpu_$JOB.txt
$PY -c "import torch,mamba_ssm,numba;assert torch.cuda.is_available();print(torch.__version__,numba.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; exit 3; }
cd $S
CPUS=$(taskset -pc $$ | sed 's/.*: //')
st infer start
$PY gatec_infer.py --model $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt --windows $D/$FASTA --manifest $D/dev_windows_manifest.json --out $E \
    --ids "${IDS:-all}" --K ${K:-64} --batch ${BATCH:-16} --ckpt ${CKPT:-512} --decode-workers ${DW:-4} --cpus "$CPUS" >> $E/infer.log 2>&1
[ -s $E/run_summary.json ] || { st infer fail; exit 1; }
st infer end; echo CHAIN_DONE
