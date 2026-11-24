#!/bin/bash
# 关卡 A 的 A2/A1 oracle 解码 GPU 作业（CAU ChaoBaiHe，协议 38 §4/§6）。所有参数在配置文件 ($1)：
#   JOB      作业标签（times.tsv）        TAG    输出子目录（smoke / full）
#   IDS      窗口 id 列表（逗号分隔）或 all  FASTA  窗口序列文件名（位于 $R/experiments/GATEA-LONGGENE/data）
#   CONDS    解码条件（默认 B,A2,A1）       DW     解码进程数
# 代码、数据、PlantCAD2 权重在 $G/home 下（HOME 指向那里，使仓库里的 ~/ 路径可用）。已完成的窗口按文件断点续跑。
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g10; export HOME=$G/home; source "$1"
R=$HOME/coding-rna-reorg; S=$R/experiments/GATEA-LONGGENE/scripts; D=$R/experiments/GATEA-LONGGENE/data; PY=$G/env/bin/python
E=$R/outputs/GATEA-LONGGENE/${TAG:-smoke}
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 \
       PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True TRITON_CACHE_DIR=$G/tc/$JOB
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
for f in $D/${FASTA} $D/windows_manifest.json $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt $HOME/plantcad2_work/models/PlantCAD2-Small-l24-d0768/pytorch_model.bin \
         $S/gatea_infer.py $S/gatea_score.py $S/gatea_decode.py $S/gatea_masks.py $R/experiments/C3-CALIB/scripts/long_gene_strata.py; do
  [ -s $f ] || { echo "MISSING $f"; st missing_input; exit 4; }
done
mkdir -p $E $G/logs
nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv,noheader > $G/logs/gpu_$JOB.txt
$PY -c "import torch,mamba_ssm,causal_conv1d,transformers,numpy,numba;assert torch.cuda.is_available();print(torch.__version__,mamba_ssm.__version__,numba.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; exit 3; }
cd $S
CPUS=$(taskset -pc $$ | sed 's/.*: //')
st infer start
$PY gatea_infer.py --model $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt --windows $D/$FASTA --manifest $D/windows_manifest.json --out $E \
    --ids "${IDS:-all}" --conds "${CONDS:-B,A2,A1}" --decode-workers ${DW:-4} --cpus "$CPUS" >> $E/infer.log 2>&1
[ -s $E/run_summary.json ] || { st infer fail; exit 1; }
st infer end
$PY gatea_score.py --manifest $D/windows_manifest.json --chains $E/chains --out $E/rows.json > $E/score.txt 2>&1 || { st score fail; exit 2; }
st all done; echo CHAIN_DONE
