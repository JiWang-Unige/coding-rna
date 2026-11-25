#!/bin/bash
# GPU 作业（ChaoBaiHe 1 × 4090）。参数在配置文件 ($1)：
#   JOB 作业标签；TAG 输出子目录；PHASE dev|test|both；IDS_DEV / IDS_TEST（逗号分隔或 all）；DW 解码进程数；WSTAR_SMOKE 冒烟时的占位权重（DEV 不全时）。
# 代码、数据、PlantCAD2 权重在 $G/home 下（HOME 指向那里）。已完成的窗口按文件断点续跑。
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g14; export HOME=$G/home; source "$1"
R=$HOME/coding-rna-reorg; S=$R/experiments/GATEB-HOMOLOGY; PY=$G/env/bin/python; E=$G/res/${TAG:-smoke}
export M34_BACKEND=pc2 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1 \
       PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True TRITON_CACHE_DIR=$G/tc/$JOB GATEB_WSTAR_SMOKE=${WSTAR_SMOKE:-0.1}
T=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T; }
for f in $S/data/dev_manifest.json $S/data/blocks_manifest.json $S/data/long_manifest.json $S/data/panel_totals.json $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt \
         $HOME/plantcad2_work/models/PlantCAD2-Small-l24-d0768/pytorch_model.bin $S/scripts/gateb_infer.py $S/scripts/gateb_score.py $S/scripts/gateb_hints.py \
         $R/experiments/GATEA-LONGGENE/scripts/gatea_decode.py $R/experiments/GATEA-LONGGENE/scripts/gatea_score.py $R/experiments/C3-CALIB/scripts/long_gene_strata.py; do
  [ -s $f ] || { echo "MISSING $f"; st missing_input; exit 4; }
done
mkdir -p $E $G/logs
nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv,noheader > $G/logs/gpu_$JOB.txt
$PY -c "import torch,mamba_ssm,numpy,numba;assert torch.cuda.is_available();print(torch.__version__,mamba_ssm.__version__,numba.__version__,torch.cuda.get_device_name(0))" >> $G/logs/gpu_$JOB.txt || { st env_fail; exit 3; }
cd $S/scripts
for c in ${PRE_EXTRACT:-}; do                             # 仅冒烟：该基因组的 CPU 作业还没跑，先在这里切窗口序列
  [ -s $G/s/$c.fa ] || $G/em/bin/python gateb_extract.py $S/data/request.tsv $c $G/d/$c.fa.gz $G/s/$c.fa >> $E/infer.log 2>&1 || { st extract_fail; exit 5; }
done
export GATEB_ALLOW_MISSING_HINTS=${ALLOW_MISSING_HINTS:-0}
CPUS=$(taskset -pc $$ | sed 's/.*: //')
st "infer start"
$PY gateb_infer.py --model $R/outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt --data $S/data --hints $G/h --seqs $G/s --out $E --phase ${PHASE:-both} \
    --ids-dev "${IDS_DEV:-all}" --ids-test "${IDS_TEST:-all}" --decode-workers ${DW:-12} --cpus "$CPUS" >> $E/infer.log 2>&1 || { st "infer fail"; exit 1; }
st "infer end"
PART=""; [ "${IDS_TEST:-all}" = all ] && [ "${IDS_DEV:-all}" = all ] || PART=--allow-partial
$PY gateb_score.py --data $S/data --chains $E/chains --totals $S/data/panel_totals.json --wstar $E/wstar.json --out $E/result.json $PART > $E/score.txt 2>&1 || { st "score fail"; exit 2; }
st "all done"; echo CHAIN_DONE
