#!/bin/bash
# Baobab CPU job: GeneCAD environment (protocol 46 s8.5).  conda py3.12 + CUDA 12.6 toolkit + gcc12 (as CAU PANEL-GENECAD/cau/build.sh), pip torch 2.7.1 (cu126), genecad f641abde (0.6.1, editable),
# causal-conv1d 1.5.0.post8 and mamba-ssm 2.2.4 from source (sm_80;sm_86 = A100 / 3090 / A5000), flash-attn 2.8.3 (prebuilt wheel if it imports, else source), HF weights.
umask 022; set -uo pipefail
G=$HOME/ie_root/gc; E=$HOME/envs/genecad; mkdir -p $G/logs $G/src $G/tmp $G/hf
export TMPDIR=$G/tmp PIP_CACHE_DIR=$G/pipcache HF_HOME=$G/hf
source /opt/ebsofts/Mamba/23.1.0-4/etc/profile.d/conda.sh 2>/dev/null || eval "$(/opt/ebsofts/Mamba/23.1.0-4/bin/conda shell.bash hook)"
echo "== $(date) host=$(hostname)"
if [ ! -x $E/bin/python ]; then
  conda create -y -p $E -c conda-forge --override-channels python=3.12 "cuda-toolkit=12.6" "gxx_linux-64=12" ninja || { echo CONDA_FAIL; exit 1; }
fi
P="$E/bin/python -m pip"
$P install "torch==2.7.1" "lightning~=2.5.1" "torchmetrics~=1.7.0" einops "transformers==4.57.6" packaging wheel setuptools psutil || { echo PIP_TORCH_FAIL; exit 1; }
$P install -e $G/repo || { echo PIP_GC_FAIL; exit 1; }
export PATH=$E/bin:$PATH CUDA_HOME=$E MAX_JOBS=${SLURM_CPUS_PER_TASK:-8} TORCH_CUDA_ARCH_LIST="8.0;8.6" \
       MAMBA_FORCE_BUILD=TRUE CAUSAL_CONV1D_FORCE_BUILD=TRUE FLASH_ATTENTION_FORCE_BUILD=TRUE \
       CC=$E/bin/x86_64-conda-linux-gnu-gcc CXX=$E/bin/x86_64-conda-linux-gnu-g++ CUDAHOSTCXX=$E/bin/x86_64-conda-linux-gnu-g++
export CPATH=$E/targets/x86_64-linux/include LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib LD_LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib
cd $G/src
[ -d causal-conv1d-1.5.0.post8 ] || { curl -sL https://github.com/Dao-AILab/causal-conv1d/archive/refs/tags/v1.5.0.post8.tar.gz | tar xz; }
[ -d mamba-2.2.4 ] || { curl -sL https://github.com/state-spaces/mamba/archive/refs/tags/v2.2.4.tar.gz | tar xz; }
for p in causal-conv1d-1.5.0.post8 mamba-2.2.4; do
  echo "== build $p $(date)"
  $P install -v --no-build-isolation --no-deps ./$p || { echo BUILD_FAIL $p; exit 1; }
done
echo "== flash-attn $(date)"
unset FLASH_ATTENTION_FORCE_BUILD
$P install --no-build-isolation --no-deps flash-attn==2.8.3 || echo "flash-attn pip (wheel or source) failed"
$E/bin/python -c "import torch,mamba_ssm,causal_conv1d,transformers;print(torch.__version__,mamba_ssm.__version__,causal_conv1d.__version__,transformers.__version__)"
$E/bin/python -c "import flash_attn;print('flash_attn',flash_attn.__version__)" || echo FLASH_IMPORT_FAIL
$E/bin/python -m pip freeze > $G/logs/freeze.txt
echo "== weights $(date)"
$E/bin/python -c "
from huggingface_hub import snapshot_download as s
for r in ['plantcad/genecad_plant','emarro/pcad2-200M-cnet-baseline','plantcad/reelprotein']: print(s(r))
print(s('Rostlab/prot_t5_xl_half_uniref50-enc', allow_patterns=['*.json','*.model','*.txt','pytorch_model.bin']))"
du -sh $G/hf/hub/*
echo "BUILD_DONE $(date)"
