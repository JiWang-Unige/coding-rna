#!/bin/bash
# phase A (login node): conda env py3.12 + CUDA 12.6 toolkit + gcc12; pip torch 2.7.1 etc.; model weights via hf-mirror
umask 077
G=$HOME/.cache/fontconfig-x2/g11; cd $G; mkdir -p logs pkgs pipcache tmp
export CONDARC=$G/condarc CONDA_PKGS_DIRS=$G/pkgs PIP_CACHE_DIR=$G/pipcache TMPDIR=$G/tmp
IDX=https://pypi.tuna.tsinghua.edu.cn/simple
{
date
~/miniconda3/bin/conda create -y -p $G/env -c conda-forge --override-channels python=3.12 "cuda-toolkit=12.6" "gxx_linux-64=12" ninja && echo CONDA_OK
$G/env/bin/python -m pip install -i $IDX "torch==2.7.1" "lightning~=2.5.1" "torchmetrics~=1.7.0" einops "transformers==4.57.6" packaging wheel setuptools psutil && echo PIP_TORCH_OK
$G/env/bin/python -m pip install -i $IDX -e $G/repo && echo PIP_GC_OK
$G/env/bin/python -m pip download -i $IDX --no-deps --no-binary :all: --no-build-isolation -d $G/src "mamba-ssm==2.2.4" "causal-conv1d==1.5.0.post8" "flash-attn==2.8.3" ; ls -la $G/src
$G/env/bin/python -c "import torch;print(torch.__version__, torch.version.cuda, torch._C._GLIBCXX_USE_CXX11_ABI)"
date; echo A_DONE
} > $G/logs/env_a.log 2>&1
