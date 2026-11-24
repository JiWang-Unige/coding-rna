#!/bin/bash
# CPU job: build causal-conv1d 1.5.0.post8, mamba-ssm 2.2.4 (and flash-attn 2.8.3 if cfg BUILD_FA=1) from source against pip torch 2.7.1 of $G/env
# (nvcc 12.6 + gcc 12 from the env; 4090 = sm_89).  Parameters: $1 = cfg file.
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g11; E=$G/env; mkdir -p $G/tmp; source "$1"
export PATH=$E/bin:$PATH CUDA_HOME=$E TMPDIR=$G/tmp PIP_CACHE_DIR=$G/pipcache MAX_JOBS=${SLURM_CPUS_PER_TASK:-8} TORCH_CUDA_ARCH_LIST=8.9 \
       MAMBA_FORCE_BUILD=TRUE CAUSAL_CONV1D_FORCE_BUILD=TRUE FLASH_ATTENTION_FORCE_BUILD=TRUE \
       CC=$E/bin/x86_64-conda-linux-gnu-gcc CXX=$E/bin/x86_64-conda-linux-gnu-g++ CUDAHOSTCXX=$E/bin/x86_64-conda-linux-gnu-g++
export CPATH=$E/targets/x86_64-linux/include LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib LD_LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib
echo "== $(date)"; nvcc --version | tail -2
cd $G/src
for p in $PKGS; do
  echo "== build $p $(date)"
  $E/bin/python -m pip install -v --no-build-isolation --no-deps --no-index $p || { echo "BUILD_FAIL $p"; exit 1; }
done
echo "BUILD_DONE $(date)"
