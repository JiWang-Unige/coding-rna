#!/bin/bash
# CPU job: flash-attn 2.8.3 from source (prebuilt wheel needs GLIBC 2.32, cluster has 2.28).  Inference only: sm_80 SASS (runs on the 4090, sm_89), backward kernels disabled.
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g11; E=$G/env; source "$1"
export PATH=$E/bin:$PATH CUDA_HOME=$E TMPDIR=$G/tmp PIP_CACHE_DIR=$G/pipcache MAX_JOBS=${SLURM_CPUS_PER_TASK:-8} \
       FLASH_ATTN_CUDA_ARCHS=80 FLASH_ATTENTION_FORCE_BUILD=TRUE \
       CC=$E/bin/x86_64-conda-linux-gnu-gcc CXX=$E/bin/x86_64-conda-linux-gnu-g++ CUDAHOSTCXX=$E/bin/x86_64-conda-linux-gnu-g++
export CPATH=$E/targets/x86_64-linux/include LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib LD_LIBRARY_PATH=$E/targets/x86_64-linux/lib:$E/lib
echo "== $(date)"
cd $G/src; rm -rf x; mkdir x; tar xzf flash_attn-2.8.3.tar.gz -C x; cd x/flash_attn-2.8.3
sed -i 's/^\(\s*\)# "-DFLASHATTENTION_DISABLE_BACKWARD",/\1"-DFLASHATTENTION_DISABLE_BACKWARD",/' setup.py
grep -n 'DISABLE_BACKWARD' setup.py
$E/bin/python -m pip install -v --no-build-isolation --no-deps --no-index . || { echo "BUILD_FAIL fa"; exit 1; }
echo "BUILD_DONE $(date)"
