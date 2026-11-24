#!/bin/bash
umask 077
G=$HOME/.cache/fontconfig-x2/g11; export HF_ENDPOINT=https://hf-mirror.com HF_HOME=$G/hf
{ date
$G/env/bin/python -m pip install -i https://pypi.tuna.tsinghua.edu.cn/simple -q huggingface_hub
for r in plantcad/genecad_plant emarro/pcad2-200M-cnet-baseline; do $G/env/bin/python -c "
from huggingface_hub import snapshot_download as s; print(s('$r'))"; done
du -sh $G/hf; find $G/hf -name '*.ckpt' -o -name '*.safetensors' -o -name '*.bin' | head
date; echo W_DONE; } > $G/logs/weights.log 2>&1
