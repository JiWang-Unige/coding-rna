#!/bin/bash
# refinement models (ReelProtein step): ProtT5 encoder + plantcad/reelprotein, via hf-mirror
umask 077
G=$HOME/.cache/fontconfig-x2/g11; export HF_ENDPOINT=https://hf-mirror.com HF_HOME=$G/hf
{ date
$G/env/bin/python -c "
from huggingface_hub import snapshot_download as s
print(s('plantcad/reelprotein'))
print(s('Rostlab/prot_t5_xl_half_uniref50-enc', allow_patterns=['*.json','*.model','*.txt','pytorch_model.bin']))"
du -sh $G/hf/hub/*; date; echo W2_DONE; } > $G/logs/weights2.log 2>&1
