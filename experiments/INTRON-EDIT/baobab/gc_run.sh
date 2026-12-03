#!/bin/bash
# Baobab GPU job body: GeneCAD (plantcad/genecad f641abde, 0.6.1, plant mode, default parameters as the CAU speed test) on the INTRON-EDIT window records of the given species.
# One multi-record FASTA per species (records.upper.fa), output $IE_OUT/genecad/<species>/ (final GFF = <sp>_GeneCAD_final.gff -> prediction.gff3 on success).
# usage: gc_run.sh SPECIES...     env: IE_OUT, IE_TAG (window dir suffix, e.g. _confirm), GC_MAXREC (smoke: keep only the first N records), NCPU
G=$HOME/ie_root/gc; E=$HOME/envs/genecad
export IE_OUT=${IE_OUT:-$HOME/coding-rna/outputs/INTRON-EDIT}; TAG=${IE_TAG:-}; NCPU=${NCPU:-${SLURM_CPUS_PER_TASK:-4}}
export PATH=$E/bin:$PATH CUDA_HOME=$E HF_HOME=$G/hf HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 PYTHONUNBUFFERED=1 TMPDIR=${TMPDIR:-$G/tmp} LD_LIBRARY_PATH=$E/lib:${LD_LIBRARY_PATH:-}
ts() { date -Is; }
echo "$(ts) genecad species=$* host=$(hostname) job=${SLURM_JOB_ID:-} cpus=$NCPU gpu=$(nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader | head -1)"
$E/bin/python -c "import torch,flash_attn,mamba_ssm,causal_conv1d;assert torch.cuda.is_available();print(torch.__version__,flash_attn.__version__,mamba_ssm.__version__)" || { echo IMPORT_FAIL; exit 3; }
for K in "$@"; do
  D=$IE_OUT/genecad/$K$TAG; IN=$IE_OUT/windows/$K$TAG/records.upper.fa
  [ -e $D/DONE ] && { echo "$(ts) skip $K"; continue; }
  rm -rf $D; mkdir -p $D $IE_OUT/logs
  if [ -n "${GC_MAXREC:-}" ]; then awk -v n=$GC_MAXREC '/^>/{c++} c<=n' $IN > $D/in.fa; IN=$D/in.fa; fi
  t0=$(date +%s)
  /usr/bin/time -f '{"seconds":%e,"max_rss_kb":%M}' -o $D/time.json genecad predict -i $IN -o $D/out -s $K -m plant --cpu-workers $NCPU > $IE_OUT/logs/GC_$K$TAG.log 2>&1; rc=$?
  F=$D/out/${K}_GeneCAD_final.gff
  if [ $rc -eq 0 ] && [ -s $F ]; then
    cp $F $D/prediction.gff3
    echo "{\"tool\":\"GeneCAD\",\"key\":\"$K\",\"fasta\":\"$IN\",\"fasta_sha256\":\"$(sha256sum $IN | cut -d' ' -f1)\",\"gff_sha256\":\"$(sha256sum $F | cut -d' ' -f1)\",\"wall_s\":$(( $(date +%s) - t0 )),\"job\":\"${SLURM_JOB_ID:-}\"}" > $D/run.json
    cp $IE_OUT/logs/GC_$K$TAG.log $D/prediction.log; rm -rf $D/out/intermediate $D/in.fa; find $D/out -mindepth 1 -maxdepth 1 -type d -exec rm -rf {} +
    [ -z "${GC_MAXREC:-}" ] && touch $D/DONE; echo "$(ts) done $K wall=$(( $(date +%s) - t0 ))"
  else echo "$(ts) FAILED $K rc=$rc"; tail -15 $IE_OUT/logs/GC_$K$TAG.log; exit 1; fi
done
echo "$(ts) tool_done GeneCAD"
