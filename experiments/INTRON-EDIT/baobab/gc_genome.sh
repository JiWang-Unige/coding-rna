#!/bin/bash
# Baobab GPU job body: GeneCAD (same environment / command as gc_run.sh) on one whole chromosome, for the window-consistency check (protocol 46 s3 / s8.5).
# usage: gc_genome.sh FASTA NAME     -> $IE_OUT/genecad_genome/NAME/prediction.gff3
G=$HOME/ie_root/gc; E=$HOME/envs/genecad; IN=$1; NAME=$2
export IE_OUT=${IE_OUT:-$HOME/coding-rna/outputs/INTRON-EDIT}; NCPU=${SLURM_CPUS_PER_TASK:-4}
export PATH=$E/bin:$PATH CUDA_HOME=$E HF_HOME=$G/hf HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 PYTHONUNBUFFERED=1 TMPDIR=$G/tmp LD_LIBRARY_PATH=$E/lib:${LD_LIBRARY_PATH:-}
D=$IE_OUT/genecad_genome/$NAME; rm -rf $D; mkdir -p $D $IE_OUT/logs
echo "$(date -Is) start $NAME host=$(hostname) job=${SLURM_JOB_ID:-} gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)"
t0=$(date +%s)
/usr/bin/time -f '{"seconds":%e,"max_rss_kb":%M}' -o $D/time.json genecad predict -i $IN -o $D/out -s $NAME -m plant --cpu-workers $NCPU --clean-intermediates > $IE_OUT/logs/GCG_$NAME.log 2>&1; rc=$?
F=$D/out/${NAME}_GeneCAD_final.gff
[ $rc -eq 0 ] && [ -s $F ] && { cp $F $D/prediction.gff3; echo "{\"fasta\":\"$IN\",\"fasta_sha256\":\"$(sha256sum $IN | cut -d' ' -f1)\",\"gff_sha256\":\"$(sha256sum $F | cut -d' ' -f1)\",\"wall_s\":$(( $(date +%s) - t0 )),\"job\":\"${SLURM_JOB_ID:-}\"}" > $D/run.json; touch $D/DONE; echo "$(date -Is) done wall=$(( $(date +%s) - t0 ))"; } || { echo FAILED rc=$rc; tail -15 $IE_OUT/logs/GCG_$NAME.log; exit 1; }
