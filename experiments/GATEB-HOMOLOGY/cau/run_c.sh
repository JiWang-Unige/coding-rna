#!/bin/bash
# CPU 作业（LiuLiHe）。参数在配置文件 ($1)：JOB 标签；CODE 基因组代号（$G/d/<CODE>.fa.gz）；PROT 蛋白代号（$G/p/<PROT>.faa.gz）；NCPU 线程。
# 协议 41 §3.2（与 GALBA v1.0.11 内部流程逐条相同）：建索引 -> miniprot -I -ut --outn=1 --aln -> boundary scorer -> miniprothint；
# 然后解析 hint（gateb_hints.py parse -> $G/h/<CODE>.tsv.gz），并切该基因组的窗口序列（$G/s/<CODE>.fa）。输出与日志在 $G/o/<CODE>/；计时写 $G/times.tsv。
umask 077; set -uo pipefail
G=$HOME/.cache/fontconfig-x2/g14; source "$1"
O=$G/o/$CODE; W=$G/tmp/$JOB; mkdir -p $O $W $G/h $G/s
S=$G/home/coding-rna-reorg/experiments/GATEB-HOMOLOGY; PY=$G/em/bin/python; N=${NCPU:-16}
T0=$G/times.tsv; st() { echo -e "$JOB\t$1\t$(date +%s)\t$(date)\t${SLURM_JOB_ID:-}" >> $T0; }
for f in $G/d/$CODE.fa.gz $G/p/$PROT.faa.gz $S/scripts/gateb_hints.py $S/scripts/gateb_extract.py $S/data/request.tsv $G/rs/blosum62.csv; do
  [ -s $f ] || { echo "MISSING $f"; st missing; exit 4; }; done
export PATH=$G/em/bin:$G/rm:$PATH
{ miniprot --version; git -C $G/rm rev-parse HEAD; } > $O/versions.txt 2>&1
st start
# 断点续跑：各步完成后写 $W/.done_<步>，重跑时跳过已完成的步
if [ ! -e $W/.done_hint ]; then
  [ -e $W/.done_aln ] || { miniprot -t$N -d $W/genome.mpi $G/d/$CODE.fa.gz 2> $O/index.log || { st index_fail; exit 1; }; st index_done
    miniprot -I -ut$N --outn=1 --aln $W/genome.mpi $G/p/$PROT.faa.gz > $W/miniprot.aln 2> $O/miniprot.log || { st aln_fail; exit 1; }; touch $W/.done_aln; st aln_done; }
  [ -e $W/.done_scorer ] || { miniprot_boundary_scorer -o $W/miniprot.gff -s $G/rs/blosum62.csv < $W/miniprot.aln > $O/scorer.log 2>&1 || { st scorer_fail; exit 1; }; touch $W/.done_scorer; st scorer_done; }
  (cd $W && $PY $G/rm/miniprothint.py $W/miniprot.gff --workdir $W --ignoreCoverage --topNperSeed 10 --minScoreFraction 0.5) > $O/miniprothint.log 2>&1 || { st hint_fail; exit 1; }
  touch $W/.done_hint; st hint_done
fi
$PY $S/scripts/gateb_hints.py parse $W $G/h/$CODE.tsv.gz >> $O/miniprothint.log 2>&1 || { st parse_fail; exit 1; }
for f in hc.gff miniprothint.gff; do gzip -c $W/$f > $O/$f.gz; done
ls -la $W > $O/workdir_listing.txt
$PY $S/scripts/gateb_extract.py $S/data/request.tsv $CODE $G/d/$CODE.fa.gz $G/s/$CODE.fa > $O/extract.log 2>&1 || { st extract_fail; exit 1; }
rm -rf $W
st "end ok"; echo RUN_DONE
