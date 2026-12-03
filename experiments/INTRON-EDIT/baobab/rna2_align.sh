#!/bin/bash
#SBATCH -J rna2_aln
#SBATCH -p private-teodoro-gpu
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH -o /srv/beegfs/scratch/users/j/jwang/ie_rna2/logs/aln_%x_%j.out
# usage: sbatch rna2_align.sh <RUN> [NREADS_LINES_LIMIT (0 = all)]
set -euo pipefail
R=$1; LIM=${2:-0}
W=/srv/beegfs/scratch/users/j/jwang/ie_rna2
module load GCC/13.3.0 STAR/2.7.11b
SUF=""; [ "$LIM" != 0 ] && SUF=_smoke
D=$W/run_$R$SUF; mkdir -p $D; cd $D
URLS=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$R&result=read_run&fields=fastq_ftp&format=tsv" | tail -n1 | cut -f2)
U1=$(echo $URLS | cut -d';' -f1); U2=$(echo $URLS | cut -d';' -f2)
echo "urls: $U1 $U2"
if [ "$LIM" != 0 ]; then
  curl -s ftp://$U1 | zcat | head -n $LIM > r1.fq || true
  curl -s ftp://$U2 | zcat | head -n $LIM > r2.fq || true
  IN="r1.fq r2.fq"; RC=cat
else
  dl(){ for k in $(seq 1 40); do curl -sf -C - -o $2 https://$1 && return 0; sleep 10; done; return 1; }
  dl $U1 r1.fq.gz; dl $U2 r2.fq.gz
  gzip -t r1.fq.gz; gzip -t r2.fq.gz
  ls -l r1.fq.gz r2.fq.gz; IN="r1.fq.gz r2.fq.gz"; RC=zcat
fi
STAR --runThreadN 8 --genomeDir $W/idx --readFilesIn $IN --readFilesCommand $RC \
  --twopassMode Basic --outSAMtype None --outSJtype Standard --outFilterType BySJout \
  --outSJfilterOverhangMin 8 8 8 8 --outSJfilterCountUniqueMin 1 1 1 1 --outSJfilterCountTotalMin 1 1 1 1 --outSJfilterDistToOtherSJmin 0 0 0 0 \
  --outFileNamePrefix ${R}_
rm -f r1.fq r2.fq r1.fq.gz r2.fq.gz
rm -rf ${R}__STARpass1 ${R}__STARgenome
grep -E "Number of input reads|Uniquely mapped reads %|Uniquely mapped reads number|% of reads mapped to multiple|% of reads unmapped" ${R}_Log.final.out
echo ALIGN_DONE
