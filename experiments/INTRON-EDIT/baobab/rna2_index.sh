#!/bin/bash
#SBATCH -J rna2_idx
#SBATCH -p private-teodoro-gpu
#SBATCH -c 8
#SBATCH --mem=40G
#SBATCH --time=01:30:00
#SBATCH -o /srv/beegfs/scratch/users/j/jwang/ie_rna2/logs/idx_%j.out
set -euo pipefail
W=/srv/beegfs/scratch/users/j/jwang/ie_rna2
module load GCC/13.3.0 STAR/2.7.11b
cd $W
if [ ! -s genome.fa ]; then
  curl -s -o g.fa.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/017/979/445/GCF_017979445.1_ASM1797944v1/GCF_017979445.1_ASM1797944v1_genomic.fna.gz
  zcat g.fa.gz > genome.fa; rm g.fa.gz
fi
mkdir -p idx
STAR --runMode genomeGenerate --genomeDir idx --genomeFastaFiles genome.fa --genomeSAindexNbases 14 --runThreadN 8 --outFileNamePrefix idx_
echo INDEX_DONE
