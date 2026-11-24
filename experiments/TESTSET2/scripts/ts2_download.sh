#!/bin/bash
# TESTSET2 download (public NCBI FTP, ONE serial curl stream, nice 19; same logic as PANEL-PREP panel_download.sh, which is frozen and hard-wired to data/panel).
# Per assembly: genomic.fna.gz, genomic.gff.gz, protein.faa.gz, assembly_report.txt, assembly_stats.txt, md5checksums.txt, datasets v2 dataset_report.
# md5 checked against NCBI md5checksums.txt (local_md5.txt) + sha256 of every file (local_sha256.txt) + download date.   usage: ts2_download.sh [key ...]
HERE=$(cd "$(dirname "$0")" && pwd)
RAW=$HOME/coding-rna-reorg/data/testset2/raw
mkdir -p "$RAW"
KEYS=${@:-$(python3 -I -c "import json;print(' '.join(s['key'] for s in sorted(json.load(open('$HERE/ts2_species.json')),key=lambda r:r['order'])))")}
for K in $KEYS; do
  read BASE ACC NAME < <(python3 -I -c "import json;s=[x for x in json.load(open('$HERE/ts2_species.json')) if x['key']=='$K'][0];print(s['ftp_base'],s['accession'],s['assembly_name'])")
  D=$RAW/${ACC}_${NAME}; mkdir -p "$D"; DIR=$(dirname "$BASE"); STEM=$(basename "$BASE")
  echo "[$(date -Is)] $K -> $D"
  for SUF in _genomic.fna.gz _genomic.gff.gz _protein.faa.gz _assembly_report.txt _assembly_stats.txt; do
    [ -s "$D/$STEM$SUF" ] || { nice -n 19 curl -fsSL --retry 5 --retry-delay 10 --max-time 7200 -o "$D/$STEM$SUF.part" "$BASE$SUF" && mv -f "$D/$STEM$SUF.part" "$D/$STEM$SUF"; } || echo "[$(date -Is)] $K MISSING $SUF"
  done
  [ -s "$D/md5checksums.txt" ] || curl -fsSL --retry 5 -o "$D/md5checksums.txt" "$DIR/md5checksums.txt"
  [ -s "$D/ncbi_dataset_report.json" ] || curl -fsSL --retry 5 -o "$D/ncbi_dataset_report.json" "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$ACC/dataset_report"
  ( cd "$D"; : > local_md5.txt; ok=1
    for SUF in _genomic.fna.gz _genomic.gff.gz _protein.faa.gz _assembly_report.txt _assembly_stats.txt; do
      F=$STEM$SUF; [ -s "$F" ] || { echo "-  $F  ncbi=-  MISSING" >> local_md5.txt; ok=0; continue; }
      L=$(nice -n 19 md5sum "$F" | cut -d' ' -f1); R=$(grep " \./$F\$" md5checksums.txt | cut -d' ' -f1)
      echo "$L  $F  ncbi=$R  $([ "$L" = "$R" ] && echo OK || echo MISMATCH)" >> local_md5.txt; [ "$L" = "$R" ] || ok=0
    done
    nice -n 19 sha256sum *.gz *.txt ncbi_dataset_report.json 2>/dev/null | grep -v -e local_sha256 -e download_date > local_sha256.txt
    date -Is > download_date.txt; echo "ftp_base=$BASE" >> download_date.txt
    [ $ok = 1 ] && echo "[$(date -Is)] $K md5 OK" || echo "[$(date -Is)] $K md5 MISMATCH_OR_MISSING"
  )
done
echo "[$(date -Is)] ALL_DONE"
