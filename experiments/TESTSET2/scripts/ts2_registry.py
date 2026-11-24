"""TESTSET2: species registry (panel_species.json schema, consumed by the frozen PANEL-PREP / PANEL-P6 code through ts2_common) from results/selection.json.
Resolves the NCBI FTP directory of each assembly (HEAD on md5checksums.txt).   usage: python3 -I ts2_registry.py
"""
import json
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = json.load(open(HERE.parent / 'results' / 'selection.json'))


def ftp_base(acc, name):
    p, num = acc[:3], acc[4:13]
    d = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{p}/{num[0:3]}/{num[3:6]}/{num[6:9]}/"
    stem = f"{acc}_{name.replace(' ', '_')}"
    req = urllib.request.Request(d + stem + '/md5checksums.txt', method='HEAD')
    urllib.request.urlopen(req, timeout=60)
    return d + stem + '/' + stem, stem


rows = []
for i, c in enumerate(S['chosen'], 1):
    base, stem = ftp_base(c['accession'], c['assembly_name'])
    key = '_'.join(c['species'].lower().split()[:2])
    rows.append(dict(order=i, key=key, organism=c['species'], species_taxid=c['species_taxid'], genus=c['genus'], family=c['family'], taxon_order=c['order'],
                     slot=c['slot'], tier=c['tier'], accession=c['accession'], assembly_name=stem.split('_', 2)[2], source=c['source'],
                     assembly_level=c['level'], assembly_date=c['assembly_date'], expected_annotation=c['annotation_name'], annotation_date=c['annotation_date'],
                     annotation_provider=c['annotation_provider'], pcg=c['pcg'], busco_complete=c['busco_complete'],
                     doc10_total_mb=round(c['total_bp'] / 1e6), total_bp=c['total_bp'], genus_exposure=c['genus_exposure'], in_tool_test=c['in_tool_test'],
                     ftp_base=base))
    print(key, base)
json.dump(rows, open(HERE / 'ts2_species.json', 'w'), indent=1)
