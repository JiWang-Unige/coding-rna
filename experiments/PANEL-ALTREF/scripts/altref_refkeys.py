"""export reference chain keys (strand, exons) per contig for R1 (_refcache) and R2 (altref cache) -> json (ont, generanno python). usage: altref_refkeys.py <key> <altref_prepared_dir> <out_json>"""
import json
import pickle
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'PANEL-P6' / 'scripts'))
import p6_common as P                                      # noqa: E402
key, alt, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
d = {}
for s in P.lengths(key):
    row = {}
    for nm, p in (('R1', P.OUT / '_refcache' / f'ref_{s}.pkl'), ('R2', alt / '_refcache' / f'ref_{s}.pkl')):
        o = pickle.load(open(p, 'rb'))
        row[nm] = sorted([t['strand'], [[a, b] for a, b, _ in t['CDS']]] for t in o['refs'])
    d[s] = row
json.dump(d, open(out, 'w'))
