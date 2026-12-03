"""Window consistency for GeneCAD on one chromosome (protocol 46 s3 / s8.5): WT-window hit vs whole-chromosome GeneCAD hit on the same references (samples of that contig).
usage (generanno env, ont): ie_genome_gc.py SPECIES CONTIG GENOME_GFF  -> prints and writes results/ntv3_genecad/window_consistency_GeneCAD_<species>_<contig>.json
Reads rows_GeneCAD_<species>.tsv (WT hit per sample) and the discovery manifest."""
import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_score as SC                                         # noqa: E402
M29, S = SC.M29, SC.S

sp, contig, gff = sys.argv[1:4]
man = SC.manifest(sp)
chains = set()
for tx in M29.load_txs(gff, contig):
    ex = [(a, b) for a, b, _ in tx['CDS']]
    if sum(b - a for a, b in ex) >= 96:
        chains.add(M29.key(tx))
ref = {r['id']: r for r in pickle.load(open(S.REFCACHE / f'ref_{contig}.pkl', 'rb'))['refs']}
rows = {}
for l in open(HERE.parent / 'results' / f'rows_GeneCAD_{sp}.tsv').read().splitlines()[1:]:
    s, st, cond, hit = l.split('\t')[:4]
    if cond == 'WT':
        rows[s] = int(hit)
out = []
for smp in man['samples']:
    if smp['contig'] != contig:
        continue
    k = M29.key(ref[smp['ref_id']])
    out.append((smp['id'], smp['set'], rows[smp['id']], int(k in chains)))
n = len(out)
res = dict(species=sp, contig=contig, n=n, wt_window=sum(o[2] for o in out) / n, genome=sum(o[3] for o in out) / n,
           diff_pp=100 * (sum(o[2] for o in out) - sum(o[3] for o in out)) / n,
           discordant_window_only=sum(1 for o in out if o[2] and not o[3]), discordant_genome_only=sum(1 for o in out if o[3] and not o[2]),
           by_set={st: dict(n=sum(1 for o in out if o[1] == st), window=sum(o[2] for o in out if o[1] == st), genome=sum(o[3] for o in out if o[1] == st)) for st in 'LS'})
d = HERE.parent / 'results' / 'ntv3_genecad'
d.mkdir(exist_ok=True)
json.dump(res, open(d / f'window_consistency_GeneCAD_{sp}_{contig}.json', 'w'), indent=1)
print(json.dumps(res))
