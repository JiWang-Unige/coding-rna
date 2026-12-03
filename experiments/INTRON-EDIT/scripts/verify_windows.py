"""Check of the edited windows (CPU): CDS coordinate convention (1-based inclusive: start codon / no internal stop), CDS unchanged in every condition, edited intron length,
filler / source bookkeeping.  usage: verify_windows.py SPECIES [--tag T]"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ie_lib as E                                              # noqa: E402

CODON = {}
bases = 'TCAG'
aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, a in enumerate(bases):
    for j, b in enumerate(bases):
        for k, c in enumerate(bases):
            CODON[a + b + c] = aa[16 * i + 4 * j + k]
RC = str.maketrans('ACGT', 'TGCA')


def cds_seq(rec, exons, strand):
    s = ''.join(rec[a:b] for a, b in exons).upper()
    return s.translate(RC)[::-1] if strand == '-' else s


def inv(pcs, x):
    """contig base x (0-based) -> record base"""
    for st, en, o in pcs:
        if o >= 0 and o <= x < o + (en - st):
            return st + (x - o)
    return None


sp = sys.argv[1]
tag = sys.argv[sys.argv.index('--tag') + 1] if '--tag' in sys.argv else ''
d = E.OUT / 'windows' / (sp + tag)
man = json.load(open(d / 'manifest.json'))
recs = E.read_fasta_subset(d / 'records.fa', {r['name'] for s in man['samples'] for r in s['recs'].values()})
bad = dict(start=0, stop=0, internal=0, mod3=0, cds_changed=0, intron_len=0, map_roundtrip=0, n=0, recs=0)
for s in man['samples']:
    wt = recs[s['recs']['WT']['name']]
    w0 = s['win'][0]
    cs = cds_seq(wt, [(a - w0, b - w0) for a, b in s['exons']], s['strand'])
    bad['n'] += 1
    bad['start'] += cs[:3] != 'ATG'
    bad['stop'] += CODON.get(cs[-3:]) != '*'
    bad['mod3'] += len(cs) % 3 != 0
    bad['internal'] += any(CODON.get(cs[i:i + 3]) == '*' for i in range(0, len(cs) - 3, 3))
    for cond, r in s['recs'].items():
        rec = recs[r['name']]
        pcs = [tuple(p) for p in r['pieces']]
        assert len(rec) == r['len'] == pcs[-1][1], (r['name'], len(rec), r['len'])
        bad['recs'] += 1
        ex = []
        for a, b in s['exons']:
            ea, eb = inv(pcs, a), inv(pcs, b - 1)
            assert ea is not None and eb is not None and eb - ea == b - 1 - a, (r['name'], a, b)
            ex.append((ea, eb + 1))
        bad['map_roundtrip'] += E.map_chain(pcs, ex) != tuple((a, b) for a, b in s['exons'])
        c2 = cds_seq(rec, ex, s['strand'])
        bad['cds_changed'] += c2 != cs
        k = s['intron_idx']
        il = ex[k + 1][0] - ex[k][1]
        want = {'short_2k': 2000, 'short_4k': 4000, 'ext_4k': 4000, 'ext_8k': 8000, 'ext_16k': 16000, 'ext_8k_shuf': 8000}.get(cond, s['L0'])
        bad['intron_len'] += il != want
print(sp, bad)
