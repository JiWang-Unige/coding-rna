"""Check of the section 8.2 / 8.3 windows (CPU).  Same checks as verify_windows.py (start / stop codon, no internal stop, CDS mod 3, CDS unchanged in every condition, edited intron length,
coordinate round trip) with the condition names of the new directories (sham_ins_16k, offset conditions `<cond>_o<offset>`), plus:
  - every original piece of every record equals the genome text at its mapped coordinates (the unedited bases are really the contig's bases),
  - the record length equals the end of the last piece, record starts at the window start (+ offset),
  - sham_ins_16k inserted text = ext_16k inserted text (when both are in the directory) and has length 16,000 - L0; ext_8k / sham_ins_8k texts are prefixes of it,
  - W45 windows: record length >= 90,000 - (deleted bases) for WT; the CDS span +- 45,000 lies in the record unless flagged (shift).
usage: verify_windows2.py SPECIES TAG [--root DIR]      (IE_OUT root default ~/coding-rna/outputs/INTRON-EDIT_FAIR); prints one dict, every key except n / recs must be 0"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ie_lib as E                                              # noqa: E402

CODON = {}
_aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i, _a in enumerate('TCAG'):
    for _j, _b in enumerate('TCAG'):
        for _k, _c in enumerate('TCAG'):
            CODON[_a + _b + _c] = _aa[16 * _i + 4 * _j + _k]
_RC = str.maketrans('ACGT', 'TGCA')


def cds_seq(rec, exons, strand):
    t = ''.join(rec[a:b] for a, b in exons).upper()
    return t.translate(_RC)[::-1] if strand == '-' else t


def inv(pcs, x):
    for st, en, o in pcs:
        if o >= 0 and o <= x < o + (en - st):
            return st + (x - o)
    return None


sp, tag = sys.argv[1], sys.argv[2]
root = Path(sys.argv[sys.argv.index('--root') + 1]) if '--root' in sys.argv else E.HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT_FAIR'
d = root / 'windows' / (sp + tag)
man = json.load(open(d / 'manifest.json'))
recs = E.read_fasta_subset(d / 'records.fa', {r['name'] for s in man['samples'] for r in s['recs'].values()})
gen = E.read_fasta_subset(E.P6 / 'genomes' / f'{sp}.nuclear.fa', {s['contig'] for s in man['samples']})
bad = dict(start=0, stop=0, internal=0, mod3=0, cds_changed=0, intron_len=0, map_roundtrip=0, genome_mismatch=0, len_mismatch=0, filler=0, w45_len=0, n=0, recs=0, upper_mismatch=0)
up = E.read_fasta_subset(d / 'records.upper.fa', {r['name'] for s in man['samples'] for r in s['recs'].values()})
WANT = {'short_2k': 2000, 'short_4k': 4000, 'ext_4k': 4000, 'ext_8k': 8000, 'ext_16k': 16000, 'ext_8k_shuf': 8000}
for s in man['samples']:
    wtname = s['recs'].get('WT', next(iter(s['recs'].values())))['name']
    w0 = s['win'][0]
    c = s['contig']
    bad['n'] += 1
    inserted = {}
    for cond, r in s['recs'].items():
        rec = recs[r['name']]
        bad['upper_mismatch'] += up[r['name']] != rec.upper()
        pcs = [tuple(p) for p in r['pieces']]
        bad['recs'] += 1
        bad['len_mismatch'] += not (len(rec) == r['len'] == pcs[-1][1])
        m = re.match(r'^(.*)_o(\d+)$', cond)
        base, off = (m.group(1), int(m.group(2))) if m else (cond, 0)
        bad['len_mismatch'] += pcs[0][2] != w0 + off
        for st, en, o in pcs:
            if o >= 0:
                bad['genome_mismatch'] += rec[st:en] != gen[c][o:o + en - st]
            else:
                inserted.setdefault(cond, []).append(rec[st:en])
        ex = []
        for a, b in s['exons']:
            ea, eb = inv(pcs, a), inv(pcs, b - 1)
            assert ea is not None and eb is not None and eb - ea == b - 1 - a, (r['name'], a, b)
            ex.append((ea, eb + 1))
        bad['map_roundtrip'] += E.map_chain(pcs, ex) != tuple((a, b) for a, b in s['exons'])
        cs = cds_seq(gen[c], [(a, b) for a, b in s['exons']], s['strand'])        # contig CDS text (original bases)
        c2 = cds_seq(rec, ex, s['strand'])
        if cond == 'WT' or base == 'WT':
            bad['start'] += cs[:3].upper() != 'ATG'
            bad['stop'] += CODON.get(cs[-3:].upper()) != '*'
            bad['mod3'] += len(cs) % 3 != 0
            bad['internal'] += any(CODON.get(cs[i:i + 3].upper()) == '*' for i in range(0, len(cs) - 3, 3))
        bad['cds_changed'] += c2.upper() != cs.upper()
        k = s['intron_idx']
        il = ex[k + 1][0] - ex[k][1]
        bad['intron_len'] += il != WANT.get(base, s['L0'])
        if tag == '_W45' and base == 'WT':
            lo, hi = s['cds_span0']
            bad['w45_len'] += (len(rec) < 2 * 45000 + (hi - lo)) and 'shift' not in (man.get('w45_rejected') or man.get('w45_flags') or {}).get(s['id'], '')
    if 'sham_ins_16k' in inserted:
        f16 = ''.join(inserted['sham_ins_16k'])
        bad['filler'] += len(f16) != 16000 - s['L0']
        for k in ('ext_16k',):
            if k in inserted:
                bad['filler'] += ''.join(inserted[k]) != f16
        for k in ('ext_8k', 'sham_ins_8k'):
            if k in inserted:
                bad['filler'] += not f16.startswith(''.join(inserted[k]))
print(sp, tag, bad)
