"""INTRON-EDIT helixer_mech stage 'subset' (protocol 46 section 7; stdlib + ie_lib, python3.12, ont): + strand samples, S: WT ext_4k ext_8k ext_16k sham_ins_8k, L: WT short_2k
-> $IE_OUT/mech/in/<species>.fa (upper-case windows, same records as windows/<sp>/records.upper.fa) and mech/in/intervals.json (edited intron in RECORD coordinates)."""
import bisect
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_lib as E                                            # noqa: E402

S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']
L_CONDS = ['WT', 'short_2k']


def rec_of(pieces, q):
    """contig base q (0-based) -> record position, or None when deleted"""
    for s, e, o in pieces:
        if o >= 0 and o <= q < o + (e - s):
            return s + (q - o)
    return None


def main():
    out = E.OUT / 'mech' / 'in'
    out.mkdir(parents=True, exist_ok=True)
    iv = {}
    for sp in E.SPECIES:
        man = json.load(open(E.OUT / 'windows' / sp / 'manifest.json'))
        want = {}
        for smp in man['samples']:
            if smp['strand'] != '+':
                continue
            conds = S_CONDS if smp['set'] == 'S' else L_CONDS
            k = smp['intron_idx']
            don, acc = smp['exons'][k][1], smp['exons'][k + 1][0]
            lo, hi = smp['cds_span0']
            for c in conds:
                rec = smp['recs'][c]
                pcs = [tuple(p) for p in rec['pieces']]
                a, b = rec_of(pcs, don - 1), rec_of(pcs, acc)
                assert a is not None and b is not None
                a += 1
                t0, t1 = rec_of(pcs, lo), rec_of(pcs, hi - 1)
                want[rec['name']] = rec
                iv[rec['name']] = dict(sp=sp, sample=smp['id'], set=smp['set'], cond=c, istart=a, iend=b, ilen=b - a, rlen=rec['len'], tlo=t0, thi=t1 + 1)
        seqs = E.read_fasta_subset(E.OUT / 'windows' / sp / 'records.upper.fa', set(want))
        assert set(seqs) == set(want), (sp, len(seqs), len(want))
        with open(out / f'{sp}.fa', 'w') as f:
            for name in sorted(seqs):          # deterministic order
                assert len(seqs[name]) == want[name]['len']
                f.write('>' + name + '\n')
                s = seqs[name]
                for i in range(0, len(s), 80):
                    f.write(s[i:i + 80] + '\n')
        print(sp, len(seqs), 'records')
    json.dump(iv, open(out / 'intervals.json', 'w'))
    from collections import Counter
    print(Counter((v['set'], v['cond']) for v in iv.values()))
    ex = {(v['set'], v['cond']): v['ilen'] for v in iv.values()}
    print(len(iv), 'records;', 'example intron lengths', {k: ex[k] for k in ex})


if __name__ == '__main__':
    main()
