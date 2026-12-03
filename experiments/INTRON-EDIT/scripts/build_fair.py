"""INTRON-EDIT protocol 46 section 8.2 (F1 / F2 / F3) window builder (CPU, ont).  New file; build_edits.py / ie_lib.py are only imported.
Every edit of the discovery windows is re-derived from the discovery records themselves (pieces + record text -> del / ins / rep operations in contig coordinates), so the
same samples, the same edit positions and the same filler are re-applied to other window extents; the discovery windows are reproduced byte for byte as a self-check.
usage (ont, generanno python):  build_fair.py SPECIES [--disc DIR] [--out DIR]
Output <out>/windows/<species><tag>/{records.fa, records.upper.fa, manifest.json, samples.tsv}:
  _W45   (F2 Helixer)    all discovery samples x all discovery conditions + sham_ins_16k (S), window = CDS span +- 45,000 bp
  _F     (F1 sham_ins_16k for Tiberius / Carbon-A / T2)   S samples, condition sham_ins_16k only, window +- 20,000 bp
  _FO    (F1 ANNEVO)     S samples: sham_ins_16k + WT / ext_16k at window offsets 5120 / 10240 / 15360 (left end cut, right end filled from the contig; same record length)
  _FZ    (F3 Vipsania frozen / pre)   discovery windows (+- 20,000) = all discovery conditions + sham_ins_16k
The sham_ins_16k edit = the ext_16k filler (full text, 16,000 - L0 bp) inserted at the sham_ins_8k position (rule of sham_ins_8k: upstream flank >= 2 kb from the CDS span, +-100 bp free of reference CDS)."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_lib as E                                              # noqa: E402

OFFSETS = (5120, 10240, 15360)
LINE = 80
FLANK_W45 = 45000


def ops_from_record(w0, pieces, text):
    """discovery record (window start w0 in contig coordinates, pieces, record text) -> edit operations in contig coordinates"""
    ops, pos, pend = [], w0, None
    for st, en, o in pieces:
        if o < 0:
            assert pend is None
            pend = (pos, text[st:en])
            continue
        if pend is not None:
            ins_at, ins_text = pend
            assert ins_at == pos
            if o > pos:
                ops.append(('rep', pos, o, ins_text))
            else:
                ops.append(('ins', pos, ins_text))
            pend = None
        elif o > pos:
            ops.append(('del', pos, o))
        pos = o + (en - st)
    assert pend is None
    return ops, pos


def window_ok(seq):
    return E.NON_ACGT.search(seq) is None


def write_dir(out, samples, order):
    out.mkdir(parents=True, exist_ok=True)
    with open(out / 'records.fa', 'w') as fa, open(out / 'records.upper.fa', 'w') as fu:
        for smp in samples:
            for cond in [c for c in order if c in smp['recs']]:
                r = smp['recs'][cond]
                for f, t in ((fa, r['seq']), (fu, r['seq'].upper())):
                    f.write('>' + r['name'] + '\n')
                    for i in range(0, len(t), LINE):
                        f.write(t[i:i + LINE] + '\n')
    n = 0
    for smp in samples:
        for r in smp['recs'].values():
            del r['seq']
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('species')
    ap.add_argument('--disc', default=str(E.HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT'))
    ap.add_argument('--out', default=str(E.HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT_FAIR'))
    args = ap.parse_args()
    sp = args.species
    d = Path(args.disc) / 'windows' / sp
    man = json.load(open(d / 'manifest.json'))
    names = {r['name'] for s in man['samples'] for r in s['recs'].values()}
    rec = E.read_fasta_subset(d / 'records.fa', names)
    contigs = {s['contig'] for s in man['samples']}
    gen = E.read_fasta_subset(E.P6 / 'genomes' / f'{sp}.nuclear.fa', contigs)
    stats = dict(species=sp, discovery_byte_identical=0, discovery_records=0, w45_ok=0, off_edge=0, off_N=0, off_ok=0, w45_len_min=None)
    W45, F, FO, FZ = [], [], [], []
    w45_info = {}
    order_all = E.L_CONDS + [c for c in E.S_CONDS if c != 'WT'] + ['sham_ins_16k']
    order_fo = ['sham_ins_16k', 'WT_o5120', 'WT_o10240', 'WT_o15360', 'ext_16k_o5120', 'ext_16k_o10240', 'ext_16k_o15360']
    for smp in man['samples']:
        c, (w0, w1) = smp['contig'], smp['win']
        lo, hi = smp['cds_span0']
        g = gen[c]
        ops = {}
        for cond, r in smp['recs'].items():
            pcs = [tuple(p) for p in r['pieces']]
            o, end = ops_from_record(w0, pcs, rec[r['name']])
            assert end == w1
            # self-check: re-applying the operations to the discovery window reproduces the discovery record byte for byte
            t, p2 = E.apply_edits(g[w0:w1], w0, o)
            stats['discovery_records'] += 1
            assert t == rec[r['name']] and [tuple(x) for x in p2] == pcs, r['name']
            stats['discovery_byte_identical'] += 1
            ops[cond] = o
        newrecs = {}
        if smp['set'] == 'S':
            ins8 = next(op for op in ops['sham_ins_8k'])
            full = next(op for op in ops['ext_16k'])
            assert ins8[0] == 'ins' and full[0] == 'ins' and len(full[2]) == 16000 - smp['L0'] and full[2].startswith(ins8[2])
            ops['sham_ins_16k'] = [('ins', ins8[1], full[2])]
        # discovery-extent records with the new condition (FZ keeps every discovery condition; F only the new one)
        fz_recs = {k: dict(name=r['name'], len=r['len'], pieces=r['pieces'], seq=rec[r['name']]) for k, r in smp['recs'].items()}
        if smp['set'] == 'S':
            t, pcs = E.apply_edits(g[w0:w1], w0, ops['sham_ins_16k'])
            nm = f"{smp['id']}_sham_ins_16k"
            fz_recs['sham_ins_16k'] = dict(name=nm, len=len(t), pieces=[list(x) for x in pcs], seq=t)
            FZ.append(dict(smp, recs=fz_recs))
            F.append(dict(smp, recs={'sham_ins_16k': dict(fz_recs['sham_ins_16k'])}))
        else:
            FZ.append(dict(smp, recs=fz_recs))
        # W45: CDS span +- 45,000; at a contig edge the window is shifted inward (same total length); N in the 20-45 kb flank is kept (the whole-genome runs contain N too), flagged
        a0, a1 = lo - FLANK_W45, hi + FLANK_W45
        flag = []
        if a0 < 0:
            a1, a0 = a1 - a0, 0; flag.append('shift')
        if a1 > len(g):
            a0, a1 = max(0, a0 - (a1 - len(g))), len(g); flag.append('shift')
        if a1 - a0 < 2 * FLANK_W45 + (hi - lo):
            flag.append('short')
        if not window_ok(g[a0:a1]):
            flag.append('N')
        for fl in set(flag):
            stats['w45_' + fl] = stats.get('w45_' + fl, 0) + 1
        stats['w45_ok'] += 1
        w45_info[smp['id']] = ','.join(sorted(set(flag)))
        nr = {}
        for cond in list(smp['recs']) + (['sham_ins_16k'] if smp['set'] == 'S' else []):
            t, pcs = E.apply_edits(g[a0:a1], a0, ops[cond])
            nr[cond] = dict(name=f"{smp['id']}_{cond}", len=len(t), pieces=[list(x) for x in pcs], seq=t)
        W45.append(dict(smp, win=[a0, a1], recs=nr))
        # offsets (S only): window [w0+off, w1+off), left end cut, right end filled from the contig
        if smp['set'] == 'S':
            nr = {'sham_ins_16k': dict(fz_recs['sham_ins_16k'])}
            ok = True
            nflag = False
            for off in OFFSETS:
                if w1 + off > len(g):
                    stats['off_edge'] += 1; ok = False; break
                if not window_ok(g[w0 + off:w1 + off]):
                    nflag = True
            if ok and nflag:
                stats['off_N'] += 1           # kept: N only in the filled right end; flagged in the manifest
                smp = dict(smp, off_flag='N')
            if ok:
                stats['off_ok'] += 1
                for off in OFFSETS:
                    for cond in ('WT', 'ext_16k'):
                        t, pcs = E.apply_edits(g[w0 + off:w1 + off], w0 + off, ops[cond])
                        nr[f'{cond}_o{off}'] = dict(name=f"{smp['id']}_{cond}_o{off}", len=len(t), pieces=[list(x) for x in pcs], seq=t)
                FO.append(dict(smp, recs=nr))
    stats['w45_len_min'] = min((r['len'] for s in W45 for r in s['recs'].values()), default=None)
    root = Path(args.out) / 'windows'
    out = {}
    for tag, samples, order in (('_W45', W45, order_all), ('_F', F, ['sham_ins_16k']), ('_FO', FO, order_fo), ('_FZ', FZ, order_all)):
        samples = [dict(s, recs={k: dict(v) for k, v in s['recs'].items()}) for s in samples]
        n = write_dir(root / (sp + tag), samples, order)
        json.dump(dict(stats=stats, w45_rejected=w45_info, samples=samples), open(root / (sp + tag) / 'manifest.json', 'w'))
        with open(root / (sp + tag) / 'samples.tsv', 'w') as f:
            f.write('id\tset\tcontig\tstrand\tref_id\tnex\tL0\twin_len\n')
            for x in samples:
                f.write('\t'.join(map(str, [x['id'], x['set'], x['contig'], x['strand'], x['ref_id'], x['nex'], x['L0'], x['win'][1] - x['win'][0]])) + '\n')
        out[tag] = (len(samples), n)
    print(sp, json.dumps(stats), json.dumps(out), flush=True)


if __name__ == '__main__':
    main()
