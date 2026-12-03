"""INTRON-EDIT protocol 46 section 8.3 (C1 confirmatory replication) window builder (CPU, ont).  New file; build_edits.py / ie_lib.py are imported, their code is not changed.
usage (ont, generanno python):  build_confirm.py SPECIES [--n 150] [--out DIR]
Sampling = section 2 S-set rules with the seed string 'C|<species>|S' (S set only): 2-6 CDS exons, all introns in [20, 1500) bp, edited intron = middle one ((n_int-1)//2), interior free of any
reference CDS, +-20 kb window inside the contig and N-free, windows of different samples do not overlap, filler = concatenated middles of long introns of other genes (as build_edits.py),
sham site = upstream flank >= 2 kb from the CDS span with +-100 bp free of reference CDS (scan_flank, pad=100).  Conditions: WT, ext_4k, ext_8k, sham_ins_8k, ext_16k, sham_ins_16k (no shuffle).
Output <out>/windows/<species>_C   (+-20 kb; Tiberius, ANNEVO, Carbon-A, T2, Vipsania, GeneCAD, NTv3)   and  <species>_W45  (+-45 kb, Helixer; same samples, same edits;
at a contig edge the window is shifted inward, N in the 20-45 kb flank is kept and flagged; flags in manifest 'w45_flags').
Each dir: records.fa (original case), records.upper.fa, manifest.json, samples.tsv."""
import argparse
import json
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_lib as E                                              # noqa: E402
import build_edits as B                                         # noqa: E402

CONF_CONDS = ['WT', 'ext_4k', 'ext_8k', 'sham_ins_8k', 'ext_16k', 'sham_ins_16k']
FLANK45 = 45000


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('species')
    ap.add_argument('--n', type=int, default=150)
    ap.add_argument('--out', default=str(E.HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT_CONFIRM'))
    args = ap.parse_args()
    sp = args.species
    lengths, seqs, refs, cds_iv = B.load_species(sp)
    pool6 = B.intron_pool(refs, cds_iv, seqs, 6000)
    print(sp, 'source introns >= 6 kb', len(pool6), flush=True)
    rng = random.Random(f'C|{sp}|S')
    cands = [(c, r) for c in refs for r in refs[c]]
    rng.shuffle(cands)
    chosen_win, samples, used_src, rej, n_seen = {}, [], set(), {}, 0
    for c, r in cands:
        if len(samples) >= args.n:
            break
        cds = sorted((a, b) for a, b, _ in r['CDS'])
        nex = len(cds)
        ints = E.introns_of(cds)
        if not (2 <= nex <= 6) or any(e - s >= B.S_MAX_INTRON for s, e in ints) or any(e - s < 20 for s, e in ints):
            continue
        k = (len(ints) - 1) // 2
        s, e = ints[k]
        L0 = e - s
        lo, hi = cds[0][0], cds[-1][1]
        w0, w1 = lo - E.FLANK, hi + E.FLANK
        n_seen += 1

        def rej_(why):
            rej[why] = rej.get(why, 0) + 1
        if w0 < 0 or w1 > len(seqs[c]):
            rej_('edge'); continue
        if cds_iv[c].overlaps(s, e):
            rej_('intron_has_ref_cds'); continue
        if any(w0 < b and a < w1 for a, b in chosen_win.get(c, [])):
            rej_('window_overlap'); continue
        win = seqs[c][w0:w1]
        if not B.clean_nonACGT(win):
            rej_('N'); continue
        n16, n8, n4 = 16000 - L0, 8000 - L0, 4000 - L0
        shi = B.scan_flank(r['strand'], lo, hi, w0, w1, 0, cds_iv[c], pad=100)
        if shi is None:
            rej_('no_sham_site'); continue
        srcs, F = [], ''
        while len(F) < n16:
            src, reused = B.find_source(pool6, used_src | {(x['contig'], x['s'], x['e']) for x in srcs}, 0, rng, None, r['gene_id'], (c, w0, w1))
            if src is None:
                break
            srcs.append(dict(src, reused=reused))
            F += seqs[src['contig']][src['s'] + B.SRC_TRIM:src['e'] - B.SRC_TRIM]
        if len(F) < n16:
            rej_('no_filler_source'); continue
        F = F[:n16]
        assert B.clean_nonACGT(F)
        for x in srcs:
            used_src.add((x['contig'], x['s'], x['e']))
        m = s + L0 // 2
        ops = {'WT': [], 'ext_4k': [('ins', m, F[:n4])], 'ext_8k': [('ins', m, F[:n8])], 'ext_16k': [('ins', m, F)],
               'sham_ins_8k': [('ins', shi[0], F[:n8])], 'sham_ins_16k': [('ins', shi[0], F)]}
        smp = dict(set='S', species=sp, contig=c, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'], exons=cds, nex=nex, intron_idx=k, intron=[s, e], L0=L0,
                   cds_span0=[lo, hi], win=[w0, w1], donor_end=cds[k][1], acceptor_start=cds[k + 1][0], sham=dict(pos0=shi[0], side=shi[1]),
                   source=dict(introns=[[x['contig'], x['s'], x['e'], x['ref'], x['reused']] for x in srcs], len=n16, insert_at0=m, ref=srcs[0]['ref']))
        smp['id'] = f'{sp}_S{len(samples):03d}'
        smp['ops'] = {k_: [list(o) for o in v] for k_, v in ops.items()}
        smp['recs'] = {}
        for cond in CONF_CONDS:
            txt, pieces = E.apply_edits(win, w0, ops[cond])
            smp['recs'][cond] = dict(name=f"{smp['id']}_{cond}", len=len(txt), pieces=pieces, seq=txt)
        samples.append(smp)
        chosen_win.setdefault(c, []).append((w0, w1))
    stats = dict(species=sp, source_pool_6kb=len(pool6), candidates_passing_basic=n_seen, selected=len(samples), rejected=rej, n_requested=args.n)
    print(stats, flush=True)
    # W45 variant of the same samples
    w45 = []
    flags = {}
    for smp in samples:
        c = smp['contig']
        lo, hi = smp['cds_span0']
        g = seqs[c]
        a0, a1 = lo - FLANK45, hi + FLANK45
        fl = []
        if a0 < 0:
            a1, a0 = a1 - a0, 0; fl.append('shift')
        if a1 > len(g):
            a0, a1 = max(0, a0 - (a1 - len(g))), len(g); fl.append('shift')
        if a1 - a0 < 2 * FLANK45 + (hi - lo):
            fl.append('short')
        if not B.clean_nonACGT(g[a0:a1]):
            fl.append('N')
        flags[smp['id']] = ','.join(sorted(set(fl)))
        nr = {}
        for cond in CONF_CONDS:
            txt, pcs = E.apply_edits(g[a0:a1], a0, [tuple(o) for o in smp['ops'][cond]])
            nr[cond] = dict(name=f"{smp['id']}_{cond}", len=len(txt), pieces=pcs, seq=txt)
        w45.append(dict(smp, win=[a0, a1], recs=nr))
    stats['w45_flag_counts'] = {f: sum(1 for v in flags.values() if f in v.split(',')) for f in ('shift', 'short', 'N')}
    root = Path(args.out) / 'windows'
    for tag, sset in (('_C', samples), ('_W45', w45)):
        out = root / (sp + tag)
        out.mkdir(parents=True, exist_ok=True)
        with open(out / 'records.fa', 'w') as fa, open(out / 'records.upper.fa', 'w') as fu:
            for smp in sset:
                for cond in CONF_CONDS:
                    r = smp['recs'][cond]
                    for f, t in ((fa, r['seq']), (fu, r['seq'].upper())):
                        f.write('>' + r['name'] + '\n')
                        for i in range(0, len(t), B.LINE):
                            f.write(t[i:i + B.LINE] + '\n')
        outs = [dict({k_: v for k_, v in x.items() if k_ != 'ops'}, recs={k_: {kk: vv for kk, vv in v.items() if kk != 'seq'} for k_, v in x['recs'].items()}) for x in sset]
        json.dump(dict(stats=stats, w45_flags=flags, samples=outs), open(out / 'manifest.json', 'w'))
        with open(out / 'samples.tsv', 'w') as f:
            f.write('id\tset\tcontig\tstrand\tref_id\tnex\tL0\twin_len\tsource\n')
            for x in sset:
                f.write('\t'.join(map(str, [x['id'], x['set'], x['contig'], x['strand'], x['ref_id'], x['nex'], x['L0'], x['win'][1] - x['win'][0], x['source']['ref']])) + '\n')
        print('wrote', out, len(sset), 'samples', sum(len(x['recs']) for x in sset), 'records', flush=True)


if __name__ == '__main__':
    main()
