"""INTRON-EDIT step 1 (CPU): draw the L / S samples of one species and write the edited windows.
usage (ont, generanno python):  build_edits.py SPECIES [--n 60] [--n-smoke K] [--out DIR]
Rules: docs/review_20261016/46_intron_editing_pilot_protocol.md section 2-3 (written before any tool was run).
Output <out>/<species>/{records.fa (original case), records.upper.fa, manifest.json, samples.tsv}"""
import argparse
import json
import pickle
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ie_lib as E                                              # noqa: E402

L_LO, L_HI = 6000, 20000
S_MAX_INTRON = 1500
KEEP2, KEEP4, SWAPKEEP = 1000, 2000, 1000
SRC_TRIM = 1000
FILLER_MIN_INTRON = 18000        # filler for ext_16k needs a 16 kb middle: intron >= 16 kb + 2 x 1 kb
SHAM_GAP = 2000
STEP = 500
LINE = 80


def load_species(sp):
    lengths = json.load(open(E.HOME / 'coding-rna' / 'data' / 'panel' / 'prepared' / sp / 'lengths.json'))
    seqs = E.read_fasta_subset(E.P6 / 'genomes' / f'{sp}.nuclear.fa', set(lengths))
    refs, cds_iv = {}, {}
    for c in lengths:
        o = pickle.load(open(E.P6 / '_refcache' / f'ref_{c}.pkl', 'rb'))
        assert len(seqs[c]) == int(lengths[c]) == int(o['length']), c
        refs[c] = o['refs']
        iv = []
        for t in list(o['refs']) + list(o['isoforms']):
            iv += [(a, b) for a, b, _ in t['CDS']]
        cds_iv[c] = E.Merged(iv)
    return lengths, seqs, refs, cds_iv


def clean_nonACGT(s):
    return E.NON_ACGT.search(s) is None


def intron_pool(refs, cds_iv, seqs, min_len):
    """introns >= min_len of the primary reference transcripts, interior free of any reference CDS (both strands), middle (ends trimmed by 1 kb) without N"""
    pool = []
    for c, rl in refs.items():
        for r in rl:
            cds = sorted((a, b) for a, b, _ in r['CDS'])
            for s, e in E.introns_of(cds):
                if e - s >= min_len and not cds_iv[c].overlaps(s, e) and clean_nonACGT(seqs[c][s + SRC_TRIM:e - SRC_TRIM]):
                    pool.append(dict(contig=c, s=s, e=e, gene=r['gene_id'], ref=r['id']))
    return pool


def scan_flank(strand, lo, hi, w0, w1, length, cds, gap=SHAM_GAP, pad=0):
    """first segment [p, p+length) in the transcription-upstream flank (then downstream) at distance >= gap from the CDS span, no reference CDS within pad bp -> (p, side) or None"""
    up_left = strand == '+'
    for side in ('up', 'down'):
        left = up_left if side == 'up' else not up_left
        if left:
            p = lo - gap - length
            while p >= w0:
                if not cds.overlaps(p - pad, p + length + pad):
                    return p, side
                p -= STEP
        else:
            p = hi + gap
            while p + length <= w1:
                if not cds.overlaps(p - pad, p + length + pad):
                    return p, side
                p += STEP
    return None


def find_source(pool, used, need, rng, avoid, other_gene, contig_win):
    """random source intron (len >= need) of another gene, not overlapping the sample's window; unused first, reuse flagged"""
    c0, a0, b0 = contig_win
    el = [x for x in pool if x['e'] - x['s'] >= need and x['gene'] != other_gene and not (x['contig'] == c0 and x['s'] < b0 and x['e'] > a0)]
    fresh = [x for x in el if (x['contig'], x['s'], x['e']) not in used]
    if fresh:
        return rng.choice(fresh), False
    return (rng.choice(el), True) if el else (None, False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('species')
    ap.add_argument('--n', type=int, default=60)
    ap.add_argument('--out', default=str(E.OUT / 'windows'))
    ap.add_argument('--tag', default='')
    ap.add_argument('--smoke', action='store_true', help='only WT + short_2k (L) / WT + ext_8k (S) records are kept')
    args = ap.parse_args()
    sp = args.species
    lengths, seqs, refs, cds_iv = load_species(sp)
    pool6 = intron_pool(refs, cds_iv, seqs, 6000)
    poolF = [x for x in pool6 if x['e'] - x['s'] >= FILLER_MIN_INTRON]   # reported only
    print(sp, 'source introns >=6kb', len(pool6), '>=18kb', len(poolF), flush=True)
    chosen_win = {}                                              # contig -> [(w0, w1)]
    samples, stats = [], dict(species=sp, source_pool_6kb=len(pool6), filler_pool_18kb=len(poolF))
    for sset in ('L', 'S'):
        rng = random.Random(f'0|{sp}|{sset}')
        cands = [(c, r) for c in refs for r in refs[c]]
        rng.shuffle(cands)
        used_src, n_ok, n_seen, rej = set(), 0, 0, {}
        for c, r in cands:
            if n_ok >= args.n:
                break
            cds = sorted((a, b) for a, b, _ in r['CDS'])
            nex = len(cds)
            ints = E.introns_of(cds)
            if nex < 2:
                continue
            lo, hi = cds[0][0], cds[-1][1]
            w0, w1 = lo - E.FLANK, hi + E.FLANK
            if sset == 'L':
                lens = [e - s for s, e in ints]
                k = max(range(len(lens)), key=lambda i: (lens[i], -i))
                if not (L_LO <= lens[k] <= L_HI):
                    continue
            else:
                if not (2 <= nex <= 6) or any(e - s >= S_MAX_INTRON for s, e in ints) or any(e - s < 20 for s, e in ints):
                    continue
                k = (len(ints) - 1) // 2
            s, e = ints[k]
            L0 = e - s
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
            if not clean_nonACGT(win):
                rej_('N'); continue
            smp = dict(set=sset, species=sp, contig=c, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'], exons=cds, nex=nex, intron_idx=k, intron=[s, e], L0=L0,
                       cds_span0=[lo, hi], win=[w0, w1], donor_end=cds[k][1], acceptor_start=cds[k + 1][0])
            ops = {'WT': []}
            if sset == 'L':
                D = L0 - 2 * KEEP2
                sh = scan_flank(r['strand'], lo, hi, w0, w1, D, cds_iv[c])
                if sh is None:
                    rej_('no_sham_site'); continue
                src, reused = find_source(pool6, used_src, L0, rng, None, r['gene_id'], (c, w0, w1))
                if src is None:
                    rej_('no_swap_source'); continue
                off = rng.randint(0, (src['e'] - src['s'] - 2 * SRC_TRIM) - (L0 - 2 * SWAPKEEP))
                a0 = src['s'] + SRC_TRIM + off
                text = seqs[src['contig']][a0:a0 + (L0 - 2 * SWAPKEEP)]
                assert len(text) == L0 - 2 * SWAPKEEP and clean_nonACGT(text)
                used_src.add((src['contig'], src['s'], src['e']))
                ops['short_2k'] = [('del', s + KEEP2, e - KEEP2)]
                ops['short_4k'] = [('del', s + KEEP4, e - KEEP4)]
                ops['sham_del'] = [('del', sh[0], sh[0] + D)]
                ops['swap'] = [('rep', s + SWAPKEEP, e - SWAPKEEP, text)]
                smp['sham'] = dict(start0=sh[0], len=D, side=sh[1])
                smp['source'] = dict(contig=src['contig'], intron=[src['s'], src['e']], ref=src['ref'], start0=a0, len=len(text), reused=reused)
            else:
                n4, n8, n16 = 4000 - L0, 8000 - L0, 16000 - L0
                shi = scan_flank(r['strand'], lo, hi, w0, w1, 0, cds_iv[c], pad=100)
                if shi is None:
                    rej_('no_sham_site'); continue
                srcs, F = [], ''
                while len(F) < n16:                                  # filler = middle(s) of long introns of other genes; several distinct sources when one middle is too short
                    src, reused = find_source(pool6, used_src | {(x['contig'], x['s'], x['e']) for x in srcs}, 0, rng, None, r['gene_id'], (c, w0, w1))
                    if src is None:
                        break
                    srcs.append(dict(src, reused=reused))
                    F += seqs[src['contig']][src['s'] + SRC_TRIM:src['e'] - SRC_TRIM]
                if len(F) < n16:
                    rej_('no_filler_source'); continue
                F = F[:n16]
                assert clean_nonACGT(F)
                for x in srcs:
                    used_src.add((x['contig'], x['s'], x['e']))
                F8 = F[:n8]
                sh8 = E.dinuc_shuffle(F8, random.Random(f'0|{sp}|S|{len(chosen_win.get(c, []))}|{r["id"]}'))
                sh8 = ''.join(ch.lower() if F8[i].islower() else ch for i, ch in enumerate(sh8))   # soft-mask pattern kept in place
                m = s + L0 // 2
                ops['ext_4k'] = [('ins', m, F[:n4])]
                ops['ext_8k'] = [('ins', m, F8)]
                ops['ext_16k'] = [('ins', m, F)]
                ops['sham_ins_8k'] = [('ins', shi[0], F8)]
                ops['ext_8k_shuf'] = [('ins', m, sh8)]
                smp['sham'] = dict(pos0=shi[0], side=shi[1], len=n8)
                smp['source'] = dict(introns=[[x['contig'], x['s'], x['e'], x['ref'], x['reused']] for x in srcs], len=n16, insert_at0=m, ref=srcs[0]['ref'])
            smp['recs'] = {}
            idx = sum(1 for x in samples if x['set'] == sset)
            smp['id'] = f'{sp}_{sset}{idx:03d}'
            for cond, o in ops.items():
                txt, pieces = E.apply_edits(win, w0, o)
                smp['recs'][cond] = dict(name=f"{smp['id']}_{cond}", len=len(txt), pieces=pieces, seq=txt)
            samples.append(smp)
            chosen_win.setdefault(c, []).append((w0, w1))
            n_ok += 1
        stats[sset] = dict(candidates_passing_basic=n_seen, selected=n_ok, rejected=rej)
        print(sset, stats[sset], flush=True)
    if args.smoke:
        for smp in samples:
            keep = ('WT', 'short_2k') if smp['set'] == 'L' else ('WT', 'ext_8k')
            smp['recs'] = {k: v for k, v in smp['recs'].items() if k in keep}
    out = Path(args.out) / (sp + args.tag)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / 'records.fa', 'w') as fa, open(out / 'records.upper.fa', 'w') as fu:
        for smp in samples:
            for cond in [c_ for c_ in (E.L_CONDS if smp['set'] == 'L' else E.S_CONDS) if c_ in smp['recs']]:
                r = smp['recs'][cond]
                for f, t in ((fa, r['seq']), (fu, r['seq'].upper())):
                    f.write('>' + r['name'] + '\n')
                    for i in range(0, len(t), LINE):
                        f.write(t[i:i + LINE] + '\n')
    for smp in samples:
        for r in smp['recs'].values():
            del r['seq']
    json.dump(dict(stats=stats, samples=samples), open(out / 'manifest.json', 'w'))
    with open(out / 'samples.tsv', 'w') as f:
        f.write('id\tset\tcontig\tstrand\tref_id\tnex\tL0\twin_len\tsource\n')
        for x in samples:
            f.write('\t'.join(map(str, [x['id'], x['set'], x['contig'], x['strand'], x['ref_id'], x['nex'], x['L0'], x['win'][1] - x['win'][0], x['source']['ref']])) + '\n')
    print('wrote', out, len(samples), 'samples', sum(len(x['recs']) for x in samples), 'records', flush=True)


if __name__ == '__main__':
    main()
