"""Cross-repo audit 2026-12-13, task B: how much of T2's long-gene failure is a *split* (one reference cut into >=2 predicted genes),
where the cut sits relative to the reference introns and the pc2 window grid, whether the pieces are "join-ready", and how separable true
split pairs are from true neighbour pairs among adjacent same-strand predicted genes (the false-merge risk of any cross-window joiner).
Descriptive only; reads existing outputs (no training, no new inference). No criteria are changed; nothing here feeds a gate verdict.

Inputs (local copies of ont outputs, as used by a0_checks.py):
  <root>/M34-NTV2-SCALEUP/panel/post_T2/<sp>/tau1/<contig>_<strand>.json   T2 panel prediction (bit-identical to T2 panel, report 43 §4.0)
  <root>/PANEL-P6/_refcache/ref_<contig>.pkl                               references (M26 CDS-evaluable primary transcripts)
usage: split_join_audit.py <c3_data_root> <out.json>
Definitions
  pieces(ref)  = same-strand T2 genes (CDS >= 96 bp) whose CDS overlaps the ref CDS by >= 60 bp (R4 MIN_BP)
  pure split   = ref not exactly hit, >= 2 pieces, and no piece overlaps another same-strand ref by >= 60 bp
  merge-touch  = ref not hit, >= 1 piece that also overlaps another ref by >= 60 bp
  cut          = gap between consecutive pieces (ordered by start); located at the gap midpoint; the ref feature containing the midpoint
                 (intron j with length L_j, or an exon); pieces that overlap each other give 'overlap'
  join-ready   = pure split where every ref junction not containing a cut is present as an intron of some piece, the leftmost piece starts at the ref
                 CDS start and the rightmost ends at the ref CDS end, i.e. only the cut introns themselves would need to be bridged
  adjacent pair= consecutive same-strand T2 genes; same_ref if one ref overlaps both by >= 60 bp, diff_ref if each overlaps a ref and no ref
                 overlaps both, other otherwise
Window grid: pc2 backend, 8,192 / 6,144, nearest-centre ownership (switch_points from a0_checks.py, self-tested there).
"""
import glob
import json
import pickle
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from a0_checks import CORE10, switch_points, selftest   # noqa: E402

MIN_BP = 60
SPAN_BINS = [('<5k', 0, 5000), ('5-10k', 5000, 10000), ('10-20k', 10000, 20000), ('20-50k', 20000, 50000), ('>=50k', 50000, 10**12)]
LI_BINS = [('<2k', 0, 2000), ('2-4k', 2000, 4000), ('4-8k', 4000, 8192), ('8-16k', 8192, 16384), ('>=16k', 16384, 10**12)]
GAP_BINS = [('overlap', -10**12, 1), ('<1k', 1, 1000), ('1-2k', 1000, 2000), ('2-4k', 2000, 4000), ('4-8k', 4000, 8000), ('8-16k', 8000, 16000),
            ('16-32k', 16000, 32000), ('>=32k', 32000, 10**12)]


def binof(x, bins):
    for n, a, b in bins:
        if a <= x < b:
            return n


def ov_bp(e1, e2):
    i = j = tot = 0
    while i < len(e1) and j < len(e2):
        a, b = max(e1[i][0], e2[j][0]), min(e1[i][1], e2[j][1])
        if b > a:
            tot += b - a
        if e1[i][1] < e2[j][1]:
            i += 1
        else:
            j += 1
    return tot


def introns(ex):
    return [(ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)]


class SpanIndex:
    def __init__(self, items):            # items: dicts with lo, hi
        self.items = sorted(items, key=lambda x: x['lo'])
        self.los = [x['lo'] for x in self.items]
        self.maxlen = max((x['hi'] - x['lo'] for x in self.items), default=0)

    def query(self, lo, hi):
        i = bisect_left(self.los, lo - self.maxlen)
        j = bisect_right(self.los, hi)
        return [x for x in self.items[i:j] if x['hi'] > lo and x['lo'] < hi]


def do_contig(sp, s, root):
    ref = pickle.load(open(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl', 'rb'))
    L = ref['length']
    cuts = switch_points(L)
    out_refs, out_pairs = [], []
    preds = {}
    for st in '+-':
        gs = []
        for g in json.load(open(root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2' / sp / 'tau1' / f'{s}_{st}.json'))['genes']:
            ex = [(int(a), int(b)) for a, b in g['exons']]
            if sum(b - a for a, b in ex) >= 96:
                gs.append(dict(ex=ex, lo=ex[0][0], hi=ex[-1][1], logp=g.get('log_p'), gain=g.get('gain'), ints=set(introns(ex))))
        preds[st] = gs
    keys = {st: {tuple(g['ex']) for g in preds[st]} for st in '+-'}
    refs = {'+': [], '-': []}
    for r in ref['refs']:
        Er = sorted((a, b) for a, b, _ in r['CDS'])
        if sum(b - a for a, b in Er) < 96:
            continue
        refs[r['strand']].append(dict(id=r['id'], ex=Er, lo=Er[0][0], hi=Er[-1][1]))
    for st in '+-':
        ridx = SpanIndex(refs[st])
        pidx = SpanIndex(preds[st])
        oidx = SpanIndex(preds['-' if st == '+' else '+'])
        # which refs each prediction overlaps (>= MIN_BP)
        rkeys = {tuple(x['ex']) for x in refs[st]}
        for g in preds[st]:
            g['is_hit'] = tuple(g['ex']) in rkeys
            g['refs'] = [x['id'] for x in ridx.query(g['lo'], g['hi']) if ov_bp(x['ex'], g['ex']) >= MIN_BP]
        for r in refs[st]:
            Er = r['ex']
            if len(Er) < 2:
                continue
            ri = introns(Er)
            li = max(b - a for a, b in ri)
            row = dict(sp=sp, nex=len(Er), span=r['hi'] - r['lo'], li=li, n_long8=sum(b - a >= 8192 for a, b in ri))
            hit = tuple(Er) in keys[st]
            pieces = sorted([g for g in pidx.query(r['lo'], r['hi']) if ov_bp(g['ex'], Er) >= MIN_BP], key=lambda g: (g['lo'], g['hi']))
            if hit:
                row['cat'] = 'hit'
            elif not pieces:
                row['cat'] = 'no_piece'
            elif any(len(set(g['refs']) - {r['id']}) for g in pieces):
                row['cat'] = 'merge_touch'
            elif len(pieces) >= 2:
                row['cat'] = 'split'
            else:
                row['cat'] = 'one_piece_wrong'
            row['n_pieces'] = len(pieces)
            if row['cat'] == 'split':
                cuts_info = []
                cut_introns = set()
                for a, b in zip(pieces, pieces[1:]):
                    gap = b['lo'] - a['hi']
                    mid = (a['hi'] + b['lo']) // 2
                    feat, flen, is_longest = 'exon', 0, False
                    for j, (ia, ib) in enumerate(ri):
                        if ia <= mid < ib:
                            feat, flen, is_longest = 'intron', ib - ia, (ib - ia) == li
                            cut_introns.add((ia, ib))
                            break
                    if mid < r['lo'] or mid >= r['hi']:
                        feat = 'outside'
                    # does the gap (or the overlap point) contain a window switch point?
                    lo_, hi_ = (a['hi'], b['lo']) if gap > 0 else (b['lo'], a['hi'])
                    i0 = bisect_left(cuts, lo_ - 500)
                    near_sw = i0 < len(cuts) and cuts[i0] <= hi_ + 500
                    other_strand_between = gap > 0 and any(o['lo'] >= a['hi'] and o['hi'] <= b['lo'] for o in oidx.query(a['hi'], b['lo']))
                    cuts_info.append(dict(gap=gap, feat=feat, flen=flen, is_longest=is_longest, near_sw=near_sw, opp_between=other_strand_between))
                row['cuts'] = cuts_info
                pint = set().union(*[g['ints'] for g in pieces])
                need = [x for x in ri if x not in cut_introns]
                row['nonbreak_junc_frac'] = sum(x in pint for x in need) / len(need) if need else 1.0
                row['join_ready'] = (all(x in pint for x in need) and pieces[0]['lo'] == r['lo'] and max(g['hi'] for g in pieces) == r['hi']
                                     and all(c['feat'] == 'intron' for c in cuts_info))
                row['ends_ok'] = pieces[0]['lo'] == r['lo'] and max(g['hi'] for g in pieces) == r['hi']
            out_refs.append(row)
        # adjacent same-strand predicted pairs
        P = sorted(preds[st], key=lambda g: (g['lo'], g['hi']))
        for a, b in zip(P, P[1:]):
            ra, rb = set(a['refs']), set(b['refs'])
            lab = 'same_ref' if ra & rb else ('diff_ref' if ra and rb else 'other')
            gap = b['lo'] - a['hi']
            opp = gap > 0 and any(o['lo'] >= a['hi'] and o['hi'] <= b['lo'] for o in oidx.query(a['hi'], b['lo']))
            out_pairs.append(dict(sp=sp, lab=lab, gap=gap, opp=opp, ubp=b['hi'] - a['lo'], hits=int(a['is_hit']) + int(b['is_hit']), lpa=a['logp'], lpb=b['logp'], ga=a['gain'], gb=b['gain'],
                                  na=len(a['ex']), nb=len(b['ex'])))
    return out_refs, out_pairs


def pct(n, d):
    return round(100 * n / d, 2) if d else None


def summarise(R, PR):
    res = {}
    multi = R
    # 1. category shares by span bin and longest-intron bin
    for key, bins, f in (('by_span', SPAN_BINS, 'span'), ('by_longest_intron', LI_BINS, 'li')):
        t = {}
        for n, a, b in bins:
            x = [r for r in multi if a <= r[f] < b]
            c = Counter(r['cat'] for r in x)
            t[n] = dict(n=len(x), **{k: pct(v, len(x)) for k, v in sorted(c.items())})
        res[key] = t
    # 2. split cuts
    S = [r for r in multi if r['cat'] == 'split']
    cuts = [c for r in S for c in r['cuts']]
    res['split_n_refs'] = len(S)
    res['split_n_cuts'] = len(cuts)
    res['cut_feature'] = {k: pct(v, len(cuts)) for k, v in Counter(c['feat'] for c in cuts).items()}
    ic = [c for c in cuts if c['feat'] == 'intron']
    res['cut_in_longest_intron_pct_of_intron_cuts'] = pct(sum(c['is_longest'] for c in ic), len(ic))
    res['cut_intron_len_bins'] = {n: pct(sum(a <= c['flen'] < b for c in ic), len(ic)) for n, a, b in LI_BINS}
    res['cut_gap_bins'] = {n: pct(sum(a <= c['gap'] < b for c in cuts), len(cuts)) for n, a, b in GAP_BINS}
    res['cut_near_switch_pct'] = pct(sum(c['near_sw'] for c in cuts), len(cuts))
    res['cut_opposite_gene_between_pct'] = pct(sum(c['opp_between'] for c in cuts), len(cuts))
    # 3. join-readiness by span
    jr = {}
    for n, a, b in SPAN_BINS:
        x = [r for r in S if a <= r['span'] < b]
        allx = [r for r in multi if a <= r['span'] < b]
        jr[n] = dict(n_split=len(x), join_ready=sum(r['join_ready'] for r in x), ends_ok=sum(r['ends_ok'] for r in x),
                     mean_nonbreak_junc_frac=round(sum(r['nonbreak_junc_frac'] for r in x) / len(x), 3) if x else None,
                     join_ready_pct_of_all_refs_in_bin=pct(sum(r['join_ready'] for r in x), len(allx)),
                     hit_pct=pct(sum(r['cat'] == 'hit' for r in allx), len(allx)))
    res['join_ready_by_span'] = jr
    # 4. adjacent pairs: separability by gap
    pt = {}
    for n, a, b in GAP_BINS:
        x = [p for p in PR if a <= p['gap'] < b]
        c = Counter(p['lab'] for p in x)
        pt[n] = dict(n=len(x), same_ref=c['same_ref'], diff_ref=c['diff_ref'], other=c['other'],
                     same_ref_share_of_labelled=pct(c['same_ref'], c['same_ref'] + c['diff_ref']),
                     same_ref_no_opp=sum(p['lab'] == 'same_ref' and not p['opp'] for p in x),
                     diff_ref_no_opp=sum(p['lab'] == 'diff_ref' and not p['opp'] for p in x))
    res['adjacent_pairs_by_gap'] = pt
    # AUROC of simple scores for same_ref vs diff_ref (descriptive)
    lab = [p for p in PR if p['lab'] in ('same_ref', 'diff_ref')]

    def auroc(score):
        pos = sorted(score(p) for p in lab if p['lab'] == 'same_ref')
        neg = sorted(score(p) for p in lab if p['lab'] == 'diff_ref')
        if not pos or not neg:
            return None
        import bisect
        tot = 0.0
        for v in pos:
            lo = bisect.bisect_left(neg, v)
            hi = bisect.bisect_right(neg, v)
            tot += lo + 0.5 * (hi - lo)
        return round(tot / (len(pos) * len(neg)), 4)
    res['auroc_same_vs_diff'] = dict(n_same=sum(p['lab'] == 'same_ref' for p in lab), n_diff=sum(p['lab'] == 'diff_ref' for p in lab),
                                     neg_gap=auroc(lambda p: -p['gap']),
                                     neg_gap_and_no_opp=auroc(lambda p: -p['gap'] - (10**9 if p['opp'] else 0)),
                                     min_logp=auroc(lambda p: min(p['lpa'], p['lpb'])),
                                     neg_min_exons=auroc(lambda p: -min(p['na'], p['nb'])))
    # operating points of a simple candidate rule for a join re-decoder: no opposite-strand gene in the gap, 1 kb <= gap < Gmax, min(log_p) < t
    # precision is against labelled pairs only (same_ref vs diff_ref); 'other' pairs (no ref) are reported as extra load; bp = union span to re-encode
    ops = []
    n_same_all = sum(p['lab'] == 'same_ref' for p in PR)
    for gmax in (8000, 16000, 32000):
        for t in (-0.5, -1.0, -2.0, -5.0, 0.0001):
            x = [p for p in PR if not p['opp'] and 1000 <= p['gap'] < gmax and min(p['lpa'], p['lpb']) < t]
            c = Counter(p['lab'] for p in x)
            ops.append(dict(gap_max=gmax, logp_lt=t, n=len(x), same=c['same_ref'], diff=c['diff_ref'], other=c['other'],
                            precision_labelled=pct(c['same_ref'], c['same_ref'] + c['diff_ref']), recall_same=pct(c['same_ref'], n_same_all),
                            diff_exact_hits_at_risk=sum(p['hits'] for p in x if p['lab'] == 'diff_ref'),
                            mbp_union=round(sum(p['ubp'] for p in x) / 1e6, 1)))
    res['join_rule_operating_points'] = ops
    big = [r for r in R if r['span'] >= 10000]
    res['ge10k'] = dict(n=len(big), hit_pct=pct(sum(r['cat'] == 'hit' for r in big), len(big)), split_pct=pct(sum(r['cat'] == 'split' for r in big), len(big)),
                        join_ready_pct=pct(sum(r['cat'] == 'split' and r['join_ready'] for r in big), len(big)))
    res['all_multi'] = dict(n=len(R), hit=sum(r['cat'] == 'hit' for r in R), join_ready=sum(r['cat'] == 'split' and r['join_ready'] for r in R),
                            split=sum(r['cat'] == 'split' for r in R))
    lp = sorted(min(p['lpa'], p['lpb']) for p in PR if p['lab'] == 'same_ref')
    lq = sorted(min(p['lpa'], p['lpb']) for p in PR if p['lab'] == 'diff_ref')
    q = lambda v, f: round(v[int(f * (len(v) - 1))], 3) if v else None
    res['min_logp_quantiles'] = dict(same_ref={f: q(lp, f) for f in (0.1, 0.25, 0.5, 0.75, 0.9)}, diff_ref={f: q(lq, f) for f in (0.1, 0.25, 0.5, 0.75, 0.9)})
    return res


def main():
    selftest()
    root, outp = Path(sys.argv[1]), Path(sys.argv[2])
    post = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    R, PR = [], []
    for sp in CORE10:
        seqs = sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(post / sp / 'tau1' / '*.json'))})
        for s in seqs:
            a, b = do_contig(sp, s, root)
            R += a
            PR += b
        print(sp, len(R), len(PR), flush=True)
    res = dict(n_multi_exon_refs=len(R), n_adjacent_pairs=len(PR), pooled=summarise(R, PR),
               species={sp: summarise([r for r in R if r['sp'] == sp], [p for p in PR if p['sp'] == sp]) for sp in CORE10})
    json.dump(res, open(outp, 'w'), indent=1)
    print(json.dumps(res['pooled'], indent=1))


if __name__ == '__main__':
    main()
