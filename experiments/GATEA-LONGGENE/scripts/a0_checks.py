"""Gate A / protocol 38 §3: A0-1 (recall by longest-intron bin) and A0-4 (window-switch-point enrichment of split breakpoints).  Local CPU only.
Criteria are the ones written in protocol 38 §3 before any result; nothing here changes them.
usage: a0_checks.py <c3_data_root> <out.json> [--a02 <a02_result.json>]
Run with a python that has numpy (the frozen M29 helpers import it), e.g. ~/m42-data/venv/bin/python3.
Window geometry (T2 = pc2 backend, whole contig, origin 0):
  experiments/M34-NTV2-SCALEUP/scripts/m34_backend.py:195-196   locations = [(a, min(a+PC_WIDTH, L)) for a in MF.starts(L, PC_WIDTH, PC_STRIDE)]
  experiments/M32-C1-PLANTCAD2/scripts/pc2_adapter.py:40-41     PC_WIDTH = 8192, PC_STRIDE = 6144
  pipeline/m28/scripts/manifest.py:18-23                         starts(): [0] if L<=width else range(0, L-width+1, stride) + [L-width] if the last start is not L-width
  pipeline/m28/src/m28/contig_emission_lattice.py:13-33          context_segments(): cut between windows i,i+1 = min(b, max(c, (a+b+c+d+2)//4)); nearest centre, ties -> lower window; first cut 0, last cut L
The functions below are verbatim re-implementations of starts/context_segments (the originals import torch/numpy-heavy modules), checked equal on a synthetic case in --selftest.
"""
import glob
import json
import pickle
import random
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import m30_common as M30                                 # noqa: E402,F401
import m29_common as M29                                 # noqa: E402

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
PC_WIDTH, PC_STRIDE = 8192, 6144
BAND = 500
IBINS = [('<1', 0, 1000), ('1-2', 1000, 2000), ('2-4', 2000, 4000), ('4-6', 4000, 6000), ('6-8', 6000, 8000), ('8-12', 8000, 12000), ('12-20', 12000, 20000), ('>=20', 20000, 10**12)]
EXS = [('2', 2, 2), ('3-5', 3, 5), ('6-9', 6, 9), ('>=10', 10, 10**6)]


def starts(length, width=PC_WIDTH, stride=PC_STRIDE):          # manifest.py:18
    if length <= width:
        return [0]
    values = list(range(0, length - width + 1, stride))
    if values[-1] != length - width:
        values.append(length - width)
    return values


def switch_points(L):
    """interior ownership cuts of the pc2 window grid on a contig of length L (context_segments cuts[1:-1])"""
    windows = [(a, min(a + PC_WIDTH, L)) for a in starts(L)]
    cuts = []
    for (a, b), (c, d) in zip(windows, windows[1:]):
        cuts.append(min(b, max(c, (a + b + c + d + 2) // 4)))
    return cuts


def band_cover(lo, hi, cuts):
    """number of integer positions p in (lo, hi) (strictly inside) with |p-cut| <= BAND for some cut"""
    tot, last = 0, lo
    for c in cuts:
        a, b = max(c - BAND, lo + 1), min(c + BAND, hi - 1)
        if b < a:
            continue
        a = max(a, last + 1)
        if b >= a:
            tot += b - a + 1
            last = b
    return tot


def near(p, cuts):
    import bisect
    i = bisect.bisect_left(cuts, p)
    return any(0 <= j < len(cuts) and abs(cuts[j] - p) <= BAND for j in (i - 1, i))


def ibin(x):
    for n, a, b in IBINS:
        if a <= x < b:
            return n


def exbin(n):
    for nm, a, b in EXS:
        if a <= n <= b:
            return nm


def selftest():
    assert starts(8000) == [0] and starts(8192) == [0] and starts(20000) == [0, 6144, 11808]
    assert switch_points(8000) == []
    assert switch_points(1_000_000)[:3] == [7168, 13312, 19456]       # regular grid: 6144*i + 7168
    assert switch_points(20000) == [7168, 13072]                      # last window (11808, 20000) is the irregular one


def run(root):
    post_root = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    rows = []          # dict per reference
    contig_bp = []     # (species, L, n_cuts)
    for sp in CORE10:
        seqs = sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(post_root / sp / 'tau1' / '*.json'))})
        for s in seqs:
            ref = pickle.load(open(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl', 'rb'))
            L = ref['length']
            M29.SEQ2SPECIES[s], M29.LENGTH[s] = sp, L
            cuts = switch_points(L)
            contig_bp.append((sp, L, sum(min(c + BAND, L) - max(c - BAND, 0) + 1 for c in cuts)))
            t2, t2genes = {}, {'+': [], '-': []}
            for st in '+-':
                for g in json.load(open(post_root / sp / 'tau1' / f'{s}_{st}.json'))['genes']:
                    ex = [(int(a), int(b)) for a, b in g['exons']]
                    if sum(b - a for a, b in ex) >= 96:
                        t2.setdefault((s, st, tuple(ex)), 1)
                        t2genes[st].append((ex[0][0], ex[-1][1]))
            ca = {}
            for tx in M29.load_txs(str(root / 'PANEL-P6' / 'carbonA' / sp / s / 'prediction.gff'), s):
                ex = [(a, b) for a, b, _ in tx['CDS']]
                if sum(b - a for a, b in ex) >= 96:
                    ca.setdefault(M29.key(tx), 1)
            for r in ref['refs']:
                Er = sorted((a, b) for a, b, _ in r['CDS'])
                k = M29.key(r)
                row = dict(sp=sp, nex=len(Er), span=Er[-1][1] - Er[0][0], cds=sum(b - a for a, b in Er), hT=k in t2, hC=k in ca,
                           li=max((Er[i + 1][0] - Er[i][1] for i in range(len(Er) - 1)), default=0))
                if row['nex'] >= 2 and row['li'] > 4000 and not row['hT']:
                    lo, hi = Er[0][0], Er[-1][1]
                    bps = []
                    for (gs, ge) in t2genes[r['strand']]:
                        if ge <= lo or gs >= hi:
                            continue
                        for p in (gs, ge):
                            if lo < p < hi:
                                bps.append(p)
                    row.update(bps=len(bps), hits=sum(near(p, cuts) for p in bps), cover=band_cover(lo, hi, cuts) / max(hi - lo - 1, 1),
                               )
                    # random-position control: same number of positions, uniform in (lo,hi), seeded per reference
                    rg = random.Random(f'{s}:{lo}:{hi}:0')
                    row['rnd_hits'] = sum(near(rg.randint(lo + 1, hi - 1), cuts) for _ in bps)
                rows.append(row)
        print(sp, 'done', len(rows), flush=True)
    return rows, contig_bp


def a01(rows):
    out = {}
    def tab(sub):
        t = {}
        for en, a, b in EXS + [('all>=2', 2, 10**6)]:
            t[en] = {}
            for bn, _, _ in IBINS:
                x = [r for r in sub if r['nex'] >= 2 and a <= r['nex'] <= b and ibin(r['li']) == bn]
                n = len(x)
                t[en][bn] = dict(n=n, T2=100 * sum(r['hT'] for r in x) / n if n else None, CA=100 * sum(r['hC'] for r in x) / n if n else None)
        return t
    out['pooled'] = tab(rows)
    out['species'] = {sp: tab([r for r in rows if r['sp'] == sp]) for sp in CORE10}
    # cliff rule: (4-6) minus (2-4)
    def cliff(t):
        res = {}
        for en, d in t.items():
            a, b = d['2-4'], d['4-6']
            if a['n'] < 30 or b['n'] < 30:
                res[en] = dict(note='n<30', n24=a['n'], n46=b['n'])
                continue
            dT, dC = b['T2'] - a['T2'], b['CA'] - a['CA']
            res[en] = dict(d_T2=dT, d_CA=dC, n24=a['n'], n46=b['n'], cliff=(dT <= -15 and dC > -5))
        return res
    out['cliff_pooled'] = cliff(out['pooled'])
    out['cliff_species'] = {sp: cliff(out['species'][sp]) for sp in CORE10}
    return out


def a04(rows, contig_bp, B=2000):
    R = [r for r in rows if 'bps' in r]
    withbp = [r for r in R if r['bps'] > 0]
    def fold(sub):
        nb = sum(r['bps'] for r in sub)
        if not nb:
            return None
        obs = sum(r['hits'] for r in sub) / nb
        exp = sum(r['cover'] * r['bps'] for r in sub) / nb
        rnd = sum(r['rnd_hits'] for r in sub) / nb
        return dict(n_ref=len(sub), n_bp=nb, obs_frac=obs, expected_frac_same_refs=exp, random_in_ref_frac=rnd, fold_vs_expected=obs / exp if exp else None,
                    fold_vs_random=obs / rnd if rnd else None)
    res = dict(n_missed_long_refs=len(R), n_with_internal_breakpoints=len(withbp), n_no_breakpoint=len(R) - len(withbp))
    # uniform-placement expectation on the raw contig grid (band bp / contig length), weighted by breakpoint count per species
    tot_bp = {sp: (sum(L for s, L, c in contig_bp if s == sp), sum(c for s, L, c in contig_bp if s == sp)) for sp in CORE10}
    res['uniform_band_fraction_contig'] = {sp: v[1] / v[0] for sp, v in tot_bp.items()}
    res['uniform_band_fraction_theory'] = (2 * BAND + 1) / PC_STRIDE
    res['pooled'] = fold(withbp)
    rng = random.Random(0)
    fs = []
    for _ in range(B):
        samp = [withbp[rng.randrange(len(withbp))] for _ in withbp]
        f = fold(samp)
        fs.append(f['fold_vs_expected'])
    fs.sort()
    res['pooled']['fold_ci95'] = [fs[int(0.025 * B)], fs[int(0.975 * B) - 1]]
    res['species'] = {}
    for sp in CORE10:
        sub = [r for r in withbp if r['sp'] == sp]
        f = fold(sub)
        if f and len(sub) >= 20:
            rg = random.Random(0)
            v = sorted(fold([sub[rg.randrange(len(sub))] for _ in sub])['fold_vs_expected'] for _ in range(B))
            f['fold_ci95'] = [v[int(0.025 * B)], v[int(0.975 * B) - 1]]
        res['species'][sp] = f
    return res


def main():
    selftest()
    root, outp = Path(sys.argv[1]), sys.argv[2]
    rows, contig_bp = run(root)
    res = dict(n_ref=len(rows), n_ref_cds96=sum(r['cds'] >= 96 for r in rows), A0_1=a01(rows), A0_4=a04(rows, contig_bp))
    if '--a02' in sys.argv:
        res['A0_2'] = json.load(open(sys.argv[sys.argv.index('--a02') + 1]))
    json.dump(res, open(outp, 'w'), indent=1)
    P = res['A0_1']['pooled']['all>=2']
    print({b: (v['n'], round(v['T2'], 1), round(v['CA'], 1)) for b, v in P.items() if v['n']})
    print(json.dumps(res['A0_4']['pooled'], indent=1))


if __name__ == '__main__':
    main()
