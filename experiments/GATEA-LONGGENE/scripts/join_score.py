"""Protocol 47 §4-§6: apply the joiner for a (t, delta) grid and score.  CPU only.
usage:
  join_score.py dev   <post_root> <refcache_dir> <runs.jsonl> <res_dir> <dev_split_manifest.json> <out.json>
  join_score.py panel <post_root> <refcache_dir> <runs.jsonl> <res_dir> <panel_totals.json> <out.json> --t T --delta D
post_root/<species>/tau1/<contig>_<strand>.json = baseline genes (exons, log_p); refcache_dir/ref_<contig>.pkl = references.
Exact CDS chain hit; predictions CDS >= 96 bp, unique chains; references unique keys, not CDS-filtered; F1 = 2 tp / (n_pred + n_ref) (report 31 convention, checked against panel_totals.json).
"""
import glob
import json
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

TS = (-1.0, -2.0, -3.0)
DELTAS = (1.0, 2.0, 4.0, 8.0, 16.0, 32.0)
SPAN_BINS = [('<5k', 0, 5000), ('5-10k', 5000, 10000), ('10-20k', 10000, 20000), ('20-50k', 20000, 50000), ('>=50k', 50000, 10**12)]
MIN_BP = 60
ALLOW_MISSING = False


def cds_ok(ex):
    return sum(b - a for a, b in ex) >= 96


def load_base(post_root):
    """-> {seq: {strand: {key_tuple: exons}}}, seq -> species"""
    base, sp_of = defaultdict(dict), {}
    for f in glob.glob(str(Path(post_root) / '*' / 'tau1' / '*.json')):
        p = Path(f)
        sp = p.parents[1].name
        seq, st = p.name[:-5].rsplit('_', 1)
        d = {}
        for g in json.load(open(f))['genes']:
            ex = tuple((int(a), int(b)) for a, b in g['exons'])
            if cds_ok(ex):
                d[ex] = ex
        base[seq][st] = d
        sp_of[seq] = sp
    return base, sp_of


def load_refs(refdir, seqs):
    """-> {seq: [(strand, key_tuple, span)]} unique keys"""
    out = {}
    for s in seqs:
        ref = pickle.load(open(Path(refdir) / f'ref_{s}.pkl', 'rb'))
        seen, rows = set(), []
        for r in ref['refs']:
            ex = tuple(sorted((a, b) for a, b, _ in r['CDS']))
            if (r['strand'], ex) in seen:                # references are not CDS-filtered (report 31 / gatea_prep n_ref)
                continue
            seen.add((r['strand'], ex))
            rows.append((r['strand'], ex, ex[-1][1] - ex[0][0]))
        out[s] = rows
    return out


def load_runs(runs_path, res_dir):
    runs = []
    for l in open(runs_path):
        r = json.loads(l)
        if r['skip']:
            continue
        p = Path(res_dir) / f"{r['id']}.json"
        r['res'] = json.load(open(p))['segs'] if p.exists() else None
        runs.append(r)
    missing = [r['id'] for r in runs if r['res'] is None]
    if missing and not ALLOW_MISSING:                    # hard failure (ChatGPT review R1, D / P1-3): a missing res must not silently fall back to no-join
        raise SystemExit(f'{len(missing)} runs have no res file, e.g. {missing[:3]}')
    return runs


def choose(run, t, delta):
    """-> chosen seg dict or None (no change)"""
    if run['res'] is None:
        return None
    elig = 0
    for i, s in enumerate(run['seams']):
        if s['min_logp'] < t:
            elig |= 1 << i
    best, bv = None, None
    for seg in sorted(run['res'], key=lambda s: (s['joins'], s['mask'])):
        if seg['infeasible'] or (seg['mask'] & ~elig):
            continue
        v = seg['S'] + delta * seg['joins']
        if bv is None or v > bv + 1e-9:
            best, bv = seg, v
    if best is None or best['mask'] == 0:
        return None
    return best


def apply(base, runs, t, delta):
    """-> new prediction {seq: {strand: {key: exons}}} and list of accepted (run, seg)"""
    new = {s: {st: dict(d) for st, d in v.items()} for s, v in base.items()}
    acc = []
    for run in runs:
        seg = choose(run, t, delta)
        if seg is None:
            continue
        lo = run['genes'][0][0][0]
        hi = max(g[-1][1] for g in run['genes'])
        repl = [tuple(tuple(e) for e in c['exons']) for c in seg['chains']]
        repl = [c for c in repl if c[-1][1] > lo and c[0][0] < hi and cds_ok(c)]
        d = new[run['seq']][run['strand']]
        olds = {tuple(tuple(e) for e in g) for g in run['genes']}
        if repl:
            rlo, rhi = min(c[0][0] for c in repl), max(c[-1][1] for c in repl)
            olds |= {k for k in d if k[0][0] < rhi and k[-1][1] > rlo}
        for k in olds:
            d.pop(k, None)
        for c in repl:
            d[c] = c
        acc.append((run, seg))
    return new, acc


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


def counts(pred, refs, keep_ref=None, keep_pred=None):
    """per seq -> (tp, n_pred, n_ref, hit list aligned with refs[seq])"""
    out = {}
    for s, rows in refs.items():
        P = set()
        for st in '+-':
            for k in pred.get(s, {}).get(st, {}):
                if keep_pred is None or keep_pred(s, k):
                    P.add((st, k))
        hits = []
        for i, (st, k, span) in enumerate(rows):
            if keep_ref is not None and not keep_ref(s, k):
                hits.append(None)
                continue
            hits.append((st, k) in P)
        nref = sum(h is not None for h in hits)
        out[s] = (sum(h is True for h in hits), len(P), nref, hits)
    return out


def f1(tp, npred, nref):
    return 200.0 * tp / max(npred + nref, 1)


def pair_labels(acc, refs):
    """for accepted joined seams: same_ref / diff_ref / other, by >= 60 bp CDS overlap with references (descriptive)"""
    c = Counter()
    byseq = defaultdict(list)
    for s, rows in refs.items():
        for st, k, span in rows:
            byseq[(s, st)].append(k)
    for run, seg in acc:
        R = byseq[(run['seq'], run['strand'])]
        for i in range(run['k'] - 1):
            if not (seg['mask'] >> i) & 1:
                continue
            a, b = run['genes'][i], run['genes'][i + 1]
            ra = {j for j, k in enumerate(R) if k[0][0] < a[-1][1] and k[-1][1] > a[0][0] and ov_bp(k, a) >= MIN_BP}
            rb = {j for j, k in enumerate(R) if k[0][0] < b[-1][1] and k[-1][1] > b[0][0] and ov_bp(k, b) >= MIN_BP}
            c['same_ref' if ra & rb else ('diff_ref' if ra and rb else 'other')] += 1
    return dict(c)


def dev_main(argv):
    post, refdir, runs_p, res, split_p, outp = argv
    base, sp_of = load_base(post)
    refs = load_refs(refdir, sorted(base))
    runs = load_runs(runs_p, res)
    blocks = json.load(open(split_p))['blocks']

    def split_of(s, k):
        for b in blocks:
            if b['seqid'] == s and b['start'] <= k[0][0] and k[-1][1] <= b['end']:
                return b['split']
        return 'cross'
    res_ = dict(n_runs=len(runs), n_runs_missing=sum(r['res'] is None for r in runs), grid=[])
    # runs crossing a fit/select/gate block boundary are not applied (protocol 47 §2; review R1, L-3 / P1-4)
    run_split = {r['id']: split_of(r['seq'], [(r['genes'][0][0][0], 0), (0, max(g[-1][1] for g in r['genes']))]) for r in runs}
    res_['n_runs_cross_block'] = sum(v == 'cross' for v in run_split.values())

    def evaluate(subset, t, dl):
        keep = lambda s, k: split_of(s, k) in subset
        b0 = counts(base, refs, keep, keep)
        tp0, np0, nr0 = (sum(v[i] for v in b0.values()) for i in range(3))
        h10_0 = sum(sum(1 for (st, k, sp), h in zip(refs[s], v[3]) if h is True and sp >= 10000) for s, v in b0.items())
        n10 = sum(sum(1 for (st, k, sp), h in zip(refs[s], v[3]) if h is not None and sp >= 10000) for s, v in b0.items())
        base_rec = dict(tp=tp0, n_pred=np0, n_ref=nr0, F1=f1(tp0, np0, nr0), hit10=h10_0, n10=n10)
        if t is None:
            return base_rec, None
        sub_runs = [r for r in runs if run_split[r['id']] in subset]
        new, acc = apply(base, sub_runs, t, dl)
        c = counts(new, refs, keep, keep)
        tp, npr, nr = (sum(v[i] for v in c.values()) for i in range(3))
        h10 = sum(sum(1 for (st, k, sp), h in zip(refs[s], v[3]) if h is True and sp >= 10000) for s, v in c.items())
        return base_rec, dict(subset='+'.join(subset), t=t, delta=dl, n_accepted=len(acc), tp=tp, n_pred=npr, dF1=f1(tp, npr, nr) - f1(tp0, np0, nr0),
                              dhit10=h10 - h10_0, dtp=tp - tp0, dpred=npr - np0)
    res_['base_fit+select'] = evaluate(('fit', 'select'), None, None)[0]
    for t in TS:
        for dl in DELTAS:
            res_['grid'].append(evaluate(('fit', 'select'), t, dl)[1])
    # §4 selection on fit+select
    G = res_['grid']
    ok = [g for g in G if g['dF1'] >= 0 and g['dhit10'] > 0]
    sel = None
    if ok:
        top = max(g['dF1'] for g in ok)
        tied = [g for g in ok if g['dF1'] >= top - 0.05]
        tied.sort(key=lambda g: (-g['dhit10'], g['delta'], g['t']))
        sel = tied[0]
    res_['selected'] = sel
    if sel:
        # DEV-gate evaluated exactly once, for the selected setting only (protocol 47 §4; review R1, L-2 / P0-2)
        res_['base_gate'], gate = evaluate(('gate',), sel['t'], sel['delta'])
        res_['gate'] = gate
        res_['verdict_dev'] = 'PASS' if gate['dF1'] >= -0.1 else 'STOP (gate dF1 < -0.1)'
    else:
        res_['verdict_dev'] = 'STOP (no setting with dF1 >= 0 and dhit10 > 0 on fit+select)'
    json.dump(res_, open(outp, 'w'), indent=1)
    print(json.dumps({k: v for k, v in res_.items() if k != 'grid'}, indent=1))


def panel_eval(base, refs, sp_of, runs, t, dl, boot=0):
    new, acc = apply(base, runs, t, dl) if t is not None else (base, [])
    c0, c1 = counts(base, refs), counts(new, refs)
    sps = sorted(set(sp_of.values()))
    per = {}
    for sp in sps:
        seqs = [s for s in refs if sp_of[s] == sp]
        tp0 = sum(c0[s][0] for s in seqs); np0 = sum(c0[s][1] for s in seqs); nr = sum(c0[s][2] for s in seqs)
        tp1 = sum(c1[s][0] for s in seqs); np1 = sum(c1[s][1] for s in seqs)
        h0 = np.array([h for s in seqs for h in c0[s][3]], bool)
        h1 = np.array([h for s in seqs for h in c1[s][3]], bool)
        span = np.array([sp_ for s in seqs for (st, k, sp_) in refs[s]])
        per[sp] = dict(tp0=tp0, tp1=tp1, n_pred0=np0, n_pred1=np1, n_ref=nr, F1_0=f1(tp0, np0, nr), F1_1=f1(tp1, np1, nr),
                       _h0=h0, _h1=h1, _span=span)
    n10 = sum(int((v['_span'] >= 10000).sum()) for v in per.values())
    r10_0 = 100 * sum(int((v['_h0'] & (v['_span'] >= 10000)).sum()) for v in per.values()) / n10
    r10_1 = 100 * sum(int((v['_h1'] & (v['_span'] >= 10000)).sum()) for v in per.values()) / n10
    med0, med1 = float(np.median([v['F1_0'] for v in per.values()])), float(np.median([v['F1_1'] for v in per.values()]))
    out = dict(t=t, delta=dl, n_accepted=len(acc), recall10_base=r10_0, recall10_join=r10_1, d_recall10=r10_1 - r10_0, n10=n10,
               medianF1_base=med0, medianF1_join=med1, d_medianF1=med1 - med0, n_species_F1_not_lower=sum(v['F1_1'] >= v['F1_0'] for v in per.values()),
               species={sp: {k: v for k, v in d.items() if not k.startswith('_')} for sp, d in per.items()})
    # span-stratified recall
    strat = {}
    for n, a, b in SPAN_BINS:
        m = [(v['_h0'][(v['_span'] >= a) & (v['_span'] < b)], v['_h1'][(v['_span'] >= a) & (v['_span'] < b)]) for v in per.values()]
        nn = sum(len(x) for x, _ in m)
        strat[n] = dict(n=nn, recall0=100 * sum(int(x.sum()) for x, _ in m) / max(nn, 1), recall1=100 * sum(int(y.sum()) for _, y in m) / max(nn, 1))
    out['by_span'] = strat
    out['accepted_pairs'] = pair_labels(acc, refs) if acc else {}
    if boot:
        rng = np.random.default_rng(0)
        d10, dmed = [], []
        idx = {sp: None for sp in per}
        for _ in range(boot):
            f0, f1_, a0, a1, nn = [], [], 0, 0, 0
            for sp, v in per.items():
                ii = rng.integers(0, len(v['_h0']), len(v['_h0']))
                h0, h1, s10 = v['_h0'][ii], v['_h1'][ii], v['_span'][ii] >= 10000
                f0.append(f1(int(h0.sum()), v['n_pred0'], v['n_ref']))
                f1_.append(f1(int(h1.sum()), v['n_pred1'], v['n_ref']))
                a0 += int((h0 & s10).sum()); a1 += int((h1 & s10).sum()); nn += int(s10.sum())
            d10.append(100 * (a1 - a0) / max(nn, 1))
            dmed.append(float(np.median(f1_) - np.median(f0)))
        out['ci95_d_recall10'] = [float(np.quantile(d10, .025)), float(np.quantile(d10, .975))]
        out['ci95_d_medianF1'] = [float(np.quantile(dmed, .025)), float(np.quantile(dmed, .975))]
    return out, per


def panel_main(argv):
    post, refdir, runs_p, res, totals_p, outp = argv[:6]
    t = float(argv[argv.index('--t') + 1]); dl = float(argv[argv.index('--delta') + 1])
    base, sp_of = load_base(post)
    refs = load_refs(refdir, sorted(base))
    runs = load_runs(runs_p, res)
    tot = json.load(open(totals_p))
    main, per = panel_eval(base, refs, sp_of, runs, t, dl, boot=2000)
    check = {sp: (per[sp]['tp0'], per[sp]['n_pred0'], per[sp]['n_ref']) == (tot[sp]['tp'], tot[sp]['n_pred'], tot[sp]['n_ref']) for sp in per}
    main['baseline_matches_panel_totals'] = check
    if not all(check.values()):                          # hard failure (review R1, P1-3)
        raise SystemExit(f'baseline does not reproduce panel_totals: {check}')
    c1 = main['d_recall10'] >= 5 and main['ci95_d_recall10'][0] > 0
    c2 = main['d_medianF1'] >= 0 and main['ci95_d_medianF1'][0] > -0.3
    c3 = main['n_species_F1_not_lower'] >= 7
    main['criteria'] = dict(recall10=c1, medianF1=c2, species=c3)
    main['verdict'] = 'GO' if (c1 and c2 and c3) else 'STOP'
    grid = []
    for tt in TS:
        for dd in DELTAS:
            g, _ = panel_eval(base, refs, sp_of, runs, tt, dd)
            grid.append({k: v for k, v in g.items() if k != 'species'})
    json.dump(dict(selected=main, grid_descriptive=grid, n_runs=len(runs), n_runs_missing=sum(r['res'] is None for r in runs)), open(outp, 'w'), indent=1)
    print(json.dumps({k: v for k, v in main.items() if k not in ('species',)}, indent=1))


if __name__ == '__main__':
    {'dev': dev_main, 'panel': panel_main}[sys.argv[1]](sys.argv[2:])
