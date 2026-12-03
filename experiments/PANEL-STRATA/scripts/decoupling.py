"""Report 44: local vs global decoupling (descriptive; criteria fixed in docs/review_20261016/44 §3 before any result).
Stage 1 (ont, generanno python, reads predictions):  decoupling.py extract <out_dir> [--procs 4]   -> <out_dir>/decoupling_rows.json.gz
Stage 2 (numpy only):                                decoupling.py analyze <out_dir>               -> decoupling.json + decoupling_tables.md
"""
import gzip
import json
import pickle
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TOOLS = ['T2', 'Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'CarbonA_filt', 'Vipsania_ft', 'Vipsania_pre']
INTB = [('<1kb', 0, 1000), ('1-2kb', 1000, 2000), ('2-4kb', 2000, 4000), ('4-6kb', 4000, 6000), ('6-8kb', 6000, 8000), ('8-12kb', 8000, 12000), ('12-20kb', 12000, 20000), ('>=20kb', 20000, 10**12)]
EXB = [('2', 2, 3), ('3-5', 3, 6), ('6-9', 6, 10), ('10-19', 10, 20), ('20+', 20, 10**6)]
SPANB = [('<2kb', 0, 2000), ('2-5kb', 2000, 5000), ('5-10kb', 5000, 10000), ('10-20kb', 10000, 20000), ('20-50kb', 20000, 50000), ('>=50kb', 50000, 10**12)]


def binidx(v, bins):
    for i, (_, a, b) in enumerate(bins):
        if a <= v < b:
            return i
    raise ValueError(v)


# ------------------------------------------------------------------ stage 1
def do_species(sp):
    import panel_strata as PS
    P, M29, R4 = PS.P, PS.M29, PS.R4
    from collections import defaultdict as dd
    out = []
    for s in P.lengths(sp):
        ref = pickle.load(open(P.OUT / '_refcache' / f'ref_{s}.pkl', 'rb'))
        M29.SEQ2SPECIES[s], M29.LENGTH[s] = sp, ref['length']
        chains = {t: PS.load_chains(t, sp, s) for t in TOOLS}
        idx = {t: R4.Index(list(chains[t].values())) for t in TOOLS}
        jset, sset, eset = {}, {}, {}
        for t in TOOLS:
            J, S, E = set(), set(), set()
            for c in chains[t].values():
                ex = sorted(c['exons'])
                st = c['strand']
                for i in range(len(ex) - 1):
                    J.add((st, ex[i][1], ex[i + 1][0]))
                S.add((st, ex[0][0] if st == '+' else ex[-1][1]))
                E.add((st, ex[-1][1] if st == '+' else ex[0][0]))
            jset[t], sset[t], eset[t] = J, S, E
        iso = dd(set)
        for t in ref['isoforms']:
            iso[t['gene_id']].add(M29.key(t))
        ref_index = R4.Index([dict(strand=t['strand'], exons=[(a, b) for a, b, _ in t['CDS']], id=t['id']) for t in ref['refs']])
        for r in ref['refs']:
            Er = sorted((a, b) for a, b, _ in r['CDS'])
            if len(Er) < 2:
                continue
            k = M29.key(r)
            st = r['strand']
            introns = [(st, Er[i][1], Er[i + 1][0]) for i in range(len(Er) - 1)]
            ilen = [Er[i + 1][0] - Er[i][1] for i in range(len(Er) - 1)]
            sc = (st, Er[0][0] if st == '+' else Er[-1][1])
            ec = (st, Er[-1][1] if st == '+' else Er[0][0])
            row = dict(sp=sp, nex=len(Er), span=Er[-1][1] - Er[0][0], il=ilen, t={})
            for t in TOOLS:
                jh = [1 if x in jset[t] else 0 for x in introns]
                sh, eh = int(sc in sset[t]), int(ec in eset[t])
                hit = int(k in chains[t])
                cat = 'hit' if hit else None
                if not hit and all(jh) and sh and eh:
                    cat = PS.classify(r, k, Er, idx[t], chains[t], ref_index, iso[r['gene_id']])
                row['t'][t] = [hit, sh, eh, jh, cat]
            out.append(row)
        print(sp, s, 'done', len(out), flush=True)
    return sp, out


def extract(out):
    out.mkdir(parents=True, exist_ok=True)
    import panel_strata as PS
    procs = int(sys.argv[sys.argv.index('--procs') + 1]) if '--procs' in sys.argv else 4
    with Pool(min(procs, 4)) as pool:
        res = pool.map(do_species, PS.CORE10, chunksize=1)
    with gzip.open(out / 'decoupling_rows.json.gz', 'wt') as f:
        json.dump(dict(tools=TOOLS, species=PS.CORE10, rows={sp: rows for sp, rows in res}), f)
    print('wrote', out / 'decoupling_rows.json.gz')


# ------------------------------------------------------------------ stage 2
def analyze(R):
    import numpy as np
    D = json.load(gzip.open(R / 'decoupling_rows.json.gz', 'rt'))
    SPEC = D['species']
    rows = [r for sp in SPEC for r in D['rows'][sp]]
    G = len(rows)
    spi = np.array([SPEC.index(r['sp']) for r in rows])
    nex = np.array([r['nex'] for r in rows])
    span = np.array([r['span'] for r in rows])
    li = np.array([max(r['il']) for r in rows])
    lib = np.array([binidx(v, INTB) for v in li])
    exb = np.array([binidx(v, EXB) for v in nex])
    spb = np.array([binidx(v, SPANB) for v in span])
    nint = np.array([len(r['il']) for r in rows])
    NB = len(INTB)
    ib = np.zeros((G, NB))                                  # introns per length-bin per gene
    for g, r in enumerate(rows):
        for L in r['il']:
            ib[g, binidx(L, INTB)] += 1
    short = lib <= 1
    long_ = lib >= 5
    res = dict(n_multiexon_ref=G, per_species_n=dict(zip(SPEC, np.bincount(spi, minlength=len(SPEC)).tolist())),
               n_by_longest_intron_bin={INTB[i][0]: int((lib == i).sum()) for i in range(NB)}, tools={})
    T = {}
    for t in TOOLS:
        hit = np.array([r['t'][t][0] for r in rows], float)
        sh = np.array([r['t'][t][1] for r in rows], float)
        eh = np.array([r['t'][t][2] for r in rows], float)
        jh = np.zeros((G, NB))
        for g, r in enumerate(rows):
            for L, h in zip(r['il'], r['t'][t][3]):
                if h:
                    jh[g, binidx(L, INTB)] += 1
        lc = np.array([1.0 if (all(r['t'][t][3]) and r['t'][t][1] and r['t'][t][2]) else 0.0 for r in rows])
        cat = [r['t'][t][4] for r in rows]
        T[t] = dict(hit=hit, sh=sh, eh=eh, jh=jh, lc=lc, miss=lc * (1 - hit), cat=cat)

    def exp_gene(tt, w):
        """expected per-gene E (length-dependent r_j) and E0 under weights w."""
        den = w.sum()
        rs, re = (w * tt['sh']).sum() / den, (w * tt['eh']).sum() / den
        N, H = (w[:, None] * ib).sum(0), (w[:, None] * tt['jh']).sum(0)
        rj = np.where(N > 0, H / np.maximum(N, 1), 1.0)
        rj = np.clip(rj, 1e-9, 1)
        E = rs * re * np.exp(ib @ np.log(rj))
        r0 = H.sum() / N.sum()
        E0 = rs * re * np.exp(nint * np.log(max(r0, 1e-9)))
        return E, E0, rs, re, rj, r0

    LAY = 5                                                   # layers: 8 bins + '>=8kb' + '<2kb' (idx 8, 9)
    gid_base = spi * NB + lib
    ns = len(SPEC)

    def species_mean(vals, w, mask_layers):
        """vals per gene; species-equal mean of species-level weighted mean within each layer (list of boolean masks)."""
        out = []
        for m in mask_layers:
            num = np.bincount(spi[m], weights=(w * vals)[m], minlength=ns)
            den = np.bincount(spi[m], weights=w[m], minlength=ns)
            ok = den > 0
            out.append(float((num[ok] / den[ok]).mean()) if ok.any() else float('nan'))
        return np.array(out)

    layers = [lib == i for i in range(NB)] + [long_, short]
    LNAMES = [b[0] for b in INTB] + ['>=8kb', '<2kb']

    def stat(tt, w):
        E, E0, *_ = exp_gene(tt, w)
        d = species_mean(tt['hit'] - E, w, layers) * 100
        d0 = species_mean(tt['hit'] - E0, w, layers) * 100
        # pooled assembly failure rates for long / short layers
        fr = []
        for m in (long_, short):
            a, b = (w * tt['miss'])[m].sum(), (w * tt['lc'])[m].sum()
            fr.append(100 * a / b if b > 0 else float('nan'))
        return d, d0, fr[0] - fr[1]

    # point estimates
    one = np.ones(G)
    for t in TOOLS:
        tt = T[t]
        E, E0, rs, re, rj, r0 = exp_gene(tt, one)
        d, d0, _ = stat(tt, one)
        out = dict(r_start=100 * rs, r_stop=100 * re, r_j_by_intron_len={INTB[i][0]: 100 * rj[i] for i in range(NB)}, r_j_all=100 * r0,
                   n_introns_by_len={INTB[i][0]: int(ib[:, i].sum()) for i in range(NB)})
        out['obs_recall_pooled_all'] = 100 * tt['hit'].mean()
        out['lc_rate_all'] = 100 * tt['lc'].mean()

        def layer_tab(masks, names):
            tab = {}
            for nm, m in zip(names, masks):
                n = int(m.sum())
                nlc = int(tt['lc'][m].sum())
                nm_ = int(tt['miss'][m].sum())
                tab[nm] = dict(n=n, recall=100 * tt['hit'][m].mean() if n else None, lc_n=nlc, lc_rate=100 * nlc / n if n else None,
                               fail_n=nm_, fail_rate=100 * nm_ / nlc if nlc else None,
                               obs_minus_exp_pooled=100 * (tt['hit'][m] - E[m]).mean() if n else None, exp_pooled=100 * E[m].mean() if n else None,
                               obs_minus_exp0_pooled=100 * (tt['hit'][m] - E0[m]).mean() if n else None)
                # per-species failure rate
                ps = {}
                for si, sp in enumerate(SPEC):
                    mm = m & (spi == si)
                    a, b = int(tt['miss'][mm].sum()), int(tt['lc'][mm].sum())
                    ps[sp] = dict(n=int(mm.sum()), lc_n=b, fail_rate=100 * a / b if b else None)
                tab[nm]['per_species'] = ps
                # error types among LC-misses
                tab[nm]['fail_types'] = dict(Counter(c for c, mk in zip(tt['cat'], tt['miss'][:]) if False))
            return tab
        out['by_longest_intron'] = layer_tab([lib == i for i in range(NB)], [b[0] for b in INTB])
        out['layers'] = layer_tab([long_, short], ['>=8kb', '<2kb'])
        out['by_exons'] = layer_tab([exb == i for i in range(len(EXB))], [b[0] for b in EXB])
        out['by_span'] = layer_tab([spb == i for i in range(len(SPANB))], [b[0] for b in SPANB])
        # error types among assembly failures, by layer
        ft = {}
        for nm, m in (('>=8kb', long_), ('<2kb', short), ('all', np.ones(G, bool))):
            c = Counter(tt['cat'][g] for g in np.nonzero(m & (tt['miss'] > 0))[0])
            ft[nm] = dict(c)
        out['fail_types'] = ft
        out['obs_minus_exp_species_equal'] = dict(zip(LNAMES, d.tolist()))
        out['obs_minus_exp0_species_equal'] = dict(zip(LNAMES, d0.tolist()))
        fr_l = out['layers']['>=8kb']['fail_rate']
        fr_s = out['layers']['<2kb']['fail_rate']
        out['fail_rate_diff_long_minus_short'] = (fr_l - fr_s) if (fr_l is not None and fr_s is not None) else None
        res['tools'][t] = out

    # bootstrap
    B = 2000
    rng = np.random.default_rng(0)
    idx_by_sp = [np.nonzero(spi == s)[0] for s in range(ns)]
    W = np.zeros((B, G), np.float32)
    for b in range(B):
        for s in range(ns):
            n = len(idx_by_sp[s])
            W[b, idx_by_sp[s]] = np.bincount(rng.integers(0, n, n), minlength=n)
    for t in TOOLS:
        tt = T[t]
        D_, D0_, F_ = [], [], []
        for b in range(B):
            d, d0, f = stat(tt, W[b].astype(float))
            D_.append(d); D0_.append(d0); F_.append(f)
        D_, D0_, F_ = np.array(D_), np.array(D0_), np.array(F_)
        ci = lambda x: [float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))]
        res['tools'][t]['bootstrap'] = dict(
            obs_minus_exp_ci={LNAMES[i]: ci(D_[:, i]) for i in range(len(LNAMES))},
            obs_minus_exp0_ci={LNAMES[i]: ci(D0_[:, i]) for i in range(len(LNAMES))},
            fail_rate_diff_ci=ci(F_))
        print(t, 'bootstrap done', flush=True)
    # verdicts
    for t in TOOLS:
        o = res['tools'][t]
        pt = o['obs_minus_exp_species_equal']['>=8kb']
        ci_ = o['bootstrap']['obs_minus_exp_ci']['>=8kb']
        c1 = bool(pt <= -10 and ci_[1] < 0)
        L, S = o['layers']['>=8kb'], o['layers']['<2kb']
        evaluable = L['lc_n'] >= 30 and S['lc_n'] >= 30
        c2 = bool(evaluable and o['fail_rate_diff_long_minus_short'] >= 15)
        o['verdict'] = dict(beyond_cumulative=c1, decoupling=c2, decoupling_evaluable=evaluable)
    (R / 'decoupling.json').write_text(json.dumps(res, indent=1))
    make_md(res, R / 'decoupling_tables.md')
    print('wrote decoupling.json / decoupling_tables.md')


def f(x, d=1):
    return 'NA' if x is None or x != x else f'{x:.{d}f}'


def make_md(res, path):
    T = list(res['tools'])
    o = []
    A = o.append
    A(f"# 报告 44 结果表（decoupling.py 生成；多外显子参考 n = {res['n_multiexon_ref']}）\n")
    A('最长内含子箱 n：' + '，'.join(f'{k} {v}' for k, v in res['n_by_longest_intron_bin'].items()) + '\n')
    A('## 1. start / stop 整体召回（%）与 junction 精确召回（%）按内含子自身长度箱\n')
    A('| 工具 | start | stop | ' + ' | '.join(b[0] for b in INTB) + ' | 全部 |')
    A('|' + '---|' * (4 + len(INTB)))
    for t in T:
        x = res['tools'][t]
        A(f"| {t} | {f(x['r_start'])} | {f(x['r_stop'])} | " + ' | '.join(f(x['r_j_by_intron_len'][b[0]]) for b in INTB) + f" | {f(x['r_j_all'])} |")
    A('\n内含子数：' + '，'.join(f"{k} {v}" for k, v in res['tools'][T[0]]['n_introns_by_len'].items()) + '\n')
    A('## 2. 按最长内含子箱：局部完整率 LC（占该箱参考 %）/ 精确链召回 / 组装失败率 P(未命中|LC)（LC 数）\n')
    for key, title, names in (('by_longest_intron', '最长内含子', [b[0] for b in INTB]), ('by_exons', '外显子数', [b[0] for b in EXB]), ('by_span', 'CDS 跨度', [b[0] for b in SPANB])):
        A(f'### 2.{["by_longest_intron","by_exons","by_span"].index(key)+1} 按{title}\n')
        for lab, fld in (('LC 率 %', 'lc_rate'), ('精确链召回 %', 'recall'), ('组装失败率 %（括号为 LC 参考数）', 'fail_rate')):
            A(f'**{lab}**\n')
            A('| 工具 | ' + ' | '.join(names) + ' |')
            A('|' + '---|' * (1 + len(names)))
            for t in T:
                cells = []
                for nm in names:
                    c = res['tools'][t][key][nm]
                    cells.append(f(c[fld]) + (f" ({c['lc_n']})" if fld == 'fail_rate' else ''))
                A(f'| {t} | ' + ' | '.join(cells) + ' |')
            A('')
    A('## 3. 两个层：最长内含子 <2 kb 与 ≥8 kb\n')
    A('| 工具 | 层 | n | 召回 % | LC 率 % | LC 数 | 组装失败率 % | 失败 − 差 (长−短) [bootstrap 95% CI] |')
    A('|---|---|---|---|---|---|---|---|')
    for t in T:
        x = res['tools'][t]
        for nm in ('<2kb', '>=8kb'):
            c = x['layers'][nm]
            extra = ''
            if nm == '>=8kb':
                lo, hi = x['bootstrap']['fail_rate_diff_ci']
                extra = f"{f(x['fail_rate_diff_long_minus_short'])} [{f(lo)}, {f(hi)}]"
            A(f"| {t} | {nm} | {c['n']} | {f(c['recall'])} | {f(c['lc_rate'])} | {c['lc_n']} | {f(c['fail_rate'])} | {extra} |")
    A('\n## 4. 累积效应检验：观察召回 − 期望召回（点，物种等权平均；[bootstrap 95% CI]；期望按内含子长度分箱的 r_j）\n')
    LN = [b[0] for b in INTB] + ['>=8kb']
    A('| 工具 | ' + ' | '.join(LN) + ' |')
    A('|' + '---|' * (1 + len(LN)))
    for t in T:
        x = res['tools'][t]
        A(f'| {t} | ' + ' | '.join(f"{f(x['obs_minus_exp_species_equal'][n])} [{f(x['bootstrap']['obs_minus_exp_ci'][n][0])}, {f(x['bootstrap']['obs_minus_exp_ci'][n][1])}]" for n in LN) + ' |')
    A('\n对照：不分内含子长度的 r_j（E0）\n')
    A('| 工具 | ' + ' | '.join(LN) + ' |')
    A('|' + '---|' * (1 + len(LN)))
    for t in T:
        x = res['tools'][t]
        A(f'| {t} | ' + ' | '.join(f"{f(x['obs_minus_exp0_species_equal'][n])} [{f(x['bootstrap']['obs_minus_exp0_ci'][n][0])}, {f(x['bootstrap']['obs_minus_exp0_ci'][n][1])}]" for n in LN) + ' |')
    A('\n观察、期望的基因池化均值（%）：最长内含子 ≥8 kb 与 <2 kb 层\n')
    A('| 工具 | ≥8kb 观察 | ≥8kb 期望 E | ≥8kb 观察−E（池化） | <2kb 观察 | <2kb 期望 E | <2kb 观察−E（池化） |')
    A('|---|---|---|---|---|---|---|')
    for t in T:
        a, b = res['tools'][t]['layers']['>=8kb'], res['tools'][t]['layers']['<2kb']
        A(f"| {t} | {f(a['recall'])} | {f(a['exp_pooled'])} | {f(a['obs_minus_exp_pooled'])} | {f(b['recall'])} | {f(b['exp_pooled'])} | {f(b['obs_minus_exp_pooled'])} |")
    A('\n## 5. 组装失败的错误类型（LC 且未命中的参考，计数）\n')
    for lay in ('<2kb', '>=8kb', 'all'):
        A(f'**{lay}**\n')
        cats = sorted({c for t in T for c in res['tools'][t]['fail_types'][lay]})
        A('| 工具 | ' + ' | '.join(cats) + ' |')
        A('|' + '---|' * (1 + len(cats)))
        for t in T:
            ft = res['tools'][t]['fail_types'][lay]
            A(f'| {t} | ' + ' | '.join(str(ft.get(c, 0)) for c in cats) + ' |')
        A('')
    A('## 6. 预写判读\n')
    A('| 工具 | ≥8kb obs−E（物种等权） | CI | 条件1 超出累积 | 长层失败率 | 短层失败率 | 差 | 条件2 脱耦 | 可评估 |')
    A('|---|---|---|---|---|---|---|---|---|')
    for t in T:
        x = res['tools'][t]
        v = x['verdict']
        A(f"| {t} | {f(x['obs_minus_exp_species_equal']['>=8kb'])} | [{f(x['bootstrap']['obs_minus_exp_ci']['>=8kb'][0])}, {f(x['bootstrap']['obs_minus_exp_ci']['>=8kb'][1])}] | {v['beyond_cumulative']} | {f(x['layers']['>=8kb']['fail_rate'])} | {f(x['layers']['<2kb']['fail_rate'])} | {f(x['fail_rate_diff_long_minus_short'])} | {v['decoupling']} | {v['decoupling_evaluable']} |")
    A('\n## 7. 逐物种组装失败率（%，LC 数）：最长内含子 ≥8 kb 层 / <2 kb 层\n')
    spl = list(res['per_species_n'])
    for lay in ('>=8kb', '<2kb'):
        A(f'**{lay}**\n')
        A('| 工具 | ' + ' | '.join(spl) + ' |')
        A('|' + '---|' * (1 + len(spl)))
        for t in T:
            ps = res['tools'][t]['layers'][lay]['per_species']
            A(f'| {t} | ' + ' | '.join(f"{f(ps[s]['fail_rate'])} ({ps[s]['lc_n']})" for s in spl) + ' |')
        A('')
    Path(path).write_text('\n'.join(o))


if __name__ == '__main__':
    if sys.argv[1] == 'extract':
        extract(Path(sys.argv[2]))
    else:
        analyze(Path(sys.argv[2]))
