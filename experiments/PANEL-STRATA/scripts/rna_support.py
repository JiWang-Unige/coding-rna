"""Protocol 46 §8.4 (R1): junction recall x intron length restricted to RNA-supported reference junctions (RefSeq/Gnomon, 5 CORE10 species).
Reference marking: the panel reference transcript (M26 CDS-assessable main transcript, _refcache `refs[i]['id']` = GFF mRNA ID `rna-XM_...`) is 'RNA-supported' iff its Gnomon
mRNA `model_evidence` contains 'support for all annotated introns' (then every junction of the transcript is supported). Otherwise 'not flagged' (unknown, not proven wrong).
Definitions (junction key, hit, length bins) are identical to decoupling.py (report 44).
Stage 1 (ont, generanno python):  rna_support.py extract <out_dir>   -> <out_dir>/rna_rows.json.gz, rna_coverage.json
Stage 2 (numpy only, local ok):   rna_support.py analyze <out_dir>   -> rna_support.json + rna_tables.md
Pre-registered reading (operationalisation fixed BEFORE any result, from protocol 46 §8.4):
  per tool, on the pooled 5 RefSeq species:
  (a) d20 = recall_supported(>=20kb) - recall_all(>=20kb); 'no difference' if |d20| < 10 pp;
  (b) 'decline persists' = recall_supported(>=12kb pooled) < recall_supported(<2kb pooled) with the gene-cluster bootstrap 95% CI of the difference (>=12kb minus <2kb) entirely < 0.
  The length effect is 'not caused by reference errors' if every tool satisfies (a) or (b).  Same d for the >=12 kb pooled bin is reported as a robustness view.
"""
import gzip
import json
import pickle
import re
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TOOLS = ['T2', 'Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'Vipsania_ft', 'Vipsania_pre']
REFSEQ5 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'amborella_trichopoda']
INTB = [('<1kb', 0, 1000), ('1-2kb', 1000, 2000), ('2-4kb', 2000, 4000), ('4-6kb', 4000, 6000), ('6-8kb', 6000, 8000), ('8-12kb', 8000, 12000), ('12-20kb', 12000, 20000), ('>=20kb', 20000, 10**12)]
EXTRA = [('<2kb', 0, 2000), ('>=12kb', 12000, 10**12), ('>=8kb', 8000, 10**12)]
SUPP_RE = re.compile(r'support for all annotated introns')
NS_RE = re.compile(r'including (\d+) samples? with support for all annotated introns')


def binidx(v, bins):
    for i, (_, a, b) in enumerate(bins):
        if a <= v < b:
            return i
    raise ValueError(v)


# ------------------------------------------------------------------ stage 1
def mrna_flags(sp):
    import panel_strata as PS
    d = PS.P.raw_dir(sp)
    gff = [p for p in d.glob('*_genomic.gff.gz')][0]
    fl = {}
    with gzip.open(gff, 'rt') as f:
        for ln in f:
            if ln.startswith('#'):
                continue
            c = ln.rstrip('\n').split('\t')
            if len(c) < 9 or c[2] != 'mRNA':
                continue
            attr = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
            me = attr.get('model_evidence', '')
            m = NS_RE.search(me)
            fl[attr['ID']] = dict(has_me=int(bool(me)), rnaseq=int('RNAseq' in me), supp=int(bool(SUPP_RE.search(me))), nsamp=int(m.group(1)) if m else 0)
    return fl


def do_species(sp):
    import panel_strata as PS
    P, M29, R4 = PS.P, PS.M29, PS.R4
    fl = mrna_flags(sp)
    out = []
    miss = 0
    for s in P.lengths(sp):
        ref = pickle.load(open(P.OUT / '_refcache' / f'ref_{s}.pkl', 'rb'))
        M29.SEQ2SPECIES[s], M29.LENGTH[s] = sp, ref['length']
        jset = {}
        for t in TOOLS:
            J = set()
            for c in PS.load_chains(t, sp, s).values():
                ex = sorted(c['exons'])
                for i in range(len(ex) - 1):
                    J.add((c['strand'], ex[i][1], ex[i + 1][0]))
            jset[t] = J
        for r in ref['refs']:
            Er = sorted((a, b) for a, b, _ in r['CDS'])
            if len(Er) < 2:
                continue
            st = r['strand']
            introns = [(st, Er[i][1], Er[i + 1][0]) for i in range(len(Er) - 1)]
            ilen = [Er[i + 1][0] - Er[i][1] for i in range(len(Er) - 1)]
            f = fl.get(r['id'])
            if f is None:
                miss += 1
                f = dict(has_me=0, rnaseq=0, supp=0, nsamp=0, unmapped=1)
            out.append(dict(sp=sp, id=r['id'], nex=len(Er), il=ilen, supp=f['supp'], nsamp=f['nsamp'], rnaseq=f['rnaseq'], has_me=f['has_me'],
                            t={t: [1 if x in jset[t] else 0 for x in introns] for t in TOOLS}))
    print(sp, 'done', len(out), 'unmapped ids', miss, flush=True)
    return sp, out, dict(n_mrna=len(fl), n_mrna_supp=sum(v['supp'] for v in fl.values()), n_mrna_has_me=sum(v['has_me'] for v in fl.values()), unmapped_ref_ids=miss)


def extract(out):
    from multiprocessing import Pool
    out.mkdir(parents=True, exist_ok=True)
    with Pool(5) as pool:
        res = pool.map(do_species, REFSEQ5, chunksize=1)
    with gzip.open(out / 'rna_rows.json.gz', 'wt') as f:
        json.dump(dict(tools=TOOLS, species=REFSEQ5, rows={sp: rows for sp, rows, _ in res}), f)
    (out / 'rna_coverage.json').write_text(json.dumps({sp: c for sp, _, c in res}, indent=1))
    print('wrote', out / 'rna_rows.json.gz')


# ------------------------------------------------------------------ stage 2
def analyze(R):
    import numpy as np
    D = json.load(gzip.open(R / 'rna_rows.json.gz', 'rt'))
    SPEC = D['species']
    rows = [r for sp in SPEC for r in D['rows'][sp]]
    G = len(rows)
    ns = len(SPEC)
    spi = np.array([SPEC.index(r['sp']) for r in rows])
    supp = np.array([r['supp'] for r in rows])
    nint = np.array([len(r['il']) for r in rows])
    # flat intron table
    gi = np.repeat(np.arange(G), nint)
    il = np.concatenate([np.array(r['il']) for r in rows])
    isupp = supp[gi]
    BINS = INTB + EXTRA
    bmask = np.stack([(il >= a) & (il < b) for _, a, b in BINS])            # (nb, N)
    H = {t: np.concatenate([np.array(r['t'][t]) for r in rows]) for t in TOOLS}
    ispi = spi[gi]
    cov = json.loads((R / 'rna_coverage.json').read_text())
    res = dict(n_genes=G, n_introns=int(len(il)), bins=[b[0] for b in BINS], species=SPEC, coverage=cov, per_species={}, tools={})
    for si, sp in enumerate(SPEC):
        m = spi == si
        res['per_species'][sp] = dict(n_multiexon=int(m.sum()), n_supp=int(supp[m].sum()), frac_supp=float(supp[m].mean()), n_introns=int((ispi == si).sum()),
                                      n_introns_supp=int(((ispi == si) & (isupp == 1)).sum()), nsamp_median_supp=float(np.median([r['nsamp'] for r, s_ in zip(rows, spi) if s_ == si and r['supp']])))
    # fraction of introns supported by length bin
    res['intron_counts'] = {b[0]: dict(all=int(bmask[k].sum()), supp=int((bmask[k] & (isupp == 1)).sum()), notflag=int((bmask[k] & (isupp == 0)).sum())) for k, b in enumerate(BINS)}
    res['gene_supp_by_longest_intron'] = {}
    lmax = np.array([max(r['il']) for r in rows])
    for nm, a, b in BINS:
        m = (lmax >= a) & (lmax < b)
        res['gene_supp_by_longest_intron'][nm] = dict(n=int(m.sum()), frac_supp=float(supp[m].mean()) if m.any() else None)

    # per-gene per-bin intron counts (all introns) and hit counts per tool, split by view -> recall = ratio of weighted sums (fast bootstrap)
    NBn = len(BINS)
    CNT = np.zeros((G, NBn))
    for k in range(NBn):
        CNT[:, k] = np.bincount(gi, weights=bmask[k].astype(float), minlength=G)
    HIT = {t: np.stack([np.bincount(gi, weights=(bmask[k] * H[t]).astype(float), minlength=G) for k in range(NBn)], 1) for t in TOOLS}
    SUPG = supp.astype(float)[:, None]
    # views at gene level: transcript is supported or not (all its introns share the flag)

    def recall(h, w_gene, sel):
        """h is tool name; sel in {'all','supp','notflag'}; returns (recall % per bin, denominator per bin)."""
        gw = w_gene * {'all': np.ones(G), 'supp': supp.astype(float), 'notflag': 1.0 - supp}[sel]
        num = gw @ HIT[h]
        den = gw @ CNT
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(den > 0, 100 * num / den, np.nan), den

    one = np.ones(G)
    VIEWS = {'all': 'all', 'supp': 'supp', 'notflag': 'notflag'}
    for t in TOOLS:
        o = {}
        for v, sel in VIEWS.items():
            rc, den = recall(t, one, sel)
            o[v] = dict(recall=dict(zip([b[0] for b in BINS], rc.tolist())), n=dict(zip([b[0] for b in BINS], den.astype(int).tolist())))
            ps = {}
            for si, sp in enumerate(SPEC):
                ws = (spi == si).astype(float)
                rcs, ds = recall(t, ws, sel)
                ps[sp] = dict(recall=dict(zip([b[0] for b in BINS], rcs.tolist())), n=dict(zip([b[0] for b in BINS], ds.astype(int).tolist())))
            o[v]['per_species'] = ps
        res['tools'][t] = o
    # bootstrap: resample genes within species (multiplicities), 2000, seed 0
    B = 2000
    rng = np.random.default_rng(0)
    idx_by_sp = [np.nonzero(spi == s)[0] for s in range(ns)]
    W = np.zeros((B, G))
    for b in range(B):
        for s in range(ns):
            n = len(idx_by_sp[s])
            W[b, idx_by_sp[s]] = np.bincount(rng.integers(0, n, n), minlength=n)
    ib = {n: k for k, n in enumerate([b[0] for b in BINS])}
    boot = {t: {v: np.zeros((B, len(BINS))) for v in VIEWS} for t in TOOLS}
    for b in range(B):
        for t in TOOLS:
            for v, sel in VIEWS.items():
                boot[t][v][b] = recall(t, W[b], sel)[0]
    ci = lambda x: [float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))] if np.isfinite(x).sum() > 0.9 * len(x) else [None, None]
    for t in TOOLS:
        o = res['tools'][t]
        for v in VIEWS:
            o[v]['ci'] = {b[0]: ci(boot[t][v][:, k]) for k, b in enumerate(BINS)}
        d, dd, ps_ = {}, {}, {}
        for nm in ('>=20kb', '>=12kb', '>=8kb', '12-20kb'):
            k = ib[nm]
            pt = o['supp']['recall'][nm] - o['all']['recall'][nm]
            d[nm] = dict(point=pt, ci=ci(boot[t]['supp'][:, k] - boot[t]['all'][:, k]))
        # decline within supported: >=12kb minus <2kb ; also within all
        for v in ('supp', 'all', 'notflag'):
            for nm in ('>=20kb', '>=12kb'):
                pt = o[v]['recall'][nm] - o[v]['recall']['<2kb']
                dd[f'{v}:{nm}-<2kb'] = dict(point=pt, ci=ci(boot[t][v][:, ib[nm]] - boot[t][v][:, ib['<2kb']]))
        o['diff_supp_minus_all'] = d
        o['decline'] = dd
        # supported vs not flagged at long bins
        o['diff_supp_minus_notflag'] = {nm: dict(point=o['supp']['recall'][nm] - o['notflag']['recall'][nm], ci=ci(boot[t]['supp'][:, ib[nm]] - boot[t]['notflag'][:, ib[nm]])) for nm in ('>=20kb', '>=12kb', '<2kb')}
        a20 = d['>=20kb']['point']
        a_ok = a20 is not None and a20 == a20 and abs(a20) < 10
        dl = dd['supp:>=12kb-<2kb']
        b_ok = dl['ci'][1] is not None and dl['ci'][1] < 0
        o['verdict'] = dict(a_diff20_lt10=bool(a_ok), b_decline_persists=bool(b_ok), pass_=bool(a_ok or b_ok),
                            a12_robust=bool(abs(d['>=12kb']['point']) < 10))
    res['overall_pass_all_tools'] = bool(all(res['tools'][t]['verdict']['pass_'] for t in TOOLS))
    (R / 'rna_support.json').write_text(json.dumps(res, indent=1))
    make_md(res, R / 'rna_tables.md')
    print('wrote rna_support.json / rna_tables.md; overall pass:', res['overall_pass_all_tools'])


def f(x, d=1):
    return 'NA' if x is None or x != x else f'{x:.{d}f}'


def make_md(res, path):
    o = []
    A = o.append
    BN = res['bins']
    TL = list(res['tools'])
    A(f"# R1 结果表（rna_support.py 生成；RefSeq 5 种多外显子参考 n = {res['n_genes']}，内含子 {res['n_introns']}）\n")
    A('## 1. 覆盖\n')
    A('| 物种 | GFF mRNA 数 | 含 model_evidence | 含 "support for all annotated introns" | 面板多外显子参考 | 其中 RNA 全内含子支持 | 比例 % | 内含子数 | 其中受支持 | 支持样本数中位数 |')
    A('|---|---|---|---|---|---|---|---|---|---|')
    for sp in res['species']:
        c, p = res['coverage'][sp], res['per_species'][sp]
        A(f"| {sp} | {c['n_mrna']} | {c['n_mrna_has_me']} | {c['n_mrna_supp']} | {p['n_multiexon']} | {p['n_supp']} | {100*p['frac_supp']:.1f} | {p['n_introns']} | {p['n_introns_supp']} | {p['nsamp_median_supp']:.0f} |")
    A('\n未能映射到 GFF mRNA 的参考 ID 数：' + '，'.join(f"{sp} {res['coverage'][sp]['unmapped_ref_ids']}" for sp in res['species']) + '\n')
    A('内含子计数（按内含子自身长度）与最长内含子箱中基因受支持比例：\n')
    A('| 箱 | 全部内含子 | 受支持 | 未标记 | 受支持占比 % | 以该箱为最长内含子的基因数 | 其中受支持基因占比 % |')
    A('|---|---|---|---|---|---|---|')
    for b in BN:
        c, g = res['intron_counts'][b], res['gene_supp_by_longest_intron'][b]
        A(f"| {b} | {c['all']} | {c['supp']} | {c['notflag']} | {100*c['supp']/max(c['all'],1):.1f} | {g['n']} | {f(100*g['frac_supp'] if g['frac_supp'] is not None else None)} |")
    for v, title in (('all', '全部 junction（RefSeq 5 种，与报告 44 同口径但仅 5 种）'), ('supp', '仅 RNA 全内含子支持转录本的 junction'), ('notflag', '未标记转录本的 junction（对照）')):
        A(f'\n## 2.{["all","supp","notflag"].index(v)+1} junction 召回 %（[bootstrap 95% CI]；括号为内含子数）：{title}\n')
        A('| 工具 | ' + ' | '.join(BN) + ' |')
        A('|' + '---|' * (1 + len(BN)))
        for t in TL:
            x = res['tools'][t][v]
            A(f'| {t} | ' + ' | '.join(f"{f(x['recall'][b])} [{f(x['ci'][b][0])}, {f(x['ci'][b][1])}] ({x['n'][b]})" for b in BN) + ' |')
    A('\n## 3. 差：受支持 − 全部（百分点；[CI]）\n')
    A('| 工具 | ≥20kb | ≥12kb | 12–20kb | ≥8kb |')
    A('|---|---|---|---|---|')
    for t in TL:
        d = res['tools'][t]['diff_supp_minus_all']
        A(f'| {t} | ' + ' | '.join(f"{f(d[n]['point'])} [{f(d[n]['ci'][0])}, {f(d[n]['ci'][1])}]" for n in ('>=20kb', '>=12kb', '12-20kb', '>=8kb')) + ' |')
    A('\n## 4. 下降是否仍存在：长箱召回 − <2kb 召回（百分点；[CI]）\n')
    A('| 工具 | 受支持 ≥12kb−<2kb | 受支持 ≥20kb−<2kb | 全部 ≥12kb−<2kb | 全部 ≥20kb−<2kb | 未标记 ≥12kb−<2kb |')
    A('|---|---|---|---|---|---|')
    for t in TL:
        d = res['tools'][t]['decline']
        keys = ['supp:>=12kb-<2kb', 'supp:>=20kb-<2kb', 'all:>=12kb-<2kb', 'all:>=20kb-<2kb', 'notflag:>=12kb-<2kb']
        A(f'| {t} | ' + ' | '.join(f"{f(d[k]['point'])} [{f(d[k]['ci'][0])}, {f(d[k]['ci'][1])}]" for k in keys) + ' |')
    A('\n## 5. 受支持 − 未标记（百分点；[CI]）\n')
    A('| 工具 | <2kb | ≥12kb | ≥20kb |')
    A('|---|---|---|---|')
    for t in TL:
        d = res['tools'][t]['diff_supp_minus_notflag']
        A(f'| {t} | ' + ' | '.join(f"{f(d[n]['point'])} [{f(d[n]['ci'][0])}, {f(d[n]['ci'][1])}]" for n in ('<2kb', '>=12kb', '>=20kb')) + ' |')
    A('\n## 6. 预写判读（a：|d20| < 10 pp；b：受支持 ≥12kb − <2kb 的 CI 上界 < 0）\n')
    A('| 工具 | d20 受支持−全部 ≥20kb | (a) | 受支持 ≥12kb−<2kb | CI | (b) | 通过 | 稳健性：|≥12kb 差| < 10 |')
    A('|---|---|---|---|---|---|---|---|')
    for t in TL:
        x = res['tools'][t]
        v = x['verdict']
        dl = x['decline']['supp:>=12kb-<2kb']
        A(f"| {t} | {f(x['diff_supp_minus_all']['>=20kb']['point'])} | {v['a_diff20_lt10']} | {f(dl['point'])} | [{f(dl['ci'][0])}, {f(dl['ci'][1])}] | {v['b_decline_persists']} | {v['pass_']} | {v['a12_robust']} |")
    A(f"\n全部工具通过：{res['overall_pass_all_tools']}\n")
    A('## 7. 逐物种 junction 召回 %（受支持 / 全部；内含子数 受支持/全部）：≥12kb 与 <2kb\n')
    for nm in ('<2kb', '>=12kb', '>=20kb'):
        A(f'**{nm}**\n')
        A('| 工具 | ' + ' | '.join(res['species']) + ' |')
        A('|' + '---|' * (1 + len(res['species'])))
        for t in TL:
            cells = []
            for sp in res['species']:
                a, b = res['tools'][t]['supp']['per_species'][sp], res['tools'][t]['all']['per_species'][sp]
                cells.append(f"{f(a['recall'][nm])} / {f(b['recall'][nm])} ({a['n'][nm]}/{b['n'][nm]})")
            A(f'| {t} | ' + ' | '.join(cells) + ' |')
        A('')
    Path(path).write_text('\n'.join(o))


if __name__ == '__main__':
    if sys.argv[1] == 'extract':
        extract(Path(sys.argv[2]))
    else:
        analyze(Path(sys.argv[2]))
