"""Protocol 46 §10.1 (R2), stage 2 (numpy only): independent-RNA-supported junction recall x intron length.
usage: rna2_analyze.py <akebia_rows.json.gz> <out_dir> <SJ.out.tab> [<SJ.out.tab> ...]
Support (fixed in rna2/SELECTION.md): pooled unique reads >= 3, max overhang >= 8 (STAR col 9, max over runs), exact coordinates, STAR motif strand == reference strand
(undefined strand 0 = not counted).  STAR SJ start/end are 1-based intron first/last base => key (start-1, end) equals (exon_i end, exon_{i+1} start) of the 0-based half-open reference.
Pre-registered reading: per tool, recall(>=12kb) < recall(<2kb) among supported junctions with bootstrap CI upper bound < 0 => length effect persists under independent RNA.
"""
import gzip, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

rows_p, out = Path(sys.argv[1]), Path(sys.argv[2])
D = json.load(gzip.open(rows_p, 'rt'))
TOOLS = D['tools']
rows = D['rows']
out.mkdir(parents=True, exist_ok=True)
# pooled SJ
uniq = defaultdict(int); ovh = defaultdict(int); strd = {}
per_run = {}
for p in sys.argv[3:]:
    n = 0
    for ln in open(p):
        c = ln.split('\t')
        k = (c[0], int(c[1]) - 1, int(c[2]))
        uniq[k] += int(c[6]); ovh[k] = max(ovh[k], int(c[8])); strd.setdefault(k, set()).add(int(c[3])); n += 1
    per_run[p] = n
SMAP = {'+': 1, '-': 2}


def supported(contig, st, a, b, strict=True):
    k = (contig, a, b)
    if uniq.get(k, 0) < 3 or ovh[k] < 8:
        return 0
    return int(SMAP[st] in strd[k]) if strict else 1


G = len(rows)
gi = np.concatenate([np.full(len(r['il']), i) for i, r in enumerate(rows)])
il = np.concatenate([np.array(r['il']) for r in rows])
sup = np.array([supported(r['contig'], r['strand'], a, b) for r in rows for a, b in r['introns']])
sup_any = np.array([supported(r['contig'], r['strand'], a, b, False) for r in rows for a, b in r['introns']])
cnt3 = np.array([uniq.get((r['contig'], a, b), 0) for r in rows for a, b in r['introns']])
H = {t: np.concatenate([np.array(r['t'][t]) for r in rows]) for t in TOOLS}
BINS = [('<1kb', 0, 1000), ('1-2kb', 1000, 2000), ('2-4kb', 2000, 4000), ('4-6kb', 4000, 6000), ('6-8kb', 6000, 8000), ('8-12kb', 8000, 12000), ('12-20kb', 12000, 20000), ('>=20kb', 20000, 10**12),
        ('<2kb', 0, 2000), ('>=12kb', 12000, 10**12), ('>=8kb', 8000, 10**12)]
NB = len(BINS)
bm = np.stack([(il >= a) & (il < b) for _, a, b in BINS])


def pg(w):
    return np.bincount(gi, weights=w.astype(float), minlength=G)


CNT = np.stack([pg(bm[k]) for k in range(NB)], 1)
CNTS = np.stack([pg(bm[k] & (sup == 1)) for k in range(NB)], 1)
HIT = {t: np.stack([pg(bm[k] * H[t]) for k in range(NB)], 1) for t in TOOLS}
HITS = {t: np.stack([pg(bm[k] * H[t] * (sup == 1)) for k in range(NB)], 1) for t in TOOLS}
rate = lambda n, d: np.where(d > 0, 100 * n / np.maximum(d, 1e-9), np.nan)
B = 2000
rng = np.random.default_rng(0)
W = np.stack([np.bincount(rng.integers(0, G, G), minlength=G) for _ in range(B)]).astype(float)
ci = lambda x: [float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))] if np.isfinite(x).sum() > 0.9 * len(x) else [None, None]
names = [b[0] for b in BINS]
ib = {n: i for i, n in enumerate(names)}
res = dict(n_genes=G, n_introns=int(len(il)), runs=per_run, n_sj_pooled=len(uniq), bins=names)
res['supported_fraction'] = {}
for k, n in enumerate(names):
    boot = rate(W @ CNTS[:, k], W @ CNT[:, k])
    res['supported_fraction'][n] = dict(n=int(CNT[:, k].sum()), n_supp=int(CNTS[:, k].sum()), pct=float(rate(CNTS[:, k].sum(), CNT[:, k].sum())), ci=ci(boot),
                                        n_supp_strandagnostic=int((bm[k] & (sup_any == 1)).sum()))
res['tools'] = {}
for t in TOOLS:
    o = dict(all={}, supp={}, diff_supp_minus_all={}, decline={}, verdict={})
    ball = {n: rate(W @ HIT[t][:, k], W @ CNT[:, k]) for k, n in enumerate(names)}
    bsup = {n: rate(W @ HITS[t][:, k], W @ CNTS[:, k]) for k, n in enumerate(names)}
    for k, n in enumerate(names):
        o['all'][n] = dict(recall=float(rate(HIT[t][:, k].sum(), CNT[:, k].sum())), n=int(CNT[:, k].sum()), ci=ci(ball[n]))
        o['supp'][n] = dict(recall=float(rate(HITS[t][:, k].sum(), CNTS[:, k].sum())), n=int(CNTS[:, k].sum()), ci=ci(bsup[n]))
    for n in ('>=20kb', '>=12kb', '>=8kb'):
        o['diff_supp_minus_all'][n] = dict(point=o['supp'][n]['recall'] - o['all'][n]['recall'], ci=ci(bsup[n] - ball[n]))
    for v, bb in (('supp', bsup), ('all', ball)):
        for n in ('>=12kb', '>=20kb'):
            o['decline'][f'{v}:{n}-<2kb'] = dict(point=o[v][n]['recall'] - o[v]['<2kb']['recall'], ci=ci(bb[n] - bb['<2kb']))
    dl = o['decline']['supp:>=12kb-<2kb']
    o['verdict'] = dict(decline_persists=bool(dl['ci'][1] is not None and dl['ci'][1] < 0), n_supp_ge12kb=o['supp']['>=12kb']['n'])
    res['tools'][t] = o
res['overall_all_tools_persist'] = bool(all(res['tools'][t]['verdict']['decline_persists'] for t in TOOLS))
(out / 'rna2_support.json').write_text(json.dumps(res, indent=1))

f = lambda x, d=1: 'NA' if x is None or x != x else f'{x:.{d}f}'
L = [f"# R2 结果表（akebia_trifoliata；参考多外显子基因 {G}，内含子 {len(il)}；独立 RNA 池化 SJ 条目 {len(uniq)}）\n", '## 1. 参考 junction 被独立 RNA 支持的比例 × 内含子长度\n',
     '| 箱 | 内含子 | 受支持 | 比例 % [CI] | 受支持（不要求链一致）|', '|---|---|---|---|---|']
for n in names:
    s = res['supported_fraction'][n]
    L.append(f"| {n} | {s['n']} | {s['n_supp']} | {f(s['pct'])} [{f(s['ci'][0])}, {f(s['ci'][1])}] | {s['n_supp_strandagnostic']} |")
for v, ttl in (('all', '全部 junction'), ('supp', '仅独立 RNA 支持的 junction')):
    L += [f'\n## 2{"ab"[v=="supp"]}. junction 召回 %（[bootstrap 95% CI]；n）：{ttl}\n', '| 工具 | ' + ' | '.join(names) + ' |', '|' + '---|' * (1 + len(names))]
    for t in TOOLS:
        x = res['tools'][t][v]
        L.append(f'| {t} | ' + ' | '.join(f"{f(x[n]['recall'])} [{f(x[n]['ci'][0])}, {f(x[n]['ci'][1])}] ({x[n]['n']})" for n in names) + ' |')
L += ['\n## 3. 差：独立 RNA 支持 − 全部（百分点 [CI]）\n', '| 工具 | ≥20kb | ≥12kb | ≥8kb |', '|---|---|---|---|']
for t in TOOLS:
    d = res['tools'][t]['diff_supp_minus_all']
    L.append(f'| {t} | ' + ' | '.join(f"{f(d[n]['point'])} [{f(d[n]['ci'][0])}, {f(d[n]['ci'][1])}]" for n in ('>=20kb', '>=12kb', '>=8kb')) + ' |')
L += ['\n## 4. 长档 − <2kb 召回（百分点 [CI]）；预注册读法 = 受支持 ≥12kb−<2kb 的 CI 上界 < 0\n', '| 工具 | 受支持 ≥12kb−<2kb | 受支持 ≥20kb−<2kb | 全部 ≥12kb−<2kb | 全部 ≥20kb−<2kb | 预注册读法成立 |', '|---|---|---|---|---|---|']
for t in TOOLS:
    d = res['tools'][t]['decline']
    L.append(f'| {t} | ' + ' | '.join(f"{f(d[k]['point'])} [{f(d[k]['ci'][0])}, {f(d[k]['ci'][1])}]" for k in ('supp:>=12kb-<2kb', 'supp:>=20kb-<2kb', 'all:>=12kb-<2kb', 'all:>=20kb-<2kb')) + f" | {res['tools'][t]['verdict']['decline_persists']} |")
L.append(f"\n全部 7 工具成立：{res['overall_all_tools_persist']}")
(out / 'tables.md').write_text('\n'.join(L))
print('done; overall', res['overall_all_tools_persist'])
