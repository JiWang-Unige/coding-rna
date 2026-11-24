"""协议 39 §5–§6：oracle@K、单剪接点偏移可回收比例、按 R4 类别的可回收比例、bootstrap、机械判定。
top-1 的 R4 分类复用关卡 A 的 gatea_score.score_window（= long_gene_strata.classify，窗口内近邻参考与其他异构体）。
用法： gatec_score.py --manifest data/windows_manifest.json --totals data/panel_totals.json --res DIR/res --out result.json [--allow-partial]
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'GATEA-LONGGENE' / 'scripts'))
import gatea_score as GS                                  # noqa: E402

KS = (1, 5, 20, 64)
MIN_CDS = 96
GO_GAIN, DROP_GAIN, GO_SJS = 8.0, 4.0, 40.0               # 协议 39 §6（综合报告 §3 原样）
NBOOT, SEED = 2000, 0


def cds_ok(ex):
    return sum(b - a for a, b in ex) >= MIN_CDS


def score_ref(rec, d):
    truth = tuple(tuple(e) for e in rec['cds'])
    t1 = GS.score_window(rec, d['top1'])
    top1_structs = {tuple(tuple(e) for e in c['exons']) for c in d['top1']}
    top1_structs = {s for s in top1_structs if cds_ok(s)}
    structs = [tuple(tuple(e) for e in s) for s in d['structs']]
    row = dict(id=rec['id'], species=rec['species'], stratum=rec['stratum'], full_genome_hit=rec['full_genome_hit'], n_exons=rec['n_exons'], span=rec['span'],
               top1_hit=t1['hit'], top1_cat=t1['cat'], K_avail=len(d['samples']))
    cur = set(top1_structs)
    oracle, ndist = {}, {}
    oracle[1], ndist[1] = int(truth in cur), len(cur)
    for k in range(1, max(KS) + 1):
        if k <= len(d['samples']):
            cur |= {structs[i] for i in d['samples'][k - 1] if cds_ok(structs[i])}
        if k in KS and k > 1:
            oracle[k], ndist[k] = int(truth in cur), len(cur)
    row['oracle'] = {str(k): v for k, v in oracle.items()}
    row['n_distinct'] = {str(k): v for k, v in ndist.items()}
    row['post_frac'] = float(np.mean([any(structs[i] == truth for i in s) for s in d['samples']])) if d['samples'] else float('nan')
    return row


def aggregate(rows, totals, idx=None):
    """rows 按 (物种, 层) 分组；idx：每组的重抽下标（bootstrap），None = 原样。返回 R(K)、各物种 R_s(K)、F_SJS、各类别可回收比例。"""
    groups = defaultdict(list)
    for r in rows:
        groups[(r['species'], r['stratum'])].append(r)
    num = defaultdict(float)
    den = 0.
    per_sp = {}
    cls_num, cls_den = defaultdict(float), defaultdict(float)
    for (sp, lay), g in sorted(groups.items()):
        sel = g if idx is None else [g[i] for i in idx[(sp, lay)]]
        N = totals[sp]['N_' + lay]
        w = N / len(sel)
        den += N
        ps = per_sp.setdefault(sp, dict(num=defaultdict(float), den=0.))
        ps['den'] += N
        for k in KS:
            v = sum(r['oracle'][str(k)] for r in sel) * w
            num[k] += v
            ps['num'][k] += v
        for r in sel:
            cls_num[r['top1_cat']] += w * r['oracle'][str(max(KS))]
            cls_den[r['top1_cat']] += w
    R = {k: 100 * num[k] / den for k in KS}
    Rs = {sp: {k: 100 * v['num'][k] / v['den'] for k in KS} for sp, v in per_sp.items()}
    cls = {c: 100 * cls_num[c] / cls_den[c] for c in cls_den}
    return dict(R=R, gain=R[max(KS)] - R[1], R_species=Rs, F_class=cls, F_SJS=cls.get('single_junction_shift', float('nan')))


def decide(gain, fsjs):
    if gain >= GO_GAIN and fsjs >= GO_SJS:
        return 'GO'
    if gain < DROP_GAIN:
        return 'DROP'
    return 'DESCRIBE_ONLY'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--totals', required=True)
    ap.add_argument('--res', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--allow-partial', action='store_true')
    args = ap.parse_args()
    recs = {w['id']: w for w in json.load(open(args.manifest))['windows']}
    totals = json.load(open(args.totals))
    rows, missing = [], []
    for wid, rec in recs.items():
        p = Path(args.res) / f'{wid}.json'
        if not p.exists():
            missing.append(wid)
            continue
        rows.append(score_ref(rec, json.load(open(p))))
    if missing and not args.allow_partial:
        sys.exit(f'missing {len(missing)} windows, e.g. {missing[:3]}')
    if any(r['K_avail'] < max(KS) for r in rows):
        sys.exit('some windows have fewer than 64 samples')
    est = aggregate(rows, totals)
    rng = np.random.default_rng(SEED)
    groups = defaultdict(list)
    for r in rows:
        groups[(r['species'], r['stratum'])].append(r)
    boots = []
    for _ in range(NBOOT):
        idx = {g: rng.integers(0, len(v), size=len(v)) for g, v in sorted(groups.items())}
        boots.append(aggregate(rows, totals, idx))

    def ci(f):
        v = np.array([f(b) for b in boots], dtype=float)
        v = v[np.isfinite(v)]
        return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] if len(v) else [float('nan')] * 2
    sjs = [r for r in rows if r['top1_cat'] == 'single_junction_shift']
    by_cat = defaultdict(lambda: [0, 0])
    for r in rows:
        by_cat[r['top1_cat']][0] += 1
        by_cat[r['top1_cat']][1] += r['oracle']['64']
    cons = {}
    for lay in ('M', 'H'):
        g = [r for r in rows if r['stratum'] == lay]
        if g:
            cons[lay] = dict(n=len(g), window_top1_hit=100 * np.mean([r['top1_hit'] for r in g]), full_genome_hit=100 * np.mean([r['full_genome_hit'] for r in g]),
                             agree=100 * np.mean([r['top1_hit'] == r['full_genome_hit'] for r in g]))
    nd = {str(k): dict(mean=float(np.mean([r['n_distinct'][str(k)] for r in rows])), median=float(np.median([r['n_distinct'][str(k)] for r in rows]))) for k in KS}
    pf = np.array([r['post_frac'] for r in rows])
    complete = not missing and len(totals) == 10
    verdict = decide(est['gain'], est['F_SJS']) if complete else 'INCOMPLETE'
    res = dict(protocol='docs/review_20261016/39_gateC_kbest_coverage_protocol.md', n_rows=len(rows), missing=len(missing),
               R=est['R'], gain=est['gain'], gain_CI95=ci(lambda b: b['gain']), R_CI95={k: ci(lambda b, k=k: b['R'][k]) for k in KS},
               F_SJS=est['F_SJS'], F_SJS_CI95=ci(lambda b: b['F_SJS']), n_SJS=len(sjs), n_SJS_recovered=sum(r['oracle']['64'] for r in sjs),
               F_class=est['F_class'], F_class_counts={c: dict(n=v[0], in_list64=v[1]) for c, v in by_cat.items()},
               R_species=est['R_species'], n_distinct=nd,
               post_frac=dict(mean=float(np.nanmean(pf)), median=float(np.nanmedian(pf)),
                              truth_in_list64_but_top1_miss=int(sum(r['oracle']['64'] and not r['oracle']['1'] for r in rows))),
               consistency=cons, thresholds=dict(GO_gain=GO_GAIN, DROP_gain=DROP_GAIN, GO_SJS=GO_SJS), verdict=verdict, rows=rows)
    json.dump(res, open(args.out, 'w'), indent=1)
    print(f"rows {len(rows)} missing {len(missing)}")
    print('oracle@K pooled R(K):', {k: round(v, 2) for k, v in est['R'].items()})
    print(f"gain {est['gain']:.2f} CI {res['gain_CI95']}  F_SJS {est['F_SJS']:.1f}% CI {res['F_SJS_CI95']} (n={len(sjs)})")
    print('F_class (weighted %):', {c: round(v, 1) for c, v in sorted(est['F_class'].items())})
    print('consistency:', cons)
    print('verdict:', verdict)


if __name__ == '__main__':
    main()
