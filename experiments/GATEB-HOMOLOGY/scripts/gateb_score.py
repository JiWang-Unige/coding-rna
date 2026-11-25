"""协议 41 §4（DEV 选 w*）、§5（面板外推、bootstrap、对照、一致性）、§6（机械判定）。公式事先写定，不在此改动。
块计数（DEV 切块与面板随机块相同）：参考 = 清单里核心区内的参考键；预测 = 两条链上 CDS >= 96 bp、CDS 跨度起点在核心区内的预测链（去重）；TP = 二者交集。
面板外推（§5.1，比值估计）：物种 s 抽样合计 R_s、ΔT_s、ΔP_s；Δtp_s = ΔT_s/R_s·n_ref_s，Δpred_s = ΔP_s/R_s·n_ref_s；
  F1_s' = 200(tp_s+Δtp_s)/(n_pred_s+Δpred_s+n_ref_s)；面板中位 F1 增益 = median(F1') - median(F1)。
≥10 kb 召回增益（§5.2）= 100·Σ_s N10_s·mean_s(hit_H - hit_T2) / Σ_s N10_s。
bootstrap（§5.3）：2000 次，default_rng(0)，每次先按物种顺序重抽块、再重抽长基因参考；95% 百分位区间。判定用点估计。
判定（§6）：GO = F1 增益 >= 5 且 召回增益 >= 20；NO-GO = F1 增益 < 2；其余 MIDDLE。
用法： gateb_score.py --data DIR --chains DIR --totals panel_totals.json --wstar wstar.json --out result.json [--allow-partial]
"""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'GATEA-LONGGENE' / 'scripts'))

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
REFSEQ = {'dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'amborella_trichopoda'}
MIN_CDS = 96
TEST_CONDS = ('T2', 'H', 'S')


def load(chains_dir, wid, cond):
    p = Path(chains_dir) / f'{wid}_{cond}.json'
    return json.load(open(p)) if p.exists() else None


def pred_keys(d, core):
    a, b = core
    out = set()
    for st, x in d['strands'].items():
        for c in x['chains']:
            ex = tuple((int(p), int(q)) for p, q in c['exons'])
            if sum(q - p for p, q in ex) >= MIN_CDS and a <= ex[0][0] < b:
                out.add((st, ex))
    return out


def ref_keys(rec):
    return {(st, tuple(tuple(e) for e in ex)) for st, ex in rec['refs']}


def block_counts(rec, d):
    """-> (R, P, TP)。"""
    rk, pk = ref_keys(rec), pred_keys(d, rec['core'])
    return len(rk), len(pk), len(rk & pk)


def f1(tp, p, r):
    return 200.0 * tp / (p + r) if p + r else float('nan')


def choose_w(dev, chains_dir, grid):
    """§4：在 grid（正值）里取 DEV 合并 F1 最高者；并列取较小者。w0 只作对照。"""
    names = [('w0', 0.0)] + [(f'w{w:g}', w) for w in grid]
    tot = {n: [0, 0, 0] for n, _ in names}
    per = {}
    for rec in dev:
        for n, _ in names:
            d = load(chains_dir, rec['id'], n)
            if d is None:
                raise FileNotFoundError(f"{rec['id']}_{n}")
            R, P, TP = block_counts(rec, d)
            for k, v in enumerate((R, P, TP)):
                tot[n][k] += v
            ps = per.setdefault(rec['species'], {}).setdefault(n, [0, 0, 0])
            for k, v in enumerate((R, P, TP)):
                ps[k] += v
    F = {n: f1(t[2], t[1], t[0]) for n, t in tot.items()}
    best = max(grid, key=lambda w: (F[f'w{w:g}'], -w))
    return dict(wstar=best, dev_F1={n: F[n] for n, _ in names}, dev_counts=tot,
                per_species={s: {n: dict(R=v[0], P=v[1], TP=v[2], F1=f1(v[2], v[1], v[0])) for n, v in x.items()} for s, x in per.items()},
                all_positive_below_w0=bool(all(F[f'w{w:g}'] < F['w0'] for w in grid)))


def collect(data, chains_dir, allow_partial=False):
    import gatea_score as GS
    blocks = json.load(open(Path(data) / 'blocks_manifest.json'))['windows']
    longs = json.load(open(Path(data) / 'long_manifest.json'))['windows']
    B, Lg, missing = {}, {}, 0
    for rec in blocks:
        ds = {c: load(chains_dir, rec['id'], c) for c in TEST_CONDS}
        if any(v is None for v in ds.values()):
            missing += 1
            continue
        row = {}
        for c, d in ds.items():
            row['R'], row['P_' + c], row['TP_' + c] = block_counts(rec, d)
        fp = {(st, tuple(tuple(e) for e in ex)) for st, ex in rec['full_genome_preds']}
        row['P_full'], row['TP_full'] = len(fp), len(fp & ref_keys(rec))
        B.setdefault(rec['species'], []).append(row)
    for rec in longs:
        ds = {c: load(chains_dir, rec['id'], c) for c in TEST_CONDS}
        if any(v is None for v in ds.values()):
            missing += 1
            continue
        row = dict(full=rec['full_genome_hit'], span=rec['span'])
        for c, d in ds.items():
            s = GS.score_window(rec, d['strands'][rec['strand']]['chains'])
            row['hit_' + c], row['cat_' + c] = s['hit'], s['cat']
        Lg.setdefault(rec['species'], []).append(row)
    if missing and not allow_partial:
        raise SystemExit(f'{missing} windows missing (use --allow-partial for smoke)')
    arr = lambda rows, k: np.array([r[k] for r in rows], dtype=float)          # noqa: E731
    Bd = {s: {k: arr(v, k) for k in v[0] if k in ('R', 'P_full', 'TP_full') or k[:2] in ('P_', 'TP')} for s, v in B.items()}
    Ld = {s: {k: arr(v, k) for k in ('full', 'span', 'hit_T2', 'hit_H', 'hit_S')} for s, v in Lg.items()}
    cats = {c: Counter(r['cat_' + c] for v in Lg.values() for r in v) for c in TEST_CONDS}
    return Bd, Ld, cats, missing


def statistics(Bd, Ld, totals, bidx=None, lidx=None):
    sps_b = [s for s in CORE10 if s in Bd]
    F0, F = {}, {'H': {}, 'S': {}}
    for s in sps_b:
        t = totals[s]
        d = Bd[s]
        sel = np.arange(len(d['R'])) if bidx is None else bidx[s]
        R = d['R'][sel].sum()
        F0[s] = f1(t['tp'], t['n_pred'], t['n_ref'])
        for c in ('H', 'S'):
            dT = (d['TP_' + c][sel] - d['TP_T2'][sel]).sum()
            dP = (d['P_' + c][sel] - d['P_T2'][sel]).sum()
            dtp = dT / R * t['n_ref'] if R else 0.0
            dpr = dP / R * t['n_ref'] if R else 0.0
            F[c][s] = 200 * (t['tp'] + dtp) / (t['n_pred'] + dpr + t['n_ref'])
    res = {}
    if sps_b:
        m0 = float(np.median([F0[s] for s in sps_b]))
        res['median_F1_T2'] = m0
        for c in ('H', 'S'):
            res[f'median_F1_{c}'] = float(np.median([F[c][s] for s in sps_b]))
            res[f'median_F1_gain_{c}'] = res[f'median_F1_{c}'] - m0
            res[f'n_species_F1_improved_{c}'] = int(sum(F[c][s] > F0[s] for s in sps_b))
            for grp, members in (('refseq', REFSEQ), ('genbank', set(CORE10) - REFSEQ)):
                g = [F[c][s] - F0[s] for s in sps_b if s in members]
                res[f'mean_F1_gain_{c}_{grp}'] = float(np.mean(g)) if g else float('nan')
        res['F1_by_species'] = {s: dict(T2=F0[s], H=F['H'][s], S=F['S'][s]) for s in sps_b}
    sps_l = [s for s in CORE10 if s in Ld]
    if sps_l:
        num = {'H': 0.0, 'S': 0.0}
        den = 0.0
        for s in sps_l:
            d = Ld[s]
            sel = np.arange(len(d['hit_T2'])) if lidx is None else lidx[s]
            N10 = totals[s]['n_span10']
            for c in ('H', 'S'):
                num[c] += N10 * (d['hit_' + c][sel] - d['hit_T2'][sel]).mean()
            den += N10
        for c in ('H', 'S'):
            res[f'recall10_gain_{c}'] = 100 * num[c] / den
    return res


def verdict(p, nb, nl):
    if nb < 10 or nl < 10:
        return 'INCOMPLETE (species < 10; mechanical verdict not defined)'
    f, g = p['median_F1_gain_H'], p['recall10_gain_H']
    if f < 2:
        return 'NO-GO'
    if f >= 5 and g >= 20:
        return 'GO'
    return 'MIDDLE'


def run(data, chains_dir, totals, nboot=2000, seed=0, allow_partial=False):
    Bd, Ld, cats, missing = collect(data, chains_dir, allow_partial)
    point = statistics(Bd, Ld, totals)
    rng = np.random.default_rng(seed)
    keys = [k for k in point if isinstance(point[k], (int, float))]
    boot = {k: [] for k in keys}
    for _ in range(nboot):
        bidx = {s: rng.integers(0, len(Bd[s]['R']), len(Bd[s]['R'])) for s in CORE10 if s in Bd}
        lidx = {s: rng.integers(0, len(Ld[s]['hit_T2']), len(Ld[s]['hit_T2'])) for s in CORE10 if s in Ld}
        r = statistics(Bd, Ld, totals, bidx, lidx)
        for k in keys:
            boot[k].append(r[k])
    ci = {k: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in boot.items()}
    # 一致性检查（§5.4）：同一批核心区 / 参考上，窗口内 T2 与全基因组 T2 的差
    sR = sum(d['R'].sum() for d in Bd.values())
    blk = {c: f1(sum(d['TP_' + c].sum() for d in Bd.values()), sum(d['P_' + c].sum() for d in Bd.values()), sR) for c in TEST_CONDS}
    blk['full'] = f1(sum(d['TP_full'].sum() for d in Bd.values()), sum(d['P_full'].sum() for d in Bd.values()), sR)
    nl = sum(len(d['hit_T2']) for d in Ld.values())
    lr = {c: 100 * sum(d['hit_' + c].sum() for d in Ld.values()) / max(nl, 1) for c in TEST_CONDS}
    lr['full'] = 100 * sum(d['full'].sum() for d in Ld.values()) / max(nl, 1)
    cons = dict(block_F1_sampled_cores=blk, block_F1_T2_minus_full=blk['T2'] - blk['full'], long_hit_rate=lr, long_T2_minus_full=lr['T2'] - lr['full'])
    cons['window_effect_flag'] = bool(abs(cons['block_F1_T2_minus_full']) > 5 or abs(cons['long_T2_minus_full']) > 5)
    nblk = {s: dict(blocks=len(Bd[s]['R']), refs=int(Bd[s]['R'].sum())) for s in Bd}
    return dict(n_species_blocks=len(Bd), n_species_long=len(Ld), n_long=nl, blocks=nblk, missing=missing, point=point, ci95=ci,
                verdict=verdict(point, len(Bd), len(Ld)), consistency=cons, long_categories={c: dict(v.most_common()) for c, v in cats.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--chains', required=True)
    ap.add_argument('--totals', required=True)
    ap.add_argument('--wstar', default='')
    ap.add_argument('--out', required=True)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--allow-partial', action='store_true')
    args = ap.parse_args()
    res = run(args.data, args.chains, json.load(open(args.totals)), args.nboot, allow_partial=args.allow_partial)
    if args.wstar and Path(args.wstar).exists():
        res['dev'] = json.load(open(args.wstar))
    json.dump(res, open(args.out, 'w'), indent=1)
    p, c = res['point'], res['ci95']
    if 'dev' in res:
        print('DEV F1 by w:', {k: round(v, 2) for k, v in res['dev']['dev_F1'].items()}, ' w* =', res['dev']['wstar'])
    print(f"blocks species {res['n_species_blocks']}  long species {res['n_species_long']} ({res['n_long']})  missing {res['missing']}")
    for k in sorted(k for k in p if k in c):
        print(f'  {k:32s} {p[k]:8.2f}  95% CI [{c[k][0]:.2f}, {c[k][1]:.2f}]')
    print('  verdict', res['verdict'])
    print('  consistency', json.dumps(res['consistency']))
    print('  long categories', json.dumps(res['long_categories']))


if __name__ == '__main__':
    main()
