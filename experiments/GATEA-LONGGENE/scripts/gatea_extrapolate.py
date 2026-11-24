"""协议 38 §4.4 面板外推与 §4.5 机械判定（公式事先写定，不在此改动）。
输入： rows.json（gatea_score.py）、panel_totals.json（gatea_prep.py）；输出 extrap.json 与终端摘要。
  Δtp_s   = mean_{抽样}(hit_A2 - hit_B) * N_s            （N_s：该物种最长内含子 >4 kb 的参考数）
  Δpred_s = mean_{抽样}(npred_A2 - npred_B) * N_s
  F1_s'   = 200 (tp_s + Δtp_s) / ((n_pred_s + Δpred_s) + n_ref_s)；面板中位 F1 = 10 个物种的中位数
  ≥10 kb 召回增益（点）= 100 * Σ_s [ Σ_{抽样, 跨度>=10kb}(hit_A2 - hit_B) / n_s * N_s ] / Σ_s (跨度>=10kb 的参考总数)
  A1 同样计算（相对 B），A1 - A2 为附加判据；bootstrap：物种内按抽样参考有放回重抽，2000 次，seed 0，95% 区间取 2.5 / 97.5 百分位。
判定（§4.5，原样）：
  NO-GO：A2 的 ≥10 kb 召回增益 < 10；GO：增益 ≥ 25 且 面板中位 F1 提高 ≥ 2.5 且 ≥ 8/10 物种 F1 改善；其余为中间。
  A1 附加：A1 - A2 的 ≥10 kb 召回增益 ≥ 3 点 -> 基因座提议势能值得做。
  一致性检查（不影响判定）：B 条件抽样命中率 - 全基因组预测在同一批参考上的命中率，绝对值 > 5 点则报告窗口效应。
物种不齐 10 个时只给点估计与区间，verdict 记为 INCOMPLETE（冒烟用）。
"""
import argparse
import json
from pathlib import Path

import numpy as np

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']


def prepare(rows, totals):
    sp_data = {}
    for sp in CORE10:
        r = [x for x in rows if x['species'] == sp and all(c in x for c in ('B', 'A2', 'A1'))]
        if not r:
            continue
        a = lambda c, f: np.array([x[c][f] for x in r], dtype=float)           # noqa: E731
        sp_data[sp] = dict(n=len(r), dhit2=a('A2', 'hit') - a('B', 'hit'), dhit1=a('A1', 'hit') - a('B', 'hit'),
                           dpred2=a('A2', 'n_pred') - a('B', 'n_pred'), dpred1=a('A1', 'n_pred') - a('B', 'n_pred'),
                           span10=np.array([x['span'] >= 10000 for x in r], dtype=float), hitB=a('B', 'hit'), hitA2=a('A2', 'hit'), hitA1=a('A1', 'hit'),
                           full=np.array([x['full_genome_hit'] for x in r], dtype=float))
    return sp_data


def statistics(sp_data, totals, idx=None):
    """idx：{species: 重抽下标}（None = 点估计）。"""
    d_rec2 = d_rec1 = den = 0.
    f1_0, f1_2, f1_1 = {}, {}, {}
    for sp, d in sp_data.items():
        t = totals[sp]
        sel = np.arange(d['n']) if idx is None else idx[sp]
        N = t['N_gt4kb']
        s10 = d['span10'][sel]
        d_rec2 += (d['dhit2'][sel] * s10).sum() / d['n'] * N
        d_rec1 += (d['dhit1'][sel] * s10).sum() / d['n'] * N
        den += t['n_span10']
        base = 200 * t['tp'] / (t['n_pred'] + t['n_ref'])
        for out, dh, dp in ((f1_2, 'dhit2', 'dpred2'), (f1_1, 'dhit1', 'dpred1')):
            out[sp] = 200 * (t['tp'] + d[dh][sel].mean() * N) / (t['n_pred'] + d[dp][sel].mean() * N + t['n_ref'])
        f1_0[sp] = base
    sps = list(sp_data)
    res = dict(recall10_gain_A2=100 * d_rec2 / den, recall10_gain_A1=100 * d_rec1 / den,
               median_F1_base=float(np.median([f1_0[s] for s in sps])), median_F1_A2=float(np.median([f1_2[s] for s in sps])),
               median_F1_A1=float(np.median([f1_1[s] for s in sps])))
    res['median_F1_gain_A2'] = res['median_F1_A2'] - res['median_F1_base']
    res['median_F1_gain_A1'] = res['median_F1_A1'] - res['median_F1_base']
    res['n_species_F1_improved_A2'] = int(sum(f1_2[s] > f1_0[s] for s in sps))
    res['recall10_A1_minus_A2'] = res['recall10_gain_A1'] - res['recall10_gain_A2']
    res['F1_by_species'] = {s: dict(base=f1_0[s], A2=f1_2[s], A1=f1_1[s]) for s in sps}
    return res


def verdict(res, n_species):
    g, f, k = res['recall10_gain_A2'], res['median_F1_gain_A2'], res['n_species_F1_improved_A2']
    if n_species < 10:
        v = 'INCOMPLETE (species < 10; mechanical verdict not defined)'
    elif g < 10:
        v = 'NO-GO'
    elif g >= 25 and f >= 2.5 and k >= 8:
        v = 'GO'
    else:
        v = 'MIDDLE'
    a1 = 'A1 gain over A2 >= 3 points: locus-proposal potential worth doing' if res['recall10_A1_minus_A2'] >= 3 else 'A1 gain over A2 < 3 points: not doing it'
    return v, a1


def run(rows, totals, nboot=2000, seed=0):
    sp_data = prepare(rows, totals)
    point = statistics(sp_data, totals)
    rng = np.random.default_rng(seed)
    keys = ['recall10_gain_A2', 'recall10_gain_A1', 'recall10_A1_minus_A2', 'median_F1_gain_A2', 'median_F1_gain_A1', 'n_species_F1_improved_A2']
    boot = {k: [] for k in keys}
    for _ in range(nboot):
        idx = {sp: rng.integers(0, d['n'], d['n']) for sp, d in sp_data.items()}
        r = statistics(sp_data, totals, idx)
        for k in keys:
            boot[k].append(r[k])
    ci = {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in boot.items()}
    v, a1 = verdict(point, len(sp_data))
    n = sum(d['n'] for d in sp_data.values())
    cons_B = sum(d['hitB'].sum() for d in sp_data.values()) / n * 100
    cons_full = sum(d['full'].sum() for d in sp_data.values()) / n * 100
    rates = {c: sum(d[k].sum() for d in sp_data.values()) / n * 100 for c, k in (('B', 'hitB'), ('A2', 'hitA2'), ('A1', 'hitA1'))}
    return dict(n_species=len(sp_data), n_windows=n, point=point, ci95=ci, verdict=v, A1_addendum=a1, hit_rate_sampled=rates,
                consistency=dict(B_sampled_hit_rate=cons_B, full_genome_hit_rate=cons_full, diff=cons_B - cons_full,
                                 window_effect_flag=bool(abs(cons_B - cons_full) > 5)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--rows', required=True)
    ap.add_argument('--totals', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--nboot', type=int, default=2000)
    args = ap.parse_args()
    res = run(json.load(open(args.rows)), json.load(open(args.totals)), args.nboot)
    json.dump(res, open(args.out, 'w'), indent=1)
    p, c = res['point'], res['ci95']
    print(f"species {res['n_species']}  windows {res['n_windows']}  sampled hit rates {({k: round(float(v), 1) for k, v in res['hit_rate_sampled'].items()})}")
    for k in ('recall10_gain_A2', 'recall10_gain_A1', 'recall10_A1_minus_A2', 'median_F1_gain_A2', 'n_species_F1_improved_A2'):
        print(f'  {k:28s} {p[k]:8.2f}  95% CI [{c[k][0]:.2f}, {c[k][1]:.2f}]')
    print('  verdict', res['verdict'], '|', res['A1_addendum'])
    print('  consistency', {k: (v if isinstance(v, bool) else round(float(v), 2)) for k, v in res['consistency'].items()})


if __name__ == '__main__':
    main()
