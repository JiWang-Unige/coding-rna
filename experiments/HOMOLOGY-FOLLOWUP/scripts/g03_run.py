"""协议 42 G03（选出 B*）、C2-1（局部 MBR 对 Viterbi）、C1-0b（蛋白类别乐观救回对 B*）。本地 CPU。
用法： ~/gatea-venv/bin/python g03_run.py [--prelim] [--out-root DIR]
  --prelim：不用 PSAURON（跳过 P2），结果写到 scratch，不作为最终结果；最终运行要求 PSAURON 打分全部完成。
冻结规则（在看到任何 DEV-select 结果之前写定）：
  * 三个 MBR 变体：chain_map / junction / gene_event（定义见 g03_common）。主 MBR 变体 = DEV-select 精确召回最高者；并列按 chain_map > junction > gene_event。
  * B* = {主 MBR, P0, P1, P2} 中 DEV-select 精确召回最高者；并列按 MBR > P0 > P1 > P2（更简单者优先）。
  * 排序器：L2 逻辑回归（C = 1，不调参），只在 DEV-fit 上拟合（训练行 = 真值在候选集里且候选数 >= 2 的基因座的全部候选；标签 = 精确命中）。无随机性（seed 0 记录在案）。
  * DEV-gate 不参与任何选择，只报告。
"""
import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g03_common as G
import g03_psauron as PS
import hf_common as H
import c1_0a as C1

NBOOT, SEED = C1.NBOOT, C1.SEED
MBR_ORDER = ['chain_map', 'junction', 'gene_event']
RULE_ORDER = ['MBR', 'P0', 'P1', 'P2']
MIN_GAIN, H_DROP_MAX = 1.0, 1.0


def build(recs, res_dir, seqs):
    out = []
    for rec in recs:
        loc = G.Locus(rec, G.load_locus(rec, res_dir))
        s = seqs[rec['id']]
        dna_of = {e: H.cds_dna(s, rec['ws'], e, rec['strand']) for e in loc.cands}
        truth = tuple(tuple(e) for e in rec['cds'])
        tdna = H.cds_dna(s, rec['ws'], truth, rec['strand'])
        out.append(dict(rec=rec, loc=loc, dna_of=dna_of, truth=truth, truth_dna=tdna))
    return out


def attach_feats(items, codon, ps):
    for it in items:
        it['feats'] = G.locus_features(it['loc'], it['dna_of'], codon, ps)


def train(items_fit, names):
    X, y = [], []
    for it in items_fit:
        loc = it['loc']
        if len(loc.cands) >= 2 and it['truth'] in loc.cands:
            for e in loc.cands:
                X.append([it['feats'][e][n] for n in names])
                y.append(float(e == it['truth']))
    X, y = np.array(X), np.array(y)
    m = G.LogReg(names).fit(X, y)
    return m, len(y), int(y.sum())


def picks_for(items, rules):
    """rules: {名: 函数(item)->结构或 None}。返回 {名: [pick]}。"""
    return {n: [f(it) for it in items] for n, f in rules.items()}


def hits(items, picks):
    return np.array([int(p is not None and p == it['truth']) for it, p in zip(items, picks)], float)


def recall(h, w=None):
    return float(100 * (h if w is None else h * w).sum() / (len(h) if w is None else w.sum()))


def verdict_gain(point, ci, minimum, guard_ok=True):
    """G09：点估计 >= 最小效应且 CI 下界 > 0 且护栏满足 -> GO；护栏违反或 CI 上界 < 最小效应 -> NO-GO；其余 INCONCLUSIVE。"""
    if not guard_ok or ci[1] < minimum:
        return 'NO-GO'
    if point >= minimum and ci[0] > 0:
        return 'GO'
    return 'INCONCLUSIVE'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--prelim', action='store_true')
    ap.add_argument('--out-root', default=str(G.EXP / 'results'))
    args = ap.parse_args()
    root = Path(args.out_root)
    t0 = time.time()
    ps = None
    if not args.prelim:
        ps = PS.load_all()
        need = PS.enumerate_dna()
        miss = [k for k in need if k not in ps]
        if miss:
            sys.exit(f'PSAURON 打分未完成：缺 {len(miss)} / {len(need)}')
    # ------------------------------------------------------------ DEV
    dev_recs = G.load_dev()
    dev_seqs = G.read_fasta_any(G.EXP / 'data' / 'dev_windows.fa.gz')
    dev = build(dev_recs, G.DEV_RES, dev_seqs)
    fit = [it for it in dev if it['rec']['split'] == 'fit']
    sel = [it for it in dev if it['rec']['split'] == 'select']
    gate = [it for it in dev if it['rec']['split'] == 'gate']
    codon = G.codon_table([it['truth_dna'] for it in fit])           # 只用 DEV-fit 真值
    attach_feats(dev, codon, ps)
    print('DEV built', len(dev), len(fit), len(sel), len(gate), f'{time.time() - t0:.0f}s', flush=True)
    models, tinfo = {}, {}
    sets = dict(P0=G.FEATS_P0, P1=G.FEATS_P1)
    if ps is not None:
        sets['P2'] = G.FEATS_P2
    for n, names in sets.items():
        models[n], nr, npos = train(fit, names)
        tinfo[n] = dict(n_rows=nr, n_pos=npos, n_feat=len(names))
    rules = {f'MBR:{u}': (lambda it, u=u: G.mbr_pick(it['loc'], u)) for u in MBR_ORDER}
    for n in models:
        rules[n] = (lambda it, n=n: G.rank_pick(it['loc'], it['feats'], models[n]))
    dev_stats = {}
    for name, items in (('fit', fit), ('select', sel), ('gate', gate)):
        pk = picks_for(items, rules)
        st = {n: recall(hits(items, p)) for n, p in pk.items()}
        st['viterbi'] = recall(np.array([float(it['truth'] in it['loc'].vit) for it in items]))
        st['oracle64'] = recall(np.array([float(it['truth'] in it['loc'].cands) for it in items]))
        st['n'] = len(items)
        dev_stats[name] = st
    # 冻结的选择
    s = dev_stats['select']
    mbr_best = max(MBR_ORDER, key=lambda u: (round(s[f'MBR:{u}'], 9), -MBR_ORDER.index(u)))
    avail = [r for r in RULE_ORDER if r == 'MBR' or r in models]
    cand_rules = {'MBR': s[f'MBR:{mbr_best}'], **{r: s[r] for r in avail if r != 'MBR'}}
    bstar = max(avail, key=lambda r: (round(cand_rules[r], 9), -RULE_ORDER.index(r)))
    bstar_name = f'MBR:{mbr_best}' if bstar == 'MBR' else bstar
    print('DEV select', json.dumps({k: round(v, 2) for k, v in s.items()}), flush=True)
    print('MBR best', mbr_best, 'B*', bstar_name, flush=True)
    # 逐物种（DEV-select）
    dev_sel_sp = {}
    for sp in sorted({it['rec']['species'] for it in sel}):
        sub = [it for it in sel if it['rec']['species'] == sp]
        pk = picks_for(sub, {bstar_name: rules[bstar_name], f'MBR:{mbr_best}': rules[f'MBR:{mbr_best}']})
        dev_sel_sp[sp] = dict(n=len(sub), viterbi=recall(np.array([float(it['truth'] in it['loc'].vit) for it in sub])), **{k: recall(hits(sub, v)) for k, v in pk.items()})
    coefs = {n: dict(zip(m.names + ['intercept'], [float(x) for x in m.w])) for n, m in models.items()}
    g03 = dict(protocol='docs/review_20261016/42_homology_followup_protocol.md G03', prelim=args.prelim, psauron=(ps is not None),
               split_counts={k: v['n'] for k, v in dev_stats.items()}, dev_recall=dev_stats, dev_select_by_species=dev_sel_sp,
               mbr_variant_selected=mbr_best, B_star=bstar_name, B_star_rule=bstar, train=tinfo, coefficients_standardized=coefs,
               selection_rule='MBR 变体与 B*：DEV-select 精确召回最高，并列取更简单者（chain_map>junction>gene_event；MBR>P0>P1>P2）',
               seconds=time.time() - t0)
    # ------------------------------------------------------------ 关卡 C
    recs, totals = G.load_gatec()
    gseqs = G.read_fasta_any(H.GATEC / 'data' / 'windows.fa')
    gc = build(recs, G.GC_RES, gseqs)
    attach_feats(gc, codon, ps)
    mname = f'MBR:{mbr_best}'
    pk = picks_for(gc, {mname: rules[mname], bstar_name: rules[bstar_name], **{n: rules[n] for n in rules}})
    rows = [dict(id=it['rec']['id'], species=it['rec']['species'], stratum=it['rec']['stratum']) for it in gc]
    w = C1.weights(rows, totals)
    o1 = np.array([float(it['truth'] in it['loc'].vit) for it in gc])
    o64 = np.array([float(it['truth'] in it['loc'].cands) for it in gc])
    hasv = np.array([float(len(it['loc'].vit) > 0) for it in gc])
    Hm = np.array([r['stratum'] == 'H' for r in rows])
    Mm = ~Hm
    frozen_rows = [dict(species=r['species'], stratum=r['stratum'], top1_cat='x', oracle={'1': a, '5': b, '20': b, '64': b}) for r, a, b in zip(rows, o1, o64)]
    est = C1.GCS.aggregate(frozen_rows, totals)
    repro = dict(R1=C1.wmean(o1, w), R64=C1.wmean(o64, w), frozen_R1=est['R'][1], frozen_R64=est['R'][64])
    assert abs(repro['R1'] - 56.43) < 0.005 and abs(repro['R64'] - 68.25) < 0.005, repro
    c10a = json.load(open(G.EXP / 'results' / 'c1_0a' / 'result.json'))
    orc_by_id = {r['id']: float(r['orc']) for r in c10a['rows']}
    orc = np.array([orc_by_id[r['id']] for r in rows])
    assert abs(C1.wmean(orc, w) - c10a['R_oracle']) < 1e-9
    hm = hits(gc, pk[mname])
    hb = hits(gc, pk[bstar_name])
    hall = {n: hits(gc, p) for n, p in pk.items()}
    wm = C1.wmean

    def trip(h):
        """给定命中向量 h：主口径 / 敏感性 A（Viterbi 无预测处弃权）/ 敏感性 B（只在 Viterbi 有预测的基因座上算）。"""
        return dict(main=h, A=h * hasv, hasv=h)
    fns = {}
    for tag, h in (('mbr', hm), ('bstar', hb)):
        fns[f'{tag}_R'] = lambda i, ww, h=h: wm(h[i], ww)
        fns[f'{tag}_gain'] = lambda i, ww, h=h: wm(h[i], ww) - wm(o1[i], ww)
        fns[f'{tag}_Hgain'] = lambda i, ww, h=h: wm(h[i], ww, Hm[i]) - wm(o1[i], ww, Hm[i])
        fns[f'{tag}_Mgain'] = lambda i, ww, h=h: wm(h[i], ww, Mm[i]) - wm(o1[i], ww, Mm[i])
        fns[f'{tag}_A_gain'] = lambda i, ww, h=h: wm((h * hasv)[i], ww) - wm(o1[i], ww)
        fns[f'{tag}_A_Hgain'] = lambda i, ww, h=h: wm((h * hasv)[i], ww, Hm[i]) - wm(o1[i], ww, Hm[i])
        fns[f'{tag}_B_gain'] = lambda i, ww, h=h: wm(h[i], ww, hasv[i] > 0) - wm(o1[i], ww, hasv[i] > 0)
        fns[f'{tag}_B_Hgain'] = lambda i, ww, h=h: wm(h[i], ww, Hm[i] & (hasv[i] > 0)) - wm(o1[i], ww, Hm[i] & (hasv[i] > 0))
    fns['R1'] = lambda i, ww: wm(o1[i], ww)
    fns['orc_R'] = lambda i, ww: wm(orc[i], ww)
    fns['c10b'] = lambda i, ww: wm(orc[i], ww) - wm(hb[i], ww)
    fns['c10b_A'] = lambda i, ww: wm((orc * hasv)[i], ww) - wm((hb * hasv)[i], ww)
    fns['c10b_B'] = lambda i, ww: wm(orc[i], ww, hasv[i] > 0) - wm(hb[i], ww, hasv[i] > 0)
    fns['mbr_vs_bstar'] = lambda i, ww: wm(hm[i], ww) - wm(hb[i], ww)
    cis = C1.boot(rows, totals, fns)
    pt = {k: f(np.arange(len(rows)), w) for k, f in fns.items()}

    def species_table(h):
        out = {}
        for sp in sorted({r['species'] for r in rows}):
            m = np.array([r['species'] == sp for r in rows])
            out[sp] = dict(n=int(m.sum()), viterbi=wm(o1, w, m), rule=wm(h, w, m), diff=wm(h, w, m) - wm(o1, w, m), diff_A=wm(h * hasv, w, m) - wm(o1, w, m))
        return out
    sp_m, sp_b = species_table(hm), species_table(hb)
    nlo = lambda t: int(sum(v['diff'] < -1e-9 for v in t.values()))

    def block(tag, h, spt):
        d = {k[len(tag) + 1:]: dict(point=pt[k], ci=cis[k]) for k in pt if k.startswith(tag + '_')}
        d['recall_by_stratum'] = dict(M=dict(viterbi=wm(o1, w, Mm), rule=wm(h, w, Mm)), H=dict(viterbi=wm(o1, w, Hm), rule=wm(h, w, Hm)))
        d['n_species_not_lower'] = int(len(spt) - nlo(spt))
        d['species'] = spt
        d['n_changed'] = dict(gained=int(((h == 1) & (o1 == 0)).sum()), lost=int(((h == 0) & (o1 == 1)).sum()),
                              gained_at_no_viterbi_call=int(((h == 1) & (o1 == 0) & (hasv == 0)).sum()),
                              rule_called_where_viterbi_none=int(sum(1 for it, p in zip(gc, pk[tag_name[tag]]) if p is not None and not it['loc'].vit)))
        return d
    tag_name = {'mbr': mname, 'bstar': bstar_name}
    mb, bb = block('mbr', hm, sp_m), block('bstar', hb, sp_b)
    # ---- C2-1
    g_ = pt['mbr_gain']; gci = cis['mbr_gain']; hg = pt['mbr_Hgain']
    guard = hg >= -H_DROP_MAX
    c2 = dict(protocol='42 §3.2 C2-1', mbr_variant=mname, R_viterbi=pt['R1'], R_mbr=pt['mbr_R'], gain=g_, gain_ci=gci, H_gain=hg, H_gain_ci=cis['mbr_Hgain'],
              pass_point=bool(g_ >= MIN_GAIN), pass_ci=bool(gci[0] > 0), pass_guard_H=bool(guard), verdict=verdict_gain(g_, gci, MIN_GAIN, guard),
              sensitivity_A_abstain_where_viterbi_none=dict(gain=pt['mbr_A_gain'], ci=cis['mbr_A_gain'], H_gain=pt['mbr_A_Hgain'], H_ci=cis['mbr_A_Hgain'],
                                                            verdict=verdict_gain(pt['mbr_A_gain'], cis['mbr_A_gain'], MIN_GAIN, pt['mbr_A_Hgain'] >= -H_DROP_MAX)),
              sensitivity_B_subset_with_viterbi_call=dict(gain=pt['mbr_B_gain'], ci=cis['mbr_B_gain'], H_gain=pt['mbr_B_Hgain'], H_ci=cis['mbr_B_Hgain'],
                                                          verdict=verdict_gain(pt['mbr_B_gain'], cis['mbr_B_gain'], MIN_GAIN, pt['mbr_B_Hgain'] >= -H_DROP_MAX)),
              detail=mb, bootstrap=dict(n=NBOOT, seed=SEED))
    # ---- C1-0b
    d_ = pt['c10b']
    c1 = dict(protocol='42 §3.2 C1-0b', B_star=bstar_name, R_oracle=pt['orc_R'], R_bstar=pt['bstar_R'], gain_oracle_over_bstar=d_, ci=cis['c10b'],
              passed=bool(d_ >= MIN_GAIN), action='通过：继续 C1-1' if d_ >= MIN_GAIN else '不足：停止 C1',
              g09_label=verdict_gain(d_, cis['c10b'], MIN_GAIN),
              sensitivity_A_abstain_where_viterbi_none=dict(gain=pt['c10b_A'], ci=cis['c10b_A'], passed=bool(pt['c10b_A'] >= MIN_GAIN)),
              sensitivity_B_subset_with_viterbi_call=dict(gain=pt['c10b_B'], ci=cis['c10b_B'], passed=bool(pt['c10b_B'] >= MIN_GAIN)),
              bstar_vs_viterbi=dict(gain=pt['bstar_gain'], ci=cis['bstar_gain'], H_gain=pt['bstar_Hgain'], H_ci=cis['bstar_Hgain'],
                                    A_gain=pt['bstar_A_gain'], A_ci=cis['bstar_A_gain'], B_gain=pt['bstar_B_gain'], B_ci=cis['bstar_B_gain']),
              detail=bb, mbr_vs_bstar=dict(diff=pt['mbr_vs_bstar'], ci=cis['mbr_vs_bstar']), bootstrap=dict(n=NBOOT, seed=SEED))
    g03['gatec'] = dict(reproduction=repro, recall_weighted={n: wm(h, w) for n, h in hall.items()} | dict(viterbi=pt['R1'], oracle64=wm(o64, w), oracle_class=pt['orc_R']),
                        n_loci_with_viterbi_call=int(hasv.sum()), n_loci=len(rows))
    g03['gatec_rows'] = [dict(id=r['id'], o1=int(a), o64=int(b), orc=int(c), mbr=int(d), bstar=int(e), hasv=int(f)) for r, a, b, c, d, e, f in zip(rows, o1, o64, orc, hm, hb, hasv)]
    outs = [(root / 'g03', g03), (root / 'c2_1', c2), (root / 'c1_0b', c1)]
    for d, obj in outs:
        d.mkdir(parents=True, exist_ok=True)
        json.dump(obj, open(d / 'result.json', 'w'), indent=1, default=float)
    print(json.dumps(dict(B_star=bstar_name, mbr=mname, c2_1={k: c2[k] for k in ('R_viterbi', 'R_mbr', 'gain', 'gain_ci', 'H_gain', 'H_gain_ci', 'verdict')},
                          c1_0b={k: c1[k] for k in ('R_oracle', 'R_bstar', 'gain_oracle_over_bstar', 'ci', 'passed', 'g09_label')}), indent=1, default=float))
    print(f'done {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
