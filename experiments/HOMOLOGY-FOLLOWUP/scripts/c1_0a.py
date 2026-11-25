"""协议 42 §3.2 C1-0a：蛋白可观测性 / 乐观蛋白类别救回 oracle（关卡 C 局部数据，本地 CPU）。
用法：~/gatea-venv/bin/python c1_0a.py [--out DIR]
候选集 = list@64（Viterbi 的 top-1 结构 ∪ 64 个 FFBS 样本的结构；只保留与参考 CDS 跨度重叠、CDS >= 96 bp 的结构；按 CDS 链去重）。
蛋白等价类：候选里翻译出完全相同蛋白串（M...*，基因方向）的结构集合。
类别内冻结的 DNA 排序（不看真值）：Viterbi 结构优先（多个 Viterbi 结构按 Viterbi gain 降序）；其后按「含该结构的样本数」降序；再按「含该结构的样本的最大路径得分（CRF 对数势能和）」降序；
最后按结构坐标字典序（仅为确定性）。乐观 oracle：完美选中真值所属的蛋白类别，类别内取排序第一的结构；该结构 == 真值链才算命中。
原本 Viterbi 已命中的基因座（真值 ∈ top-1 结构集）保持命中；真值不在候选里的基因座不变（仍按 Viterbi 的命中状态，即未命中）。
"""
import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hf_common as H                                     # noqa: E402

sys.path.insert(0, str(H.GATEC / 'scripts'))
import gatec_score as GCS                                 # noqa: E402  冻结打分：score_ref（oracle@K、top-1 的 R4 类别）与 aggregate

NBOOT, SEED = 2000, 20261125                              # G05 / G08
GAIN_MIN = 2.0                                            # 协议 42 §3.2 C1-0a
MIN_CDS = 96


# ------------------------------------------------------------------ 蛋白差异类型
def diff_type(pt, pv):
    """真值蛋白 pt 对 Viterbi 对应结构的蛋白 pv 的差异类型（互斥，按顺序判）。
    去掉最长公共前缀 p 与（不与前缀重叠的）最长公共后缀 s，剩余 rt、rv。
    identical；aa_1_2（max(|rt|,|rv|) <= 2，含 1-2 个替换及 <= 2 aa 的 indel）；
    纯插入/缺失（一侧剩余为空）：位于末端 -> n_trunc / c_trunc（N 端/C 端截断或延伸），位于内部 -> indel_le10 / indel_gt10（> 10 aa，多为缺/多外显子）；
    两侧剩余都非空且 > 2：公共后缀 >= 10 aa -> internal_rewrite（内部一段被替换，其后阅读框恢复）；否则 divergent（移码/下游整体不同）。"""
    if pt == pv:
        return 'identical'
    n = min(len(pt), len(pv))
    p = 0
    while p < n and pt[p] == pv[p]:
        p += 1
    s = 0
    while s < n - p and pt[len(pt) - 1 - s] == pv[len(pv) - 1 - s]:
        s += 1
    rt, rv = len(pt) - p - s, len(pv) - p - s
    if max(rt, rv) <= 2:
        return 'aa_1_2'
    if rt == 0 or rv == 0:
        if p == 0:
            return 'n_trunc'
        if s == 0:
            return 'c_trunc'
        return 'indel_le10' if max(rt, rv) <= 10 else 'indel_gt10'
    return 'internal_rewrite' if s >= 10 else 'divergent'


DIFF_ORDER = ['identical', 'aa_1_2', 'n_trunc', 'c_trunc', 'indel_le10', 'indel_gt10', 'internal_rewrite', 'divergent', 'no_viterbi_call']


# ------------------------------------------------------------------ 候选集与 oracle
def ovl(a, b):
    return sum(max(0, min(x1, y1) - max(x0, y0)) for x0, x1 in a for y0, y1 in b)


def build_candidates(rec, d):
    """返回 (cands, viterbi_list)。cands: {结构: dict(freq, best_score, vit_rank)}；viterbi_list：与参考跨度重叠且 CDS >= 96 的 top-1 结构（按 gain 降序）。"""
    lo, hi = rec['cds'][0][0], rec['cds'][-1][1]
    structs = [tuple(tuple(e) for e in s) for s in d['structs']]
    cands = {}
    vit = []
    for c in sorted(d['top1'], key=lambda c: -c['gain']):
        ex = tuple(tuple(e) for e in c['exons'])
        if ex[0][0] < hi and ex[-1][1] > lo and GCS.cds_ok(ex) and ex not in vit:
            vit.append(ex)
    for ex in vit:
        cands[ex] = dict(freq=0, best_score=-np.inf)
    for sidx, (sl, sc) in enumerate(zip(d['samples'], d['sample_scores'])):
        for i in sorted(set(sl)):
            ex = structs[i]
            if not GCS.cds_ok(ex):
                continue
            c = cands.setdefault(ex, dict(freq=0, best_score=-np.inf))
            c['freq'] += 1
            c['best_score'] = max(c['best_score'], sc)
    return cands, vit


def rank_key(ex, cands, vit, mode='vit_first'):
    c = cands[ex]
    v = vit.index(ex) if ex in vit else None
    if mode == 'vit_first':
        return (0 if v is not None else 1, v if v is not None else 0, -c['freq'], -c['best_score'], ex)
    return (-c['freq'], 0 if v is not None else 1, v if v is not None else 0, -c['best_score'], ex)    # 敏感性：频率优先


def oracle_pick(truth, cands, vit, prots, mode='vit_first'):
    """完美选中真值所属蛋白类别后，类别内按冻结 DNA 排序选第一个结构。返回 (选中的结构 或 None, 类别大小)。真值蛋白不在候选里 -> (None, 0)。"""
    pt = prots[truth] if truth in prots else None
    if pt is None:
        return None, 0
    cls = [e for e in cands if prots[e] == pt]
    if not cls:
        return None, 0
    return min(cls, key=lambda e: rank_key(e, cands, vit, mode)), len(cls)


def oracle_hit(truth, cands, vit, prots, mode='vit_first'):
    """规则：Viterbi 已命中则保持命中；否则（真值在候选集）oracle 选中的结构 == 真值才命中；真值不在候选里保持未命中。"""
    if truth in vit:
        return 1
    if truth not in cands:
        return 0
    pick, _ = oracle_pick(truth, cands, vit, prots, mode)
    return int(pick == truth)


def locus_row(rec, d, seq):
    truth = tuple(tuple(e) for e in rec['cds'])
    base = GCS.score_ref(rec, d)                                          # 冻结打分：oracle['1']、oracle['64']、top1_cat
    cands, vit = build_candidates(rec, d)
    prots = {ex: H.protein(seq, rec['ws'], ex, rec['strand']) for ex in cands}
    pt = H.protein(seq, rec['ws'], truth, rec['strand'])
    prots_t = dict(prots)
    prots_t.setdefault(truth, pt)
    in_list = truth in cands
    assert int(in_list or truth in vit) == base['oracle']['64'], rec['id']
    assert int(truth in vit) == base['oracle']['1'], rec['id']
    o_vit = oracle_hit(truth, cands, vit, prots_t)
    o_freq = oracle_hit(truth, cands, vit, prots_t, 'freq_first')
    # Viterbi 对应结构：与真值 CDS 重叠最大的 top-1 结构
    vbest = max(vit, key=lambda e: ovl(e, truth)) if vit else None
    dt = diff_type(pt, prots[vbest]) if vbest is not None else 'no_viterbi_call'
    classes = defaultdict(list)
    for e in cands:
        classes[prots[e]].append(e)
    pick, csize = oracle_pick(truth, cands, vit, prots_t) if (in_list or truth in vit) else (None, 0)
    row = dict(id=rec['id'], species=rec['species'], stratum=rec['stratum'], top1_cat=base['top1_cat'], n_exons=rec['n_exons'],
               o1=base['oracle']['1'], o64=base['oracle']['64'], orc=o_vit, orc_freqfirst=o_freq,
               n_struct=len(cands), n_class=len(classes),
               prot_vit_eq_truth=int(any(prots[e] == pt for e in vit)),             # 任一 Viterbi 结构的蛋白 == 真值蛋白
               prot_best_vit_eq_truth=int(dt == 'identical'),
               prot_in_list=int(pt in classes), truth_in_list=int(in_list or truth in vit),
               truth_class_size=csize, truth_class_first=int(pick == truth) if pick is not None else None,
               truth_class_has_vit=int(any(prots[e] == pt for e in vit)), diff_type=dt)
    if dt != 'identical' and vbest is not None:
        row['vit_len_aa'], row['truth_len_aa'] = len(prots[vbest]), len(pt)
    return row


# ------------------------------------------------------------------ 加权与 bootstrap
def weights(rows, totals):
    cnt = Counter((r['species'], r['stratum']) for r in rows)
    return np.array([totals[r['species']]['N_' + r['stratum']] / cnt[(r['species'], r['stratum'])] for r in rows])


def wmean(v, w, mask=None):
    v, w = np.asarray(v, float), np.asarray(w, float)
    if mask is not None:
        v, w = v[mask], w[mask]
    return float(100 * (v * w).sum() / w.sum()) if w.sum() > 0 else float('nan')


def boot(rows, totals, fns, nboot=NBOOT, seed=SEED):
    """物种 × 层内配对重抽基因座（G05）；fns：{名: f(行下标数组, 权重数组) -> 标量}。重抽后权重 = N / n 不变（n 不变）。"""
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r['species'], r['stratum'])].append(i)
    keys = sorted(groups)
    w = weights(rows, totals)
    rng = np.random.default_rng(seed)
    out = {k: [] for k in fns}
    for _ in range(nboot):
        idx = np.concatenate([np.array(groups[g])[rng.integers(0, len(groups[g]), size=len(groups[g]))] for g in keys])
        for k, f in fns.items():
            out[k].append(f(idx, w[idx]))
    return {k: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in out.items()}


def ci_lower(point, ci):
    return ci[0]


def verdict(gain, ci):
    """G09：点估计 >= 2.0 且 CI 下界 > 0 -> GO（并给出 CI 下界是否 >= 2.0）；CI 上界 < 2.0 -> NO-GO；其余 INCONCLUSIVE。"""
    if ci[1] < GAIN_MIN:
        return 'NO-GO'
    if gain >= GAIN_MIN and ci[0] > 0:
        return 'GO'
    return 'INCONCLUSIVE'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(H.HERE.parent / 'results' / 'c1_0a'))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    recs = {w['id']: w for w in json.load(open(H.GATEC / 'data' / 'windows_manifest.json'))['windows']}
    totals = json.load(open(H.GATEC / 'data' / 'panel_totals.json'))
    seqs = H.read_fasta(H.GATEC / 'data' / 'windows.fa')
    rows = []
    for wid, rec in recs.items():
        d = json.load(open(H.GATEC / 'results' / 'full' / 'res' / f'{wid}.json'))
        assert len(seqs[wid]) == rec['we'] - rec['ws']
        rows.append(locus_row(rec, d, seqs[wid]))
    w = weights(rows, totals)
    col = lambda k: np.array([r[k] if r[k] is not None else np.nan for r in rows], float)
    o1, o64, orc = col('o1'), col('o64'), col('orc')

    # --- 复现检查：与冻结 gatec_score 的 R(1)、R(64) 对照
    frozen_rows = [dict(species=r['species'], stratum=r['stratum'], top1_cat=r['top1_cat'], oracle={'1': r['o1'], '5': r['o64'], '20': r['o64'], '64': r['o64']}) for r in rows]
    est = GCS.aggregate(frozen_rows, totals)
    R1, R64 = wmean(o1, w), wmean(o64, w)
    repro = dict(R1_here=R1, R64_here=R64, R1_frozen=est['R'][1], R64_frozen=est['R'][64], ref_R1=56.43, ref_R64=68.25,
                 ok=bool(abs(R1 - 56.43) < 0.005 and abs(R64 - 68.25) < 0.005 and abs(R1 - est['R'][1]) < 1e-9))
    Rorc = wmean(orc, w)
    gain = Rorc - R1

    fns = dict(R1=lambda i, ww: wmean(o1[i], ww), R64=lambda i, ww: wmean(o64[i], ww), Rorc=lambda i, ww: wmean(orc[i], ww),
               gain=lambda i, ww: wmean(orc[i], ww) - wmean(o1[i], ww),
               gain_if_perfect_candidate_pick=lambda i, ww: wmean(o64[i], ww) - wmean(o1[i], ww),
               prot_same_all=lambda i, ww: wmean(col('prot_best_vit_eq_truth')[i], ww))
    cis = boot(rows, totals, fns)

    # --- 描述量
    def block(mask):
        m = np.asarray(mask)
        return dict(n=int(m.sum()), N_weighted=float(w[m].sum()), R1=wmean(o1, w, m), R64=wmean(o64, w, m), Rorc=wmean(orc, w, m), gain=wmean(orc, w, m) - wmean(o1, w, m),
                    prot_same_pct=wmean(col('prot_best_vit_eq_truth'), w, m))
    strat = {}
    strat['stratum'] = {s: block([r['stratum'] == s for r in rows]) for s in ('M', 'H')}
    strat['species'] = {s: block([r['species'] == s for r in rows]) for s in sorted({r['species'] for r in rows})}
    strat['top1_cat'] = {c: block([r['top1_cat'] == c for r in rows]) for c in sorted({r['top1_cat'] for r in rows})}

    miss = o1 == 0
    resc = (o1 == 0) & (o64 == 1)                                           # 真值在 list@64 但 Viterbi 未命中（可救回的上限，555 个）
    dist = {}
    for name, m in (('all_loci', np.ones(len(rows), bool)), ('viterbi_miss', miss), ('rescuable_list64', resc)):
        c = Counter(r['diff_type'] for r, mm in zip(rows, m) if mm)
        tot_w = w[m].sum()
        dist[name] = {t: dict(n=int(c.get(t, 0)), weighted_pct=float(100 * sum(wi for r, wi, mm in zip(rows, w, m) if mm and r['diff_type'] == t) / tot_w)) for t in DIFF_ORDER}
    dist['viterbi_miss_by_R4'] = {cat: {t: sum(1 for r in rows if r['top1_cat'] == cat and r['diff_type'] == t) for t in DIFF_ORDER}
                                  for cat in sorted({r['top1_cat'] for r in rows}) if cat != 'hit'}

    inl = col('truth_in_list') == 1
    tc = col('truth_class_size')
    desc = dict(
        prot_same_all=wmean(col('prot_best_vit_eq_truth'), w), prot_same_all_n=int(col('prot_best_vit_eq_truth').sum()),
        prot_same_given_dna_miss=wmean(col('prot_best_vit_eq_truth'), w, miss), prot_same_given_dna_miss_n=int(col('prot_best_vit_eq_truth')[miss].sum()), n_dna_miss=int(miss.sum()),
        prot_any_vit_eq_truth_all=wmean(col('prot_vit_eq_truth'), w),
        prot_level_R1=wmean(col('prot_vit_eq_truth'), w), prot_level_R64=wmean(col('prot_in_list'), w),
        truth_struct_in_list64_n=int(inl.sum()),
        truth_class_unique_pct=wmean(tc == 1, w, inl), truth_class_unique_n=int((tc[inl] == 1).sum()),
        truth_class_size_mean=float(np.mean(tc[inl])), truth_class_size_median=float(np.median(tc[inl])), truth_class_size_max=int(np.max(tc[inl])),
        truth_class_first_pct=wmean(col('truth_class_first') == 1, w, inl), truth_class_first_n=int((col('truth_class_first')[inl] == 1).sum()),
        rescuable_n=int(resc.sum()), rescuable_weighted_pct_of_all=wmean(resc, w),
        rescuable_truth_class_has_vit_n=int(col('truth_class_has_vit')[resc].sum()),
        rescued_n=int(((orc == 1) & (o1 == 0)).sum()), rescued_weighted_pct_of_all=wmean((orc == 1) & (o1 == 0), w),
        lost_in_class_n=int(((o64 == 1) & (orc == 0)).sum()),
        broke_correct_n=int(((o1 == 1) & (orc == 0)).sum()),
        orc_freqfirst_R=wmean(col('orc_freqfirst'), w), orc_freqfirst_gain=wmean(col('orc_freqfirst'), w) - R1,
        n_class_mean=float(np.mean(col('n_class'))), n_class_median=float(np.median(col('n_class'))),
        n_struct_mean=float(np.mean(col('n_struct'))), n_struct_median=float(np.median(col('n_struct'))),
        n_class_ge2_pct=wmean(col('n_class') >= 2, w))
    # 类别内排序失败的细节：真值蛋白类别里 Viterbi 同类（同蛋白不同结构，纯蛋白分数无法区分）与「类别内频率不敌」
    fail = [r for r in rows if r['truth_in_list'] == 1 and r['o1'] == 0 and r['orc'] == 0]
    desc['rescuable_but_oracle_fail'] = dict(n=len(fail), truth_class_has_vit=int(sum(r['truth_class_has_vit'] for r in fail)), other=int(sum(1 - r['truth_class_has_vit'] for r in fail)))
    # 无同蛋白区分力：可救回基因座里，真值蛋白 == Viterbi 蛋白（纯蛋白打分器看不出差别）
    desc['rescuable_prot_same_as_vit_n'] = int(sum(1 for r in rows if r['o1'] == 0 and r['truth_in_list'] == 1 and r['diff_type'] == 'identical'))

    hasv = np.array([r['diff_type'] != 'no_viterbi_call' for r in rows])
    desc['gain_restricted_to_loci_with_viterbi_call'] = wmean(resc & hasv, w)          # 只算 Viterbi 在该处有预测（纯重排序可处理）的救回
    desc['gain_loci_without_viterbi_call'] = wmean(resc & ~hasv, w)                    # Viterbi 在该处无预测：还需要「该不该报基因」的接受/拒绝决策，不只是类别间重排序
    desc['rescuable_without_viterbi_call_n'] = int((resc & ~hasv).sum())
    desc['rescuable_with_viterbi_call_n'] = int((resc & hasv).sum())
    decision = verdict(gain, cis['gain'])
    res = dict(protocol='docs/review_20261016/42_homology_followup_protocol.md §3.2 C1-0a', n_rows=len(rows), reproduction=repro,
               R1=R1, R64=R64, R_oracle=Rorc, gain=gain, CI95=cis, threshold_gain=GAIN_MIN, verdict=decision,
               verdict_note='G09：点估计 >= 2.0 且 CI 下界 > 0 判 GO；CI 上界 < 2.0 判 NO-GO；其余 INCONCLUSIVE。另报告 CI 下界是否也 >= 2.0。',
               ci_lower_ge_threshold=bool(cis['gain'][0] >= GAIN_MIN), descriptive=desc, stratified=strat, diff_types=dist,
               tie_break='Viterbi 结构优先（多个按 gain 降序）> 含该结构的样本数降序 > 含该结构样本的最大路径得分降序 > 坐标字典序',
               bootstrap=dict(n=NBOOT, seed=SEED, scheme='物种 x 层内配对重抽基因座'), rows=rows)
    json.dump(res, open(out / 'result.json', 'w'), indent=1, default=float)
    print(json.dumps({k: res[k] for k in ('reproduction', 'R1', 'R64', 'R_oracle', 'gain', 'CI95', 'verdict', 'ci_lower_ge_threshold')}, indent=1))
    print(json.dumps(desc, indent=1))


if __name__ == '__main__':
    main()
