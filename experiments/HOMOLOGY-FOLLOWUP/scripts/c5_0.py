"""协议 42 §3.2 C5-0：单剪接点偏移的几何描述（只描述，不设门槛；关卡 C 局部数据，本地 CPU）。
对象 = top-1（Viterbi）的 R4 类别为 single_junction_shift 的抽样参考（协议 39 §5.2；类别由冻结 gatec_score.score_ref 给出），共 225 个。
预测结构 = 与真值 CDS 重叠最大的 top-1 结构（与冻结 long_gene_strata.classify 选 best 的规则一致）。
差异剪接点：真值与预测各有恰一个剪接点不同（R4 定义）；剪接点 = (前一外显子终点 e, 后一外显子起点 s)，基因组左边界 = e，右边界 = s。
链方向：+ 链左 = 供体、右 = 受体；- 链左 = 受体、右 = 供体。「外显子侧碱基」：左边界 e-1，右边界 s（外显子里紧挨内含子的那个碱基）。
偏移（基因方向，有符号）= sgn * (预测边界 - 真值边界)，sgn = +1（+ 链）/ -1（- 链）；> 0 表示预测边界在基因方向更下游。
token 几何：关卡 C 的窗口序列本身被当成一个 contig（局部坐标从 0 起），按 8,192/6,144 的网格切编码窗口（hf_common.Geometry，复制冻结的 starts/context_segments），
碱基归属于「最近中心」的编码窗口；token 从该编码窗口的「定向起点」起算（+ 链窗口左端；- 链窗口右端），每 6 个碱基一组。
「同一 token」= 真值与预测的外显子侧碱基属于同一归属窗口且 token 号相同。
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
import c1_0a as C1                                        # noqa: E402

GCS = C1.GCS

DIST_BINS = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (7, 12), (13, 30), (31, 100), (101, 10 ** 9)]
EDGE_BINS = [(0, 63), (64, 255), (256, 1023), (1024, 2047), (2048, 10 ** 9)]


def bin_of(v, bins):
    for a, b in bins:
        if a <= v <= b:
            return f'{a}' if a == b else (f'{a}-{b}' if b < 10 ** 9 else f'>={a}')


def best_pred(rec, d):
    truth = tuple(tuple(e) for e in rec['cds'])
    cs = [tuple(tuple(e) for e in c['exons']) for c in d['top1']]
    cs = [c for c in cs if GCS.cds_ok(c) and C1.ovl(c, truth) > 0]
    return max(cs, key=lambda c: C1.ovl(c, truth)) if cs else None


def diff_boundaries(truth, pred):
    """真值与预测差异的剪接点边界：[(side, 真值边界, 预测边界)]，side 'L'（e）或 'R'（s）。要求恰一个剪接点不同。"""
    JR = {(truth[i][1], truth[i + 1][0]) for i in range(len(truth) - 1)}
    JQ = {(pred[i][1], pred[i + 1][0]) for i in range(len(pred) - 1)}
    A, B = JR - JQ, JQ - JR
    assert len(truth) == len(pred) and len(A) == 1 and len(B) == 1
    (e1, s1), (e2, s2) = list(A)[0], list(B)[0]
    out = []
    if e1 != e2:
        out.append(('L', e1, e2))
    if s1 != s2:
        out.append(('R', s1, s2))
    return out


def boundary_event(side, tb, pb, strand, ws, geo):
    sgn = 1 if strand == '+' else -1
    role = ('donor' if side == 'L' else 'acceptor') if strand == '+' else ('acceptor' if side == 'L' else 'donor')
    off = sgn * (pb - tb)
    def exon_base(b):                                      # 外显子侧碱基（局部坐标）
        return (b - 1 if side == 'L' else b) - ws
    pt, pp = exon_base(tb), exon_base(pb)
    wt, tt, it, ot = geo.token(pt, strand)
    wp, tp, ip, op = geo.token(pp, strand)
    # 边界（两个碱基之间的切口）在定向坐标里的位置：切口 = 外显子侧碱基与内含子侧碱基之间；落在 token 边缘（cut % 6 == 0）时 = token 间界
    cut_t = ot + 1 if ((strand == '+') == (side == 'L')) else ot      # 外显子侧碱基在切口之前（定向）时，切口 = o+1，否则 = o
    cut_p = op + 1 if ((strand == '+') == (side == 'L')) else op
    et, st_ = geo.edge_dist(pt)
    return dict(side=side, role=role, offset=off, dist=abs(off), true_base=pt, pred_base=pp,
                same_owner=int(wt == wp), same_token=int(wt == wp and tt == tp), adjacent_token=int(wt == wp and abs(tt - tp) <= 1),
                true_pos_in_token=it, pred_pos_in_token=ip, true_cut_mod6=cut_t % 6, pred_cut_mod6=cut_p % 6,
                mod6_abs=abs(off) % 6, mod6_signed=off % 6, mod3_abs=abs(off) % 3,
                edge_dist_true=et, seam_dist_true=st_, edge_dist_pred=geo.edge_dist(pp)[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(H.HERE.parent / 'results' / 'c5_0'))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    recs = {w['id']: w for w in json.load(open(H.GATEC / 'data' / 'windows_manifest.json'))['windows']}
    totals = json.load(open(H.GATEC / 'data' / 'panel_totals.json'))
    allrows, sjs = [], []
    for wid, rec in recs.items():
        d = json.load(open(H.GATEC / 'results' / 'full' / 'res' / f'{wid}.json'))
        base = GCS.score_ref(rec, d)
        allrows.append(dict(species=rec['species'], stratum=rec['stratum'], top1_cat=base['top1_cat'], id=wid))
        if base['top1_cat'] != 'single_junction_shift':
            continue
        truth = tuple(tuple(e) for e in rec['cds'])
        pred = best_pred(rec, d)
        geo = H.Geometry(rec['we'] - rec['ws'])
        evs = [boundary_event(s, tb, pb, rec['strand'], rec['ws'], geo) for s, tb, pb in diff_boundaries(truth, pred)]
        endpoint = truth[0][0] != pred[0][0] or truth[-1][1] != pred[-1][1]
        sjs.append(dict(id=wid, species=rec['species'], stratum=rec['stratum'], strand=rec['strand'], n_exons=rec['n_exons'], endpoint_also=int(endpoint),
                        n_sides=len(evs), events=evs, in_list64=base['oracle']['64'],
                        max_dist=max(e['dist'] for e in evs), all_le6=int(all(e['dist'] <= 6 for e in evs)),
                        all_same_token=int(all(e['same_token'] for e in evs)), all_adjacent=int(all(e['adjacent_token'] for e in evs))))
    w_all = C1.weights(allrows, totals)
    pos = {r['id']: i for i, r in enumerate(allrows)}
    w_s = np.array([w_all[pos[r['id']]] for r in sjs])
    n = len(sjs)
    print('SJS loci', n)

    def wfrac(v, mask=None):
        v = np.asarray(v, float)
        m = np.ones(len(v), bool) if mask is None else np.asarray(mask)
        return float(100 * (v[m] * w_s[m]).sum() / w_s[m].sum())

    def wdist(keys, binfn, order=None):
        """locus 级（keys：每个 locus 一个值）加权分布。"""
        c, cw = Counter(), defaultdict(float)
        for k, wi in zip(keys, w_s):
            c[k] += 1
            cw[k] += wi
        tot = sum(cw.values())
        order = order or sorted(c)
        return {str(k): dict(n=c.get(k, 0), weighted_pct=float(100 * cw.get(k, 0) / tot)) for k in order}

    # 事件级（每个差异边界一个事件）：权重 = 其基因座的权重
    ev = [(e, wi, r) for r, wi in zip(sjs, w_s) for e in r['events']]
    ew = np.array([x[1] for x in ev])

    def evdist(fn, order):
        c, cw = Counter(), defaultdict(float)
        for e, wi, r in ev:
            k = fn(e)
            c[k] += 1
            cw[k] += wi
        tot = sum(cw.values())
        return {str(k): dict(n=c.get(k, 0), weighted_pct=float(100 * cw.get(k, 0) / tot)) for k in order}

    def evfrac(fn):
        v = np.array([fn(e) for e, _, _ in ev], float)
        return dict(n=int(v.sum()), of=len(v), weighted_pct=float(100 * (v * ew).sum() / ew.sum()))

    dist_order = [bin_of(a, DIST_BINS) for a, _ in DIST_BINS]
    ld = [bin_of(r['max_dist'], DIST_BINS) for r in sjs]
    # 偶然同 token 概率：给定偏移 k（< 6）、外显子侧碱基在 token 内位置均匀 -> (6-k)/6；k >= 6 为 0
    chance = float(100 * sum(wi * (max(0, 6 - e['dist']) / 6) for e, wi, _ in ev) / ew.sum())
    res = dict(protocol='docs/review_20261016/42_homology_followup_protocol.md §3.2 C5-0（只描述，无门槛）', n_loci=n,
               weights='协议 39：N_{s,l}/n_{s,l}；n = 未加权计数', N_weighted=float(w_s.sum()),
               n_loci_sides=Counter(r['n_sides'] for r in sjs), endpoint_also=dict(n=int(sum(r['endpoint_also'] for r in sjs)), weighted_pct=wfrac([r['endpoint_also'] for r in sjs])),
               in_list64=dict(n=int(sum(r['in_list64'] for r in sjs)), weighted_pct=wfrac([r['in_list64'] for r in sjs])),
               per_locus=dict(
                   dist_max_bins=wdist(ld, None, dist_order),
                   le6=dict(n=int(sum(r['all_le6'] for r in sjs)), weighted_pct=wfrac([r['all_le6'] for r in sjs])),
                   all_same_token=dict(n=int(sum(r['all_same_token'] for r in sjs)), weighted_pct=wfrac([r['all_same_token'] for r in sjs])),
                   all_adjacent_token=dict(n=int(sum(r['all_adjacent'] for r in sjs)), weighted_pct=wfrac([r['all_adjacent'] for r in sjs])),
                   median_max_dist_unweighted=float(np.median([r['max_dist'] for r in sjs])),
                   le6_within_list64=dict(n=int(sum(r['all_le6'] for r in sjs if r['in_list64'])), of=int(sum(r['in_list64'] for r in sjs)),
                                          weighted_pct=wfrac([r['all_le6'] for r in sjs], [bool(r['in_list64']) for r in sjs])),
                   in_list64_by_le6={('le6' if k else 'gt6'): dict(n=int(sum(1 for r in sjs if r['all_le6'] == k)),
                                                                    list64_pct=wfrac([r['in_list64'] for r in sjs], [r['all_le6'] == k for r in sjs])) for k in (1, 0)}),
               per_event=dict(
                   n_events=len(ev), role=evdist(lambda e: e['role'], ['donor', 'acceptor']),
                   dist_bins=evdist(lambda e: bin_of(e['dist'], DIST_BINS), dist_order),
                   le6=evfrac(lambda e: e['dist'] <= 6),
                   direction=evdist(lambda e: 'downstream(+)' if e['offset'] > 0 else 'upstream(-)', ['downstream(+)', 'upstream(-)']),
                   same_token=evfrac(lambda e: e['same_token']), same_token_given_le6=None,
                   same_token_chance_expected_weighted_pct=chance,
                   adjacent_token=evfrac(lambda e: e['adjacent_token']),
                   same_owner_window=evfrac(lambda e: e['same_owner']),
                   mod6_abs=evdist(lambda e: e['mod6_abs'], range(6)), mod6_signed=evdist(lambda e: e['mod6_signed'], range(6)), mod3_abs=evdist(lambda e: e['mod3_abs'], range(3)),
                   true_pos_in_token=evdist(lambda e: e['true_pos_in_token'], range(6)), true_cut_mod6=evdist(lambda e: e['true_cut_mod6'], range(6)),
                   pred_pos_in_token=evdist(lambda e: e['pred_pos_in_token'], range(6)),
                   edge_dist_to_8192_window=evdist(lambda e: bin_of(e['edge_dist_true'], EDGE_BINS), [bin_of(a, EDGE_BINS) for a, _ in EDGE_BINS]),
                   seam_dist_to_owned_segment=evdist(lambda e: bin_of(e['seam_dist_true'], EDGE_BINS), [bin_of(a, EDGE_BINS) for a, _ in EDGE_BINS]),
                   edge_dist_min_unweighted=int(min(e['edge_dist_true'] for e, _, _ in ev)), edge_dist_median_unweighted=float(np.median([e['edge_dist_true'] for e, _, _ in ev]))),
               )
    le6 = [e['dist'] <= 6 for e, _, _ in ev]
    m6 = np.array(le6)
    st = np.array([e['same_token'] for e, _, _ in ev], float)
    res['per_event']['same_token_chance_given_le6_weighted_pct'] = float(100 * sum(wi * (max(0, 6 - e['dist']) / 6) for e, wi, _ in ev if e['dist'] <= 6) / sum(wi for e, wi, _ in ev if e['dist'] <= 6))
    res['per_event']['same_token_given_le6'] = dict(n=int(st[m6].sum()), of=int(m6.sum()), weighted_pct=float(100 * (st[m6] * ew[m6]).sum() / ew[m6].sum()))
    # 分层：物种 / 层 / 链 / 子类
    res['strata'] = dict(
        stratum=wdist([r['stratum'] for r in sjs], None), strand=wdist([r['strand'] for r in sjs], None),
        species=wdist([r['species'] for r in sjs], None), sides=wdist([r['n_sides'] for r in sjs], None), endpoint_also=wdist([r['endpoint_also'] for r in sjs], None))
    # bootstrap：对全部 4,000 个抽样参考做物种 × 层内配对重抽（协议 39 / G05 同方案，seed 20261125），报告主要比例的 CI
    arr = lambda f: np.array([f(r) if r is not None else np.nan for r in rows_by_idx], float)
    rows_by_idx = [None] * len(allrows)
    for r, wi in zip(sjs, w_s):
        rows_by_idx[pos[r['id']]] = r
    m_sjs = np.array([r is not None for r in rows_by_idx])
    v_le6 = np.array([r['all_le6'] if r else 0 for r in rows_by_idx], float)
    v_tok = np.array([r['all_same_token'] if r else 0 for r in rows_by_idx], float)
    v_adj = np.array([r['all_adjacent'] if r else 0 for r in rows_by_idx], float)
    f = lambda v: (lambda i, ww: float(100 * (v[i] * ww * m_sjs[i]).sum() / (ww * m_sjs[i]).sum()))
    res['bootstrap_CI95'] = dict(n=C1.NBOOT, seed=C1.SEED, **C1.boot(allrows, totals, dict(le6_per_locus=f(v_le6), same_token_per_locus=f(v_tok), adjacent_token_per_locus=f(v_adj))))
    res['loci'] = sjs
    json.dump(res, open(out / 'result.json', 'w'), indent=1, default=float)
    pe, pl = res['per_event'], res['per_locus']
    print('per-locus <=6:', pl['le6'], ' same token:', pl['all_same_token'], ' adjacent:', pl['all_adjacent_token'])
    print('per-event <=6:', pe['le6'], ' same token:', pe['same_token'], ' chance:', round(chance, 1), ' given <=6:', pe['same_token_given_le6'])
    print('CI', res['bootstrap_CI95'])


if __name__ == '__main__':
    main()
