"""协议 42 D1：拟南芥 / 水稻 与面板物种 1:1 同源对（RBH 或 OrthoFinder）的内含子位置 + 相位守恒。
定义（在看到任何 D1 结果之前写定；协议只给阈值，这里是主持人对"事件级 / 整链可投影"的具体化）：
  同源对：RBH = panel->AO 的最佳命中（按 bits）与 AO->panel 的最佳命中互相指向，E <= 1e-5，query 与 target 覆盖都 >= 50%。
         一个面板基因可以同时和拟南芥、水稻各有一个 RBH 对；两个源物种分别统计。
  内含子事件：转录方向上第 i 个外显子之后累计 CDS 长度 c（扣掉首个 CDS 的起始相位）-> (密码子序号 c//3, 相位 c%3)；映射到蛋白比对列。
  事件匹配：靶（面板）基因的内含子，在源基因里存在一个内含子，相位相同且比对列相同（主分析，容差 0 列；敏感性容差 ±2 列）。
  事件级守恒 = 比对区内被匹配的靶内含子数 / 比对区内靶内含子总数（落在 MMseqs2 局部比对区之外的内含子不计入分母，另报告其比例）。
  整链可投影 = 含至少一个内含子的对里，源基因的内含子集合投影到靶后与靶内含子集合完全相同（两侧各自的全部内含子都落在比对区内且一一匹配）的比例。
判定（协议 §3.2 D1）：事件 >= 85% 且整链 >= 60% 为阳性；事件 < 70% 或整链 < 30% 为阴性；其余中间。判定取两个源物种合并的配对总体；分物种与分源另报。
bootstrap：对基因对有放回重抽 2,000 次（seed 20261125），只给事件级与整链比例的 95% 区间，不参与判定。
用法：homology_06_d1.py <rbh dir (fwd.m8, rev.m8)> <src_structures.json> <refcache> <out.json> [pairs.tsv（可选：OrthoFinder 1:1 对 panel_id<TAB>src_id，覆盖 RBH）]
"""
import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

SEED, DRAWS = 20261125, 2000
PANEL = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
         'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']


def introns(cds, strand):
    """cds：[(a,b,phase)] 升序 -> [(codon_index, phase)]（转录方向）；首 CDS 的起始相位已扣除。"""
    ex = sorted(cds)
    if strand == '-':
        ex = ex[::-1]
    ph0 = int(ex[0][2]) if str(ex[0][2]).isdigit() else 0
    c, out = -ph0, []
    for a, b, _ in ex[:-1]:
        c += b - a
        out.append((c // 3, c % 3))
    return out


def col_map(aln, start):
    """aln：带 '-' 的比对串；start：该序列在比对区的起始残基序号（0 基）-> {残基序号: 列}"""
    m, i = {}, start
    for j, ch in enumerate(aln):
        if ch != '-':
            m[i] = j
            i += 1
    return m


def best_hits(path):
    best = {}
    for line in open(path):
        p = line.rstrip('\n').split('\t')
        q, t, pid, aln, ql, tl, qs, qe, ts, te, ev, bits, qa, ta = p
        if float(ev) > 1e-5:
            continue
        if (int(qe) - int(qs) + 1) / int(ql) < 0.5 or (int(te) - int(ts) + 1) / int(tl) < 0.5:
            continue
        b = float(bits)
        if q not in best or b > best[q][0]:
            best[q] = (b, t, int(qs) - 1, int(qe), int(ts) - 1, int(te), qa, ta, float(pid))
    return best


def main(rbhd, src_json, refcache, out_json, pairs_tsv=None):
    fwd = best_hits(Path(rbhd) / 'fwd.m8')
    rev = best_hits(Path(rbhd) / 'rev.m8')
    src = json.load(open(src_json))
    srcmap = {}
    for sp, d in src.items():
        for q, v in d.items():
            srcmap[f'{sp}|{q}'] = v
    # 靶结构
    tgt = {}
    for pk in sorted(Path(refcache).glob('ref_*.pkl')):
        ref = pickle.load(open(pk, 'rb'))
        if ref['species'] not in PANEL:
            continue
        for r in ref['refs']:
            tgt[f'{ref["species"]}|{r["id"]}'] = r
    pairs = []
    if pairs_tsv:
        for l in open(pairs_tsv):
            a, b = l.rstrip('\n').split('\t')[:2]
            pairs.append((a, b))
        # 使用 OrthoFinder 对时仍需要比对：取 fwd 命中里 target == b 的比对
        raise SystemExit('OrthoFinder 对的比对串需另行提供；本版本只实现 RBH')
    for q, h in fwd.items():
        t = h[1]
        if t in rev and rev[t][1] == q:
            pairs.append((q, t))
    rows = []
    for q, t in pairs:
        if q not in tgt or t not in srcmap:
            continue
        hq = fwd[q]
        _, _, qs, qe, ts, te, qa, ta, pid = hq
        tr, sr = tgt[q], srcmap[t]
        ti = introns([(int(a), int(b), ph) for a, b, ph in tr['CDS']], tr['strand'])
        si = introns([(int(a), int(b), ph) for a, b, ph in sr['cds']], sr['strand'])
        if not ti and not si:
            continue
        qcol, scol = col_map(qa, qs), col_map(ta, ts)           # q = 面板（靶），t = 源
        # 比对区内：靶残基序号在 [qs, qe) 且源残基序号在 [ts, te)
        def to_col(intr, cmap, lo, hi):
            out, outside = [], 0
            for ci, ph in intr:
                if lo <= ci < hi and ci in cmap:
                    out.append((cmap[ci], ph))
                else:
                    outside += 1
            return out, outside
        tc, t_out = to_col(ti, qcol, qs, qe)
        sc, s_out = to_col(si, scol, ts, te)
        row = dict(q=q, t=t, src=t.split('|')[0], sp=q.split('|')[0], pid=pid, n_t=len(ti), n_s=len(si), t_in=len(tc), t_out=t_out, s_in=len(sc), s_out=s_out)
        for tol in (0, 2):
            sset = defaultdict(list)
            for c, ph in sc:
                sset[ph].append(c)
            matched, used = 0, defaultdict(set)
            for c, ph in tc:
                hit = [x for x in sset[ph] if abs(x - c) <= tol and x not in used[ph]]
                if hit:
                    used[ph].add(min(hit, key=lambda x: abs(x - c)))
                    matched += 1
            row[f'm{tol}'] = matched
            row[f'chain{tol}'] = int(t_out == 0 and s_out == 0 and matched == len(tc) == len(sc))
        rows.append(row)
    res = dict(n_rbh_pairs=len(pairs), n_pairs_with_intron=len(rows))

    def summarize(sel):
        sel = list(sel)
        if not sel:
            return None
        out = {}
        for tol in (0, 2):
            ev_den = sum(r['t_in'] for r in sel)
            out[f'tol{tol}'] = dict(event=round(100 * sum(r[f'm{tol}'] for r in sel) / ev_den, 2) if ev_den else None, chain=round(100 * np.mean([r[f'chain{tol}'] for r in sel]), 2))
        out['n_pairs'] = len(sel)
        out['n_target_introns_in_region'] = sum(r['t_in'] for r in sel)
        out['frac_target_introns_outside_region'] = round(sum(r['t_out'] for r in sel) / max(1, sum(r['n_t'] for r in sel)), 4)
        out['mean_pident'] = round(float(np.mean([r['pid'] for r in sel])), 1)
        return out
    res['pooled'] = summarize(rows)
    res['by_src'] = {s: summarize(r for r in rows if r['src'] == s) for s in ('arabidopsis_thaliana', 'oryza_sativa')}
    res['by_panel'] = {s: summarize(r for r in rows if r['sp'] == s) for s in PANEL}
    # 按序列一致度分层（>=60 / 40-60 / <40）
    res['by_identity'] = {n: summarize(r for r in rows if lo <= r['pid'] < hi) for n, lo, hi in (('ge60', 60, 101), ('40_60', 40, 60), ('lt40', 0, 40))}
    rng = np.random.default_rng(SEED)
    n = len(rows)
    t_in = np.array([r['t_in'] for r in rows]); m0 = np.array([r['m0'] for r in rows]); ch0 = np.array([r['chain0'] for r in rows])
    ev, chn = [], []
    for _ in range(DRAWS):
        ix = rng.integers(0, n, n)
        ev.append(100 * m0[ix].sum() / max(1, t_in[ix].sum()))
        chn.append(100 * ch0[ix].mean())
    res['bootstrap_ci95_tol0'] = dict(event=[round(float(x), 2) for x in np.percentile(ev, [2.5, 97.5])], chain=[round(float(x), 2) for x in np.percentile(chn, [2.5, 97.5])])
    p = res['pooled']['tol0']
    res['verdict'] = ('阳性' if p['event'] >= 85 and p['chain'] >= 60 else ('阴性' if p['event'] < 70 or p['chain'] < 30 else '中间'))
    json.dump(res, open(out_json, 'w'), indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ('n_rbh_pairs', 'n_pairs_with_intron', 'pooled', 'bootstrap_ci95_tol0', 'verdict')}, ensure_ascii=False, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:5], *(sys.argv[5:6]))
