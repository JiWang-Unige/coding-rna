"""INTRON-EDIT: edited-junction-level re-evaluation (protocol 46 section 6; post-hoc, reading fixed before the tables were computed).
usage (generanno env, ont, CPU):  ie_junction.py TOOL          TOOL = Helixer (only tool scored so far)
  stage 1  per record: tj / left / right / other junctions / ngenes / hit  -> results/junction_rows_<TOOL>.tsv
  stage 2  paired transition tables, paired bootstrap (2,000 draws, default_rng(0), resample within species), reading, record lengths
           -> results/ie_junction.json, results/ie_junction_tables.md
Coordinates: 0-based half-open, as ie_score.py. 'left' = end of CDS exon k (genomic left end of the edited intron), 'right' = start of exon k+1."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_score as SC                                         # noqa: E402
import ie_lib as E                                            # noqa: E402
M29 = SC.M29
RES = HERE.parent / 'results'
SPECIES = E.SPECIES
L_CONDS = ['WT', 'short_2k', 'short_4k', 'sham_del', 'swap']
S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']
B, SEED = 2000, 0
HX_LEN = 64152
FIELDS = ['sample', 'species', 'set', 'strand', 'cond', 'reclen', 'tj', 'left', 'right', 'other_hit', 'other_n', 'ngenes', 'npred', 'hit']


def stage1(tool):
    out = []
    for sp in SPECIES:
        man = SC.manifest(sp)
        base = SC.run_dir(tool, sp)
        for smp in man['samples']:
            strand, ex_ref = smp['strand'], [tuple(x) for x in smp['exons']]
            k = smp['intron_idx']
            don, acc = ex_ref[k][1], ex_ref[k + 1][0]
            lo, hi = smp['cds_span0']
            junc_ref = [(ex_ref[i][1], ex_ref[i + 1][0]) for i in range(len(ex_ref) - 1)]
            others = [j for i, j in enumerate(junc_ref) if i != k]
            want = tuple(ex_ref)
            for cond, rec in smp['recs'].items():
                name = rec['name']
                g = SC.gff_of(base, name)
                M29.SEQ2SPECIES[name], M29.LENGTH[name] = sp, rec['len']
                pcs = [tuple(p) for p in rec['pieces']]
                tj = left = right = hit = npred = ngen = 0
                found = set()
                if g.exists():
                    for tx in M29.load_txs(str(g), name):
                        ex = [(a, b) for a, b, _ in tx['CDS']]
                        if sum(b - a for a, b in ex) < 96:
                            continue
                        npred += 1
                        if tx['strand'] != strand:
                            continue
                        ch = E.map_chain(pcs, ex)
                        if ch is not None and ch == want:
                            hit = 1
                        ends = [E.map_back(pcs, b - 1) for a, b in ex]       # last base of each exon
                        starts = [E.map_back(pcs, a) for a, b in ex]
                        for e in ends:
                            if e is not None and e + 1 == don:
                                left = 1
                        for s in starts:
                            if s is not None and s == acc:
                                right = 1
                        for i in range(len(ex) - 1):
                            x, y = ends[i], starts[i + 1]
                            if x is not None and y is not None:
                                j = (x + 1, y)
                                if j == (don, acc):
                                    tj = 1
                                elif j in others:
                                    found.add(j)
                        pts = [m for m in (starts[0], ends[-1]) if m is not None]
                        if pts and min(pts) < hi and max(pts) + 1 > lo:
                            ngen += 1
                out.append([smp['id'], sp, smp['set'], strand, cond, rec['len'], tj, left, right, len(found), len(others), ngen, npred, hit])
    with open(RES / f'junction_rows_{tool}.tsv', 'w') as f:
        f.write('\t'.join(FIELDS) + '\n')
        for r in out:
            f.write('\t'.join(map(str, r)) + '\n')
    print('stage1 rows', len(out))


# ------------------------------------------------------------------------------------------------------------------------------------
def read_rows(tool):
    rows = [dict(zip(FIELDS, l.split('\t'))) for l in open(RES / f'junction_rows_{tool}.tsv').read().splitlines()[1:]]
    for r in rows:
        for k in FIELDS[5:]:
            r[k] = int(r[k])
    return rows


class Data:
    """samples of one set (optionally one strand), arrays per species: field -> {cond: array[n]}"""
    def __init__(self, rows, sset, strand=None):
        self.sp = {}
        by = {}
        for r in rows:
            if r['set'] != sset or (strand and r['strand'] != strand):
                continue
            by.setdefault((r['species'], r['sample']), {})[r['cond']] = r
        for sp in SPECIES:
            ids = sorted(s for (p, s) in by if p == sp)
            self.sp[sp] = [by[(sp, s)] for s in ids]
        self.N = sum(len(v) for v in self.sp.values())

    def vec(self, cond, field):
        return {sp: np.array([s[cond][field] for s in v], dtype=float) for sp, v in self.sp.items()}


def draws(data):
    rng = np.random.default_rng(SEED)
    return {sp: rng.integers(0, len(v), (B, len(v))) for sp, v in data.sp.items() if len(v)}


def pooled(d, idx, f):
    """mean over all samples of per-sample vector f(species) ; point + per-draw"""
    pt = sum(f[sp].sum() for sp in f) / sum(len(f[sp]) for sp in f)
    tot = sum(f[sp][idx[sp]].sum(1) for sp in f) / sum(len(f[sp]) for sp in f)
    return pt, tot


def ci(pt, tot):
    return dict(est=round(100 * float(pt), 2), lo=round(100 * float(np.percentile(tot, 2.5)), 2), hi=round(100 * float(np.percentile(tot, 97.5)), 2))


def analyse(rows, sset, conds, strand):
    d = Data(rows, sset, strand)
    idx = draws(d)
    res = dict(n=d.N, rates={}, trans={}, net={}, diff_net={})
    tjw = d.vec('WT', 'tj')
    netd = {}
    for c in conds:
        r = {}
        for fld in ['tj', 'left', 'right', 'hit']:
            pt, tot = pooled(d, idx, d.vec(c, fld))
            r[fld] = ci(pt, tot)
        z = _cat(d, c)
        r['both_ends_not_junction'] = round(100 * float(((z['left'] + z['right'] == 2) & (z['tj'] == 0)).sum()) / d.N, 2)
        oh = sum(d.vec(c, 'other_hit')[sp].sum() for sp in d.sp)
        on = sum(d.vec(c, 'other_n')[sp].sum() for sp in d.sp)
        r['other_junction_recovered'] = dict(hit=int(oh), n=int(on), pct=round(100 * oh / on, 2))
        r['mean_ngenes'] = round(float(sum(d.vec(c, 'ngenes')[sp].sum() for sp in d.sp) / d.N), 3)
        r['ngenes_ge2_pct'] = round(100 * float(sum((d.vec(c, 'ngenes')[sp] >= 2).sum() for sp in d.sp) / d.N), 2)
        res['rates'][c] = r
        if c == 'WT':
            continue
        tjc = d.vec(c, 'tj')
        cells = {'wrong_to_right': lambda a, b: (a == 0) & (b == 1), 'right_to_right': lambda a, b: (a == 1) & (b == 1),
                 'right_to_wrong': lambda a, b: (a == 1) & (b == 0), 'wrong_to_wrong': lambda a, b: (a == 0) & (b == 0)}
        t = {}
        for name, fn in cells.items():
            f = {sp: fn(tjw[sp], tjc[sp]).astype(float) for sp in d.sp}
            pt, tot = pooled(d, idx, f)
            t[name] = ci(pt, tot)
            t[name + '_n'] = int(sum(f[sp].sum() for sp in f))
        nw = sum((tjw[sp] == 0).sum() for sp in d.sp)
        t['rescue_given_wt_wrong_pct'] = round(100 * t['wrong_to_right_n'] / nw, 2) if nw else None
        t['wt_wrong_n'] = int(nw)
        res['trans'][c] = t
        f = {sp: tjc[sp] - tjw[sp] for sp in d.sp}
        netd[c] = pooled(d, idx, f)
        res['net'][c] = ci(*netd[c])
    if 'short_2k' in conds:
        for ctrl in ['sham_del', 'swap', 'short_4k']:
            res['diff_net']['short_2k_minus_' + ctrl] = ci(netd['short_2k'][0] - netd[ctrl][0], netd['short_2k'][1] - netd[ctrl][1])
    if 'ext_8k' in conds:
        # net junction loss: sham minus ext (positive = ext loses more)
        for a, b in [('sham_ins_8k', 'ext_8k'), ('ext_8k_shuf', 'ext_8k')]:
            res['diff_net'][f'{a}_minus_{b}'] = ci(netd[a][0] - netd[b][0], netd[a][1] - netd[b][1])
    # WT: target junction right but whole chain wrong
    if sset == 'L':
        tj, hit = d.vec('WT', 'tj'), d.vec('WT', 'hit')
        num = {sp: ((tj[sp] == 1) & (hit[sp] == 0)).astype(float) for sp in d.sp}
        den = {sp: (tj[sp] == 1).astype(float) for sp in d.sp}
        n_, d_ = sum(v.sum() for v in num.values()), sum(v.sum() for v in den.values())
        bn = sum(num[sp][idx[sp]].sum(1) for sp in d.sp)
        bd = sum(den[sp][idx[sp]].sum(1) for sp in d.sp)
        ok = bd > 0
        rr = bn[ok] / bd[ok]
        res['wt_junction_right_chain_wrong'] = dict(n_junction_right=int(d_), n_chain_wrong=int(n_), pct=round(100 * n_ / d_, 2) if d_ else None,
                                                    lo=round(100 * float(np.percentile(rr, 2.5)), 2), hi=round(100 * float(np.percentile(rr, 97.5)), 2))
    return res


def _cat(d, c):
    return {k: np.concatenate([d.vec(c, k)[sp] for sp in d.sp]) for k in ['left', 'right', 'tj']}


def lengths(rows):
    out = {}
    for sset, conds in [('S', ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']), ('L', L_CONDS)]:
        for c in conds:
            ls = np.array([r['reclen'] for r in rows if r['set'] == sset and r['cond'] == c])
            q = np.percentile(ls, [0, 25, 50, 75, 100])
            out[f'{sset}/{c}'] = dict(n=len(ls), min=int(q[0]), q25=int(q[1]), median=int(q[2]), q75=int(q[3]), max=int(q[4]),
                                      gt_64152=int((ls > HX_LEN).sum()), eq_64152=int((ls == HX_LEN).sum()), le_64152=int((ls <= HX_LEN).sum()))
    s8 = {r['sample']: r['reclen'] for r in rows if r['set'] == 'S' and r['cond'] == 'ext_8k'}
    sh = {r['sample']: r['reclen'] for r in rows if r['set'] == 'S' and r['cond'] == 'sham_ins_8k'}
    sf = {r['sample']: r['reclen'] for r in rows if r['set'] == 'S' and r['cond'] == 'ext_8k_shuf'}
    out['S_ext8k_vs_sham_equal_len'] = dict(n=len(s8), equal=sum(s8[k] == sh[k] for k in s8), max_abs_diff=max(abs(s8[k] - sh[k]) for k in s8),
                                            shuf_equal=sum(s8[k] == sf[k] for k in s8))
    # cross-over discordance between ext_8k and sham at the 64,152 threshold
    out['S_ext8k_vs_sham_cross_discordant'] = sum((s8[k] > HX_LEN) != (sh[k] > HX_LEN) for k in s8)
    plus = {r['sample'] for r in rows if r['strand'] == '+'}
    for c in ['WT', 'ext_8k', 'sham_ins_8k']:
        ls = [r['reclen'] for r in rows if r['set'] == 'S' and r['cond'] == c and r['sample'] in plus]
        out[f'S_plus/{c}_gt_64152'] = f"{sum(x > HX_LEN for x in ls)}/{len(ls)}"
    return out


def stage2(tool):
    rows = read_rows(tool)
    R = dict(tool=tool, B=B, seed=SEED, analyses={})
    for strand, lab in [('+', 'plus'), (None, 'all')]:
        for sset, conds in [('L', L_CONDS), ('S', S_CONDS)]:
            R['analyses'][f'{sset}_{lab}'] = analyse(rows, sset, conds, strand)
    R['lengths'] = lengths(rows)
    # reading (fixed in protocol 46 section 6.3), judged on + strand
    dn = R['analyses']['L_plus']['diff_net']['short_2k_minus_sham_del']
    R['reading'] = dict(diff_net_short2k_minus_sham_del_plus=dn, criterion='diff >= 10 pp and CI lower > 0',
                        satisfied=bool(dn['est'] >= 10 and dn['lo'] > 0),
                        all_samples=R['analyses']['L_all']['diff_net']['short_2k_minus_sham_del'])
    json.dump(R, open(RES / ('ie_junction.json' if tool == 'Helixer' else f'ie_junction_{tool}.json'), 'w'), indent=1)
    write_md(R)
    print('stage2 done; reading satisfied =', R['reading']['satisfied'])


def f(x):
    return f"{x['est']:.1f} [{x['lo']:.1f}, {x['hi']:.1f}]"


def write_md(R):
    o = [f"# INTRON-EDIT 被编辑 junction 层面重评（{R['tool']}；协议 46 §6；事后分析）\n",
         "单位：占样本百分比（点估计 [95% bootstrap CI，2,000 次，seed 0，物种内配对重抽样]）。`tj` = 被编辑内含子的精确 junction 命中；left/right = 内含子基因组左/右端各自被某预测 CDS 外显子边界命中；other = 其余 junction 被精确恢复。\n"]
    for lab, name in [('plus', '仅 + 链参考（主分析）'), ('all', '全部样本（描述）')]:
        for sset in ['L', 'S']:
            a = R['analyses'][f'{sset}_{lab}']
            o.append(f"\n## {sset} 集，{name}，n = {a['n']}\n")
            o.append("### 各条件命中率\n\n| 条件 | tj | left | right | 整链 hit | 其余 junction 恢复 | 预测基因数均值 | ≥2 基因 % |\n|---|---|---|---|---|---|---|---|")
            for c, r in a['rates'].items():
                o.append(f"| {c} | {f(r['tj'])} | {f(r['left'])} | {f(r['right'])} | {f(r['hit'])} | {r['other_junction_recovered']['pct']} ({r['other_junction_recovered']['hit']}/{r['other_junction_recovered']['n']}) | {r['mean_ngenes']} | {r['ngenes_ge2_pct']} |")
            o.append("\n### WT → 条件 目标 junction 配对转换（占全部样本 %）\n\n| 条件 | 错→对 (rescue) | 对→对 | 对→错 (引入错误) | 错→错 | 净 rescue | WT 错者中被挽救 % |\n|---|---|---|---|---|---|---|")
            for c, t in a['trans'].items():
                o.append(f"| {c} | {f(t['wrong_to_right'])} (n={t['wrong_to_right_n']}) | {f(t['right_to_right'])} (n={t['right_to_right_n']}) | {f(t['right_to_wrong'])} (n={t['right_to_wrong_n']}) | {f(t['wrong_to_wrong'])} (n={t['wrong_to_wrong_n']}) | {f(a['net'][c])} | {t['rescue_given_wt_wrong_pct']} (WT 错 n={t['wt_wrong_n']}) |")
            o.append("\n### 净 rescue（净变化）之差\n")
            for k, v in a['diff_net'].items():
                o.append(f"- {k}：{f(v)}")
            if 'wt_junction_right_chain_wrong' in a:
                w = a['wt_junction_right_chain_wrong']
                o.append(f"\nL 集 WT 中目标 junction 已对、整链仍错：{w['n_chain_wrong']}/{w['n_junction_right']} = {w['pct']}% [{w['lo']}, {w['hi']}]")
    r = R['reading']
    o.append(f"\n## 预写读法（§6.3，+ 链主分析）\n\nshort_2k 净 rescue − sham_del 净 rescue = {f(r['diff_net_short2k_minus_sham_del_plus'])} pp；判据 {r['criterion']}；**满足 = {r['satisfied']}**。全部样本参照：{f(r['all_samples'])}。\n")
    o.append("\n## 输入长度核对（§6.4）\n\n| 集/条件 | n | min | Q25 | 中位 | Q75 | max | > 64,152 | = 64,152 | ≤ 64,152 |\n|---|---|---|---|---|---|---|---|---|---|")
    for k, v in R['lengths'].items():
        if '/' in k and isinstance(v, dict) and 'q25' in v:
            o.append(f"| {k} | {v['n']} | {v['min']} | {v['q25']} | {v['median']} | {v['q75']} | {v['max']} | {v['gt_64152']} | {v['eq_64152']} | {v['le_64152']} |")
    L = R['lengths']
    o.append(f"\next_8k 与 sham_ins_8k 记录长度逐样本相同：{L['S_ext8k_vs_sham_equal_len']['equal']}/{L['S_ext8k_vs_sham_equal_len']['n']}（最大绝对差 {L['S_ext8k_vs_sham_equal_len']['max_abs_diff']}）；ext_8k_shuf 与 ext_8k 等长：{L['S_ext8k_vs_sham_equal_len']['shuf_equal']}/{L['S_ext8k_vs_sham_equal_len']['n']}；两者在 64,152 上跨线不一致的样本数：{L['S_ext8k_vs_sham_cross_discordant']}。+ 链参考中 > 64,152：WT {L['S_plus/WT_gt_64152']}、ext_8k {L['S_plus/ext_8k_gt_64152']}、sham_ins_8k {L['S_plus/sham_ins_8k_gt_64152']}。")
    (RES / ('ie_junction_tables.md' if tool == 'Helixer' else f'ie_junction_tables_{tool}.md')).write_text('\n'.join(o) + '\n')


if __name__ == '__main__':
    tool = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == 'stage2':
        stage2(tool)
    else:
        stage1(tool)
        stage2(tool)
