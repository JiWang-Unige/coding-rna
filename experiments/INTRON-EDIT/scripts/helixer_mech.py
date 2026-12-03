"""INTRON-EDIT helixer_mech (protocol 46 section 7; reading fixed before any network output was read).
usage (generanno env, ont, CPU), after the Baobab job output has been copied to $IE_OUT/mech/out/<species>/ :
  helixer_mech.py score        convert the HelixerPost GFFs of every edge threshold, score records (tj / hit / gene counts), (A) probability statistics, bootstrap, reading
                               -> results/helixer_mech_rows.tsv, results/helixer_mech.json, results/helixer_mech_tables.md
Scoring follows ie_junction.py stage 1 (target junction tj, whole-chain hit, left/right, other junctions, ngenes) with two additions: off_target = predicted genes (CDS >= 96 bp, any strand)
that do not overlap the target reference CDS span in record coordinates, and nall = all predicted genes of the record."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_score as SC                                         # noqa: E402
import ie_lib as E                                            # noqa: E402
import ie_junction as J                                       # noqa: E402
M29, V = SC.M29, SC.V
RES = HERE.parent / 'results'
MECH = E.OUT / 'mech'
EDGES = ['0.1', '0.05', '0.02', '0.01']
SPECIES = E.SPECIES
S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']
L_CONDS = ['WT', 'short_2k']
B, SEED = 2000, 0
FIELDS = ['edge', 'sample', 'species', 'set', 'cond', 'tj', 'left', 'right', 'other_hit', 'other_n', 'ngenes', 'nall', 'off_target', 'hit']


def stage_rows():
    iv = json.load(open(MECH / 'in' / 'intervals.json'))
    out = []
    for e in EDGES:
        for sp in SPECIES:
            man = SC.manifest(sp)
            names = [n for n, v in iv.items() if v['sp'] == sp]
            gff = MECH / 'out' / sp / 'post' / f'edge_{e}.gff3'
            base = MECH / 'runs' / f'edge_{e}' / sp
            V.convert(str(gff), base, names)
            for smp in man['samples']:
                if smp['strand'] != '+':
                    continue
                ex_ref = [tuple(x) for x in smp['exons']]
                k = smp['intron_idx']
                don, acc = ex_ref[k][1], ex_ref[k + 1][0]
                lo, hi = smp['cds_span0']
                junc_ref = [(ex_ref[i][1], ex_ref[i + 1][0]) for i in range(len(ex_ref) - 1)]
                others = [j for i, j in enumerate(junc_ref) if i != k]
                want = tuple(ex_ref)
                for cond in (S_CONDS if smp['set'] == 'S' else L_CONDS):
                    rec = smp['recs'][cond]
                    name = rec['name']
                    v = iv[name]
                    g = SC.gff_of(base, name)
                    M29.SEQ2SPECIES[name], M29.LENGTH[name] = sp, rec['len']
                    pcs = [tuple(p) for p in rec['pieces']]
                    tj = left = right = hit = nall = ngen = off = 0
                    found = set()
                    if g.exists():
                        for tx in M29.load_txs(str(g), name):
                            ex = [(a, b) for a, b, _ in tx['CDS']]
                            if sum(b - a for a, b in ex) < 96:
                                continue
                            nall += 1
                            if not (ex[0][0] < v['thi'] and ex[-1][1] > v['tlo']):
                                off += 1
                            if tx['strand'] != '+':
                                continue
                            ch = E.map_chain(pcs, ex)
                            if ch is not None and ch == want:
                                hit = 1
                            ends = [E.map_back(pcs, b - 1) for a, b in ex]
                            starts = [E.map_back(pcs, a) for a, b in ex]
                            for x in ends:
                                if x is not None and x + 1 == don:
                                    left = 1
                            for s in starts:
                                if s is not None and s == acc:
                                    right = 1
                            for i in range(len(ex) - 1):
                                x, y = ends[i], starts[i + 1]
                                if x is not None and y is not None:
                                    jn = (x + 1, y)
                                    if jn == (don, acc):
                                        tj = 1
                                    elif jn in others:
                                        found.add(jn)
                            pts = [m for m in (starts[0], ends[-1]) if m is not None]
                            if pts and min(pts) < hi and max(pts) + 1 > lo:
                                ngen += 1
                    out.append([e, smp['id'], sp, smp['set'], cond, tj, left, right, len(found), len(others), ngen, nall, off, hit])
    with open(RES / 'helixer_mech_rows.tsv', 'w') as f:
        f.write('\t'.join(FIELDS) + '\n')
        for r in out:
            f.write('\t'.join(map(str, r)) + '\n')
    print('rows', len(out))
    return out


def read_rows():
    rows = [dict(zip(FIELDS, l.split('\t'))) for l in open(RES / 'helixer_mech_rows.tsv').read().splitlines()[1:]]
    for r in rows:
        for k in FIELDS[5:]:
            r[k] = int(r[k])
    return rows


class D:
    """per-species sorted sample ids of one set + per (edge, cond) field vectors"""
    def __init__(self, rows, sset):
        by = {}
        for r in rows:
            if r['set'] == sset:
                by.setdefault((r['species'], r['sample']), {})[(r['edge'], r['cond'])] = r
        self.sp = {sp: [by[(p, s)] for s in sorted(s for (p2, s) in by if p2 == sp)] for sp in SPECIES for p in [sp]}
        self.N = sum(len(v) for v in self.sp.values())

    def vec(self, edge, cond, field):
        return {sp: np.array([s[(edge, cond)][field] for s in v], dtype=float) for sp, v in self.sp.items()}


def gff_compare():
    """default-edge HelixerPost output of this run vs the original prediction.gff3 of section 5 (same records): per record, set of (type, start, end, strand, phase) lines"""
    iv = json.load(open(MECH / 'in' / 'intervals.json'))
    res = dict(records=0, identical=0, differing=[], main_vs_explicit_default_identical=True)
    for sp in SPECIES:
        names = {n for n, v in iv.items() if v['sp'] == sp}

        def load(p):
            d = {}
            for l in open(p):
                if l[0] == '#' or not l.strip():
                    continue
                c = l.rstrip('\n').split('\t')
                if c[0] in names:
                    d.setdefault(c[0], set()).add((c[2], c[3], c[4], c[6], c[7]))
            return d
        a = load(E.OUT / 'native' / 'Helixer' / sp / 'prediction.gff3')
        b = load(MECH / 'out' / sp / 'post' / 'edge_0.1.gff3')
        m = load(MECH / 'out' / sp / 'post' / 'edge_0.1_main.gff3')
        for n in names:
            res['records'] += 1
            if a.get(n, set()) == b.get(n, set()):
                res['identical'] += 1
            else:
                res['differing'].append(n)
            if m.get(n, set()) != b.get(n, set()):
                res['main_vs_explicit_default_identical'] = False
    return res


def analyse_post(rows):
    d = D(rows, 'S')
    dl = D(rows, 'L')
    idx = J.draws(d)
    idl = J.draws(dl)
    R = dict(n_S=d.N, n_L=dl.N, edges=EDGES, S={}, L={})
    for tag, dd, ii, conds in [('S', d, idx, S_CONDS), ('L', dl, idl, L_CONDS)]:
        for e in EDGES:
            res = {}
            for c in conds:
                r = {}
                for fld in ['tj', 'hit', 'left', 'right']:
                    r[fld] = J.ci(*J.pooled(dd, ii, dd.vec(e, c, fld)))
                oh = sum(dd.vec(e, c, 'other_hit')[s].sum() for s in dd.sp)
                on = sum(dd.vec(e, c, 'other_n')[s].sum() for s in dd.sp)
                r['other_junction_pct'] = round(100 * oh / on, 2) if on else None
                for fld in ['nall', 'off_target', 'ngenes']:
                    v = dd.vec(e, c, fld)
                    pt, tot = J.pooled(dd, ii, v)
                    r['mean_' + fld] = dict(est=round(float(pt), 3), lo=round(float(np.percentile(tot, 2.5)), 3), hi=round(float(np.percentile(tot, 97.5)), 3))
                r['ngenes_ge2_pct'] = round(100 * float(sum((dd.vec(e, c, 'ngenes')[s] >= 2).sum() for s in dd.sp) / dd.N), 2)
                res[c] = r
            R[tag][e] = res
        # changes relative to edge 0.1, paired per sample (percentage points)
        ch = {}
        for e in EDGES[1:]:
            ch[e] = {}
            for c in conds:
                for fld in ['tj', 'hit']:
                    a, b0 = dd.vec(e, c, fld), dd.vec('0.1', c, fld)
                    ch[e][f'{c}/{fld}'] = J.ci(*J.pooled(dd, ii, {s: a[s] - b0[s] for s in dd.sp}))
                for fld in ['nall', 'off_target']:
                    a, b0 = dd.vec(e, c, fld), dd.vec('0.1', c, fld)
                    pt, tot = J.pooled(dd, ii, {s: a[s] - b0[s] for s in dd.sp})
                    ch[e][f'{c}/{fld}'] = dict(est=round(float(pt), 3), lo=round(float(np.percentile(tot, 2.5)), 3), hi=round(float(np.percentile(tot, 97.5)), 3))
        R[tag]['change_vs_0.1'] = ch
    # reading quantities (S set, tj)
    gap = R['S']['0.1']['sham_ins_8k']['tj']['est'] - R['S']['0.1']['ext_8k']['tj']['est']
    rec = {e: R['S']['change_vs_0.1'][e]['ext_8k/tj'] for e in EDGES[1:]}
    shamd = {e: R['S']['change_vs_0.1'][e]['sham_ins_8k/tj'] for e in EDGES[1:]}
    R['reading_post'] = dict(gap_pp=round(gap, 2), recovery_pp=rec, sham_change_pp=shamd)
    return R


def _bmean(vals, idx):
    """vals: {sp: array with nan}; mean over available + per-draw"""
    num = sum(np.nansum(vals[s]) for s in vals)
    den = sum((~np.isnan(vals[s])).sum() for s in vals)
    bn = sum(np.nansum(vals[s][idx[s]], axis=1) for s in vals)
    bd = sum((~np.isnan(vals[s][idx[s]])).sum(1) for s in vals)
    ok = bd > 0
    return (num / den if den else float('nan')), (bn[ok] / bd[ok]) if ok.any() else np.array([np.nan]), int(den)


def analyse_probs():
    rows = []
    for sp in SPECIES:
        lines = open(MECH / 'out' / sp / 'probs.tsv').read().splitlines()
        h = lines[0].split('\t')
        rows += [dict(zip(h, l.split('\t'))) for l in lines[1:]]

    def num(x):
        return float('nan') if x == '' else float(x)
    out = {}
    tabs = {}
    for sset, conds in [('S', S_CONDS), ('L', L_CONDS)]:
        by = {}
        for r in rows:
            if r['set'] == sset:
                by.setdefault((r['sp'], r['sample']), {})[r['cond']] = r
        sp_ids = {sp: sorted(s for (p, s) in by if p == sp) for sp in SPECIES}
        rng = np.random.default_rng(SEED)
        idx = {sp: rng.integers(0, len(v), (B, len(v))) for sp, v in sp_ids.items()}
        for c in conds:
            for suf, lab in [('', 't200'), ('_20', 't20')]:
                cell = {}
                def vec(field, f=lambda x: x):
                    return {sp: np.array([f(num(by[(sp, s)][c][field + suf])) for s in sp_ids[sp]]) for sp in SPECIES}
                nn = vec('n')
                avail = {sp: nn[sp] > 0 for sp in SPECIES}
                cell['n_samples'] = int(sum(len(v) for v in sp_ids.values()))
                cell['n_interior'] = int(sum(avail[sp].sum() for sp in SPECIES))
                if suf == '_20' or True:
                    cell['ilen_median'] = float(np.median(np.concatenate([[float(by[(sp, s)][c]['ilen']) for s in sp_ids[sp]] for sp in SPECIES])))
                for field in ['min', 'med', 'run01', 'frac01', 'wmin']:
                    v = vec(field)
                    allv = np.concatenate([v[sp][avail[sp]] for sp in SPECIES])
                    allv = allv[~np.isnan(allv)]
                    pt, tot, n = _bmean({sp: np.where(avail[sp], v[sp], np.nan) for sp in SPECIES}, idx)
                    cell[field] = dict(mean=pt, lo=float(np.nanpercentile(tot, 2.5)), hi=float(np.nanpercentile(tot, 97.5)), median=float(np.median(allv)) if len(allv) else None,
                                       q25=float(np.percentile(allv, 25)) if len(allv) else None, q75=float(np.percentile(allv, 75)) if len(allv) else None, n=int(len(allv)))
                for name, fn, fld in [('valley', lambda x: float(x >= 100), 'run01'), ('wvalley', lambda x: float(x < 0.1), 'wmin')]:
                    v = {sp: np.where(avail[sp] & ~np.isnan(vec(fld)[sp]), np.array([fn(x) if not np.isnan(x) else np.nan for x in vec(fld)[sp]]), np.nan) for sp in SPECIES}
                    pt, tot, n = _bmean(v, idx)
                    cell[name] = dict(frac=pt, lo=float(np.nanpercentile(tot, 2.5)), hi=float(np.nanpercentile(tot, 97.5)), n=n)
                tabs[f'{sset}/{c}/{lab}'] = cell
    out['cells'] = tabs
    c = tabs['S/ext_8k/t200']
    out['reading_net'] = dict(valley_frac_ext8k_t200=c['valley']['frac'], n=c['valley']['n'], lo=c['valley']['lo'], hi=c['valley']['hi'])
    return out


def reading(Rp, Ra):
    rp = Rp['reading_post']
    rec = {e: v['est'] for e, v in rp['recovery_pp'].items()}
    sham = {e: v['est'] for e, v in rp['sham_change_pp'].items()}
    b_ok = [e for e in rec if rec[e] >= 22 and sham[e] >= -5]
    vf = Ra['reading_net']['valley_frac_ext8k_t200']
    a_ok = (vf >= 0.70) and all(v < 10 for v in rec.values())
    verdict = 'B (mainly post-processing)' if b_ok else ('A (mainly network)' if a_ok else 'mixed / undetermined')
    return dict(verdict=verdict, B_settings_meeting=b_ok, A_met=bool(a_ok), recovery_pp=rec, sham_change_pp=sham, valley_frac=vf, rule='B: any edge with rec >= 22 pp and sham drop <= 5 pp; A: valley >= 70% and all rec < 10 pp; else mixed')


def f(x):
    return f"{x['est']:.1f} [{x['lo']:.1f}, {x['hi']:.1f}]"


def f3(x):
    return f"{x['est']:.2f} [{x['lo']:.2f}, {x['hi']:.2f}]"


def write_md(R):
    o = ["# INTRON-EDIT Helixer 机制检验（协议 46 §7；事后分析）\n", f"只用 + 链参考样本；S 集 n = {R['post']['n_S']}，L 集 n = {R['post']['n_L']}；百分比 / 均值后为 95% bootstrap CI（2,000 次，seed 0，物种内配对重抽样）。\n"]
    g = R['gff_compare']
    o.append(f"默认参数（edge 0.1）重新后处理与 §5 原始 GFF 逐记录比较：{g['identical']}/{g['records']} 条记录的基因 / CDS / exon 行集完全一致；Helixer.py 内置后处理与显式 `helixer_post_bin` 默认调用一致：{g['main_vs_explicit_default_identical']}。\n")
    o.append("## (A) 网络概率：被编辑内含子内部 genic = 1 − P(intergenic)\n")
    o.append("`t200` = 去掉两端各 200 bp（预写主统计），`t20` = 去掉各 20 bp（描述性补充）。valley = 最长 genic < 0.1 连续段 ≥ 100 bp；wvalley = 100 bp 滑窗均值最小值 < 0.1（HelixerPost 窗口的近似）。\n")
    for lab in ['t200', 't20']:
        o.append(f"\n### {lab}\n\n| 集/条件 | 样本 | 可计算内部区间 | 内含子长度中位 | min 均值 | min 中位 [Q25,Q75] | median 均值 | 中位 | run01 中位 [Q25,Q75] (bp) | frac01 均值 | valley 比例 [CI] | wmin 均值 | wvalley 比例 [CI] |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for k, c in R['probs']['cells'].items():
            if not k.endswith(lab):
                continue
            def mm(x, d=3):
                return 'NA' if x is None or (isinstance(x, float) and np.isnan(x)) else f'{x:.{d}f}'
            o.append(f"| {k[:-len(lab) - 1]} | {c['n_samples']} | {c['n_interior']} | {c['ilen_median']:.0f} | {mm(c['min']['mean'])} | {mm(c['min']['median'])} [{mm(c['min']['q25'])}, {mm(c['min']['q75'])}] | {mm(c['med']['mean'])} | {mm(c['med']['median'])} | "
                     f"{mm(c['run01']['median'], 0)} [{mm(c['run01']['q25'], 0)}, {mm(c['run01']['q75'], 0)}] | {mm(c['frac01']['mean'])} | {mm(c['valley']['frac'])} [{mm(c['valley']['lo'])}, {mm(c['valley']['hi'])}] | {mm(c['wmin']['mean'])} | {mm(c['wvalley']['frac'])} [{mm(c['wvalley']['lo'])}, {mm(c['wvalley']['hi'])}] |")
    o.append("\n## (B) 只改 HelixerPost edge-threshold（其余 window 100 / peak 0.8 / min-coding 60 不变）\n")
    for tag, conds, name in [('S', S_CONDS, 'S 集（延长）'), ('L', L_CONDS, 'L 集（缩短，描述）')]:
        o.append(f"\n### {name}\n\n| edge | 条件 | tj % | 整链 hit % | 记录内预测基因数均值 | 脱靶基因数均值 | ngenes ≥ 2 % | 其余 junction 恢复 % |\n|---|---|---|---|---|---|---|---|")
        for e in EDGES:
            for c in conds:
                r = R['post'][tag][e][c]
                o.append(f"| {e} | {c} | {f(r['tj'])} | {f(r['hit'])} | {f3(r['mean_nall'])} | {f3(r['mean_off_target'])} | {r['ngenes_ge2_pct']} | {r['other_junction_pct']} |")
        o.append(f"\n相对 edge 0.1 的配对变化（百分点 / 基因数）：\n\n| edge | 条件 | Δ tj pp | Δ hit pp | Δ 预测基因数 | Δ 脱靶基因数 |\n|---|---|---|---|---|---|")
        for e in EDGES[1:]:
            for c in conds:
                ch = R['post']['change_vs_0.1'] if False else R['post'][tag]['change_vs_0.1'][e]
                o.append(f"| {e} | {c} | {f(ch[c + '/tj'])} | {f(ch[c + '/hit'])} | {f3(ch[c + '/nall'])} | {f3(ch[c + '/off_target'])} |")
    r = R['reading']
    o.append(f"\n## 预写读法（§7.5）\n\ngap = P(tj | sham, 0.1) − P(tj | ext_8k, 0.1) = {R['post']['reading_post']['gap_pp']} pp。ext_8k 恢复量（pp，较 edge 0.1）：{r['recovery_pp']}；sham 变化：{r['sham_change_pp']}；valley 比例 = {r['valley_frac']:.3f}。\n\n规则：{r['rule']}。\n\n**判定：{r['verdict']}**（满足 B 的设置：{r['B_settings_meeting']}；A 条件：{r['A_met']}）\n")
    (RES / 'helixer_mech_tables.md').write_text('\n'.join(o) + '\n')


def main():
    if len(sys.argv) < 2 or sys.argv[1] != 'score':
        print(__doc__)
        return
    if '--reuse-rows' not in sys.argv:
        stage_rows()
    rows = read_rows()
    R = dict(B=B, seed=SEED, hashes={})
    R['gff_compare'] = gff_compare()
    R['post'] = analyse_post(rows)
    R['probs'] = analyse_probs()
    R['reading'] = reading(R['post'], R['probs'])
    json.dump(R, open(RES / 'helixer_mech.json', 'w'), indent=1)
    write_md(R)
    print('verdict', R['reading']['verdict'])


if __name__ == '__main__':
    main()
