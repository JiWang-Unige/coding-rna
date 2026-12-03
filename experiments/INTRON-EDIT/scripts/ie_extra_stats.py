"""INTRON-EDIT protocol 46 section 8.1 (A1, A2): zero-GPU analyses on existing row tables.
A1: L-set WT failure strata by error type (from junction_rows_<tool>.tsv) + short_2k / sham_del rescue per stratum.
A2: 15 tool pairs, paired induced-failure difference (sham_ins_8k - ext_8k) bootstrap + Holm; tool x length dose slope
    (logistic, species fixed effects, small ridge) tool differences.
Bootstrap: 2,000 draws, numpy default_rng(0), resampling samples within species (species fixed), same draws for all tools.
usage: ie_extra_stats.py [--rows DIR] [--out DIR]"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SPECIES = ['hakea_prostrata', 'akebia_trifoliata', 'zizania_latifolia', 'dryas_octopetala']
TOOLS = ['Helixer', 'Vipsania_ft', 'Tiberius', 'CarbonA_unf', 'T2', 'ANNEVO']
B, SEED = 2000, 0
RIDGE = 0.01
CLASSES = ['i', 'ii', 'iii', 'iv']
CLASS_NAME = {'i': '(i) 目标 junction 对、整链错', 'ii': '(ii) junction 错、至少一端对', 'iii': '(iii) 两端都错', 'iv': '(iv) 无同链重叠预测基因'}


def read_junction(tool):
    """{sample: {cond: dict}} + sample meta (species, set, strand)"""
    lines = open(HERE.parent / 'results' / f'junction_rows_{tool}.tsv').read().splitlines()
    hd = lines[0].split('\t')
    d, meta = {}, {}
    for l in lines[1:]:
        r = dict(zip(hd, l.split('\t')))
        d.setdefault(r['sample'], {})[r['cond']] = {k: int(r[k]) for k in ('tj', 'left', 'right', 'ngenes', 'hit', 'reclen')}
        meta[r['sample']] = (r['species'], r['set'], r['strand'])
    return d, meta


def read_rows(tool):
    """hit from rows_<tool>_<species>.tsv: {sample: {cond: hit}}"""
    d = {}
    for sp in SPECIES:
        lines = open(HERE.parent / 'results' / f'rows_{tool}_{sp}.tsv').read().splitlines()
        hd = lines[0].split('\t')
        for l in lines[1:]:
            r = dict(zip(hd, l.split('\t')))
            d.setdefault(r['sample'], {})[r['cond']] = int(r['hit'])
    return d


def species_idx(sizes):
    """one set of bootstrap index arrays per species, drawn once and reused everywhere (same order of species)"""
    rng = np.random.default_rng(SEED)
    return {sp: rng.integers(0, n, (B, n)) for sp, n in sizes.items()}


def ratio_boot(num, den, sp_of, idx):
    """pooled ratio sum(num)/sum(den); num/den arrays over samples (sorted by species groups); resample within species"""
    num, den = np.asarray(num, float), np.asarray(den, float)
    sn = sd = 0
    for sp, ix in idx.items():
        m = sp_of == sp
        a, b = num[m], den[m]
        sn = sn + a[ix].sum(1)
        sd = sd + b[ix].sum(1)
    pt = num.sum() / den.sum() if den.sum() > 0 else float('nan')
    with np.errstate(invalid='ignore', divide='ignore'):
        dr = sn / sd
    dr = dr[np.isfinite(dr)]
    if len(dr) < 50 or den.sum() == 0:
        return pt, float('nan'), float('nan')
    return pt, float(np.percentile(dr, 2.5)), float(np.percentile(dr, 97.5))


def a1(tool, strand):
    d, meta = read_junction(tool)
    ids = sorted(s for s in d if meta[s][1] == 'L' and (strand == 'all' or meta[s][2] == strand))
    sp_of = np.array([meta[s][0] for s in ids])
    sizes = {sp: int((sp_of == sp).sum()) for sp in SPECIES}
    rng = np.random.default_rng(SEED)
    idx = {sp: rng.integers(0, n, (B, n)) for sp, n in sizes.items()}
    wt = [d[s]['WT'] for s in ids]
    s2 = [d[s]['short_2k'] for s in ids]
    sd = [d[s]['sham_del'] for s in ids]
    cls = []
    for w in wt:
        if w['hit']:
            cls.append('ok')
        elif w['ngenes'] == 0:
            cls.append('iv')
        elif w['tj']:
            cls.append('i')
        elif w['left'] or w['right']:
            cls.append('ii')
        else:
            cls.append('iii')
    cls = np.array(cls)
    fail = cls != 'ok'
    res = dict(n=len(ids), n_wt_fail=int(fail.sum()), n_wt_hit=int((~fail).sum()), wt_hit_rate=float((~fail).mean()), classes={})
    # also: failed WT with ngenes==0 but tj=1 would be inconsistent
    for c in CLASSES:
        m = cls == c
        r = dict(n=int(m.sum()))
        r['share_of_failures'] = ratio_boot(m.astype(float), fail.astype(float), sp_of, idx)
        r['share_of_all'] = ratio_boot(m.astype(float), np.ones(len(ids)), sp_of, idx)
        if m.any():
            for name, rec in (('short_2k', s2), ('sham_del', sd)):
                hit = np.array([x['hit'] for x in rec], float)
                tj = np.array([x['tj'] for x in rec], float)
                r[f'rescue_hit_{name}'] = ratio_boot(hit * m, m.astype(float), sp_of, idx) + (int((hit * m).sum()),)
                r[f'rescue_tj_{name}'] = ratio_boot(tj * m, m.astype(float), sp_of, idx) + (int((tj * m).sum()),)
        res['classes'][c] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()}
    # all failures pooled
    r = {}
    for name, rec in (('short_2k', s2), ('sham_del', sd)):
        hit = np.array([x['hit'] for x in rec], float)
        r[f'rescue_hit_{name}'] = list(ratio_boot(hit * fail, fail.astype(float), sp_of, idx)) + [int((hit * fail).sum())]
    res['all_fail'] = r
    sh = res['classes']['i']['share_of_failures']
    res['reading_i_ge_50'] = bool(sh[0] >= 0.5)
    return res


# ---------- A2 ----------
def load_S(tool):
    d, meta = read_junction(tool)
    h = read_rows(tool)
    ids = sorted(s for s in d if meta[s][1] == 'S')
    return ids, d, meta, h


def logistic_w(X, y, w, iters=60):
    """weighted logistic regression with ridge RIDGE (all coefficients), Newton"""
    beta = np.zeros(X.shape[1])
    P = RIDGE * np.eye(X.shape[1])
    for _ in range(iters):
        eta = np.clip(X @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        g = X.T @ (w * (y - p)) - P @ beta
        H = X.T @ (X * (w * p * (1 - p))[:, None]) + P
        step = np.linalg.solve(H, g)
        mx = np.abs(step).max()
        if mx > 3:
            step = step * 3 / mx                      # damped Newton
        beta = beta + step
        if np.abs(step).max() < 1e-8:
            break
    return beta


def a2(strand_filter=None):
    data = {}
    for t in TOOLS:
        data[t] = load_S(t)
    ids = data[TOOLS[0]][0]
    for t in TOOLS:
        assert data[t][0] == ids, t
    meta = data[TOOLS[0]][2]
    if strand_filter:
        ids = [s for s in ids if meta[s][2] == strand_filter]
    sp_of = np.array([meta[s][0] for s in ids])
    sizes = {sp: int((sp_of == sp).sum()) for sp in SPECIES}
    rng = np.random.default_rng(SEED)
    idx = {sp: rng.integers(0, n, (B, n)) for sp, n in sizes.items()}
    # per-tool delta_i = hit(sham) - hit(ext8k), plus hit(WT)
    dlt = {t: np.array([data[t][3][s]['sham_ins_8k'] - data[t][3][s]['ext_8k'] for s in ids], float) for t in TOOLS}
    out = dict(n=len(ids), n_by_species=sizes, tools={}, pairs=[])

    def pooled_draws(v):
        sm = 0
        for sp, ix in idx.items():
            sm = sm + v[sp_of == sp][ix].sum(1)
        return sm / len(v)

    for t in TOOLS:
        dr = pooled_draws(dlt[t])
        hit = {c: float(np.mean([data[t][3][s][c] for s in ids])) for c in ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']}
        out['tools'][t] = dict(delta=float(dlt[t].mean()), lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)), hit=hit)
    ps = []
    for a, b in itertools.combinations(TOOLS, 2):
        v = dlt[a] - dlt[b]
        dr = pooled_draws(v)
        p = min(1.0, 2 * min((dr <= 0).sum() + 1, (dr >= 0).sum() + 1) / (B + 1))
        out['pairs'].append(dict(a=a, b=b, diff=float(v.mean()), lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)), p=float(p)))
        ps.append(p)
    holm(out['pairs'], ps)
    # ---- dose slopes ----
    cond4 = ['WT', 'ext_4k', 'ext_8k', 'ext_16k']
    nsm = len(ids)
    # intron length L0 from record lengths (ext_4k reclen = WT reclen + 4000 - L0)
    jd = data[TOOLS[0]][1]
    L0 = np.array([4000 - (jd[s]['ext_4k']['reclen'] - jd[s]['WT']['reclen']) for s in ids], float)
    out['L0_kb_median'] = float(np.median(L0) / 1000)
    sp_code = np.array([SPECIES.index(x) for x in sp_of])
    for coding in ('log2len', 'ordinal'):
        rows_s, xs = [], []
        for ci, c in enumerate(cond4):
            if coding == 'log2len':
                x = np.log2((L0 if c == 'WT' else np.full(nsm, {'ext_4k': 4000, 'ext_8k': 8000, 'ext_16k': 16000}[c])) / 1000)
            else:
                x = np.full(nsm, float(ci))
            xs.append(x)
        # design: species dummies (4) + slope; long format sample-major stacking by condition
        def design():
            X = []
            y = []
            sidx = []
            for ci, c in enumerate(cond4):
                D = np.zeros((nsm, 5))
                D[np.arange(nsm), sp_code] = 1
                D[:, 4] = xs[ci]
                X.append(D)
                y.append(np.array([data_hit[s][c] for s in ids], float))
                sidx.append(np.arange(nsm))
            return np.vstack(X), np.concatenate(y), np.concatenate(sidx)
        slopes = {}
        for t in TOOLS:
            data_hit = data[t][3]
            X, y, sidx = design()
            w0 = np.ones(len(y))
            b_pt = logistic_w(X, y, w0)[4]
            # bootstrap weights: counts of each sample in the draw
            sl = np.empty(B)
            for k in range(B):
                cnt = np.zeros(nsm)
                for sp, ix in idx.items():
                    pos = np.where(sp_of == sp)[0]
                    np.add.at(cnt, pos[ix[k]], 1)
                sl[k] = logistic_w(X, y, cnt[sidx])[4]
            slopes[t] = (float(b_pt), sl)
        key = 'slope_' + coding
        out[key] = {t: dict(slope=slopes[t][0], lo=float(np.percentile(slopes[t][1], 2.5)), hi=float(np.percentile(slopes[t][1], 97.5))) for t in TOOLS}
        prs, ps = [], []
        for a, b in itertools.combinations(TOOLS, 2):
            dr = slopes[a][1] - slopes[b][1]
            p = min(1.0, 2 * min((dr <= 0).sum() + 1, (dr >= 0).sum() + 1) / (B + 1))
            prs.append(dict(a=a, b=b, diff=slopes[a][0] - slopes[b][0], lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)), p=float(p)))
            ps.append(p)
        holm(prs, ps)
        out[key + '_pairs'] = prs
    return out


def holm(rows, ps):
    order = np.argsort(ps)
    m = len(ps)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * ps[i]))
        rows[i]['p_holm'] = float(run)


# ---------- output ----------
def pc(x):
    return 'NA' if x is None or (isinstance(x, float) and np.isnan(x)) else f'{100 * x:.1f}'


def ci(v):
    return f'{pc(v[0])} [{pc(v[1])}, {pc(v[2])}]'


def main():
    a = sys.argv[1:]
    out = Path(a[a.index('--out') + 1]) if '--out' in a else HERE.parent / 'results' / 'extra'
    out.mkdir(parents=True, exist_ok=True)
    A1 = {}
    for strand, label in (('+', 'plus'), ('all', 'all')):
        A1[label] = {t: a1(t, strand) for t in TOOLS}
    A2 = {'all': a2(), 'plus': a2('+')}
    json.dump(dict(A1=A1, A2=A2), open(out / 'ie_extra_stats.json', 'w'), indent=1)
    md = ['# 补充统计表（§8.1 A1 / A2；脚本 ie_extra_stats.py）', '']
    for label, title in (('plus', '+ 链参考（主分析；Helixer 不输出 - 链）'), ('all', '全部样本')):
        md += [f'## A1 L 集 WT 失败样本的错误类型分层：{title}', '',
               '失败 = L 集 WT 整链未命中。占比 = 占 WT 失败样本；括号内为 95% 百分位 CI（2,000 次，物种内重抽样）。rescue = short_2k（对照 sham_del）整链命中率，分母为该类 WT 失败数。', '',
               '| 工具 | n | WT 命中 | 失败数 | (i) 占失败 % | (ii) | (iii) | (iv) | (i)≥50% |', '|---|---|---|---|---|---|---|---|---|']
        for t in TOOLS:
            r = A1[label][t]
            c = r['classes']
            md.append(f"| {t} | {r['n']} | {pc(r['wt_hit_rate'])}% | {r['n_wt_fail']} | " + ' | '.join(f"{ci(c[k]['share_of_failures'])} (n={c[k]['n']})" for k in CLASSES) + f" | {'是' if r['reading_i_ge_50'] else '否'} |")
        md += ['', f'### rescue（错→对，整链）：{title}', '', '| 工具 | 类别 | n | short_2k rescue % [CI] (k) | sham_del rescue % [CI] (k) | short_2k 目标 junction 恢复 % |', '|---|---|---|---|---|---|']
        for t in TOOLS:
            r = A1[label][t]
            for k in CLASSES:
                c = r['classes'][k]
                if c['n'] == 0:
                    continue
                md.append(f"| {t} | {CLASS_NAME[k]} | {c['n']} | {ci(c['rescue_hit_short_2k'][:3])} ({c['rescue_hit_short_2k'][3]}) | {ci(c['rescue_hit_sham_del'][:3])} ({c['rescue_hit_sham_del'][3]}) | "
                          + (ci(c['rescue_tj_short_2k'][:3]) if k != 'i' else '(已对)') + ' |')
            af = r['all_fail']
            md.append(f"| {t} | 全部失败 | {r['n_wt_fail']} | {ci(af['rescue_hit_short_2k'][:3])} ({af['rescue_hit_short_2k'][3]}) | {ci(af['rescue_hit_sham_del'][:3])} ({af['rescue_hit_sham_del'][3]}) | |")
        md.append('')
    for label, title in (('all', '全部样本（§3 同口径，主）'), ('plus', '仅 + 链（Helixer 敏感性）')):
        r = A2[label]
        md += [f'## A2 诱导失败的工具间配对差：{title}（n={r["n"]}）', '', '各工具 S 集命中率 % 与诱导失败 Δ = hit(sham_ins_8k) − hit(ext_8k)（百分点，CI）：', '',
               '| 工具 | WT | ext_4k | ext_8k | ext_16k | sham_ins_8k | Δ pp [CI] |', '|---|---|---|---|---|---|---|']
        for t in TOOLS:
            x = r['tools'][t]
            md.append(f"| {t} | " + ' | '.join(pc(x['hit'][c]) for c in ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']) + f" | {pc(x['delta'])} [{pc(x['lo'])}, {pc(x['hi'])}] |")
        md += ['', '15 对配对差 Δ_a − Δ_b（pp），p 为 bootstrap 双侧，Holm 校正：', '', '| a | b | 差 pp [CI] | p | p_Holm |', '|---|---|---|---|---|']
        for p in r['pairs']:
            md.append(f"| {p['a']} | {p['b']} | {pc(p['diff'])} [{pc(p['lo'])}, {pc(p['hi'])}] | {p['p']:.4f} | {p['p_holm']:.4f} |")
        for coding, nm in (('log2len', 'x = log2(内含子长度/kb)，WT 用实际长度'), ('ordinal', '敏感性：x = 0,1,2,3 序数')):
            md += ['', f'tool × 长度 剂量斜率（logistic，WT→ext_4k→ext_8k→ext_16k，物种固定效应，岭 {RIDGE}；{nm}；logit/单位）：', '', '| 工具 | 斜率 [CI] |', '|---|---|']
            for t in TOOLS:
                s = r['slope_' + coding][t]
                md.append(f"| {t} | {s['slope']:.2f} [{s['lo']:.2f}, {s['hi']:.2f}] |")
            md += ['', '| a | b | 斜率差 [CI] | p | p_Holm |', '|---|---|---|---|---|']
            for p in r['slope_' + coding + '_pairs']:
                md.append(f"| {p['a']} | {p['b']} | {p['diff']:.2f} [{p['lo']:.2f}, {p['hi']:.2f}] | {p['p']:.4f} | {p['p_holm']:.4f} |")
        md.append('')
    open(out / 'tables.md', 'w').write('\n'.join(md) + '\n')
    print('done')


if __name__ == '__main__':
    main()
