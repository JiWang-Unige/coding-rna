"""协议 42 D0：G_m = R_m,高同源 - R_m,无同源（匹配协变量），D = G_T2 - G_ANNEVO；G06 的配对 1 Mb 块 bootstrap（2,000 次，seed 20261125，逐物种配对差的中位数）。
命中 = 精确 CDS 链匹配（预测基因主转录本、CDS >= 96 bp），与面板口径一致。
匹配实现（本脚本在看到任何 D 之前写定）：
  主分析 = 物种内粗化精确匹配（CEM）：层 = CDS 长度四分位 x 外显子数类（1 / 2-4 / 5-9 / >=10）x 基因组跨度三分位；两组都非空的层才进入；
          权重 = 该层的"无同源"基因数（把高同源的召回加权到无同源的协变量分布上）；G = sum w (R_高 - R_无) / sum w。
  敏感性 = 线性概率模型（高 vs 无，物种内；协变量：log CDS 长度、外显子数（log）、log 跨度、GC、重复含量、log 内含子中位长度（单外显子记 0 并加指示变量）、partial）中"高同源"系数。
  GC、重复含量、内含子长度、参考质量不进入层，只进入敏感性模型，并报告 CEM 加权后两组协变量的标准化均值差。
用法：homology_04b_d0.py <labels.tsv> <covariates dir> <annevo dir> <post_T2 dir> <refcache dir> <out.json>
"""
import glob
import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path

try:
    import numpy as np
except ImportError:      # 仅用于只需要链解析函数的验证脚本
    np = None

PANEL = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
         'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
DRAWS, SEED, BLK = 2000, 20261125, 1_000_000
MIN_CDS = 96


def chains_from_gff(path, seq):
    """每个预测基因取 CDS 最长的转录本；返回 {(seq, strand, ((a,b),...))}（0 基半开，与参考同口径）。"""
    cds = defaultdict(list)
    tx_gene, tx_strand = {}, {}
    for line in open(path):
        if line[0] == '#':
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9:
            continue
        if p[2] == 'mRNA':
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            tx_gene[at['ID']] = at.get('Parent')
            tx_strand[at['ID']] = p[6]
        elif p[2] == 'CDS':
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            cds[at['Parent']].append((int(p[3]) - 1, int(p[4])))
    best = {}
    for t, ex in cds.items():
        g = tx_gene.get(t, t)
        L = sum(b - a for a, b in ex)
        if g not in best or L > best[g][0]:
            best[g] = (L, t, sorted(ex))
    out = set()
    for g, (L, t, ex) in best.items():
        if L >= MIN_CDS:
            out.add((seq, tx_strand[t], tuple(ex)))
    return out


def chains_from_t2(post, sp, seq):
    out = set()
    for st in '+-':
        d = json.load(open(Path(post) / sp / 'tau1' / f'{seq}_{st}.json'))
        for g in d['genes']:
            ex = tuple((int(a), int(b)) for a, b in g['exons'])
            if sum(b - a for a, b in ex) >= MIN_CDS:
                out.add((seq, st, ex))
    return out


def load_species(sp, labels, covd, annevo, post, refcache):
    cov = {}
    for l in list(open(Path(covd) / f'covariates_{sp}.tsv'))[1:]:
        p = l.rstrip('\n').split('\t')
        cov[p[1]] = p
    lab = labels[sp]
    seqs = sorted({p[3] for p in cov.values()})
    t2, an, refkey = set(), set(), {}
    for s in seqs:
        t2 |= chains_from_t2(post, sp, s)
        an |= chains_from_gff(Path(annevo) / sp / s / 'prediction/full_grammar.gff3', s)
        ref = pickle.load(open(Path(refcache) / f'ref_{s}.pkl', 'rb'))
        for r in ref['refs']:
            if r['id'] in cov and r['id'] not in refkey:
                refkey[r['id']] = (s, r['strand'], tuple(sorted((int(a), int(b)) for a, b, *_ in r['CDS'])))
    ids = [i for i in cov if i in refkey and i in lab]
    rows = []
    for i in ids:
        c = cov[i]
        k = refkey[i]
        rows.append(dict(id=i, seq=c[3], first=k[2][0][0], label=lab[i], t2=int(k in t2), an=int(k in an), n_exon=int(c[5]), cds=int(c[6]), span=int(c[7]), gc=float(c[8]),
                         rep=float(c[9]), intron=(float(c[10]) if c[10] != '' else 0.0), partial=int(c[11])))
    refset = set(refkey[i] for i in ids)
    tp_t2, tp_an = len(refset & t2), len(refset & an)
    f1 = lambda tp, npred: 100 * 2 * tp / (npred + len(refset))
    return rows, dict(n_ref=len(refset), tp_t2=tp_t2, tp_an=tp_an, n_pred_t2=len(t2), n_pred_an=len(an), f1_t2=round(f1(tp_t2, len(t2)), 2), f1_an=round(f1(tp_an, len(an)), 2))


def strata(rows):
    cds = np.array([r['cds'] for r in rows])
    span = np.array([r['span'] for r in rows])
    ne = np.array([r['n_exon'] for r in rows])
    q = lambda x, k: np.digitize(x, np.quantile(x, np.linspace(0, 1, k + 1)[1:-1]))
    ec = np.digitize(ne, [2, 5, 10])
    return q(cds, 4) * 12 + ec * 3 + q(span, 3)           # 48 层


def design(rows):
    X = np.array([[1.0, np.log(r['cds']), np.log(r['n_exon']), np.log(r['span']), r['gc'], r['rep'], np.log1p(r['intron']), float(r['intron'] == 0), r['partial']] for r in rows])
    return X


def sufficient(rows, S):
    """块 x (层 x {高,无} x {n, t2, an}) 的计数；块 x 线性模型的充分统计。"""
    blocks = sorted({(r['seq'], r['first'] // BLK) for r in rows})
    bidx = {b: i for i, b in enumerate(blocks)}
    nb = len(blocks)
    cnt = np.zeros((nb, 48, 2, 3))
    keep = [i for i, r in enumerate(rows) if r['label'] in ('high', 'none')]
    X = design(rows)
    p = X.shape[1]
    xtx = np.zeros((nb, p, p))
    xty = np.zeros((nb, 2, p + 1))            # 对 y = 高同源指示不需要；这里 y = 命中（t2, an），设计里再加 high 列
    # 线性模型设计矩阵 = [X, high]
    Z = np.hstack([X, np.array([[float(r['label'] == 'high')] for r in rows])])
    zz = np.zeros((nb, p + 1, p + 1))
    zy = np.zeros((nb, 2, p + 1))
    for i in keep:
        r = rows[i]
        b = bidx[(r['seq'], r['first'] // BLK)]
        l = int(r['label'] == 'none')
        cnt[b, S[i], l] += (1, r['t2'], r['an'])
        zz[b] += np.outer(Z[i], Z[i])
        zy[b, 0] += Z[i] * r['t2']
        zy[b, 1] += Z[i] * r['an']
    return cnt, zz, zy


def g_cem(cnt_tot):
    """cnt_tot：(..., 48, 2, 3) 层计数 -> (..., 2) 每个模型的 G（点）。"""
    nh, nn = cnt_tot[..., 0, 0], cnt_tot[..., 1, 0]
    ok = (nh > 0) & (nn > 0)
    w = np.where(ok, nn, 0.0)
    out = []
    for m in (1, 2):
        rh = np.where(ok, cnt_tot[..., 0, m] / np.maximum(nh, 1), 0)
        rn = np.where(ok, cnt_tot[..., 1, m] / np.maximum(nn, 1), 0)
        out.append(100 * (w * (rh - rn)).sum(-1) / np.maximum(w.sum(-1), 1))
    return np.stack(out, -1)


def g_lpm(zz, zy):
    """zz：(..., p+1, p+1)；zy：(..., 2, p+1) -> 'high' 系数（最后一维），(...,2)。"""
    out = []
    for m in (0, 1):
        beta = np.linalg.solve(zz + 1e-8 * np.eye(zz.shape[-1]), zy[..., m, :, None])[..., 0]
        out.append(100 * beta[..., -1])
    return np.stack(out, -1)


def main(labels_tsv, covd, annevo, post, refcache, out_json):
    labels = defaultdict(dict)
    hdr = None
    for l in open(labels_tsv):
        p = l.rstrip('\n').split('\t')
        if hdr is None:
            hdr = p
            continue
        labels[p[0]][p[1]] = p[8]
    rng = np.random.default_rng(SEED)
    res, boots_cem, boots_lpm = {}, [], []
    seeds = {}
    for sp in PANEL:
        rows, chk = load_species(sp, labels, covd, annevo, post, refcache)
        S = strata(rows)
        cnt, zz, zy = sufficient(rows, S)
        nb = cnt.shape[0]
        n_h = sum(r['label'] == 'high' for r in rows)
        n_n = sum(r['label'] == 'none' for r in rows)
        n_m = sum(r['label'] == 'mid' for r in rows)
        pt_cem = g_cem(cnt.sum(0))
        pt_lpm = g_lpm(zz.sum(0), zy.sum(0))
        raw = {}
        for lab in ('high', 'mid', 'none'):
            sel = [r for r in rows if r['label'] == lab]
            raw[lab] = dict(n=len(sel), recall_t2=round(100 * np.mean([r['t2'] for r in sel]), 2) if sel else None, recall_an=round(100 * np.mean([r['an'] for r in sel]), 2) if sel else None)
        # 匹配后协变量均衡（CEM 权重 = 无同源层计数；比较加权后的高同源均值与无同源均值）
        nh = cnt.sum(0)[..., 0, 0]
        nn = cnt.sum(0)[..., 1, 0]
        ok = (nh > 0) & (nn > 0)
        bal = {}
        X = design(rows)
        names = ['log_cds', 'log_exon', 'log_span', 'gc', 'repeat', 'log1p_intron', 'single_exon', 'partial']
        lbl = np.array([r['label'] for r in rows])
        for j, nm in enumerate(names, start=1):
            xs = X[:, j]
            mh = [xs[(S == s) & (lbl == 'high')].mean() if ((S == s) & (lbl == 'high')).any() else np.nan for s in range(48)]
            mn = [xs[(S == s) & (lbl == 'none')].mean() if ((S == s) & (lbl == 'none')).any() else np.nan for s in range(48)]
            w = np.where(ok, nn, 0).astype(float)
            sel = ok & ~np.isnan(mh) & ~np.isnan(mn)
            wm_h = np.nansum(w[sel] * np.array(mh)[sel]) / w[sel].sum() if sel.any() else np.nan
            wm_n = np.nansum(w[sel] * np.array(mn)[sel]) / w[sel].sum() if sel.any() else np.nan
            sd = xs[(lbl == 'high') | (lbl == 'none')].std() or 1.0
            bal[nm] = dict(smd_raw=round(float((xs[lbl == 'high'].mean() - xs[lbl == 'none'].mean()) / sd), 3) if n_h and n_n else None,
                           smd_matched=round(float((wm_h - wm_n) / sd), 3) if sel.any() else None)
        # bootstrap：块有放回重抽（高/无/中间的基因随块一起走；T2 与 ANNEVO 用同一批块 = 配对）
        draws = rng.integers(0, nb, size=(DRAWS, nb))
        C = np.zeros((DRAWS, nb))
        for d in range(DRAWS):
            C[d] = np.bincount(draws[d], minlength=nb)
        cnt_b = np.tensordot(C, cnt, axes=(1, 0))
        zz_b = np.tensordot(C, zz, axes=(1, 0))
        zy_b = np.tensordot(C, zy, axes=(1, 0))
        boots_cem.append(g_cem(cnt_b))
        boots_lpm.append(g_lpm(zz_b, zy_b))
        res[sp] = dict(check=chk, n_high=n_h, n_mid=n_m, n_none=n_n, n_blocks=nb, raw=raw, strata_used=int(ok.sum()), frac_high_in_used_strata=round(float(nh[ok].sum() / max(nh.sum(), 1)), 3),
                       frac_none_in_used_strata=round(float(nn[ok].sum() / max(nn.sum(), 1)), 3), balance=bal,
                       G_cem=dict(T2=round(float(pt_cem[0]), 2), ANNEVO=round(float(pt_cem[1]), 2), d=round(float(pt_cem[0] - pt_cem[1]), 2)),
                       G_lpm=dict(T2=round(float(pt_lpm[0]), 2), ANNEVO=round(float(pt_lpm[1]), 2), d=round(float(pt_lpm[0] - pt_lpm[1]), 2)),
                       G_raw=dict(T2=round(raw['high']['recall_t2'] - raw['none']['recall_t2'], 2) if raw['high']['n'] and raw['none']['n'] else None,
                                  ANNEVO=round(raw['high']['recall_an'] - raw['none']['recall_an'], 2) if raw['high']['n'] and raw['none']['n'] else None))
        print(sp, res[sp]['check'], res[sp]['raw'], res[sp]['G_cem'], res[sp]['G_lpm'], flush=True)
    out = dict(draws=DRAWS, seed=SEED, ci='95% 百分位', species=res)
    for name, B, key in (('cem', boots_cem, 'G_cem'), ('lpm', boots_lpm, 'G_lpm')):
        B = np.stack(B, 1)                       # (draws, 10, 2)
        d_sp = B[..., 0] - B[..., 1]
        D = np.median(d_sp, 1)
        pt = np.median([res[s][key]['d'] for s in PANEL])
        lo, hi = np.percentile(D, [2.5, 97.5])
        ok_sp = [s for s in PANEL if res[s]['n_high'] >= 50 and res[s]['n_none'] >= 50]
        idx = [PANEL.index(s) for s in ok_sp]
        D2 = np.median(d_sp[:, idx], 1)
        pt2 = np.median([res[s][key]['d'] for s in ok_sp])
        out[name] = dict(D_point=round(float(pt), 2), D_ci95=[round(float(lo), 2), round(float(hi), 2)], mean_of_boot=round(float(D.mean()), 2),
                         verdict=('D >= 8 且 CI 下界 > 0：阳性（只作描述）' if pt >= 8 and lo > 0 else ('CI 完全落在 [-3,+3]：等价（无实际差异）' if lo >= -3 and hi <= 3 else '既非阳性也非等价：不确定')),
                         per_species_d={s: res[s][key]['d'] for s in PANEL},
                         sensitivity_species_ge50=dict(species=ok_sp, D_point=round(float(pt2), 2), D_ci95=[round(float(x), 2) for x in np.percentile(D2, [2.5, 97.5])]),
                         G_T2_median=round(float(np.median([res[s][key]['T2'] for s in PANEL])), 2), G_ANNEVO_median=round(float(np.median([res[s][key]['ANNEVO'] for s in PANEL])), 2))
        print(name, out[name]['D_point'], out[name]['D_ci95'], out[name]['verdict'])
    json.dump(out, open(out_json, 'w'), indent=1, ensure_ascii=False)


if __name__ == '__main__':
    main(*sys.argv[1:7])
