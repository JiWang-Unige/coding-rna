"""协议 42 G03 / C2-1 / C1-0b 公共代码：数据加载、候选集、MBR 三个变体、排序器特征与逻辑回归。
候选集 = c1_0a.build_candidates（Viterbi 与参考跨度重叠且 CDS>=96 的结构 ∪ 64 个 FFBS 样本中 CDS>=96 的结构，按 CDS 链去重）；Viterbi 结构的 best_score = viterbi_score。
所有规则只看 CRF 输出（样本、路径分、logZ）和候选的 DNA 序列，不看参考真值；参考真值只用于训练标签与评价（见 evaluate 函数）。
"""
import gzip
from functools import lru_cache
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hf_common as H                                     # noqa: E402
import c1_0a as C1                                        # noqa: E402

EXP = HERE.parent
DEV_RES = EXP / 'results' / 'dev_full' / 'full' / 'res'
GC_RES = H.GATEC / 'results' / 'full' / 'res'
K = 64


# ------------------------------------------------------------------ 加载
def read_fasta_any(path):
    path = str(path)
    op = gzip.open if path.endswith('.gz') else open
    out, cur, buf = {}, None, []
    with op(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if cur is not None:
                    out[cur] = ''.join(buf)
                cur, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if cur is not None:
        out[cur] = ''.join(buf)
    return out


def load_dev():
    """DEV 缓冲版划分；丢弃的窗口（split == 'dropped'）不返回。"""
    recs = [w for w in json.load(open(EXP / 'data' / 'dev_windows_manifest_buffer.json'))['windows']]
    sp = {w['window_id']: w['split'] for w in csv_rows(EXP / 'results' / 'dev_split' / 'manifest_buffer.tsv')}
    for r in recs:
        r['split'] = sp[r['id']]
    return [r for r in recs if r['split'] != 'dropped']


def csv_rows(p):
    lines = open(p).read().splitlines()
    hdr = lines[0].split('\t')
    return [dict(zip(hdr, l.split('\t'))) for l in lines[1:]]


def load_gatec():
    recs = json.load(open(H.GATEC / 'data' / 'windows_manifest.json'))['windows']
    totals = json.load(open(H.GATEC / 'data' / 'panel_totals.json'))
    return recs, totals


def load_locus(rec, res_dir):
    d = json.load(open(Path(res_dir) / f"{rec['id']}.json"))
    assert len(d['samples']) == K
    return d


# ------------------------------------------------------------------ 候选
class Locus:
    """一个基因座：候选结构、频率、样本集合（每个样本在该基因座的结构集合）。无真值字段。"""

    def __init__(self, rec, d):
        cands, vit = C1.build_candidates(rec, d)
        structs = [tuple(tuple(e) for e in s) for s in d['structs']]
        self.id, self.strand, self.ws = rec['id'], rec['strand'], rec['ws']
        self.vit = list(vit)
        self.logZ = d['logZ']
        self.vit_score = d['viterbi_score']
        self.samples = []                                   # 每个样本：该基因座上 CDS>=96 的结构集合（frozenset）
        for sl in d['samples']:
            self.samples.append(frozenset(structs[i] for i in set(sl) if C1.GCS.cds_ok(structs[i])))
        self.cands = sorted(cands, key=lambda e: e)         # 确定性顺序
        self.info = {e: dict(freq=cands[e]['freq'], best=(self.vit_score if e in self.vit else cands[e]['best_score'])) for e in self.cands}
        for e in self.vit:                                   # 同时出现在样本里的 Viterbi 结构，best_score 取两者最大
            if cands[e]['freq'] > 0:
                self.info[e]['best'] = max(cands[e]['best_score'], self.vit_score)


# ------------------------------------------------------------------ MBR
@lru_cache(maxsize=None)
def sites(ex):
    """结构的剪接/边界位点集合：内含子 (a_i.end, a_{i+1}.start) 加 CDS 两端 (first start, last end)。"""
    s = {('I', ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)}
    s.add(('L', ex[0][0]))
    s.add(('R', ex[-1][1]))
    return frozenset(s)


def cds_set(ex):
    return ex


def _cds_len(ex):
    return sum(b - a for a, b in ex)


def _cds_overlap(e1, e2):
    return C1.ovl(e1, e2)


def util_chain(c, g):
    """(i) 全链 MAP：精确 CDS 链匹配 = 1，否则 0。"""
    return 1.0 if c == g else 0.0


def util_junction(c, g):
    """(ii) 剪接点 MBR：位点集合（内含子 + CDS 两端）的 F1 = 2|S_c ∩ S_g| / (|S_c| + |S_g|)。"""
    sc, sg = sites(c), sites(g)
    return 2.0 * len(sc & sg) / (len(sc) + len(sg))


def util_gene(c, g):
    """(iii) 基因事件效用：CDS 碱基 F1 = 2|CDS_c ∩ CDS_g| / (|CDS_c| + |CDS_g|)；基因组坐标上的重叠碱基数（不看链外信息）。"""
    return 2.0 * _cds_overlap(c, g) / (_cds_len(c) + _cds_len(g))


UTILS = {'chain_map': util_chain, 'junction': util_junction, 'gene_event': util_gene}


def expected_utility(c, sample_sets, util):
    """E[U(c, G)] = (1/S) sum_s max_{g in G_s} U(c, g)；G_s 为空的样本效用 0。
    sample_sets 是 64 个样本各自的结构集合（保留样本频率：同一结构出现在 m 个样本里权重 m/64；不去重等权）。Viterbi 不是样本。"""
    tot = 0.0
    for gs in sample_sets:
        if gs:
            tot += max(util(c, g) for g in gs)
    return tot / len(sample_sets)


def mbr_scores(loc, util_name):
    u = UTILS[util_name]
    return {e: expected_utility(e, loc.samples, u) for e in loc.cands}


def mbr_pick(loc, util_name):
    """argmax 期望效用；并列：Viterbi 结构优先 -> 样本频率高 -> 最大路径分高 -> 坐标字典序。无候选返回 None。"""
    if not loc.cands:
        return None
    sc = mbr_scores(loc, util_name)
    return min(loc.cands, key=lambda e: (-round(sc[e], 12), 0 if e in loc.vit else 1, -loc.info[e]['freq'], -loc.info[e]['best'], e))


# ------------------------------------------------------------------ 特征（不读真值）
AA = 'ACDEFGHIKLMNPQRSTVWY'
FEATS_P0 = ['logP', 'rel_logP', 'freq', 'freq_rel', 'is_vit', 'log_len', 'n_exons']
FEATS_P1 = FEATS_P0 + [f'aa_{a}' for a in AA] + ['cai', 'gc', 'gc3', 'internal_stop', 'start_atg', 'end_stop', 'frame_ok', 'aa_entropy', 'max_aa_frac', 'max_run', 'lowcomplex']
FEATS_P2 = FEATS_P1 + ['ps_orf', 'ps_arf', 'ps_diff']


def seq_features(dna, codon_logrscu):
    """只依赖候选 CDS 的 DNA（基因方向）与密码子使用表的特征；不接受任何参考 / 真值参数。"""
    dna = dna.upper()
    prot_full = H.translate(dna)
    i = prot_full.find('*')
    prot = prot_full if i < 0 else prot_full[:i + 1]
    body = prot.rstrip('*')
    n = max(len(body), 1)
    cnt = Counter(body)
    f = {f'aa_{a}': cnt.get(a, 0) / n for a in AA}
    L = len(dna)
    cod = [dna[j:j + 3] for j in range(0, L - L % 3, 3)]
    cod_n = [c for c in cod if c in codon_logrscu]
    f['cai'] = float(np.mean([codon_logrscu[c] for c in cod_n])) if cod_n else 0.0
    f['gc'] = (dna.count('G') + dna.count('C')) / max(L, 1)
    g3 = [c[2] for c in cod if len(c) == 3]
    f['gc3'] = sum(1 for b in g3 if b in 'GC') / max(len(g3), 1)
    stop_pos = prot_full.find('*')
    f['internal_stop'] = float(stop_pos >= 0 and stop_pos < len(prot_full) - 1)
    f['start_atg'] = float(dna[:3] == 'ATG')
    f['end_stop'] = float(len(prot_full) > 0 and prot_full[-1] == '*')
    f['frame_ok'] = float(L % 3 == 0)
    p = np.array([v / n for v in cnt.values()]) if cnt else np.array([1.0])
    f['aa_entropy'] = float(-(p * np.log(p)).sum())
    f['max_aa_frac'] = float(p.max())
    run, best = 1, 1
    for a, b in zip(body, body[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    f['max_run'] = best / n
    w = 12
    if len(body) >= w:
        lc = sum(1 for j in range(0, len(body) - w + 1) if len(set(body[j:j + w])) <= 3)
        f['lowcomplex'] = lc / (len(body) - w + 1)
    else:
        f['lowcomplex'] = 0.0
    return f


def locus_features(loc, dna_of, codon_logrscu, ps=None):
    """返回 {结构: 特征 dict}。dna_of: 结构 -> 基因方向 CDS DNA。ps: {dna 键: (orf, arf5 数组)} 或 None。"""
    if not loc.cands:
        return {}
    bests = [loc.info[e]['best'] for e in loc.cands]
    bmax = max(bests)
    fmax = max(loc.info[e]['freq'] for e in loc.cands)
    out = {}
    for e in loc.cands:
        f = {}
        b = loc.info[e]['best']
        f['logP'] = b - loc.logZ
        f['rel_logP'] = b - bmax
        f['freq'] = loc.info[e]['freq'] / K
        f['freq_rel'] = loc.info[e]['freq'] / fmax if fmax > 0 else 0.0
        f['is_vit'] = float(e in loc.vit)
        f['log_len'] = math.log(_cds_len(e))
        f['n_exons'] = math.log1p(len(e))
        dna = dna_of[e]
        f.update(seq_features(dna, codon_logrscu))
        if ps is not None:
            orf, arf = ps[dna_key(dna)]
            lg = lambda x: math.log(min(max(x, 1e-6), 1 - 1e-6) / (1 - min(max(x, 1e-6), 1 - 1e-6)))
            f['ps_orf'] = lg(orf)
            f['ps_arf'] = lg(float(np.mean(arf)))
            f['ps_diff'] = f['ps_orf'] - f['ps_arf']
        out[e] = f
    return out


def dna_key(dna):
    import hashlib
    return hashlib.sha1(dna.upper().replace('N', 'A').encode()).hexdigest()


def codon_table(cds_dna_list):
    """从训练真值 CDS 估计 log RSCU：log(f(codon) / max_{同义} f)。只在 DEV-fit 的真值上估计。"""
    cnt = Counter()
    for dna in cds_dna_list:
        dna = dna.upper()
        for j in range(0, len(dna) - len(dna) % 3 - 3, 3):    # 不含最后一个密码子（终止）
            cnt[dna[j:j + 3]] += 1
    by_aa = defaultdict(list)
    for c, a in H.CODON.items():
        if a != '*':
            by_aa[a].append(c)
    tab = {}
    for a, cs in by_aa.items():
        tot = sum(cnt[c] for c in cs) + len(cs) * 0.5
        mx = max((cnt[c] + 0.5) / tot for c in cs)
        for c in cs:
            tab[c] = math.log(((cnt[c] + 0.5) / tot) / mx)
    return tab


# ------------------------------------------------------------------ 逻辑回归（L2，L-BFGS，不调参：C = 1）
class LogReg:
    def __init__(self, names, C=1.0):
        self.names, self.C = list(names), C

    def fit(self, X, y):
        from scipy.optimize import minimize
        self.mu, self.sd = X.mean(0), X.std(0) + 1e-9
        Z = (X - self.mu) / self.sd
        Z1 = np.hstack([Z, np.ones((len(Z), 1))])
        reg = np.ones(Z1.shape[1]) / self.C
        reg[-1] = 0.0

        def fg(w):
            s = Z1 @ w
            nll = np.logaddexp(0, s) - y * s
            p = 1 / (1 + np.exp(-s))
            return nll.sum() + 0.5 * (reg * w * w).sum(), Z1.T @ (p - y) + reg * w
        r = minimize(fg, np.zeros(Z1.shape[1]), jac=True, method='L-BFGS-B', options=dict(maxiter=2000))
        self.w = r.x
        return self

    def score(self, X):
        Z = (X - self.mu) / self.sd
        return Z @ self.w[:-1] + self.w[-1]


def rank_pick(loc, feats, model):
    """按模型得分取最高；并列：Viterbi 优先 -> 频率 -> 坐标。"""
    if not loc.cands:
        return None
    X = np.array([[feats[e][n] for n in model.names] for e in loc.cands])
    s = model.score(X)
    j = min(range(len(loc.cands)), key=lambda i: (-round(float(s[i]), 12), 0 if loc.cands[i] in loc.vit else 1, -loc.info[loc.cands[i]]['freq'], loc.cands[i]))
    return loc.cands[j]
