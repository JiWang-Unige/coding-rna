"""协议 42 G04 + C1-1：在 DEV 上拟合 γ、选出唯一 A*，在关卡 C 局部数据上对 B*（MBR 剪接点）判定。本地 CPU。
用法： ~/gatea-venv/bin/python c1_1_fit.py [--out DIR]

冻结规则（在看到任何 A_* 结果之前写定）：
  * 增强：A_R(y) = q(y) + γ_R·zR(y)；A_E(y) = q(y) + γ_E·zE(y)；A_EL(y) = q(y) + γ_E·zE(y) + γ_L·zL(y)。
    q = B*（MBR 剪接点，g03_common.mbr_scores(loc, 'junction')）给候选的期望效用（位点 F1，0–1）。
    zR = ReelProtein Mean_Score；zE = esm_m5（纯蛋白）。同一蛋白串只有一个分数（按 protein_id 查表）。
    zL = 局部分数的联合特征（DNA–蛋白）：候选与同基因座 Viterbi 的蛋白差异区 ±25 aa 的局部 ESM 伪对数似然（S = 5），
         取 local(候选) − local(Viterbi 蛋白)；候选蛋白与 Viterbi 蛋白相同、或该基因座无 Viterbi 预测时为 0。不套 C1-0a 的上界。
  * 标准化：全局 z，均值与标准差只在 DEV-fit 上估计（候选数 >= 2 的基因座的全部候选；zL 的标准差只用有定义的候选，且不减均值，保持“0 = 与 Viterbi 相同”）。
    每基因座内中心化对 argmax 无影响（每个基因座加同一常数），所以选全局 z，不另做中心化。
  * γ 拟合：γ >= 0（越像天然蛋白越应该被选），在固定网格上最大化 DEV-fit 精确召回（每基因座取 A 分最高的候选，并列与 G03 相同：
    Viterbi 优先 -> 样本频率 -> 最大路径分 -> 坐标）。召回并列取 γ 总和更小者（更保守），再取 γ_E 更小者。γ=0 即 B*。无随机性（seed 0 仅记录）。
  * A* = {A_R, A_E, A_EL} 中 DEV-select 精确召回最高者；并列取更简单者（A_R > A_E > A_EL）。DEV-gate 只报告。
  * C1-1：关卡 C 上 A* 对 B* 的加权召回差 >= +1.0；基因座 bootstrap（G05：2,000 次，物种 × 层内配对，seed 20261125）CI 下界 > 0；
    护栏：比局部 Viterbi >= +2.0、H 层召回对 Viterbi 下降 <= 1.0、>= 7/10 物种相对 B* 不降。orthogroup bootstrap 待 OrthoFinder，此处不做。
"""
import argparse
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g03_common as G                                    # noqa: E402
import g03_psauron as PS                                  # noqa: E402
import g03_run as R                                       # noqa: E402
import hf_common as H                                     # noqa: E402
import c1_0a as C1                                        # noqa: E402

EXP = G.EXP
SCORES = EXP / 'results' / 'c1_1_scores' / 'out'
CAND_MAP = EXP / 'results' / 'c1_1_smoke' / 'enum' / 'cand_map.tsv.gz'
NBOOT, SEED = C1.NBOOT, C1.SEED
GRID = [0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0]
ARMS = ['A_R', 'A_E', 'A_EL']                             # 简单度顺序
MIN_GAIN, VIT_GAIN, H_DROP_MAX, MIN_SPECIES = 1.0, 2.0, 1.0, 7


# ------------------------------------------------------------------ 分数加载
def load_scores():
    """返回 (reel{pid: Mean_Score}, esm{pid: esm_m5}, loc{task: local_pll})。按蛋白 id 查表 -> 同一蛋白同一分数。"""
    def read(p, kcol, vcol):
        out = {}
        with open(p) as f:
            hdr = f.readline().rstrip('\n').split('\t')
            ki, vi = hdr.index(kcol), hdr.index(vcol)
            for line in f:
                a = line.rstrip('\n').split('\t')
                assert a[ki] not in out, ('重复键', a[ki])
                out[a[ki]] = float(a[vi])
        return out
    return (read(SCORES / 'reel' / 'reel.tsv', 'protein_id', 'Mean_Score'),
            read(SCORES / 'esm' / 'esm.tsv', 'protein_id', 'esm_m5'),
            read(SCORES / 'loc' / 'local_s5.tsv', 'task', 'local_pll'))


def load_cand_map():
    """{(set, window_id, 结构 JSON): (protein_id, vit_protein_id, lo, hi, vhi)}。"""
    out = {}
    with gzip.open(CAND_MAP, 'rt') as f:
        f.readline()
        for line in f:
            s, w, st, p, v, lo, hi, vh = line.rstrip('\n').split('\t')
            out[(s, w, st)] = (p, v, lo, hi, vh)
    return out


def cand_raw_scores(setname, rec_id, e, cm, reel, esm, loc):
    """一个候选的 (R, E, L) 原始分；缺失抛 KeyError。L = local(候选) − local(Viterbi 蛋白)，无差异区为 0。"""
    p, v, lo, hi, vh = cm[(setname, rec_id, json.dumps(e))]
    L = 0.0
    if lo != '':
        lo, hi, vh = int(lo), int(hi), int(vh)
        L = loc[f'{p}:{(lo + hi) // 2}'] - loc[f'{v}:{(lo + vh) // 2}']
    return reel[p], esm[p], L, p


# ------------------------------------------------------------------ 平铺结构：每基因座的候选按 G03 并列顺序排好
def tb_order(loc):
    """并列顺序（与 g03_common.mbr_pick / rank_pick 的并列一致）：Viterbi 优先 -> 频率高 -> 最大路径分高 -> 坐标。"""
    return sorted(loc.cands, key=lambda e: (0 if e in loc.vit else 1, -loc.info[e]['freq'], -loc.info[e]['best'], e))


class Flat:
    """items：每项需有 .cands（已按并列顺序）、.q、.R、.E、.L（与 cands 对齐的数组）、.truth_idx（真值在 cands 中的下标，无则 -1；只用于拟合与评价）。
    std：dict(muR, sdR, muE, sdE, sdL)，由 DEV-fit 估计后传入。"""

    def __init__(self, items, std):
        self.n = len(items)
        lens = np.array([len(it['q']) for it in items])
        self.seg_locus = np.flatnonzero(lens > 0)           # 有候选的基因座下标
        L_ = lens[self.seg_locus]
        self.offs = np.concatenate([[0], np.cumsum(L_)[:-1]]).astype(int)
        self.seg = np.repeat(np.arange(len(L_)), L_)
        cat = lambda k: np.concatenate([np.asarray(items[i][k], float) for i in self.seg_locus]) if len(L_) else np.zeros(0)
        self.q = cat('q')
        self.zR = (cat('R') - std['muR']) / std['sdR']
        self.zE = (cat('E') - std['muE']) / std['sdE']
        self.zL = cat('L') / std['sdL']
        tr = np.array([items[i]['truth_idx'] for i in self.seg_locus])
        self.truth_flat = np.where(tr >= 0, self.offs + tr, -1)

    def pick_flat(self, gR=0.0, gE=0.0, gL=0.0):
        """每个有候选的基因座取 A 分最高的候选（先对 12 位小数取整；并列取排在前面者 = G03 并列规则）。返回平铺下标。"""
        s = np.round(self.q + gR * self.zR + gE * self.zE + gL * self.zL, 12)
        mx = np.maximum.reduceat(s, self.offs)
        idx = np.flatnonzero(s == mx[self.seg])
        _, first = np.unique(self.seg[idx], return_index=True)
        return idx[first]

    def hits(self, gR=0.0, gE=0.0, gL=0.0):
        """长度 n 的 0/1 向量（无候选基因座为 0）。"""
        pf = self.pick_flat(gR, gE, gL)
        h = np.zeros(self.n)
        h[self.seg_locus] = (pf == self.truth_flat).astype(float)
        return h

    def picks_local(self, gR=0.0, gE=0.0, gL=0.0):
        """长度 n 的数组：所选候选在该基因座里的下标（无候选 -1）。"""
        pf = self.pick_flat(gR, gE, gL)
        p = np.full(self.n, -1)
        p[self.seg_locus] = pf - self.offs
        return p


def recall(h):
    return float(100 * np.mean(h))


# ------------------------------------------------------------------ 拟合与选择（只接触传入的 items）
def estimate_std(fit_items):
    """DEV-fit 上的标准化参数：候选数 >= 2 的基因座的全部候选；zL 只用有差异区（L != 0）的候选算标准差，不中心化。"""
    sel = [it for it in fit_items if len(it['q']) >= 2]
    R_ = np.concatenate([it['R'] for it in sel])
    E_ = np.concatenate([it['E'] for it in sel])
    L_ = np.concatenate([it['L'] for it in sel])
    Lnz = L_[L_ != 0]
    return dict(muR=float(R_.mean()), sdR=float(R_.std()), muE=float(E_.mean()), sdE=float(E_.std()), sdL=float(Lnz.std()), n_cand=int(len(R_)), n_L_defined=int(len(Lnz)))


def fit_gamma(fit_flat, arm, grid=GRID):
    """在 DEV-fit 上网格搜索 γ：最大化精确召回；并列取 γ 总和更小，再取 γ_E 更小。返回 (γ 字典, DEV-fit 召回, 整张网格表)。"""
    if arm == 'A_R':
        combos = [dict(gR=g) for g in grid]
    elif arm == 'A_E':
        combos = [dict(gE=g) for g in grid]
    else:
        combos = [dict(gE=a, gL=b) for a in grid for b in grid]
    table = [(c, recall(fit_flat.hits(**c))) for c in combos]
    best = min(table, key=lambda t: (-round(t[1], 9), sum(t[0].values()), t[0].get('gE', 0.0), t[0].get('gL', 0.0)))
    return best[0], best[1], table


def select_A_star(sel_flat, gammas):
    """从 {A_R, A_E, A_EL} 里按 DEV-select 精确召回最高选唯一 A*；并列取更简单者。只接触 DEV-select 的平铺结构。"""
    rec = {a: recall(sel_flat.hits(**gammas[a])) for a in ARMS}
    star = max(ARMS, key=lambda a: (round(rec[a], 9), -ARMS.index(a)))
    return star, rec


# ------------------------------------------------------------------ 构造 items
def make_items(built, setname, cm, reel, esm, loc_scores, with_scores=True):
    """built：g03_run.build 的输出。返回 items 列表（候选按并列顺序）。"""
    items = []
    for it in built:
        loc, rec = it['loc'], it['rec']
        order = tb_order(loc)
        q = G.mbr_scores(loc, 'junction')
        d = dict(id=rec['id'], cands=order, q=np.array([q[e] for e in order]), truth_idx=(order.index(it['truth']) if it['truth'] in order else -1),
                 vit_idx=[order.index(e) for e in loc.vit if e in order], prot=[])
        if with_scores:
            Rv, Ev, Lv, P = [], [], [], []
            for e in order:
                r, e_, l_, p = cand_raw_scores(setname, rec['id'], e, cm, reel, esm, loc_scores)
                Rv.append(r); Ev.append(e_); Lv.append(l_); P.append(p)
            d.update(R=np.array(Rv), E=np.array(Ev), L=np.array(Lv), prot=P)
        items.append(d)
    return items


# ------------------------------------------------------------------ bootstrap（与 C1.boot 相同的重抽，另保留分布以便 Holm）
def boot_samples(rows, totals, fns, nboot=NBOOT, seed=SEED):
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r['species'], r['stratum'])].append(i)
    keys = sorted(groups)
    w = C1.weights(rows, totals)
    rng = np.random.default_rng(seed)
    out = {k: np.empty(nboot) for k in fns}
    for b in range(nboot):
        idx = np.concatenate([np.array(groups[g])[rng.integers(0, len(groups[g]), size=len(groups[g]))] for g in keys])
        for k, f in fns.items():
            out[k][b] = f(idx, w[idx])
    return out


def ci_of(x):
    return [float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))]


def boot_p(x, nboot=NBOOT):
    """双侧 bootstrap p：2·min(P(d <= 0), P(d >= 0))，(计数 + 1)/(n + 1) 平滑，上限 1。"""
    lo, hi = (np.sum(x <= 0) + 1) / (nboot + 1), (np.sum(x >= 0) + 1) / (nboot + 1)
    return float(min(1.0, 2 * min(lo, hi)))


def holm(ps):
    """Holm-Bonferroni 校正后的 p。ps: {名: p}。"""
    order = sorted(ps, key=lambda k: ps[k])
    m, out, run = len(ps), {}, 0.0
    for i, k in enumerate(order):
        run = max(run, min(1.0, (m - i) * ps[k]))
        out[k] = run
    return out


# ------------------------------------------------------------------ 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(EXP / 'results' / 'c1_1'))
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    reel, esm, loc_scores = load_scores()
    cm = load_cand_map()
    ps = PS.load_all()
    # ---------------- DEV：构造（与 G03 相同）
    dev_recs = G.load_dev()
    dev_seqs = G.read_fasta_any(EXP / 'data' / 'dev_windows.fa.gz')
    dev = R.build(dev_recs, G.DEV_RES, dev_seqs)
    fit_b = [it for it in dev if it['rec']['split'] == 'fit']
    sel_b = [it for it in dev if it['rec']['split'] == 'select']
    gate_b = [it for it in dev if it['rec']['split'] == 'gate']
    items = {s: make_items(b, 'dev', cm, reel, esm, loc_scores) for s, b in (('fit', fit_b), ('select', sel_b), ('gate', gate_b))}
    print('DEV items built', {k: len(v) for k, v in items.items()}, f'{time.time() - t0:.0f}s', flush=True)
    # 分数覆盖与同蛋白一致性
    n_cand = sum(len(it['q']) for v in items.values() for it in v)
    # ---------------- 标准化与拟合（只用 DEV-fit）
    std = estimate_std(items['fit'])
    flat = {s: Flat(v, std) for s, v in items.items()}
    gammas, fit_rec, tables = {}, {}, {}
    for a in ARMS:
        gammas[a], fit_rec[a], tables[a] = fit_gamma(flat['fit'], a)
    b_rec = {s: recall(flat[s].hits()) for s in flat}
    print('B* (gamma=0) recall', b_rec, 'gammas', gammas, 'fit recall', fit_rec, flush=True)
    # ---------------- 选 A*（只用 DEV-select）
    star, sel_rec = select_A_star(flat['select'], gammas)
    dev_rec = {s: {'B*': b_rec[s], **{a: recall(flat[s].hits(**gammas[a])) for a in ARMS},
                   'viterbi': recall(np.array([float(it['truth_idx'] >= 0 and it['truth_idx'] in it['vit_idx']) for it in items[s]])),
                   'oracle64': recall(np.array([float(it['truth_idx'] >= 0) for it in items[s]])),
                   'pure_R(gamma=inf)': recall(flat[s].hits(gR=1e6)), 'pure_E(gamma=inf)': recall(flat[s].hits(gE=1e6))} for s in flat}
    print('A* =', star, gammas[star], 'DEV-select', sel_rec, flush=True)
    # ---------------- 关卡 C（A* 已冻结后才读取）
    recs, totals = G.load_gatec()
    gseqs = G.read_fasta_any(H.GATEC / 'data' / 'windows.fa')
    gc = R.build(recs, G.GC_RES, gseqs)
    gitems = make_items(gc, 'gatec', cm, reel, esm, loc_scores)
    gflat = Flat(gitems, std)
    rows = [dict(id=it['rec']['id'], species=it['rec']['species'], stratum=it['rec']['stratum']) for it in gc]
    w = C1.weights(rows, totals)
    wm = C1.wmean
    o1 = np.array([float(it['truth'] in it['loc'].vit) for it in gc])
    hasv = np.array([float(len(it['loc'].vit) > 0) for it in gc])
    Hm = np.array([r['stratum'] == 'H' for r in rows]); Mm = ~Hm
    # 与 G03 的 B* 逐基因座一致
    g03 = json.load(open(EXP / 'results' / 'g03' / 'result.json'))
    g03_b = np.array([r['bstar'] for r in g03['gatec_rows']], float)
    assert [r['id'] for r in g03['gatec_rows']] == [r['id'] for r in rows]
    hb = gflat.hits()
    assert (hb == g03_b).all(), 'gamma=0 与 G03 的 B* 不一致'
    # P0/P1/P2（与 G03 相同的拟合，只用 DEV-fit）作为次要比较
    codon = G.codon_table([it['truth_dna'] for it in fit_b])
    R.attach_feats(dev, codon, ps)
    R.attach_feats(gc, codon, ps)
    models = {n: R.train(fit_b, names)[0] for n, names in dict(P0=G.FEATS_P0, P1=G.FEATS_P1, P2=G.FEATS_P2).items()}
    hP = {n: R.hits(gc, [G.rank_pick(it['loc'], it['feats'], m) for it in gc]) for n, m in models.items()}
    # 各臂在关卡 C 的命中
    hA = {a: gflat.hits(**gammas[a]) for a in ARMS}
    hstar = hA[star]
    cand_hits = {'Astar': hstar, **{a: hA[a] for a in ARMS}, **hP}
    # bootstrap 函数
    fns = {'R1': lambda i, ww: wm(o1[i], ww), 'Bstar_R': lambda i, ww: wm(hb[i], ww)}
    for k, h in cand_hits.items():
        fns[f'{k}_R'] = lambda i, ww, h=h: wm(h[i], ww)
        fns[f'{k}_vsB'] = lambda i, ww, h=h: wm(h[i], ww) - wm(hb[i], ww)
    h = hstar
    fns.update({
        'star_vsVit': lambda i, ww: wm(h[i], ww) - wm(o1[i], ww),
        'star_H_vsVit': lambda i, ww: wm(h[i], ww, Hm[i]) - wm(o1[i], ww, Hm[i]),
        'star_H_vsB': lambda i, ww: wm(h[i], ww, Hm[i]) - wm(hb[i], ww, Hm[i]),
        'star_M_vsB': lambda i, ww: wm(h[i], ww, Mm[i]) - wm(hb[i], ww, Mm[i]),
        'star_A_vsB': lambda i, ww: wm((h * hasv)[i], ww) - wm((hb * hasv)[i], ww),
        'star_B_vsB': lambda i, ww: wm(h[i], ww, hasv[i] > 0) - wm(hb[i], ww, hasv[i] > 0),
        'star_A_vsVit': lambda i, ww: wm((h * hasv)[i], ww) - wm(o1[i], ww),
        'star_B_vsVit': lambda i, ww: wm(h[i], ww, hasv[i] > 0) - wm(o1[i], ww, hasv[i] > 0),
        'star_A_H_vsVit': lambda i, ww: wm((h * hasv)[i], ww, Hm[i]) - wm(o1[i], ww, Hm[i]),
        'star_B_H_vsVit': lambda i, ww: wm(h[i], ww, Hm[i] & (hasv[i] > 0)) - wm(o1[i], ww, Hm[i] & (hasv[i] > 0)),
    })
    for k, hh in cand_hits.items():
        fns[f'{k}_A_vsB'] = lambda i, ww, hh=hh: wm((hh * hasv)[i], ww) - wm((hb * hasv)[i], ww)
        fns[f'{k}_B_vsB'] = lambda i, ww, hh=hh: wm(hh[i], ww, hasv[i] > 0) - wm(hb[i], ww, hasv[i] > 0)
    pt = {k: f(np.arange(len(rows)), w) for k, f in fns.items()}
    bs = boot_samples(rows, totals, fns)
    cis = {k: ci_of(v) for k, v in bs.items()}
    chk = C1.boot(rows, totals, {'x': fns['Astar_vsB']}, nboot=50)['x']                      # 与冻结 bootstrap 同一重抽的自检
    assert np.allclose(chk, ci_of(boot_samples(rows, totals, {'x': fns['Astar_vsB']}, nboot=50)['x']))
    # ---------------- 主判定
    gain, gci = pt['Astar_vsB'], cis['Astar_vsB']
    g_vit, g_vit_ci = pt['star_vsVit'], cis['star_vsVit']
    h_drop = pt['star_H_vsVit']
    sp_rows = {}
    for sp in sorted({r['species'] for r in rows}):
        m = np.array([r['species'] == sp for r in rows])
        sp_rows[sp] = dict(n=int(m.sum()), viterbi=wm(o1, w, m), Bstar=wm(hb, w, m), Astar=wm(h, w, m), diff_vs_B=wm(h, w, m) - wm(hb, w, m))
    n_not_lower = int(sum(v['diff_vs_B'] >= -1e-9 for v in sp_rows.values()))
    guards = dict(vs_viterbi_ge_2=bool(g_vit >= VIT_GAIN), H_drop_le_1=bool(h_drop >= -H_DROP_MAX), species_not_lower_ge_7=bool(n_not_lower >= MIN_SPECIES))
    guard_ok = all(guards.values())
    label = R.verdict_gain(gain, gci, MIN_GAIN, guard_ok)
    if label == 'GO':
        decision = '基因座层面通过，待 orthogroup bootstrap 后终判（G09 / 协议 C1-1：只有基因座 bootstrap 显著时终判为 INCONCLUSIVE）'
    elif label == 'NO-GO':
        decision = 'NO-GO'
    else:
        decision = 'INCONCLUSIVE'
    # ---------------- 次要比较（Holm，6 个）
    secondary = ['A_R', 'A_E', 'A_EL', 'P0', 'P1', 'P2']
    ps_raw = {k: boot_p(bs[f'{k}_vsB']) for k in secondary}
    ps_holm = holm(ps_raw)
    sec = {k: dict(gain_vs_Bstar=pt[f'{k}_vsB'], ci=cis[f'{k}_vsB'], p_boot=ps_raw[k], p_holm=ps_holm[k], recall=pt[f'{k}_R'],
                   sens_A=dict(gain=pt[f'{k}_A_vsB'], ci=cis[f'{k}_A_vsB']), sens_B=dict(gain=pt[f'{k}_B_vsB'], ci=cis[f'{k}_B_vsB'])) for k in secondary}
    # ---------------- 分层救回（A* 对 B*）：按 C1-0a 差异类型与 R4 类别
    c10a = {r['id']: r for r in json.load(open(EXP / 'results' / 'c1_0a' / 'result.json'))['rows']}
    gained = (h == 1) & (hb == 0)
    lost = (h == 0) & (hb == 1)
    tot_w = w.sum()
    strat = {}
    for fld in ('diff_type', 'top1_cat'):
        cats = defaultdict(lambda: dict(n=0, gained=0, lost=0, w_gained=0.0, w_lost=0.0))
        for i, r in enumerate(rows):
            c = cats[c10a[r['id']][fld]]
            c['n'] += 1; c['gained'] += int(gained[i]); c['lost'] += int(lost[i])
            c['w_gained'] += 100 * w[i] * gained[i] / tot_w; c['w_lost'] += 100 * w[i] * lost[i] / tot_w
        strat[fld] = {k: dict(v, w_net=v['w_gained'] - v['w_lost']) for k, v in sorted(cats.items())}
    # 救回的来源：真值在候选集里且 B* 没选中的基因座
    o64 = np.array([float(it['truth'] in it['loc'].cands) for it in gc])
    pool_miss = (o64 == 1) & (hb == 0) & (o1 == 0)
    rescue_detail = dict(n_gained=int(gained.sum()), n_lost=int(lost.sum()), n_gained_at_no_viterbi=int((gained & (hasv == 0)).sum()), n_lost_at_no_viterbi=int((lost & (hasv == 0)).sum()),
                         n_candidate_set_rescuable_not_B=int(pool_miss.sum()), n_truth_in_set_B_miss=int(((o64 == 1) & (hb == 0)).sum()))
    # 描述：纯分数的成对区分力（仅描述）
    desc = {s: dict(pure_R_recall=recall(flat[s].hits(gR=1e6)), pure_E_recall=recall(flat[s].hits(gE=1e6))) for s in flat}
    desc['gatec_weighted'] = dict(pure_R=wm(gflat.hits(gR=1e6), w), pure_E=wm(gflat.hits(gE=1e6), w), pure_E_plus_L=wm(gflat.hits(gE=1e6, gL=1e6), w))
    result = dict(
        protocol='docs/review_20261016/42_homology_followup_protocol.md G04 / C1-1', B_star='MBR:junction', seed=0, bootstrap=dict(n=NBOOT, seed=SEED, note='物种 × 层内配对；orthogroup 聚类 bootstrap 待 OrthoFinder'),
        coverage=dict(n_candidates_dev=n_cand, n_candidates_gatec=int(sum(len(it['q']) for it in gitems)), missing_reel=0, missing_esm=0, missing_local=0,
                      note='cand_raw_scores 缺任何一个分数都会 KeyError 中止；本次无缺失'),
        standardization=std, grid=GRID, gammas=gammas, fit_recall=fit_rec,
        fit_grid={a: [dict(gamma=c, recall=r) for c, r in t] for a, t in tables.items()},
        dev_select_recall=sel_rec, A_star=star, A_star_gamma=gammas[star], A_star_is_joint_feature=(star == 'A_EL'),
        dev_recall=dev_rec, descriptive=desc,
        c1_1=dict(R_viterbi=pt['R1'], R_Bstar=pt['Bstar_R'], R_Astar=pt['Astar_R'], gain_vs_Bstar=gain, ci=gci, p_boot=boot_p(bs['Astar_vsB']),
                  vs_viterbi=dict(gain=g_vit, ci=g_vit_ci), H_vs_viterbi=dict(gain=h_drop, ci=cis['star_H_vsVit']),
                  H_vs_Bstar=dict(gain=pt['star_H_vsB'], ci=cis['star_H_vsB']), M_vs_Bstar=dict(gain=pt['star_M_vsB'], ci=cis['star_M_vsB']),
                  species=sp_rows, n_species_not_lower=n_not_lower, guards=guards, point_ge_1=bool(gain >= MIN_GAIN), ci_lower_gt_0=bool(gci[0] > 0),
                  g09_label=label, decision=decision,
                  sens_A_abstain_no_viterbi=dict(vs_Bstar=pt['star_A_vsB'], ci_vs_Bstar=cis['star_A_vsB'], vs_viterbi=pt['star_A_vsVit'], ci_vs_viterbi=cis['star_A_vsVit'],
                                                 H_vs_viterbi=pt['star_A_H_vsVit'], ci_H=cis['star_A_H_vsVit'],
                                                 verdict=R.verdict_gain(pt['star_A_vsB'], cis['star_A_vsB'], MIN_GAIN, pt['star_A_H_vsVit'] >= -H_DROP_MAX)),
                  sens_B_subset_with_viterbi=dict(vs_Bstar=pt['star_B_vsB'], ci_vs_Bstar=cis['star_B_vsB'], vs_viterbi=pt['star_B_vsVit'], ci_vs_viterbi=cis['star_B_vsVit'],
                                                  H_vs_viterbi=pt['star_B_H_vsVit'], ci_H=cis['star_B_H_vsVit'],
                                                  verdict=R.verdict_gain(pt['star_B_vsB'], cis['star_B_vsB'], MIN_GAIN, pt['star_B_H_vsVit'] >= -H_DROP_MAX)),
                  strata=strat, rescue=rescue_detail),
        secondary_holm=sec, seconds=time.time() - t0)
    json.dump(result, open(out / 'result.json', 'w'), indent=1, default=float)
    print(json.dumps({k: result[k] for k in ('gammas', 'dev_select_recall', 'A_star', 'A_star_gamma')}, indent=1, default=float))
    print(json.dumps({k: result['c1_1'][k] for k in ('R_viterbi', 'R_Bstar', 'R_Astar', 'gain_vs_Bstar', 'ci', 'vs_viterbi', 'H_vs_viterbi', 'n_species_not_lower', 'guards', 'g09_label', 'decision')}, indent=1, default=float))
    print(f'done {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
