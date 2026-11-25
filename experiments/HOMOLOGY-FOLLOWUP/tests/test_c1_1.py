"""协议 42 G04 / C1-1 的测试：A* 只用 DEV-select；γ 不读关卡 C；相同蛋白相同分数；平铺选择与暴力选择一致；Holm；bootstrap 与冻结实现一致。"""
import inspect
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import c1_1_fit as F          # noqa: E402
import c1_0a as C1            # noqa: E402

STD = dict(muR=0.0, sdR=1.0, muE=0.0, sdE=1.0, sdL=1.0)


def synth_items(n, seed, informative=True):
    """合成基因座：每个有 2–5 个候选；真值候选的 R/E 略高（informative）或无信息。"""
    rng = np.random.default_rng(seed)
    items = []
    for i in range(n):
        k = int(rng.integers(2, 6))
        q = np.sort(rng.random(k))[::-1] * 0.5
        t = int(rng.integers(0, k))
        sig = 0.8 if informative else 0.0
        R = rng.normal(size=k); E = rng.normal(size=k); L = rng.normal(size=k) * (rng.random(k) < 0.7)
        R[t] += sig; E[t] += sig
        items.append(dict(q=q, R=R, E=E, L=L, truth_idx=t))
    return items


def brute_pick(it, std, gR=0.0, gE=0.0, gL=0.0):
    s = np.round(it['q'] + gR * (it['R'] - std['muR']) / std['sdR'] + gE * (it['E'] - std['muE']) / std['sdE'] + gL * it['L'] / std['sdL'], 12)
    return int(np.flatnonzero(s == s.max())[0])           # 并列取排在前面者（= G03 并列顺序）


def test_flat_matches_brute_force_including_ties():
    items = synth_items(300, 1)
    for it in items[:60]:                                 # 制造完全并列
        it['q'] = np.round(it['q'], 1)
        it['R'] = np.round(it['R'], 0); it['E'] = np.round(it['E'], 0)
    fl = F.Flat(items, STD)
    for g in (dict(), dict(gR=0.3), dict(gE=0.05, gL=0.1), dict(gR=1e6)):
        got = fl.picks_local(**g)
        exp = [brute_pick(it, STD, **g) for it in items]
        assert list(got) == exp
        h = fl.hits(**g)
        assert list(h) == [float(e == it['truth_idx']) for e, it in zip(exp, items)]


def test_gamma_zero_is_bstar_pick():
    items = synth_items(200, 2)
    fl = F.Flat(items, STD)
    exp = [int(np.flatnonzero(np.round(it['q'], 12) == np.round(it['q'], 12).max())[0]) for it in items]
    assert list(fl.picks_local()) == exp


def test_identical_protein_identical_score():
    """相同蛋白（同 protein_id）经 cand_raw_scores 得到相同的 R/E；Flat 中同分候选的 zR/zE 相同。"""
    cm = {('dev', 'w1', '[[1, 2]]'): ('P', 'V', '', '', ''), ('dev', 'w1', '[[3, 4]]'): ('P', 'V', '', '', ''), ('dev', 'w1', '[[5, 6]]'): ('Q', 'V', '3', '5', '4')}
    reel, esm, loc = {'P': 0.9, 'Q': 0.2, 'V': 0.9}, {'P': -1.5, 'Q': -2.5, 'V': -1.5}, {'Q:4': -3.0, 'V:3': -2.0}
    a = F.cand_raw_scores('dev', 'w1', ((1, 2),), cm, reel, esm, loc)
    b = F.cand_raw_scores('dev', 'w1', ((3, 4),), cm, reel, esm, loc)
    assert a == b                                            # 同蛋白：R、E、L(=0)、protein_id 全同
    c = F.cand_raw_scores('dev', 'w1', ((5, 6),), cm, reel, esm, loc)
    assert c[2] == pytest.approx(-1.0)                       # local(候选) − local(Viterbi 蛋白)
    items = [dict(q=np.array([0.3, 0.3]), R=np.array([0.9, 0.9]), E=np.array([-1.5, -1.5]), L=np.zeros(2), truth_idx=0)]
    fl = F.Flat(items, STD)
    assert fl.zR[0] == fl.zR[1] and fl.zE[0] == fl.zE[1]


def test_real_scores_one_value_per_protein():
    reel, esm, loc = F.load_scores()                          # 重复键会在读取时 assert
    cm = F.load_cand_map()
    seen = {}
    for (s, w, st), (p, v, lo, hi, vh) in list(cm.items())[::7]:
        r, e = reel[p], esm[p]
        assert seen.setdefault(p, (r, e)) == (r, e)
        if lo != '':
            assert f'{p}:{(int(lo) + int(hi)) // 2}' in loc and f'{v}:{(int(lo) + int(vh)) // 2}' in loc


def test_astar_selection_uses_only_dev_select():
    """A* 的选择：换掉 DEV-gate 与关卡 C（这里是任意另一批数据）不改变结果；选择函数不接触其他划分。"""
    fit, sel = synth_items(400, 3), synth_items(200, 4)
    std = F.estimate_std(fit)
    ffit, fsel = F.Flat(fit, std), F.Flat(sel, std)
    g = {a: F.fit_gamma(ffit, a)[0] for a in F.ARMS}
    star1, rec1 = F.select_A_star(fsel, g)
    # 换一批 gate 数据并翻转其真值：不影响 A*
    gate = synth_items(200, 5)
    for it in gate:
        it['truth_idx'] = (it['truth_idx'] + 1) % len(it['q'])
    _ = F.Flat(gate, std).hits(**g[star1])
    star2, rec2 = F.select_A_star(fsel, g)
    assert (star1, rec1) == (star2, rec2)
    # 换 DEV-select 的真值则可以改变召回（说明选择确实读 DEV-select）
    sel2 = [dict(it, truth_idx=(it['truth_idx'] + 1) % len(it['q'])) for it in sel]
    assert F.select_A_star(F.Flat(sel2, std), g)[1] != rec1
    # 并列取更简单者：无信息、γ 全为 0 时三条同召回 -> A_R
    z = {a: dict(gR=0.0) if a == 'A_R' else dict(gE=0.0) if a == 'A_E' else dict(gE=0.0, gL=0.0) for a in F.ARMS}
    assert F.select_A_star(fsel, z)[0] == 'A_R'


def test_select_and_fit_do_not_reference_gate_c():
    banned = ('gatec', 'GC_RES', 'load_gatec', 'GATEC', 'gflat', 'gitems')
    for fn in (F.fit_gamma, F.select_A_star, F.estimate_std, F.Flat):
        src = inspect.getsource(fn)
        assert not any(b in src for b in banned), fn.__name__
    # 主流程里：拟合与选 A* 都发生在读取关卡 C 之前
    m = inspect.getsource(F.main)
    i_load = m.index('G.load_gatec()')
    assert m.index('fit_gamma(') < i_load and m.index('select_A_star(') < i_load
    # fit_gamma 只接收 DEV-fit 的平铺结构：形参里没有关卡 C / select 相关名
    assert list(inspect.signature(F.fit_gamma).parameters) == ['fit_flat', 'arm', 'grid']
    assert list(inspect.signature(F.select_A_star).parameters) == ['sel_flat', 'gammas']


def test_gamma_fit_ties_prefer_smaller_gamma_and_nonnegative():
    items = synth_items(300, 6, informative=False)
    for it in items:                                          # 让 R/E/L 完全无作用：每个候选取同一值
        it['R'] = np.zeros(len(it['q'])); it['E'] = np.zeros(len(it['q'])); it['L'] = np.zeros(len(it['q']))
    std = dict(muR=0.0, sdR=1.0, muE=0.0, sdE=1.0, sdL=1.0)
    fl = F.Flat(items, std)
    for a in F.ARMS:
        g, _, _ = F.fit_gamma(fl, a)
        assert all(v == 0.0 for v in g.values())
    assert min(F.GRID) == 0.0


def test_holm():
    out = F.holm({'a': 0.01, 'b': 0.04, 'c': 0.03})
    assert out['a'] == pytest.approx(0.03) and out['c'] == pytest.approx(0.06) and out['b'] == pytest.approx(0.06)
    assert all(v <= 1 for v in F.holm({'x': 0.9, 'y': 0.8}).values())


def test_boot_samples_match_frozen_boot_ci():
    rng = np.random.default_rng(0)
    rows = [dict(species=f's{i % 2}', stratum='M' if i % 3 else 'H') for i in range(60)]
    totals = {s: {'N_M': 500, 'N_H': 100} for s in ('s0', 's1')}
    h = rng.random(60) < 0.5
    w0 = C1.weights(rows, totals)
    fn = {'x': lambda i, ww: C1.wmean(h[i].astype(float), ww)}
    a = C1.boot(rows, totals, fn, nboot=40)['x']
    b = F.ci_of(F.boot_samples(rows, totals, fn, nboot=40)['x'])
    assert np.allclose(a, b)
