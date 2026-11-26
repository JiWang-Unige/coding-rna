import sys, pathlib, re
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
import c4_core as C


def test_stratum_rules():
    assert C.stratum([(0, 299)]) == 'short_single'
    assert C.stratum([(0, 300)]) == 'long_single'          # 边界：>= 300 为长
    assert C.stratum([(0, 100), (200, 399)]) == 'short_multi'    # 总 CDS 299
    assert C.stratum([(0, 150), (200, 350)]) == 'long_multi'     # 总 CDS 300
    assert C.stratum([(0, 1000)]) == 'long_single'


def _synth(n, shift, rng):
    lp = rng.uniform(-6, 0, n)
    p = 1 / (1 + np.exp(-(lp - shift)))
    return lp, (rng.uniform(size=n) < p).astype(float)


def test_fallback_when_few_candidates():
    rng = np.random.default_rng(0)
    lp1, y1 = _synth(500, -2.0, rng)
    lp2, y2 = _synth(99, -2.0, rng)                          # 99 < 100 -> 回退
    lp = np.r_[lp1, lp2]; y = np.r_[y1, y2]
    st = np.array(['long_multi'] * 500 + ['short_single'] * 99)
    r = C.fit_thresholds(lp, y, st, n_ref=700)
    assert r['fallback']['short_single'] and r['thresholds']['short_single'] == C.THR_GLOBAL
    assert not r['fallback']['long_multi']
    assert r['fallback']['short_multi'] and r['fallback']['long_single']   # 0 候选也回退
    lp2b, y2b = _synth(100, -2.0, rng)                       # 恰好 100 不回退
    r2 = C.fit_thresholds(np.r_[lp1, lp2b], np.r_[y1, y2b], np.array(['long_multi'] * 500 + ['short_single'] * 100), n_ref=700)
    assert not r2['fallback']['short_single']


def test_fit_improves_over_global_and_is_optimal_vs_bruteforce():
    rng = np.random.default_rng(1)
    la, ya = _synth(300, -1.0, rng); lb, yb = _synth(300, -3.0, rng)
    lp = np.r_[la, lb]; y = np.r_[ya, yb]
    st = np.array(['long_multi'] * 300 + ['long_single'] * 300)
    r = C.fit_thresholds(lp, y, st, n_ref=int(y.sum()) + 50, min_cand=100)
    assert r['F1_fit'] >= r['F1_global_on_fit'] - 1e-9
    # 网格暴力：两层阈值取候选值
    best = 0
    for ta in np.unique(la)[::5]:
        for tb in np.unique(lb)[::5]:
            tp = ya[la >= ta].sum() + yb[lb >= tb].sum(); pr = (la >= ta).sum() + (lb >= tb).sum()
            best = max(best, C.f1(tp, pr, int(y.sum()) + 50))
    assert r['F1_fit'] >= best - 1e-9


def test_apply_uses_stratum_threshold():
    lp = np.array([-1.0, -1.0, -3.0]); st = np.array(['long_multi', 'short_single', 'long_multi'])
    th = {s: C.THR_GLOBAL for s in C.STRATA}; th['long_multi'] = -2.0; th['short_single'] = -0.5
    assert C.apply(lp, st, th).tolist() == [True, False, False]


def test_fit_reads_no_panel():
    """拟合脚本与核心模块的源码中不得出现面板路径 / 物种名。"""
    for f in ('c4_core.py', 'c4_fit.py'):
        txt = (ROOT / 'scripts' / f).read_text()
        assert not re.search(r'post_T2|PANEL-P6|panel|CORE10|dryas|zizania|themeda', txt, re.I), f
