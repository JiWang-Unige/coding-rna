"""Protocol 47 joiner: segmentation masks, choice rule and replacement (pure-python parts)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import join_score as J      # noqa: E402
import join_prep as P       # noqa: E402


def test_seg_intervals():
    g = [[(0, 10), (20, 30)], [(100, 110)], [(200, 210), (300, 310)]]
    assert P.seg_intervals(g, 0) == []
    assert P.seg_intervals(g, 1) == [(0, 110)]
    assert P.seg_intervals(g, 2) == [(100, 310)]
    assert P.seg_intervals(g, 3) == [(0, 310)]


def run_rec(S, mins, k=2):
    segs = [dict(mask=m, joins=bin(m).count('1'), S=S[m], infeasible=False, chains=[dict(exons=[(0, 50), (900, 1000)], gain=1.0)]) for m in range(2 ** (k - 1))]
    return dict(seq='c', strand='+', k=k, genes=[[(0, 50), (60, 100)], [(900, 1000)]], seams=[dict(gap=800, min_logp=x) for x in mins], res=segs)


def test_choose_delta_and_t():
    r = run_rec({0: 10.0, 1: 7.0}, [-2.5])
    assert J.choose(r, -1.0, 2.0) is None          # 7 + 2 < 10
    assert J.choose(r, -1.0, 4.0)['mask'] == 1     # 7 + 4 > 10
    assert J.choose(r, -3.0, 4.0) is None          # seam not eligible at t = -3
    r = run_rec({0: 10.0, 1: 8.0}, [-2.5])
    assert J.choose(r, -1.0, 2.0) is None          # tie -> fewer joins


def test_apply_replaces():
    r = run_rec({0: 10.0, 1: 9.0}, [-2.5])
    base = {'c': {'+': {((0, 50), (60, 100)): 1, ((900, 1000),): 1, ((5000, 5200),): 1}, '-': {}}}
    new, acc = J.apply(base, [r], -1.0, 2.0)
    assert set(new['c']['+']) == {((0, 50), (900, 1000)), ((5000, 5200),)}
    assert len(acc) == 1 and base['c']['+'].__len__() == 3


def test_runs_for():
    G = [dict(lo=0, hi=100, logp=-0.1), dict(lo=2000, hi=3000, logp=-3), dict(lo=5000, hi=6000, logp=-0.2), dict(lo=60000, hi=61000, logp=-5)]
    assert P.runs_for(G, [], -1.0, 1000, 16000) == [[0, 1, 2]]
    assert P.runs_for(G, [dict(lo=3500, hi=4500)], -1.0, 1000, 16000) == [[0, 1]]
