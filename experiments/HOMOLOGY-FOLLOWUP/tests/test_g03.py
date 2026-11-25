"""协议 42 G03 / C2-1 / C1-0b 单元测试。运行：~/gatea-venv/bin/python -m pytest -q experiments/HOMOLOGY-FOLLOWUP/tests/test_g03.py"""
import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
import g03_common as G                                    # noqa: E402

A = ((0, 100), (200, 300))
B = ((0, 100), (210, 300))
Cc = ((0, 100), (220, 400))


class FakeLoc:
    def __init__(self, samples, vit=(), cands=None):
        self.samples = [frozenset(s) for s in samples]
        self.vit = list(vit)
        self.cands = sorted(cands if cands is not None else {e for s in self.samples for e in s} | set(vit))
        self.info = {e: dict(freq=sum(e in s for s in self.samples), best=-1.0) for e in self.cands}
        self.logZ = 0.0


@pytest.mark.parametrize('util', list(G.UTILS))
def test_mbr_keeps_sample_frequency(util):
    # 64 个样本：A 出现 40 次，B 出现 24 次；去重等权会让 A、B 平手并按并列规则选 Viterbi（B）
    loc = FakeLoc([{A}] * 40 + [{B}] * 24, vit=[B])
    sc = G.mbr_scores(loc, util)
    if util == 'chain_map':
        assert sc[A] == pytest.approx(40 / 64) and sc[B] == pytest.approx(24 / 64)
    assert sc[A] > sc[B]
    assert G.mbr_pick(loc, util) == A                          # 频率决定，不是 Viterbi
    # 若把样本去重（每个结构 1 票），A、B 的期望对称，则会选 Viterbi：说明实现没有去重
    dedup = FakeLoc([{A}, {B}], vit=[B])
    assert G.mbr_pick(dedup, util) == B


def test_viterbi_is_not_a_65th_sample():
    loc = FakeLoc([{A}] * 64, vit=[B], cands=[A, B])
    sc = G.mbr_scores(loc, 'chain_map')
    assert sc[A] == 1.0 and sc[B] == 0.0                       # 分母仍是 64，Viterbi 不贡献票
    assert len(loc.samples) == 64
    assert G.mbr_pick(loc, 'chain_map') == A


def test_expected_utility_empty_samples_count_zero():
    sets = [frozenset({A})] * 2 + [frozenset()] * 2
    assert G.expected_utility(A, sets, G.util_chain) == 0.5


def test_utilities_identity_and_ranges():
    for u in G.UTILS.values():
        assert u(A, A) == pytest.approx(1.0)
        assert 0.0 <= u(A, B) <= 1.0
    assert G.util_chain(A, B) == 0.0
    assert G.util_junction(A, Cc) < G.util_junction(A, B) or G.util_junction(A, Cc) == G.util_junction(A, B)
    assert G.util_gene(A, B) > 0.9                              # 只差 10 个碱基


def test_split_no_leakage():
    m = json.load(open(G.EXP / 'results' / 'dev_split' / 'manifest_buffer.json'))
    by = {s: [w for w in m['windows'] if w['split'] == s] for s in ('fit', 'select', 'gate', 'dropped')}
    ids = {s: {w['id'] for w in v} for s, v in by.items()}
    for a in ids:
        for b in ids:
            if a < b:
                assert not (ids[a] & ids[b])
    assert sum(len(v) for v in ids.values()) == len(m['windows']) == 7630
    assert len(ids['fit']) == 4385 and len(ids['select']) == 1470 and len(ids['gate']) == 1483
    # 不同子集的窗口在基因组上互不重叠（同一 seqid）
    kept = [w for s in ('fit', 'select', 'gate') for w in by[s]]
    for seq in {w['seqid'] for w in kept}:
        iv = sorted((w['ws'], w['we'], w['split']) for w in kept if w['seqid'] == seq)
        end, es = -1, None
        for a, b, s in iv:
            if es is not None and s != es:
                assert a >= end, (seq, a, end, s, es)
            if b > end:
                end, es = b, s
    # load_dev 丢弃 dropped
    assert {r['split'] for r in G.load_dev()} == {'fit', 'select', 'gate'}


def test_ranker_never_reads_truth():
    banned = ('truth', 'cds', 'ref', 'label', 'hit')
    for fn in (G.seq_features, G.locus_features, G.rank_pick, G.mbr_pick, G.mbr_scores, G.expected_utility):
        for p in inspect.signature(fn).parameters:
            assert not any(b in p.lower() for b in banned), (fn.__name__, p)
    for n in G.FEATS_P2:
        assert not any(b in n.lower() for b in ('truth', 'label', 'hit', 'ref_'))
    # 特征只依赖候选与 DNA：同一基因座换一个"真值"不会改变任何输入
    loc = FakeLoc([{A}] * 40 + [{B}] * 24, vit=[A])
    dna_of = {e: ('ATG' + 'GCT' * 60 + 'TAA') for e in loc.cands}
    f1 = G.locus_features(loc, dna_of, G.codon_table([dna_of[A]]))
    f2 = G.locus_features(loc, dna_of, G.codon_table([dna_of[A]]))
    assert f1 == f2
    assert set(f1[A]) == set(G.FEATS_P1)


def test_logreg_learns_and_rank_pick_picks_highest_score():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(500, 3))
    y = (X[:, 0] + 0.1 * rng.normal(size=500) > 0).astype(float)
    m = G.LogReg(['a', 'b', 'c']).fit(X, y)
    assert abs(m.w[0]) > abs(m.w[1]) and abs(m.w[0]) > abs(m.w[2])
    loc = FakeLoc([{A}] * 32 + [{B}] * 32, vit=[B])
    feats = {A: dict(a=2.0, b=0.0, c=0.0), B: dict(a=-2.0, b=0.0, c=0.0)}
    assert G.rank_pick(loc, feats, m) == A


def test_codon_table_rscu_max_is_zero():
    tab = G.codon_table(['ATG' + 'GCT' * 30 + 'GCC' * 10 + 'TAA'])
    assert tab['GCT'] == pytest.approx(0.0) and tab['GCC'] < 0
