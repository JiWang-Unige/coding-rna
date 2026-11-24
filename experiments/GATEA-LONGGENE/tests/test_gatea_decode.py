"""协议 38 §4.2 解码器与掩码的单元测试（Mac venv：numpy numba torch）。运行：~/gatea-venv/bin/python -m pytest -q experiments/GATEA-LONGGENE/tests"""
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
import gatea_decode as D                                  # noqa: E402
import gatea_masks as K                                   # noqa: E402
import m29_skyline_reuse as SK                            # noqa: E402  (冻结解码器，对照)

# ---------- 掩码：位置与链方向 ----------
L, WS = 10000, 5000
CDS = [(5100, 5200), (11000, 11100)]                      # 内含子 [5200, 11000) = 5800 bp > 4 kb；窗口 [5000, 15000)


def test_a2_plus_strand_positions():
    m = K.allow_mask('A2', CDS, WS, WS + L, '+')
    lo, hi = 5200 + 2000 - WS, 11000 - 2000 - WS          # 局部 [2200, 4000)
    forbidden = ~m[:, [r for r in range(15) if r not in (4, 5, 6)]].any(axis=1)
    assert forbidden.sum() == hi - lo and forbidden[lo:hi].all() and not forbidden[:lo].any() and not forbidden[hi:].any()
    assert m[lo:hi, 4:7].all() and not m[lo:hi, 0].any()
    assert m[:lo].all() and m[hi:].all()


def test_a2_minus_strand_is_reverse_complement_coordinates():
    m = K.allow_mask('A2', CDS, WS, WS + L, '-')
    marked = np.flatnonzero(~m[:, 0])
    # 逐点定义：基因组位置 g 在 '-' 链的定向下标是 (L-1) - (g - WS)
    expect = sorted((L - 1) - (g - WS) for g in range(5200 + 2000, 11000 - 2000))
    assert list(marked) == expect
    assert not m[:, 0][L - 4000:L - 2200].any() is False                    # 区间 [6000, 7800) 内全被限制
    assert marked.min() == 6000 and marked.max() == 7799
    assert m[marked, 4:7].all()


def test_a2_threshold_and_multiple_introns():
    assert K.allow_mask('A2', [(0, 10), (4010, 4020)], 0, 4020, '+') is not None
    m = K.allow_mask('A2', [(0, 10), (4010, 4020)], 0, 4020, '+')                 # 内含子正好 4000 bp：不是 >4 kb，不加约束
    assert m.all()
    m = K.allow_mask('A2', [(0, 10), (4011, 4020)], 0, 4020, '+')                 # 4001 bp：恰好 1 个位置
    assert (~m[:, 0]).sum() == 1 and not m[2010, 0]
    m = K.allow_mask('A2', [(0, 10), (5000, 5010), (20000, 20010)], 0, 20010, '+')   # 5 kb + 15 kb：两个区间
    assert (~m[:, 0]).sum() == (5000 - 10 - 4000) + (20000 - 5010 - 4000)


@pytest.mark.parametrize('strand', '+-')
def test_a1_span(strand):
    m = K.allow_mask('A1', CDS, WS, WS + L, strand)
    banned = np.flatnonzero(~m[:, 0])
    gen = np.arange(5100, 11100) - WS
    expect = np.sort(gen if strand == '+' else (L - 1) - gen)
    assert (banned == expect).all()
    assert m[:, 1:].all()


def test_b_is_none():
    assert K.allow_mask('B', CDS, WS, WS + L, '+') is None


# ---------- 解码器 ----------
EX1 = 'ATG' + 'GCT' * 3                                    # 12 bp，3 的倍数
EX2 = 'GCT' * 2 + 'TAA'


def crafted(intron_mid):
    return 'CC' + EX1 + 'GT' + intron_mid + 'AG' + EX2 + 'CC'


def logits_for(n, bias, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(0, 0.05, (n, 15)).astype(np.float32)
    for r, v in bias.items():
        x[:, r] += v
    return torch.from_numpy(x)


def same(a, b):
    return a['chains'] == b['chains'] and a['gain'] == b['gain'] and a['chain_gains'] == b['chain_gains']


def test_b_reproduces_frozen_decoder():
    rng = np.random.default_rng(1)
    found = 0
    for k in range(8):
        n = int(rng.integers(150, 600))
        seq = ''.join(rng.choice(list('ACGT'), n))
        seq = seq[:40] + 'ATG' + 'GCT' * 20 + 'GTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAG' + 'GCT' * 5 + 'TAA' + seq[40:]
        n = len(seq)
        lg = torch.from_numpy(rng.normal(0, 1, (n, 15)).astype(np.float32))
        lg[:, 1:] += 0.8                                  # 让基因出现
        ref = SK.decode_full_grammar_skyline(seq, lg, 128)
        found += len(ref['chains'])
        assert same(ref, D.decode_masked(seq, lg, None, 128))
        assert same(ref, D.decode_masked(seq, lg, np.ones((n, 15), dtype=bool), 128))
        # 检查点边界不影响结果
        assert same(ref, D.decode_masked(seq, lg, None, 128, checkpoint_bp=64))
    assert found > 0                                      # 测试不是空转


def test_a2_forbids_gene_end_inside_masked_interval():
    # 内含子内含一个与外显子 1 同框的终止密码子：B 条件偏好"不剪接、在内含子里终止"的单外显子基因，A2 把该区间强制为内含子
    mid = 'C' + 'CCC' * 8 + 'TAA' + 'CC' * 6                 # 内含子 = GT + mid + AG
    seq = crafted(mid)
    n = len(seq)
    lg = logits_for(n, {1: 1.0, 2: 1.0, 3: 1.0, 7: 1.0, 8: 1.0, 9: 1.0, 10: 1.0, 11: 1.0, 12: 1.0, 13: 3.0, 14: 3.0, 4: -0.5, 5: -0.5, 6: -0.5})
    intron0 = 2 + len(EX1)                                  # 内含子起点（局部）
    intron1 = intron0 + 2 + len(mid) + 2                    # 终点（半开）
    lo, hi = intron0 + 6, intron1 - 6                       # 掩码区间，覆盖 TAA
    taa = intron0 + 2 + len(mid) - 12 - 2                   # TAA 的起点（mid 里 'C'+'CCC'*8 之后）
    assert seq[intron0 + 2 + 1 + 24: intron0 + 2 + 1 + 27] == 'TAA' and lo <= intron0 + 2 + 25 < hi
    allow = np.ones((n, 15), dtype=bool)
    allow[lo:hi, :] = False
    allow[lo:hi, 4:7] = True
    base = D.decode_masked(seq, lg, None, 128, return_path=True)
    cons = D.decode_masked(seq, lg, allow, 128, return_path=True)
    # B：单外显子基因，终止密码子落在掩码区间里
    assert len(base['chains']) == 1 and len(base['chains'][0]) == 1
    end_b = base['chains'][0][-1][1]
    assert lo < end_b <= hi + 3
    assert (base['path'][lo:hi] == 14).any()
    # A2：掩码区间每个位置都是内含子角色；基因在内含子之后才结束，且是两个外显子
    assert np.isin(cons['path'][lo:hi], [4, 5, 6]).all()
    assert len(cons['chains']) == 1 and len(cons['chains'][0]) == 2
    assert cons['chains'][0][-1][1] > hi
    assert cons['gain'] < base['gain']                      # 约束只会降低最优分数


def test_a1_forbids_background_over_span():
    seq = crafted('C' * 30)
    n = len(seq)
    lg = logits_for(n, {r: -1.0 for r in range(1, 15)})     # 偏好背景：B 不出基因
    assert D.decode_masked(seq, lg, None, 128)['chains'] == ()
    allow = np.ones((n, 15), dtype=bool)
    allow[2:n - 2, 0] = False
    res = D.decode_masked(seq, lg, allow, 128, return_path=True)
    assert (res['path'][2:n - 2] != 0).all()
    assert len(res['chains']) == 1 and len(res['chains'][0]) == 2
    assert res['chains'][0][0][0] == 2 and res['chains'][0][-1][1] == n - 2


def test_infeasible_raises():
    seq = crafted('C' * 30)
    n = len(seq)
    lg = logits_for(n, {})
    allow = np.ones((n, 15), dtype=bool)
    allow[0:5, :] = False                                   # 序列开头就要求内含子角色：内含子必须跟在外显子之后，无合法路径
    allow[0:5, 4:7] = True
    with pytest.raises(D.Infeasible):
        D.decode_masked(seq, lg, allow, 128)
    seqN = seq[:6] + 'N' + seq[7:]                       # N 落在外显子里，A1 跨度内无法不经背景穿过
    allow = np.ones((n, 15), dtype=bool)
    allow[2:n - 2, 0] = False
    with pytest.raises(D.Infeasible):
        D.decode_masked(seqN, lg, allow, 128)
