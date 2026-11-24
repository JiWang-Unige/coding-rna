"""协议 39 §7 单元测试：FFBS 样本服从 CRF 分布；最大积路径 = 冻结 Viterbi；配分函数 = 冻结前向消息。
运行：~/gatea-venv/bin/python -m pytest -q experiments/GATEC-KBEST/tests"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
sys.path.insert(0, str(HERE.parents[1] / 'GATEA-LONGGENE' / 'scripts'))
import gatec_ffbs as F                                    # noqa: E402
import gatea_decode as D                                  # noqa: E402  （冻结解码器的逐位相同副本）
import m29_skyline_reuse as SK                            # noqa: E402  （冻结解码器）
from src.m28.full_grammar_boundary_compiled import _forward_messages, _state_table   # noqa: E402


def enumerate_paths(dest, roles, bg, codes, gain):
    """穷举所有从背景出发、在末端回到背景的合法路径，返回 {角色元组: 对数权重}。"""
    out = {}

    def rec(t, s, acc, rl):
        if t == len(codes):
            if s == bg:
                out[tuple(rl)] = acc
            return
        for e in range(3):
            d = dest[codes[t], s, e]
            if d < 0:
                break
            r = roles[codes[t], s, e]
            rec(t + 1, d, acc + gain[t, r], rl + [r])
    rec(0, bg, 0.0, [])
    return out


def exact_probs(paths):
    keys = list(paths)
    v = np.array([paths[k] for k in keys])
    lz = np.logaddexp.reduce(v)
    return dict(zip(keys, np.exp(v - lz))), lz


def synthetic_table(rng, S=4):
    dest = np.full((5, S, 3), -1, dtype=np.int64)
    roles = np.zeros((5, S, 3), dtype=np.int64)
    for b in range(5):
        for s in range(S):
            k = rng.integers(1, 4)
            tg = rng.choice(S, size=k, replace=False)
            if s == 0:
                tg = np.r_[0, [x for x in tg if x != 0]][:3]   # 背景（0）第 0 条边为自环、角色 0，与真实语法相同
            for e, d in enumerate(tg):
                dest[b, s, e] = d
                roles[b, s, e] = 0 if (s == 0 and e == 0) else rng.integers(1, 15)
    return dest, roles, 0


def check_sampling(T, dest, roles, bg, seq, logits, K, rng_seed=0, tol=0.012):
    codes = F.encode(seq)
    gain = (logits.double() - logits.double()[:, :1]).numpy()
    paths = enumerate_paths(dest, roles, bg, codes, gain)
    probs, lz = exact_probs(paths)
    c, g, off = F.prepare_batch(T, [seq], [logits])
    cps = F.backward_filter(T, c, g, ckpt=3)
    assert abs(float(F.log_partition(cps, T)[0]) - lz) < 1e-9
    gen = torch.Generator().manual_seed(rng_seed)
    P = F.forward_sample(T, c, g, off, cps, K, ckpt=3, generator=gen)[0].numpy()
    cnt = Counter(tuple(int(x) for x in row) for row in P)
    assert set(cnt) <= set(probs)                          # 只抽到合法路径
    maxdiff = max(abs(cnt.get(k, 0) / K - p) for k, p in probs.items())
    assert maxdiff < tol, maxdiff
    # 卡方（自由度 = 路径数 − 1，只合并期望数 ≥ 5 的格）
    exp = np.array([probs[k] * K for k in probs])
    obs = np.array([cnt.get(k, 0) for k in probs])
    big = exp >= 5
    chi = (((obs[big] - exp[big]) ** 2) / exp[big]).sum() + ((obs[~big].sum() - exp[~big].sum()) ** 2) / max(exp[~big].sum(), 1e-9)
    dof = big.sum()
    assert chi < dof + 5 * np.sqrt(2 * dof) + 10, (chi, dof)
    return len(probs)


@pytest.mark.parametrize('seed', [0, 1, 2])
def test_ffbs_synthetic_lattice_matches_enumeration(seed):
    rng = np.random.default_rng(seed)
    dest, roles, bg = synthetic_table(rng)
    T = F.Tables(table=(dest, roles, bg))
    seq = ''.join(rng.choice(list('ACGT'), size=7))
    logits = torch.from_numpy(rng.normal(0, 1, size=(7, 15)))
    n = check_sampling(T, dest, roles, bg, seq, logits, K=60000)
    assert n > 5


def test_ffbs_real_grammar_small_cap_matches_enumeration():
    states, dest, roles, bg = _state_table(2)
    T = F.Tables(max_exons=2)
    seq = 'CATGGTAAGCAGTAGAATGTGAC'                         # 含 ATG、GT..AG、终止密码子：允许单外显子与双外显子基因
    rng = np.random.default_rng(3)
    lg = rng.normal(0, 1.5, size=(len(seq), 15))
    lg[:, 0] += 1.0
    n = check_sampling(T, dest, roles, bg, seq, torch.from_numpy(lg), K=60000)
    assert n >= 3


def test_log_partition_equals_frozen_forward_messages():
    rng = np.random.default_rng(5)
    seq = ''.join(rng.choice(list('ACGT'), size=1500))
    lg = torch.from_numpy(rng.normal(0, 2, size=(1500, 15)))
    T = F.Tables(128)
    c, g, off = F.prepare_batch(T, [seq], [lg])
    cps = F.backward_filter(T, c, g, ckpt=256)
    states, dest, roles, bg = _state_table(128)
    init = np.full(len(states), -np.inf)
    init[bg] = 0.
    gain = (lg.double() - lg.double()[:, :1]).numpy()
    pos = np.array([0, 512, 1024, 1500], dtype=np.int64)
    final, _ = _forward_messages(F.encode(seq).astype(np.int8), gain, np.ones((1500, 15), dtype=np.bool_), init, pos, dest, roles)
    assert abs(float(F.log_partition(cps, T)[0]) - final[bg]) < 1e-6 * max(1., abs(final[bg]))


def planted(rng, n):
    seq = list(rng.choice(list('ACGT'), size=n))
    for p in range(100, n - 400, 350):                      # 种下 ATG…GT…AG…终止 片段，让基因可行
        frag = 'ATG' + 'GCT' * 10 + 'GTAAGT' + 'T' * 60 + 'CAG' + 'GCA' * 8 + 'TAA'
        seq[p:p + len(frag)] = list(frag)
    return ''.join(seq)


@pytest.mark.parametrize('seed', [0, 1])
def test_max_product_equals_frozen_viterbi(seed):
    rng = np.random.default_rng(seed)
    seq = planted(rng, 3000)
    lg = rng.normal(0, 1, size=(3000, 15)).astype(np.float32)
    lg[:, 0] += 0.5
    for p in range(100, 2600, 350):                         # 让种下的基因有正增益
        lg[p:p + 3, 13] += 6; lg[p + 3:p + 33, 1:4] += 2; lg[p + 33:p + 96, 4:7] += 2; lg[p + 96:p + 123, 1:4] += 2; lg[p + 120:p + 123, 14] += 6
    lgt = torch.from_numpy(lg)
    T = F.Tables(128)
    c, g, off = F.prepare_batch(T, [seq], [lgt])
    cps = F.backward_filter(T, c, g, log=False, ckpt=700)
    path = F.forward_sample(T, c, g, off, cps, 1, log=False, ckpt=700)[0, 0].numpy()
    ref = SK.decode_full_grammar_skyline(seq, lgt, 128)
    cop = D.decode_masked(seq, lgt, None, 128)
    assert F.path_to_chains(path) == tuple(ref['chains']) == cop['chains']
    assert len(ref['chains']) >= 1
    assert abs(F.path_score(path, lg) - ref['gain']) < 1e-6
    assert abs(float(cps[0][0, T.bg]) - ref['gain']) < 1e-6


def test_padding_batch_equals_separate():
    rng = np.random.default_rng(7)
    seqs = [planted(rng, 1200), planted(rng, 900)]
    lgs = [torch.from_numpy(rng.normal(0, 1, size=(len(s), 15))) for s in seqs]
    T = F.Tables(128)
    c, g, off = F.prepare_batch(T, seqs, lgs)
    lz = F.log_partition(F.backward_filter(T, c, g, ckpt=256), T)
    for b in range(2):
        c1, g1, _ = F.prepare_batch(T, [seqs[b]], [lgs[b]])
        lz1 = F.log_partition(F.backward_filter(T, c1, g1, ckpt=256), T)
        assert abs(float(lz[b]) - float(lz1[0])) < 1e-8
    # 最大积：补齐批里的路径 = 单独解码的路径
    cps = F.backward_filter(T, c, g, log=False, ckpt=256)
    P = F.forward_sample(T, c, g, off, cps, 1, log=False, ckpt=256).numpy()
    for b in range(2):
        o = int(off[b])
        assert (P[b, 0, :o] == 0).all()
        ref = D.decode_masked(seqs[b], lgs[b].float(), None, 128)
        assert F.path_to_chains(P[b, 0, o:]) == ref['chains']


def test_padded_sampling_distribution_unchanged():
    """补齐批中较短窗口的样本分布 = 单独采样的精确分布（真实语法，小上限）。"""
    states, dest, roles, bg = _state_table(2)
    T = F.Tables(max_exons=2)
    s_short, s_long = 'CATGGTAAGCAGTAGA', 'GGCATGTAACCATGAAATGAC'
    rng = np.random.default_rng(11)
    l_short = torch.from_numpy(rng.normal(0, 1.5, size=(len(s_short), 15)))
    l_long = torch.from_numpy(rng.normal(0, 1.5, size=(len(s_long), 15)))
    gain = (l_short - l_short[:, :1]).numpy()
    probs, lz = exact_probs(enumerate_paths(dest, roles, bg, F.encode(s_short), gain))
    c, g, off = F.prepare_batch(T, [s_long, s_short], [l_long, l_short])
    cps = F.backward_filter(T, c, g, ckpt=4)
    K = 40000
    P = F.forward_sample(T, c, g, off, cps, K, ckpt=4, generator=torch.Generator().manual_seed(1))[1].numpy()
    o = int(off[1])
    cnt = Counter(tuple(int(x) for x in row[o:]) for row in P)
    assert max(abs(cnt.get(k, 0) / K - p) for k, p in probs.items()) < 0.015
