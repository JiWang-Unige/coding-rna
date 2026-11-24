"""协议 39 §4：精确全基因语法 CRF 上的路径采样（FFBS）与最大积解码，torch 批量实现（GPU 用于正式运行，CPU 用于单元测试）。

分布：p(路径 | 窗口) ∝ exp(Σ_i [logit_i(角色_i) − logit_i(背景)])，状态表与转移就是冻结解码器的 `_state_table(max_exons)`
（pipeline/m28/src/m28/full_grammar_boundary_compiled.py，按碱基 0..4 = ACGTN 给每个状态最多 3 条出边 (目标, 角色)；背景自环是背景的第 0 条边、角色 0）。
与关卡 A 的解码器副本（gatea_decode.decode_masked，许可全真）是同一个状态空间、同一个打分；这里不剪枝、不截断。

实现："后向滤波 + 前向采样"，与"前向滤波 + 后向采样"同分布，好处是只用出边表：
  β_n = 1[背景]；β_t(s) = ⊕_e [gain_t(角色_e) + β_{t+1}(目标_e)]（⊕ = logsumexp 或 max）；
  从 t = 0 的背景出发，P(边 e | s, t) ∝ exp(gain_t(角色_e) + β_{t+1}(目标_e))，用 Gumbel-max 精确抽样。
β 每 `ckpt` 个位置存一次检查点，采样时按块重算（内存 ∝ ckpt × 批 × 状态数）。
批内窗口长度不同：在序列前端补齐（碱基 N、增益 0），所有窗口末端对齐；窗口 b 的样本在其起点 off_b 之前强制停在背景（背景第 0 条边）。
因为 β 只依赖右侧，补齐不改变任何真实位置的 β，也不改变样本分布（单元测试）。
"""
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[3]
for p in (ROOT / 'pipeline/m28',):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
from src.m28.full_grammar_boundary_compiled import _state_table      # noqa: E402  （冻结，只导入）

LOOKUP = np.full(256, 4, dtype=np.int64)
for _i, _b in enumerate('ACGTN'):
    LOOKUP[ord(_b)] = _i


def encode(seq):
    return LOOKUP[np.frombuffer(seq.upper().encode('ascii'), dtype=np.uint8)]


class Tables:
    def __init__(self, max_exons=128, device='cpu', table=None):
        if table is None:
            states, dest, roles, bg = _state_table(max_exons)
        else:                                               # 合成格子（测试用）：(dest[5,S,3]，roles[5,S,3]，背景下标)
            dest, roles, bg = table
        dest = np.asarray(dest).astype(np.int64)
        S = dest.shape[1]
        dest = np.where(dest < 0, S, dest)                  # -1 → 汇点 S（β = −inf）
        self.S, self.bg, self.device = S, int(bg), device
        self.D = torch.from_numpy(dest).to(device)          # [5,S,3]
        self.R = torch.from_numpy(np.asarray(roles).astype(np.int64)).to(device)


def _bstep(T, beta_next, code_t, gain_t, out, log):
    """beta_next [B,S+1]（末列 −inf）→ out[:, :S]。code_t [B]，gain_t [B,15]。"""
    d = T.D[code_t]                                         # [B,S,3]
    r = T.R[code_t]
    B, S, _ = d.shape
    v = torch.gather(gain_t, 1, r.view(B, -1)).view(B, S, 3) + torch.gather(beta_next, 1, d.view(B, -1)).view(B, S, 3)
    out[:, :S] = torch.logsumexp(v, -1) if log else v.amax(-1)
    return out


def prepare_batch(T, seqs, logits_list, dtype=torch.float64):
    """seqs：定向序列列表；logits_list：对应 [n,15] 势能（任意设备/精度）。返回前端补齐的 codes [B,Lmax]、gain [B,Lmax,15]、off [B]。"""
    B = len(seqs)
    lens = [len(s) for s in seqs]
    Lmax = max(lens)
    codes = torch.full((B, Lmax), 4, dtype=torch.int64)
    gain = torch.zeros((B, Lmax, 15), dtype=dtype, device=T.device)
    off = torch.tensor([Lmax - n for n in lens], dtype=torch.int64)
    for b, (s, lg) in enumerate(zip(seqs, logits_list)):
        n = lens[b]
        assert tuple(lg.shape) == (n, 15)
        codes[b, Lmax - n:] = torch.from_numpy(encode(s))
        lg = lg.to(T.device, dtype)
        gain[b, Lmax - n:] = lg - lg[:, :1]
    return codes.to(T.device), gain, off.to(T.device)


@torch.no_grad()
def backward_filter(T, codes, gain, log=True, ckpt=512):
    """返回检查点 {t: β_t [B,S+1]}（t ∈ 0, ckpt, 2ckpt, …, Lmax）。"""
    B, L = codes.shape
    dt = gain.dtype
    beta = torch.full((B, T.S + 1), -float('inf'), dtype=dt, device=T.device)
    beta[:, T.bg] = 0.
    other = beta.clone()
    cps = {L: beta.clone()}
    for t in range(L - 1, -1, -1):
        _bstep(T, beta, codes[:, t], gain[:, t], other, log)
        beta, other = other, beta
        if t % ckpt == 0:
            cps[t] = beta.clone()
    return cps


@torch.no_grad()
def forward_sample(T, codes, gain, off, cps, K, log=True, ckpt=512, generator=None):
    """返回角色路径 [B,K,Lmax] uint8（补齐段为 0）。log=False 时为最大积回溯（K 应为 1，平局取较小边号）。"""
    B, L = codes.shape
    dt = gain.dtype
    st = torch.full((B, K), T.bg, dtype=torch.int64, device=T.device)
    path = torch.zeros((B, K, L), dtype=torch.uint8, device=T.device)
    starts = sorted(cps)
    for a, b in zip(starts[:-1], starts[1:]):
        buf = torch.empty((b - a + 1, B, T.S + 1), dtype=dt, device=T.device)    # buf[j] = β_{a+j}，j = 1..b-a
        buf[b - a] = cps[b]
        for t in range(b - 1, a, -1):
            buf[t - a, :, T.S] = -float('inf')
            _bstep(T, buf[t - a + 1], codes[:, t], gain[:, t], buf[t - a], log)
        for t in range(a, b):
            c = codes[:, t][:, None].expand(B, K)
            d = T.D[c, st]                                  # [B,K,3]
            r = T.R[c, st]
            w = torch.gather(gain[:, t], 1, r.view(B, -1)).view(B, K, 3) + torch.gather(buf[t - a + 1], 1, d.view(B, -1)).view(B, K, 3)
            if log:
                u = torch.rand(w.shape, dtype=dt, device=T.device, generator=generator).clamp_(1e-300, 1.)
                w = w - torch.log(-torch.log(u))
            e = w.argmax(-1)
            e = torch.where((t >= off)[:, None], e, torch.zeros_like(e))
            st = torch.gather(d, 2, e[..., None])[..., 0]
            path[:, :, t] = torch.gather(r, 2, e[..., None])[..., 0].to(torch.uint8)
    if not bool((st == T.bg).all()):
        raise ValueError('sampled path does not end in background')
    return path


def log_partition(cps, T):
    return cps[0][:, T.bg]


def path_to_chains(path, max_exons=128):
    """与 gatea_decode.decode_masked / 冻结解码器相同的链提取规则（定向坐标，外显子半开区间）。"""
    path = np.asarray(path)
    starts = np.flatnonzero((path == 13) & np.r_[True, path[:-1] != 13])
    ends = np.flatnonzero((path == 14) & np.r_[path[1:] != 14, True]) + 1
    if len(starts) != len(ends) or np.any(starts >= ends):
        raise ValueError('Incomplete gene boundary roles')
    coding = (path != 0) & ((path < 4) | (path > 6))
    opening = np.r_[True, ~coding[:-1]]
    opening[starts] = True
    closing = np.r_[~coding[1:], True]
    closing[ends - 1] = True
    exon_starts = np.flatnonzero(coding & opening)
    exon_ends = np.flatnonzero(coding & closing) + 1
    chains, cursor = [], 0
    for a, b in zip(starts, ends):
        chain = []
        while cursor < len(exon_starts) and exon_starts[cursor] < b:
            x, y = int(exon_starts[cursor]), int(exon_ends[cursor])
            if not a <= x < y <= b:
                raise ValueError('exon outside its complete gene')
            chain.append((x, y))
            cursor += 1
        if not 1 <= len(chain) <= max_exons:
            raise ValueError('chain exceeds exon cap')
        chains.append(tuple(chain))
    if cursor != len(exon_starts):
        raise ValueError('coding rows outside complete genes')
    return tuple(chains)


def path_score(path, logits):
    lg = np.asarray(logits, dtype=np.float64)
    p = np.asarray(path, dtype=np.int64)
    return float((lg[np.arange(len(p)), p] - lg[:, 0]).sum())
