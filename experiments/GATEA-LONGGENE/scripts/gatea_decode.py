"""协议 38 §4.2：带角色许可掩码的完整语法 skyline 解码器（冻结解码器 m29_skyline_reuse 的副本，只在 `_step` 里多一个 allow[位置, 角色] 判断）。

为什么要副本：冻结解码器把"背景自环"写死（following[background] = alpha[background]，增益恒为 0，因为每个角色的增益是 row[role]-row[0]），
所以"禁止背景角色"（A1）不能靠把 row[0] 设为 -inf 做到；A2 的"其余角色 -inf"也一样用同一个许可数组实现，两者是精确的 -inf（该位置该角色的转移不存在），
没有有限大数的精度问题。许可全为 True 时与冻结解码器逐位相同（tests/test_gatea.py 对随机输入逐项比较链与分数）。
冻结的部分（状态表、_prune、_skyline_groups、_selected_scores）全部直接导入，不改。
无可行路径（掩码与序列语法冲突，例如 A1 跨度内有 N）抛 Infeasible，由调用者记为 infeasible。
角色编号（15 个；pipeline/m28/src/m28/labels.py:3-6 的内部顺序；解码器语义见 full_grammar_boundary_messages.py:_transitions 与 m29_skyline_reuse.py 末尾的 coding 定义）：
  0 基因间区/背景；1-3 CDS（相位 0/1/2）；4-6 内含子（GT..AG 全长，含供体二核苷酸与受体 AG，labels.py:13 REGION_COLUMNS 的 (4,5,6)）；
  7-9 供体（外显子末碱基）；10-12 受体（外显子首碱基）；13 起始 ATG；14 终止密码子。
"""
import sys
from pathlib import Path

import numpy as np
from numba import njit
import torch

ROOT = Path(__file__).resolve().parents[3]
for p in (ROOT / 'pipeline/m28', ROOT / 'pipeline/m28/scripts', ROOT / 'experiments/M29-CARBON-A-GAP/scripts'):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import m29_skyline_reuse as SK                                # noqa: E402  (冻结，只导入)
from src.m28.full_grammar_boundary_compiled import _state_table      # noqa: E402
from src.m28.full_grammar_viterbi import _selected_scores     # noqa: E402

BACKGROUND_ROLE = 0
INTRON_ROLES = (4, 5, 6)
_prune = SK._prune
_skyline_groups = SK._skyline_groups


class Infeasible(ValueError):
    pass


@njit(cache=False, fastmath=False, parallel=False)
def _step(alpha, active, active_count, base, row, allow, destinations, roles, background,
          following, predecessor, gain, candidates, groups, best, next_active):
    for role in range(15):
        gain[role] = np.float64(row[role]) - np.float64(row[0])
    candidate_count = 0
    if allow[0] and alpha[background] != -np.inf:
        # 背景延续优先（与冻结版相同的平局偏好）；背景当前不可达时不预置，避免把 -inf 候选放进去
        following[background] = alpha[background]
        predecessor[background] = background * 3 + 1
        candidates[0] = background
        candidate_count = 1
    proposals = 0
    for i in range(active_count):
        state = active[i]
        for edge in range(3):
            target = destinations[base, state, edge]
            if target < 0:
                break
            proposals += 1
            role = roles[base, state, edge]
            if not allow[role]:
                continue
            value = alpha[state] + gain[role]
            if value > following[target]:
                if following[target] == -np.inf:
                    candidates[candidate_count] = target
                    candidate_count += 1
                following[target] = value
                predecessor[target] = state * 3 + edge + 1
    kept, discarded = _prune(following, candidates, candidate_count, groups, best, next_active)
    for i in range(active_count):
        alpha[active[i]] = -np.inf
    return kept, proposals, discarded


@njit(cache=False, fastmath=False, parallel=False)
def _forward(codes, logits, allow, positions, destinations, roles, background, groups, group_count):
    size = destinations.shape[1]
    alpha = np.full(size, -np.inf, dtype=np.float64)
    alpha[background] = 0.
    following = np.full(size, -np.inf, dtype=np.float64)
    active = np.empty(size, dtype=np.int32)
    next_active = np.empty(size, dtype=np.int32)
    active[0] = background
    active_count = 1
    candidates = np.empty(size, dtype=np.int32)
    predecessor = np.empty(size, dtype=np.uint32)
    gain = np.empty(15, dtype=np.float64)
    best = np.empty(group_count, dtype=np.float64)
    checkpoints = np.empty((len(positions), size), dtype=np.float64)
    checkpoints[0] = alpha
    cursor = 1
    for i in range(len(codes)):
        kept, edges, removed = _step(alpha, active, active_count, codes[i], logits[i], allow[i],
                                     destinations, roles, background, following, predecessor, gain, candidates, groups, best, next_active)
        alpha, following = following, alpha
        active, next_active = next_active, active
        active_count = kept
        if i + 1 == positions[cursor]:
            checkpoints[cursor] = alpha
            cursor += 1
    return alpha[background], checkpoints


@njit(cache=False, fastmath=False, parallel=False)
def _trace(codes, logits, allow, positions, checkpoints, destinations, roles, background, groups, group_count):
    size = destinations.shape[1]
    path = np.empty(len(codes), dtype=np.uint8)
    tail = background
    longest = 0
    for block in range(len(positions) - 1):
        longest = max(longest, positions[block + 1] - positions[block])
    arena = np.empty((longest, size), dtype=np.uint32)
    gain = np.empty(15, dtype=np.float64)
    candidates = np.empty(size, dtype=np.int32)
    next_active = np.empty(size, dtype=np.int32)
    best = np.empty(group_count, dtype=np.float64)
    for block in range(len(positions) - 2, -1, -1):
        a, b = positions[block], positions[block + 1]
        predecessors = arena[:b - a]
        alpha = checkpoints[block].copy()
        following = np.full(size, -np.inf, dtype=np.float64)
        active = np.empty(size, dtype=np.int32)
        active_count = 0
        for state in range(size):
            if alpha[state] != -np.inf:
                active[active_count] = state
                active_count += 1
        for i in range(a, b):
            kept, edges, removed = _step(alpha, active, active_count, codes[i], logits[i], allow[i],
                                         destinations, roles, background, following, predecessors[i - a], gain,
                                         candidates, groups, best, next_active)
            alpha, following = following, alpha
            active, next_active = next_active, active
            active_count = kept
        if alpha[tail] != checkpoints[block + 1, tail]:
            raise ValueError('Skyline selected boundary score changed under recomputation')
        for i in range(b - 1, a - 1, -1):
            token = predecessors[i - a, tail]
            if token == 0:
                raise ValueError('Missing skyline predecessor on selected path')
            state, edge = (token - 1) // 3, (token - 1) % 3
            if destinations[codes[i], state, edge] != tail:
                raise ValueError('Invalid skyline selected predecessor edge')
            path[i] = roles[codes[i], state, edge]
            tail = state
    if tail != background:
        raise ValueError('Skyline selected path does not begin in background')
    return path


@torch.no_grad()
def decode_masked(sequence, logits, allow, max_exons=128, checkpoint_bp=8192, return_path=False):
    """与 m29_skyline_reuse.decode_full_grammar_skyline 同签名同返回（chains, gain, chain_gains），多一个 allow（bool [n,15]，None = 全许可）。"""
    sequence = sequence.upper()
    n = len(sequence)
    if (not n or set(sequence) - set('ACGTN') or checkpoint_bp < 1
            or logits.device.type != 'cpu' or logits.dtype not in (torch.float32, torch.float64)
            or tuple(logits.shape) != (n, 15) or not bool(torch.isfinite(logits).all())):
        raise ValueError('Normalized DNA, aligned finite CPU roles and positive checkpoint span required')
    if allow is None:
        allow = np.ones((n, 15), dtype=np.bool_)
    allow = np.ascontiguousarray(allow, dtype=np.bool_)
    assert allow.shape == (n, 15)
    states, destinations, roles, background = _state_table(max_exons)
    groups, group_count = _skyline_groups(max_exons)
    lookup = np.full(256, 4, dtype=np.int8)
    for i, base in enumerate('ACGTN'):
        lookup[ord(base)] = i
    codes = lookup[np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)]
    positions = np.array([0] + list(range(checkpoint_bp, n, checkpoint_bp)) + [n], dtype=np.int64)
    values = logits.detach().numpy()
    score, checkpoints = _forward(codes, values, allow, positions, destinations, roles, background, groups, group_count)
    if score == -np.inf:
        raise Infeasible('no grammar-legal path satisfies the role mask')
    path = _trace(codes, values, allow, positions, checkpoints, destinations, roles, background, groups, group_count)
    starts = np.flatnonzero((path == 13) & np.r_[True, path[:-1] != 13])
    ends = np.flatnonzero((path == 14) & np.r_[path[1:] != 14, True]) + 1
    if len(starts) != len(ends) or np.any(starts >= ends):
        raise ValueError('Incomplete skyline selected gene boundary roles')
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
                raise ValueError('Skyline selected exon outside its complete gene')
            chain.append((x, y))
            cursor += 1
        if not 1 <= len(chain) <= max_exons:
            raise ValueError('Skyline selected chain exceeds unchanged exon cap')
        chains.append(tuple(chain))
    if cursor != len(exon_starts):
        raise ValueError('Skyline selected coding rows outside complete genes')
    reconstructed, gains = _selected_scores(values, path, starts, ends)
    if reconstructed != score:
        raise ValueError('Skyline selected per-base score differs from optimum')
    out = dict(chains=tuple(chains), gain=float(score), chain_gains=tuple(float(v) for v in gains))
    if return_path:
        out['path'] = path
    return out
