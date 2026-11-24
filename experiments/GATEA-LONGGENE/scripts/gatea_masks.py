"""协议 38 §4.2 的三个条件的角色许可掩码（B / A2 / A1），坐标全部在"定向"坐标里。

窗口局部坐标 p = g - ws（g 为 contig 上的基因组坐标，半开区间 [a, b)）。
定向序列：'+' 链即窗口序列本身；'-' 链是窗口序列的反向互补，定向下标 i 对应局部位置 L-1-p。
所以基因组半开区间 [g0, g1) 在 '-' 链的定向半开区间是 [L-(g1-ws), L-(g0-ws))。
A2：参考里每个 >4 kb 的内含子 [s, e)，把 [s+2000, e-2000)（距两端剪接位点都 >= 2 kb 的位置）限制为内含子角色（4,5,6），即其余 14 个角色许可 = False。
A1：参考 CDS 跨度 [首个 CDS 起点, 末个 CDS 终点) 内禁止背景角色 0（其余角色不动）。
B：不加约束（返回 None）。
"""
import numpy as np

INTRON_ROLES = (4, 5, 6)
BACKGROUND_ROLE = 0
LONG_INTRON, MARGIN = 4000, 2000


def to_oriented(g0, g1, ws, L, strand):
    a, b = g0 - ws, g1 - ws
    assert 0 <= a <= b <= L, (g0, g1, ws, L)
    return (a, b) if strand == '+' else (L - b, L - a)


def a2_intervals(cds, long_intron=LONG_INTRON, margin=MARGIN):
    """基因组坐标下被限制为内含子的区间列表（cds：按坐标排序的 [(a, b), ...]）。"""
    out = []
    for (a1, b1), (a2, b2) in zip(cds[:-1], cds[1:]):
        if a2 - b1 > long_intron:
            out.append((b1 + margin, a2 - margin))
    return out


def allow_mask(cond, cds, ws, we, strand):
    """-> None（B）或 bool 数组 [L, 15]（定向坐标，True = 该位置该角色许可）。"""
    L = we - ws
    if cond == 'B':
        return None
    allow = np.ones((L, 15), dtype=np.bool_)
    if cond == 'A2':
        for g0, g1 in a2_intervals(cds):
            a, b = to_oriented(g0, g1, ws, L, strand)
            allow[a:b, :] = False
            allow[a:b, INTRON_ROLES[0]:INTRON_ROLES[-1] + 1] = True
    elif cond == 'A1':
        a, b = to_oriented(cds[0][0], cds[-1][1], ws, L, strand)
        allow[a:b, BACKGROUND_ROLE] = False
    else:
        raise ValueError(cond)
    return allow
