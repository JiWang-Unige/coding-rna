"""协议 42 §3.2 C5-1 的公共纯函数（无 torch 依赖，本地与 CAU 共用）：槽位几何、需要抽取的位点清单。

槽位：以切口 c（基因方向，位于 oriented[c-1] 与 oriented[c] 之间）为中心的 8 个碱基 oriented[c-4 .. c+3]。供体：外显子 4 碱基 + 内含子 GT/GC + 2 碱基；
受体：内含子末 4 碱基（含 AG）+ 外显子前 4 碱基。每个槽位取三样东西（全部来自 T2 本身的编码器 + 头，见 c5_1_extract.py）：
  pool = 该碱基所在 6-bp token 的均值池化特征（T2 头在该碱基看到的 token 向量）
  one  = 该碱基未池化的 1-bp 特征（同一编码器、同一窗口、同一朝向）
  conv = T2 头自带的 DNA 卷积（已训练、冻结）在该碱基处的 32 维输出
所有碱基都用它自己的「归属编码窗口」（最近中心规则，复制自冻结的 context_segments）里的特征，与生产推理一致。
"""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hf_common as H                                     # noqa: E402

SLOT_LO, SLOT_HI = -4, 4                                   # 槽位相对切口：c-4 .. c+3
N_SLOTS = SLOT_HI - SLOT_LO
KMER = H.KMER


def load_groups(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as f:
        return [json.loads(l) for l in f if l.strip()]


def gen_pos(i, L, strand):
    """基因方向下标 i -> 窗口内基因组局部下标。"""
    return i if strand == '+' else L - 1 - i


def slot_info(c, L, strand, geo):
    """一个切口的 8 个槽位：[(owner 窗口号, 窗口内 oriented 下标 o, token 号, token 内位置)]；任一槽位越界返回 None。"""
    out = []
    for k in range(SLOT_LO, SLOT_HI):
        i = c + k
        if not 0 <= i < L:
            return None
        p = gen_pos(i, L, strand)
        w, tok, pos, o = geo.token(p, strand)
        out.append((w, o, tok, pos))
    return out


def cut_residue(info):
    """切口的 token 内偏移 r = (c 对应的定向窗口内下标) mod 6，取第 5 个槽位（= c 本身）的 token 内位置；用 6 维 one-hot 表示。"""
    return info[-SLOT_LO][3]


def plan_sites(groups, window_len=None):
    """groups -> {window_id: {cut: dict(strand, L, role_set)}}。同一窗口内同一切口只抽一次（供体/受体共用槽位）。"""
    plan = {}
    for g in groups:
        w = plan.setdefault(g['window'], {})
        for c in [g['true']] + list(g['comps']):
            w.setdefault(c, dict(strand=g['strand'], L=g['L']))
    return plan


def plan_stats(plan):
    """需要的位点数、编码窗口数（每个记录里被槽位用到的归属窗口的并集）。"""
    n_sites, n_enc, n_bad, enc_bp = 0, 0, 0, 0
    for wid, cuts in plan.items():
        geo = None
        used = set()
        for c, m in cuts.items():
            if geo is None:
                geo = H.Geometry(m['L'])
            info = slot_info(c, m['L'], m['strand'], geo)
            if info is None:
                n_bad += 1
                continue
            n_sites += 1
            used.update(w for w, _, _, _ in info)
        n_enc += len(used)
        enc_bp += sum(geo.wins[w][1] - geo.wins[w][0] for w in used) if geo else 0
    return dict(sites=n_sites, bad_sites=n_bad, encoder_windows=n_enc, encoder_bp=enc_bp)
