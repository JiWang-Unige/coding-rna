"""协议 41 §3.3–§3.5：miniprothint 输出 -> 紧凑 hint 表 -> 窗口内定向的 hint 势能 H [L, 15]。
hint 类（全部带链，0 起点半开）：
  C  CDS hint：miniprothint 代表性比对（miniprot_representatives.gtf；协议 41 §3.3 更正）的 CDS 区间；
  I  内含子 hint：hc.gff ∪ miniprothint.gff 的 intron 特征（并集，按 (seqid, 链, 起, 止) 去重）。
势能（定向坐标，只用与解码链同链的 hint）：
  C 区间内每个碱基：编码角色 1-3、7-14 各 +1；I 区间内每个碱基：内含子角色 4-6 +1；
  每个 I 的供体位点（定向坐标里内含子前一个碱基，即上游外显子末碱基）：7-9 +1；受体位点（内含子后一个碱基）：10-12 +1。
  同类重叠只计一次（指示量），不同类相加。解码用 logits + w * H。
角色编号同 gatea_decode：0 背景，1-3 CDS，4-6 内含子，7-9 供体，10-12 受体，13 起始，14 终止。
打乱对照：H 整条沿定向轴循环平移 k，k ~ U{ceil(L/4), ..., floor(3L/4)}。
用法（CAU CPU 作业里）： python gateb_hints.py parse <miniprothint 工作目录> <out.tsv.gz>
"""
import gzip
import math
import sys
from collections import defaultdict

import numpy as np

CODING_ROLES = (1, 2, 3, 7, 8, 9, 10, 11, 12, 13, 14)
INTRON_ROLES = (4, 5, 6)
DONOR_ROLES = (7, 8, 9)
ACCEPTOR_ROLES = (10, 11, 12)


def _gff_rows(path):
    with open(path) as f:
        for line in f:
            if not line.strip() or line[0] == '#':
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) >= 8:
                yield p


def parse_workdir(wd):
    """-> 排好序的去重 hint 列表 [(kind, seqid, strand, start0, end0)]。"""
    out = set()
    for p in _gff_rows(f'{wd}/miniprot_representatives.gtf'):
        if p[2] == 'CDS' and p[6] in '+-':
            out.add(('C', p[0], p[6], int(p[3]) - 1, int(p[4])))
    for fn in ('hc.gff', 'miniprothint.gff'):
        for p in _gff_rows(f'{wd}/{fn}'):
            if p[2] == 'intron' and p[6] in '+-':
                out.add(('I', p[0], p[6], int(p[3]) - 1, int(p[4])))
    return sorted(out, key=lambda h: (h[1], h[2], h[0], h[3], h[4]))


def write_tsv(hints, path):
    with gzip.open(path, 'wt') as f:
        for h in hints:
            f.write('\t'.join(map(str, h)) + '\n')


def read_tsv(path):
    idx = defaultdict(list)
    with gzip.open(path, 'rt') as f:
        for line in f:
            k, s, st, a, b = line.rstrip('\n').split('\t')
            idx[(s, st, k)].append((int(a), int(b)))
    return {key: HintTrack(v) for key, v in idx.items()}


class HintTrack:
    """一个 (seqid, 链, 类) 的区间集合，支持窗口重叠查询。"""

    def __init__(self, ivs):
        a = np.array(sorted(ivs), dtype=np.int64).reshape(-1, 2)
        self.s, self.e = a[:, 0], a[:, 1]
        self.maxlen = int((self.e - self.s).max()) if len(a) else 0

    def query(self, ws, we):
        lo = np.searchsorted(self.s, ws - self.maxlen, side='left')
        hi = np.searchsorted(self.s, we, side='left')
        m = self.e[lo:hi] > ws
        return list(zip(self.s[lo:hi][m].tolist(), self.e[lo:hi][m].tolist()))


def window_hints(tracks, seqid, ws, we, strand):
    """-> dict(C=[(g0, g1)], I=[(g0, g1)])：与窗口重叠的同链 hint（基因组坐标，未裁剪）。"""
    return {k: (tracks[(seqid, strand, k)].query(ws, we) if (seqid, strand, k) in tracks else []) for k in ('C', 'I')}


def to_oriented(g0, g1, ws, L, strand):
    """基因组半开区间 -> 定向半开区间（可越出 [0, L)，由调用者裁剪）。'-' 链定向下标 i 对应局部位置 L-1-p。"""
    a, b = g0 - ws, g1 - ws
    return (a, b) if strand == '+' else (L - b, L - a)


def build_H(hints, ws, we, strand):
    """hints：window_hints 的输出。-> float32 [L, 15]，定向坐标。"""
    L = we - ws
    cds = np.zeros(L, dtype=bool)
    intr = np.zeros(L, dtype=bool)
    don = np.zeros(L, dtype=bool)
    acc = np.zeros(L, dtype=bool)
    for g0, g1 in hints.get('C', ()):
        a, b = to_oriented(g0, g1, ws, L, strand)
        cds[max(a, 0):min(b, L)] = True
    for g0, g1 in hints.get('I', ()):
        a, b = to_oriented(g0, g1, ws, L, strand)
        intr[max(a, 0):min(b, L)] = True
        if 0 <= a - 1 < L:
            don[a - 1] = True
        if 0 <= b < L:
            acc[b] = True
    H = np.zeros((L, 15), dtype=np.float32)
    H[:, list(CODING_ROLES)] += cds[:, None]
    H[:, list(INTRON_ROLES)] += intr[:, None]
    H[:, list(DONOR_ROLES)] += don[:, None]
    H[:, list(ACCEPTOR_ROLES)] += acc[:, None]
    return H


def shuffle_offset(rng, L):
    return int(rng.integers(math.ceil(L / 4), math.floor(3 * L / 4) + 1))


def apply(logits, H, w, shift=0):
    """logits [L,15] float32 numpy -> logits + w * roll(H, shift)；w == 0 时原样返回（逐位相同）。"""
    if w == 0:
        return logits
    Hs = np.roll(H, shift, axis=0) if shift else H
    return (logits + np.float32(w) * Hs).astype(np.float32)


if __name__ == '__main__':
    if sys.argv[1] == 'parse':
        hs = parse_workdir(sys.argv[2])
        write_tsv(hs, sys.argv[3])
        from collections import Counter
        print('hints', dict(Counter(h[0] for h in hs)), flush=True)
    else:
        raise SystemExit(__doc__)
