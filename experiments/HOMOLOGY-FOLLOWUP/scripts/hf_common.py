"""协议 42 批次 1 的公共函数：标准遗传密码翻译（含负链）、窗口序列读取、8,192 bp 编码窗口几何（复制冻结的 context_segments / manifest.starts，不修改冻结代码）。
坐标约定（与关卡 C 一致）：外显子 = 基因组半开区间 [a, b)，0 基；窗口序列 windows.fa 第 0 个碱基对应基因组坐标 ws；链内外显子按基因组升序。
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
GATEC = ROOT / 'experiments' / 'GATEC-KBEST'

BASES = 'TCAG'
AAS = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: AAS[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
_COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s):
    return s.translate(_COMP)[::-1]


def translate(dna):
    """DNA（基因方向）-> 氨基酸串；终止密码子 = '*'，不在第一个终止处截断（内部终止照留）；含 N 的密码子 = 'X'；末尾不足 3 碱基丢弃。"""
    dna = dna.upper()
    return ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - len(dna) % 3, 3))


def cds_dna(seq, ws, exons, strand):
    """基因组窗口序列 seq（起点 ws）+ 外显子链 -> 基因方向的 CDS DNA。"""
    s = ''.join(seq[a - ws:b - ws] for a, b in sorted(exons))
    return s if strand == '+' else rc(s)


def protein(seq, ws, exons, strand):
    """蛋白串：从第一个 CDS 碱基按 3 碱基翻译；在第一个终止密码子处截止（含该 '*'）。第一个终止之后的序列不属于该基因的蛋白。"""
    p = translate(cds_dna(seq, ws, exons, strand))
    i = p.find('*')
    return p if i < 0 else p[:i + 1]


def read_fasta(path):
    out, cur, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if cur is not None:
                out[cur] = ''.join(buf)
            cur, buf = line[1:].strip().split()[0], []
        else:
            buf.append(line.strip())
    if cur is not None:
        out[cur] = ''.join(buf)
    return out


# ---- 编码窗口几何（M35 pc2_adapter：PC_WIDTH = 8192, PC_STRIDE = 6144；窗口序列本身当作一个 contig，局部坐标从 0 起）----
PC_WIDTH, PC_STRIDE, KMER = 8192, 6144, 6


def starts(length, width=PC_WIDTH, stride=PC_STRIDE):          # pipeline/m28/scripts/manifest.py:18
    if length <= width:
        return [0]
    values = list(range(0, length - width + 1, stride))
    if values[-1] != length - width:
        values.append(length - width)
    return values


def context_segments(length, windows):                         # pipeline/m28/src/m28/contig_emission_lattice.py:13（逐字复制，去掉 torch 依赖）
    windows = [tuple(w) for w in windows]
    cuts = [0]
    for (a, b), (c, d) in zip(windows, windows[1:]):
        cuts.append(min(b, max(c, (a + b + c + d + 2) // 4)))
    cuts.append(length)
    return tuple((i, cuts[i], cuts[i + 1]) for i in range(len(windows)))


class Geometry:
    """一个关卡 C 窗口（长度 L，局部坐标）的编码几何。"""

    def __init__(self, L):
        self.L = L
        self.wins = [(a, min(a + PC_WIDTH, L)) for a in starts(L)]
        self.segs = context_segments(L, self.wins)

    def owner(self, p):
        """局部基因组碱基 p（0 基）-> (窗口号, 窗口 [a,b), 归属段 [s,e))。"""
        for i, s, e in self.segs:
            if s <= p < e:
                return i, self.wins[i], (s, e)
        raise ValueError(p)

    def token(self, p, strand):
        """碱基 p 在其归属编码窗口（定向）里的 (窗口号, 6-bp token 号, token 内位置 0-5, 定向碱基序号)。token 从定向窗口起点起算：+ 链从窗口左端，- 链从窗口右端（反向互补后的起点）。"""
        i, (a, b), _ = self.owner(p)
        o = p - a if strand == '+' else (b - 1) - p
        return i, o // KMER, o % KMER, o

    def edge_dist(self, p):
        """到归属 8,192 窗口两端的最近距离，以及到归属段（拼接缝）两端的最近距离。"""
        i, (a, b), (s, e) = self.owner(p)
        return min(p - a, b - 1 - p), min(p - s, e - 1 - p)
