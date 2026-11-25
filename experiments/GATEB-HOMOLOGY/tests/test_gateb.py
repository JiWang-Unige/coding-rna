"""协议 41 §7 的单元测试。运行：~/gatea-venv/bin/python -m pytest -q experiments/GATEB-HOMOLOGY/tests
  1. hint 方向：'+' / '-' 链上 CDS、内含子、供体、受体落到正确的定向位置与角色；'-' 链上的真实基因结构经 hint 转换后与其定向结构逐位对上。
  2. w = 0：势能逐位不变，解码结果与冻结解码器逐位相同。
  3. 打乱偏移范围；块计数、DEV 选权与面板外推在玩具数据上与手算一致。
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
sys.path.insert(0, str(HERE.parents[1] / 'GATEA-LONGGENE' / 'scripts'))
import gateb_hints as GH                                  # noqa: E402
import gateb_score as SC                                  # noqa: E402
import gatea_decode as D                                  # noqa: E402
import m29_skyline_reuse as SK                            # noqa: E402  （冻结解码器，对照）
import manifest as MF                                     # noqa: E402

CODING = list(GH.CODING_ROLES)
INTRON = [4, 5, 6]
DON = [7, 8, 9]
ACC = [10, 11, 12]


def rows_with(H, roles, value=1):
    return np.flatnonzero((H[:, roles] == value).all(axis=1))


# ---------- 1. 方向 ----------
WS, WE = 1000, 1100
L = WE - WS


def test_plus_strand_positions():
    H = GH.build_H(dict(C=[(1010, 1020)], I=[(1020, 1050)]), WS, WE, '+')
    assert list(rows_with(H, INTRON)) == list(range(20, 50))
    assert (H[10:20][:, CODING] >= 1).all() and (H[:10] == 0).all()
    assert H[19, DON].tolist() == [2, 2, 2]                 # 外显子末碱基：CDS + 供体
    assert H[50, ACC].tolist() == [1, 1, 1] and H[50, 1] == 0   # 受体 = 内含子后一个碱基
    assert (H[:, 0] == 0).all()                             # 背景角色从不加分
    assert H[20:50][:, [r for r in range(15) if r not in INTRON]].sum() == 0


def test_minus_strand_is_reverse_complement_coordinates():
    H = GH.build_H(dict(C=[(1010, 1020)], I=[(1020, 1050)]), WS, WE, '-')
    # 逐点：基因组位置 g 在 '-' 链的定向下标 = (L-1) - (g - WS)
    o = lambda g: (L - 1) - (g - WS)                        # noqa: E731
    assert sorted(rows_with(H, INTRON)) == sorted(o(g) for g in range(1020, 1050))
    assert sorted(np.flatnonzero((H[:, 1] > 0))) == sorted(o(g) for g in range(1010, 1020))
    # '-' 链转录方向向左：供体（上游外显子末碱基）是内含子右侧的碱基 g = 1050，受体是左侧 g = 1019
    assert np.flatnonzero(H[:, 7] - H[:, 1] > 0).tolist() == [o(1050)]
    assert np.flatnonzero(H[:, 10] - H[:, 1] > 0).tolist() == [o(1019)]
    assert H[o(1019), ACC].tolist() == [2, 2, 2]            # 受体落在 CDS hint 的外显子首碱基上


def test_overlap_counts_once_and_clipping():
    H = GH.build_H(dict(C=[(990, 1010), (1005, 1015)], I=[(1090, 1200)]), WS, WE, '+')
    assert H[:15, 1].tolist() == [1] * 15 and H[15, 1] == 0
    assert (H[90:, 4] == 1).all() and H[89, 7] == 1          # 受体在窗口外（1200），不写
    assert H.max() <= 2


def test_strand_selection_from_tracks(tmp_path):
    p = tmp_path / 'h.tsv.gz'
    GH.write_tsv([('C', 'chr', '+', 1010, 1020), ('I', 'chr', '-', 1020, 1050), ('I', 'chr', '+', 5000, 9000), ('C', 'chr2', '+', 1000, 1100)], p)
    tr = GH.read_tsv(p)
    hp = GH.window_hints(tr, 'chr', WS, WE, '+')
    hm = GH.window_hints(tr, 'chr', WS, WE, '-')
    assert hp == dict(C=[(1010, 1020)], I=[]) and hm == dict(C=[], I=[(1020, 1050)])
    assert GH.window_hints(tr, 'chr', 4000, 5001, '+')['I'] == [(5000, 9000)]
    assert GH.window_hints(tr, 'chr', 9000, 9100, '+')['I'] == []


EX1 = 'ATG' + 'GCT' * 3
EX2 = 'GCT' * 2 + 'TAA'
INTRON_SEQ = 'GT' + 'C' * 40 + 'AG'


@pytest.mark.parametrize('strand', '+-')
def test_true_gene_hints_line_up_with_decoded_structure(strand):
    """在 strand 链上放一个两外显子基因；用它的基因组结构造 hint；hint 势能应把（偏好背景的）解码拉回这个基因。"""
    gene = 'CC' + EX1 + INTRON_SEQ + EX2 + 'CC'
    n = len(gene)
    genomic = gene if strand == '+' else MF.rc(gene)
    ws = 500
    # 定向坐标里的结构
    e1 = (2, 2 + len(EX1))
    it = (e1[1], e1[1] + len(INTRON_SEQ))
    e2 = (it[1], it[1] + len(EX2))
    tog = (lambda a, b: (a + ws, b + ws)) if strand == '+' else (lambda a, b: (n - b + ws, n - a + ws))
    hints = dict(C=[tog(*e1), tog(*e2)], I=[tog(*it)])
    H = GH.build_H(hints, ws, ws + n, strand)
    assert rows_with(H, INTRON).tolist() == list(range(*it))
    assert np.flatnonzero(H[:, 7] - H[:, 1]).tolist() == [e1[1] - 1] and np.flatnonzero(H[:, 10] - H[:, 1]).tolist() == [e2[0]]
    rng = np.random.default_rng(0)
    lg = rng.normal(0, 0.05, (n, 15)).astype(np.float32)
    lg[:, 1:] -= 1.0                                        # 偏好背景：无 hint 时不出基因
    oriented = genomic if strand == '+' else MF.rc(genomic)
    assert D.decode_masked(oriented, torch.from_numpy(lg), None, 128)['chains'] == ()
    r = D.decode_masked(oriented, torch.from_numpy(GH.apply(lg, H, 3.0)), None, 128)
    assert r['chains'] == ((e1, e2),)
    # 另一条链的 hint 不影响这条链
    Hother = GH.build_H(GH.window_hints({}, 'x', ws, ws + n, strand), ws, ws + n, strand)
    assert (Hother == 0).all()


# ---------- 2. w = 0 ----------
def test_zero_weight_reproduces_frozen_decoder():
    rng = np.random.default_rng(1)
    found = 0
    for k in range(6):
        n = int(rng.integers(150, 600))
        seq = ''.join(rng.choice(list('ACGT'), n))
        seq = seq[:40] + 'ATG' + 'GCT' * 20 + 'GT' + 'A' * 80 + 'AG' + 'GCT' * 5 + 'TAA' + seq[40:]
        n = len(seq)
        lg = rng.normal(0, 1, (n, 15)).astype(np.float32)
        lg[:, 1:] += 0.8
        hints = dict(C=[(int(rng.integers(0, n // 2)), int(rng.integers(n // 2, n)))], I=[(50, 120)])
        for st in '+-':
            H = GH.build_H(hints, 0, n, st)
            assert H.any()
            lg0 = GH.apply(lg, H, 0.0)
            assert lg0 is lg                                # 逐位不变（同一数组）
            lgs = GH.apply(lg, H, 0.0, shift=17)
            assert lgs is lg
            ref = SK.decode_full_grammar_skyline(seq, torch.from_numpy(lg), 128)
            got = D.decode_masked(seq, torch.from_numpy(np.ascontiguousarray(lg0)), None, 128)
            assert ref['chains'] == got['chains'] and ref['gain'] == got['gain'] and ref['chain_gains'] == got['chain_gains']
            found += len(ref['chains'])
            assert D.decode_masked(seq, torch.from_numpy(GH.apply(lg, H, 1.0)), None, 128)['gain'] != ref['gain']   # 非零权重确实改变了势能
    assert found > 0


# ---------- 3. 打乱与打分 ----------
def test_shuffle_offset_range_and_roll():
    rng = np.random.default_rng(0)
    for Lw in (4, 5, 7, 1000, 290001):
        ks = [GH.shuffle_offset(rng, Lw) for _ in range(200)]
        assert min(ks) >= math.ceil(Lw / 4) and max(ks) <= math.floor(3 * Lw / 4)
    H = np.zeros((10, 15), dtype=np.float32)
    H[2, 4] = 1
    out = GH.apply(np.zeros((10, 15), dtype=np.float32), H, 2.0, shift=3)
    assert np.flatnonzero(out[:, 4]).tolist() == [5] and out[5, 4] == 2.0


def _chains(path, rid, cond, strands):
    path.mkdir(exist_ok=True)
    json.dump(dict(strands={st: dict(chains=[dict(exons=e) for e in ch]) for st, ch in strands.items()}), open(path / f'{rid}_{cond}.json', 'w'))


def test_block_counts_core_rule(tmp_path):
    rec = dict(id='b1', core=[100, 200], refs=[['+', [[110, 150], [160, 230]]], ['-', [[120, 300]]]])
    _chains(tmp_path, 'b1', 'X', {'+': [[[110, 150], [160, 230]], [[90, 300]], [[199, 400]]], '-': [[[120, 300]], [[130, 140]]]})
    R, P, TP = SC.block_counts(rec, SC.load(tmp_path, 'b1', 'X'))
    # 预测：(+,110..230) 起点在核心区；(+,90..) 起点在核心区外；(+,199..400) 在；(-,120..300) 在；(-,130..140) CDS 10 bp < 96 不计
    assert (R, P, TP) == (2, 3, 2)


def test_choose_w_and_extrapolation(tmp_path):
    dev = [dict(id='d1', species='a', core=[0, 1000], refs=[['+', [[0, 200]]], ['+', [[300, 500]]]])]
    grid = (0.1, 1.0)
    _chains(tmp_path, 'd1', 'w0', {'+': [[[0, 200]]]})                       # F1 = 200*1/(1+2)
    _chains(tmp_path, 'd1', 'w0.1', {'+': [[[0, 200]], [[300, 500]]]})      # 2/(2+2) -> 100
    _chains(tmp_path, 'd1', 'w1', {'+': [[[0, 200]], [[300, 500]]]})        # 并列 -> 取较小 w
    ch = SC.choose_w(dev, tmp_path, grid)
    assert ch['wstar'] == 0.1 and abs(ch['dev_F1']['w0'] - 200 / 3) < 1e-9 and ch['dev_F1']['w0.1'] == 100
    # 外推：R = 10，ΔT = 2，ΔP = 1；n_ref = 100 -> Δtp = 20，Δpred = 10
    Bd = {'dryas_octopetala': dict(R=np.array([4., 6.]), P_T2=np.array([3., 5.]), TP_T2=np.array([2., 3.]), P_H=np.array([4., 5.]), TP_H=np.array([3., 4.]),
                                   P_S=np.array([3., 5.]), TP_S=np.array([2., 3.]))}
    Ld = {'dryas_octopetala': dict(hit_T2=np.array([0., 0., 1., 0.]), hit_H=np.array([1., 0., 1., 1.]), hit_S=np.array([0., 0., 1., 0.]))}
    totals = {'dryas_octopetala': dict(tp=50, n_pred=90, n_ref=100, n_span10=40)}
    p = SC.statistics(Bd, Ld, totals)
    assert abs(p['median_F1_T2'] - 200 * 50 / 190) < 1e-9
    assert abs(p['median_F1_H'] - 200 * 70 / 200) < 1e-9
    assert abs(p['median_F1_gain_S']) < 1e-12
    assert abs(p['recall10_gain_H'] - 50.0) < 1e-9 and p['recall10_gain_S'] == 0
    assert SC.verdict(dict(median_F1_gain_H=5.0, recall10_gain_H=20.0), 10, 10) == 'GO'
    assert SC.verdict(dict(median_F1_gain_H=6.0, recall10_gain_H=19.9), 10, 10) == 'MIDDLE'
    assert SC.verdict(dict(median_F1_gain_H=1.99, recall10_gain_H=40), 10, 10) == 'NO-GO'
    assert SC.verdict(dict(median_F1_gain_H=2.0, recall10_gain_H=0), 10, 10) == 'MIDDLE'


def test_parse_workdir(tmp_path):
    (tmp_path / 'miniprot_representatives.gtf').write_text('c\tm\tCDS\t11\t20\t5\t+\t0\tx\nc\tm\texon\t11\t20\t5\t+\t.\tx\nc\tm\tCDS\t31\t40\t5\t-\t0\tx\n')
    (tmp_path / 'hc.gff').write_text('c\tminiprothint\tintron\t21\t30\t.\t+\t.\tal_score=0.5;\nc\tminiprothint\tstart_codon\t11\t13\t.\t+\t0\tx\n')
    (tmp_path / 'miniprothint.gff').write_text('c\tminiprothint\tintron\t21\t30\t.\t+\t.\tprots=a,b;\nc\tminiprothint\tintron\t41\t60\t.\t-\t.\tprots=a;\n')
    hs = GH.parse_workdir(tmp_path)
    assert hs == [('C', 'c', '+', 10, 20), ('I', 'c', '+', 20, 30), ('C', 'c', '-', 30, 40), ('I', 'c', '-', 40, 60)]
    GH.write_tsv(hs, tmp_path / 'o.tsv.gz')
    assert gzip.open(tmp_path / 'o.tsv.gz', 'rt').read().count('\n') == 4
