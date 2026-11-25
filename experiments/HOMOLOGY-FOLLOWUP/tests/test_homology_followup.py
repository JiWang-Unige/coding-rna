"""协议 42 批次 1 单元测试。运行：~/gatea-venv/bin/python -m pytest -q experiments/HOMOLOGY-FOLLOWUP/tests"""
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
import hf_common as H                                     # noqa: E402
import c1_0a as C1                                        # noqa: E402
import c5_0 as C5                                         # noqa: E402


def test_translate_basic_and_stop():
    assert H.translate('ATGGCTAAATAA') == 'MAK*'
    assert H.translate('ATGNNNTGA') == 'MX*'
    assert H.translate('ATGGC') == 'M'                      # 末尾不足 3 碱基丢弃


def test_protein_stops_at_first_stop():
    assert H.protein('ATGTAAGGG', 0, [(0, 9)], '+') == 'M*'


def test_plus_strand_spliced_cds():
    # 窗口序列 ws=10：外显子 [12,18) 与 [24,30)，中间是内含子
    seq = 'CC' + 'CC' + 'ATGGCT' + 'GTAAGT' + 'AAATAA' + 'GG'          # 局部：外显子1 = 局部 [4,10)，内含子 [10,16)，外显子2 = [16,22)
    assert H.protein(seq, 0, [(4, 10), (16, 22)], '+') == 'MAKQ'[:0] + 'MAK*'


def test_minus_strand_is_reverse_complement_and_exon_order():
    plus = 'ATGGCT' + 'AAATAA'
    minus_genomic = H.rc(plus)                           # 基因在 - 链：基因组 + 方向上看到的是反向互补
    seq = 'GG' + minus_genomic + 'CC'
    # 单个连续外显子
    assert H.protein(seq, 0, [(2, 14)], '-') == 'MAK*'
    # 两个外显子，中间 4 碱基内含子：基因方向先出现的外显子在基因组坐标上更靠右
    ex1, intr, ex2 = 'ATGGCT', 'GTAG', 'AAATAA'
    g = H.rc(ex1 + intr + ex2)                           # 基因组上从左到右：rc(ex2) rc(intr) rc(ex1)
    seq2 = 'TT' + g + 'TT'
    a = (2, 2 + 6)                                       # rc(ex2)
    b = (2 + 6 + 4, 2 + 6 + 4 + 6)                       # rc(ex1)
    assert H.protein(seq2, 0, [a, b], '-') == 'MAK*'
    assert H.protein(seq2, 0, [b, a], '-') == 'MAK*'     # 传入顺序无关（内部按基因组升序）


def test_window_offset_ws():
    seq = 'ATGAAATAA'
    assert H.protein(seq, 100, [(100, 109)], '+') == 'MK*'


def test_identical_protein_same_class_and_oracle_class_logic():
    # 三个结构：A、B 蛋白相同（B 是 A 的 DNA 替代剪接位点但同义），C 蛋白不同
    A, B, C = ((0, 10),), ((0, 9), (12, 13)), ((0, 4),)
    prots = {A: 'MKK*', B: 'MKK*', C: 'MQ*'}
    cands = {A: dict(freq=3, best_score=-1.), B: dict(freq=10, best_score=-0.5), C: dict(freq=20, best_score=0.)}
    # A 是 Viterbi；真值 = B（与 Viterbi 同蛋白、不同结构）：类别内 Viterbi 优先 -> 选 A -> oracle 不救回
    assert C1.oracle_hit(B, cands, [A], prots) == 0
    # 敏感性：频率优先 -> 选 B -> 命中
    assert C1.oracle_hit(B, cands, [A], prots, 'freq_first') == 1
    # 真值 = C，类别唯一，Viterbi = A -> 救回
    assert C1.oracle_hit(C, cands, [A], prots) == 1
    assert len({e for e in cands if prots[e] == prots[A]}) == 2    # A、B 完全相同蛋白 -> 同一类


def test_oracle_never_breaks_correct_locus():
    A, B = ((0, 10),), ((0, 9), (12, 13))
    prots = {A: 'MKK*', B: 'MKK*'}
    cands = {A: dict(freq=1, best_score=-5.), B: dict(freq=63, best_score=0.)}
    # Viterbi = A = 真值，B 同蛋白且频率高很多：仍保持正确
    assert C1.oracle_hit(A, cands, [A], prots) == 1
    assert C1.oracle_hit(A, cands, [A], prots, 'freq_first') == 1       # 「Viterbi 已命中则保持」是显式规则，与类别内排序方式无关
    # 真值不在候选里：保持未命中
    T = ((50, 60),)
    assert C1.oracle_hit(T, cands, [A], {**prots, T: 'MQ*'}) == 0


def test_oracle_on_real_data_never_breaks_and_never_exceeds_list64():
    import json
    res = H.HERE.parent / 'results' / 'c1_0a' / 'result.json'
    if not res.exists():
        pytest.skip('c1_0a result.json 尚未生成')
    rows = json.load(open(res))['rows']
    assert all(not (r['o1'] == 1 and r['orc'] == 0) for r in rows)
    assert all(r['orc'] <= r['o64'] for r in rows)
    assert all(r['orc'] >= r['o1'] for r in rows)


def test_diff_types():
    assert C1.diff_type('MAKK*', 'MAKK*') == 'identical'
    assert C1.diff_type('MAKK*', 'MARK*') == 'aa_1_2'
    assert C1.diff_type('MAKQQ*', 'MAK*') == 'aa_1_2'                   # 删 2 aa
    assert C1.diff_type('MKLVHGGTT*', 'GGTT*') == 'n_trunc'
    assert C1.diff_type('MKLVHGGTTAAAA*', 'MKLVHGGTT') == 'c_trunc'
    assert C1.diff_type('MKLVWWWHGGTTPPQ*', 'MKLVHGGTTPPQ*') == 'indel_le10'
    assert C1.diff_type('MKLVHGGTT' + 'W' * 20 + 'PPQRSTAVLL*', 'MKLVHGGTTPPQRSTAVLL*') == 'indel_gt10'
    assert C1.diff_type('MKLVAAAAAAAPPQRSTAVLLGGGG*', 'MKLVWWWWWWWPPQRSTAVLLGGGG*') == 'internal_rewrite'
    assert C1.diff_type('MKLVHGGTTPPQ*', 'MQQWRSDFYNNLL*') == 'divergent'


def test_geometry_tokens_plus_and_minus():
    g = H.Geometry(40000)
    assert g.wins[0] == (0, 8192) and g.wins[1] == (6144, 14336) and g.wins[-1][1] == 40000
    # 位置 100：归属窗口 0；+ 链 token 从窗口左端起算
    assert g.token(100, '+')[:3] == (0, 100 // 6, 100 % 6)
    # - 链从窗口右端起算：碱基 8191 是定向第 0 个碱基
    o = 8191 - 7000
    assert g.token(7000, '-')[:3] == (0, o // 6, o % 6)
    assert g.token(7000 - 6, '-')[1] == o // 6 + 1
    # 归属段按最近中心：窗口 0（中心 4096）与窗口 1（中心 10240）的分界在 7168 附近
    assert g.owner(7000)[0] == 0 and g.owner(7400)[0] == 1
    # 归属段首尾相接、覆盖整条序列
    assert g.segs[0][1] == 0 and g.segs[-1][2] == 40000
    assert all(a[2] == b[1] for a, b in zip(g.segs, g.segs[1:]))


def test_c5_boundary_offsets_signs_and_strand():
    geo = H.Geometry(20000)
    t, p = ((100, 200), (300, 400)), ((100, 203), (300, 400))
    # + 链：左边界（供体）下游 +3
    (s, tb, pb), = C5.diff_boundaries(t, p)
    ev = C5.boundary_event(s, tb, pb, '+', 0, geo)
    assert (ev['role'], ev['offset'], ev['dist']) == ('donor', 3, 3)
    # - 链：同样的基因组位移对应基因方向 -3，且左边界是受体
    ev = C5.boundary_event(s, tb, pb, '-', 0, geo)
    assert (ev['role'], ev['offset']) == ('acceptor', -3)
    # 恰一个剪接点不同；两侧都不同时给出两个边界
    assert len(C5.diff_boundaries(((0, 10), (20, 30)), ((0, 12), (22, 30)))) == 2
    with pytest.raises(AssertionError):
        C5.diff_boundaries(((0, 10), (20, 30), (40, 50)), ((0, 12), (22, 30), (41, 50)))


def test_c5_same_token():
    geo = H.Geometry(20000)
    # + 链、左边界：外显子侧碱基 = e-1。真值 e=1001（碱基 1000，token 166，位置 4）；预测 e=1002（碱基 1001，token 166，位置 5）-> 同 token
    ev = C5.boundary_event('L', 1001, 1002, '+', 0, geo)
    assert ev['same_token'] == 1 and ev['true_pos_in_token'] == 4
    ev = C5.boundary_event('L', 1001, 1003, '+', 0, geo)               # 碱基 1002 -> token 167
    assert ev['same_token'] == 0 and ev['adjacent_token'] == 1
