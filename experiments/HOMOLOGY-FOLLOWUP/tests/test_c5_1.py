"""协议 42 C5-1 测试：竞争位点定义（供体 / 受体、正负链、阅读框、已注释排除）、槽位几何与编码窗口一致、PCA 只用 fit、探针三臂参数量匹配与判定。"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import c5_1_groups as GR      # noqa: E402
import c5_1_common as CC      # noqa: E402
import c5_1_probe as PR       # noqa: E402
import c5_1_reduce as RD      # noqa: E402
import hf_common as H         # noqa: E402
from collections import Counter  # noqa: E402

EX1 = 'ATGGCTGCTGCT'
INTRON = 'GTAGT' + 'A' * 30 + 'AG'
EX2 = 'GCTGCTGCTTAA'


def oriented_seq():
    return 'CCC' + EX1 + INTRON + EX2 + 'CCC'


def make_rec(strand, other=None):
    O = oriented_seq()
    L = len(O)
    e1 = (3, 3 + len(EX1))
    e2 = (3 + len(EX1) + len(INTRON), 3 + len(EX1) + len(INTRON) + len(EX2))
    if strand == '+':
        seq, cds = O, [list(e1), list(e2)]
    else:
        seq = H.rc(O)
        cds = [[L - e2[1], L - e2[0]], [L - e1[1], L - e1[0]]]
    rec = dict(id='t1', species='sp', gene_id='g1', ref_id='r1', split='fit', strand=strand, ws=0, we=L, seqid='chr', cds=cds, other_isoforms=other or [])
    return rec, seq


@pytest.mark.parametrize('strand', ['+', '-'])
def test_competitors_donor_only(strand):
    rec, seq = make_rec(strand)
    g = GR.window_groups(rec, seq, Counter())
    assert len(g) == 1 and g[0]['role'] == 'donor'
    assert sorted(g[0]['deltas']) == [-9, -6, -3, 3]          # GC 在 EX1 的 GCT 重复里，+3 为 GTAGT 的第二个 GT
    assert g[0]['true'] == 3 + len(EX1)                       # 基因方向切口与链无关
    assert all(d % 3 == 0 for d in g[0]['deltas'])


def test_annotated_alternative_excluded():
    c0 = 3 + len(EX1)
    alt = [[[3, c0 + 3], [3 + len(EX1) + len(INTRON), 3 + len(EX1) + len(INTRON) + len(EX2)]]]
    rec, seq = make_rec('+', other=alt)
    g = GR.window_groups(rec, seq, Counter())
    assert 3 not in g[0]['deltas']


def test_non_multiple_of_three_and_stop_rejected():
    rec, seq = make_rec('+')
    # 改成 GT 紧贴 +2（会移 2 nt）：不是 3 的倍数 -> 不应出现
    O = oriented_seq().replace('GTAGT', 'GTGTA', 1)
    rec['we'] = len(O)
    g = GR.window_groups(rec, O, Counter())
    assert all(d % 3 == 0 for x in g for d in x['deltas'])
    # 新生终止密码子：+3 处的三个碱基是 TAA
    O2 = oriented_seq().replace('GTAGT', 'TAAGT', 1)               # 真供体变成 TA -> 非合法 -> 不成组
    assert GR.window_groups(rec, O2, Counter()) == []


def test_bad_orf_reference_skipped():
    rec, seq = make_rec('+')
    st = Counter()
    seq2 = seq.replace('TAA', 'CAA')
    assert GR.window_groups(rec, seq2, st) == [] and st['ref_bad_orf'] == 1


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('L', [900, 20000])
def test_slot_mapping_matches_encoder_window(strand, L):
    rng = np.random.default_rng(1)
    seq = ''.join(rng.choice(list('ACGT'), size=L))
    O = seq if strand == '+' else H.rc(seq)
    geo = H.Geometry(L)
    for c in (10, 500 if L == 900 else 5000, 7000 if L > 8192 else 800, L - 10):
        info = CC.slot_info(c, L, strand, geo)
        assert len(info) == 8
        for k, (w, o, tok, pos) in zip(range(-4, 4), info):
            a, b = geo.wins[w]
            gen = seq[a:b]
            enc_o = gen if strand == '+' else H.rc(gen)                  # 该编码窗口的定向串
            assert enc_o[o] == O[c + k]
            assert tok == o // 6 and pos == o % 6
    assert CC.slot_info(2, L, strand, geo) is None


def test_plan_dedup_and_stats():
    groups = [dict(window='a', true=100, comps=[103, 97], strand='+', L=900), dict(window='a', true=103, comps=[100], strand='+', L=900)]
    plan = CC.plan_sites(groups)
    assert sorted(plan['a']) == [97, 100, 103]
    st = CC.plan_stats(plan)
    assert st['sites'] == 3 and st['encoder_windows'] == 1


def test_pca_uses_fit_only(tmp_path):
    rng = np.random.default_rng(0)
    raw = tmp_path / 'raw'
    raw.mkdir()
    groups = [dict(window='f', split='fit'), dict(window='s', split='select')]
    for name, scale in (('f', 1.0), ('s', 1000.0)):
        n = 40
        np.savez(raw / f's_{name}.npz', win=np.array([name] * n), cut=np.arange(n, dtype=np.int32), r=np.zeros(n, np.int8), edge=np.zeros(n, np.int32),
                 pool=(rng.normal(size=(n, 8, 50)) * scale).astype(np.float16), one=(rng.normal(size=(n, 8, 50)) * scale).astype(np.float16),
                 conv=rng.normal(size=(n, 8, 32)).astype(np.float16))
    paths = RD.shards(raw)
    fit = lambda w: np.array([x == 'f' for x in w])        # noqa: E731
    m1, b1, v1, n1 = RD.fit_pca(paths, 'pool', fit, 5)
    assert n1 == 40 * 8
    # 把 select 的特征换掉，基不变
    z = dict(np.load(raw / 's_s.npz'))
    z['pool'] = (z['pool'].astype(np.float32) * 0 + 7).astype(np.float16)
    np.savez(raw / 's_s.npz', **z)
    m2, b2, v2, _ = RD.fit_pca(RD.shards(raw), 'pool', fit, 5)
    assert np.allclose(m1, m2) and np.allclose(b1, b2)


def synth(signal_stream, n_per_split=(300, 150, 300), seed=0):
    """合成基因座组与特征：signal_stream in (None, 'one', 'pool')：真位点在该流第 0 个主成分的第 3 个槽位上略高。"""
    rng = np.random.default_rng(seed)
    groups, rows, win, cut = [], [], [], []
    N = 0
    feats = dict(conv=[], pool=[], one=[], r=[])

    def add(sig):
        x = {k: rng.normal(size=(8, 32)).astype(np.float32) for k in ('conv', 'pool', 'one')}
        if signal_stream:
            x[signal_stream][3, 0] += 2.5 * sig
        for k in x:
            feats[k].append(x[k])
        feats['r'].append(int(rng.integers(0, 6)))
    gid = 0
    for sp, n in zip(('fit', 'select', 'gate'), n_per_split):
        for role in ('donor', 'acceptor'):
            for _ in range(n):
                gene = f'g{gid // 2}'
                w = f'w{gid}'
                k = int(rng.integers(1, 4))
                comps = list(range(1000, 1000 + 3 * k, 3))
                groups.append(dict(window=w, gene=gene, split=sp, role=role, true=500, comps=comps, deltas=[c - 500 for c in comps]))
                for c in [500] + comps:
                    add(1.0 if c == 500 else 0.0)
                    win.append(w); cut.append(c)
                gid += 1
    F = dict(win=np.array(win), cut=np.array(cut), r=np.array(feats['r'], np.int8), conv=np.array(feats['conv'], np.float16),
             pool=np.array(feats['pool'], np.float16), one=np.array(feats['one'], np.float16))
    return groups, F, {(w, int(c)): i for i, (w, c) in enumerate(zip(F['win'], F['cut']))}


def test_arm_dimensions_param_matched():
    groups, F, sr = synth(None, (20, 10, 10))
    rows = list(range(5))
    d = {a: PR.arm_matrix(F, rows, a).shape[1] for a in PR.ARMS}
    assert d['B0'] == 8 * 32 + 8 * 16 + 6 and d['B1'] == d['B2'] == d['B0'] + 128


def test_probe_detects_unpooled_signal_only_in_B2():
    groups, F, sr = synth('one')
    res = PR.run(groups, F, sr, n_boot=200)
    assert res['dims']['B1'] == res['dims']['B2']
    assert res['primary']['point'] > 20 and res['primary']['lo'] > 0 and res['verdict'] == 'GO'
    assert abs(res['gate']['B0']['pairwise_acc'] - 50) < 10 and abs(res['gate']['B1']['pairwise_acc'] - 50) < 10


def test_probe_pooled_signal_is_visible_to_all_arms():
    groups, F, sr = synth('pool')
    res = PR.run(groups, F, sr, n_boot=200)
    assert res['gate']['B0']['pairwise_acc'] > 70 and abs(res['primary']['point']) < 5 and res['verdict'] != 'GO'


def test_probe_no_signal_is_not_go():
    groups, F, sr = synth(None)
    res = PR.run(groups, F, sr, n_boot=200)
    assert abs(res['primary']['point']) < 6 and res['verdict'] != 'GO'
    for a in PR.ARMS:
        assert abs(res['gate'][a]['pairwise_acc'] - 50) < 6


def test_verdict_rules():
    assert PR.verdict(6.0, 1.0, 9.0, 500, 500) == 'GO'
    assert PR.verdict(6.0, -1.0, 9.0, 500, 500) == 'INCONCLUSIVE'
    assert PR.verdict(1.0, -1.0, 3.0, 500, 500) == 'NO-GO'
    assert PR.verdict(9.0, 5.0, 9.0, 150, 500).startswith('INCONCLUSIVE')
    assert PR.verdict(9.0, 5.0, 9.0, 500, 150).startswith('INCONCLUSIVE')


def test_bootstrap_reproducible_and_clustered():
    rng = np.random.default_rng(0)
    a, b = rng.random(300), rng.random(300)
    genes = np.repeat(np.arange(100), 3)
    r1 = PR.bootstrap_diff(a, b, genes)
    r2 = PR.bootstrap_diff(a, b, genes)
    assert r1[:3] == r2[:3] and r1[1] < r1[0] < r1[2]


def test_pairwise_accuracy_ties():
    assert PR.pair_win(np.array([1., 1., 0.]), np.array([0., 1., 1.])).tolist() == [1.0, 0.5, 0.0]


RAW = Path(__file__).resolve().parents[1] / 'results' / 'c5_1_smoke' / 'out' / 's1' / 'raw'


@pytest.mark.skipif(not RAW.exists(), reason='smoke raw shards not present')
def test_smoke_raw_token_alignment():
    """CAU 冒烟的原始分片：相邻槽位同一 token 当且仅当 (r + 相对位置 + 1) % 6 != 0；完整 token 内 1-bp 特征均值 = 池化特征。"""
    bad, full = 0, 0
    for p in sorted(RAW.glob('s*.npz')):
        z = np.load(p)
        pool, one, r = z['pool'].astype(np.float32), z['one'].astype(np.float32), z['r']
        for i in range(len(r)):
            for k in range(7):
                same = ((int(r[i]) - 4 + k + 1) % 6) != 0
                bad += int(same != np.array_equal(pool[i, k], pool[i, k + 1]))
            for k0 in range(-4, -1):
                if (int(r[i]) + k0) % 6 == 0:
                    s = k0 + 4
                    full += 1
                    err = np.abs(one[i, s:s + 6].mean(0) - pool[i, s]).max() / (np.abs(pool[i, s]).max() + 1e-9)
                    assert err < 2e-2
    assert bad == 0 and full > 0
