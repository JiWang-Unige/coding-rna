"""打分与外推的单元测试（合成数据）。"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scripts'))
import gatea_score as S                                   # noqa: E402
import gatea_extrapolate as X                             # noqa: E402

REC = dict(id='w1', species='dryas_octopetala', seqid='c1', strand='+', ref_id='r1', cds=[[1000, 1200], [6000, 6300]], span=5300, n_exons=2, longest_intron=4800,
           full_genome_hit=0, other_isoforms=[], neighbors=[dict(id='r2', exons=[[9000, 9500], [12000, 12400]])])


def test_hit_and_counts():
    ok = S.score_window(REC, [dict(exons=[[1000, 1200], [6000, 6300]]), dict(exons=[[9000, 9050]])])      # 第二个链 CDS < 96：不计
    assert ok['hit'] == 1 and ok['n_pred'] == 1 and ok['cat'] == 'hit'


def test_split_and_merge():
    split = S.score_window(REC, [dict(exons=[[1000, 1200]]), dict(exons=[[6000, 6300]])])           # 两个预测各覆盖 >= 60 bp：拆分
    assert split['hit'] == 0 and split['cat'] == 'split' and split['n_pred'] == 2
    merge = S.score_window(REC, [dict(exons=[[1000, 1200], [6000, 6300], [9000, 9500], [12000, 12400]])])   # 与邻居参考重叠 >= 60 bp：融合
    assert merge['cat'] == 'merge'
    absent = S.score_window(REC, [])
    assert absent['cat'] == 'absent_no_call' and absent['n_pred'] == 0


def synth_rows(a2_gain, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for sp in X.CORE10:
        for i in range(50):
            hb = int(rng.random() < 0.2)
            h2 = int(hb or rng.random() < a2_gain)
            rows.append(dict(id=f'{sp}{i}', species=sp, span=20000 if i % 2 == 0 else 5000, full_genome_hit=hb,
                             B=dict(hit=hb, n_pred=2), A2=dict(hit=h2, n_pred=2 - (h2 - hb)), A1=dict(hit=h2, n_pred=2)))
    return rows


TOT = {sp: dict(tp=1000, n_pred=1200, n_ref=1500, N_gt4kb=500, n_span10=600) for sp in X.CORE10}


def test_extrapolation_arithmetic_and_verdict():
    rows = [dict(id=f'{sp}{i}', species=sp, span=20000, full_genome_hit=0, B=dict(hit=0, n_pred=2), A2=dict(hit=int(i < 25), n_pred=1), A1=dict(hit=int(i < 30), n_pred=2))
            for sp in X.CORE10 for i in range(50)]
    p = X.statistics(X.prepare(rows, TOT), TOT)
    # 每物种 Δhit = 0.5，N = 500 -> Δtp = 250；分母 6000：增益 = 100 * 10 * 250 / 6000 = 41.67
    assert abs(p['recall10_gain_A2'] - 100 * 10 * 250 / 6000) < 1e-9
    assert abs(p['recall10_gain_A1'] - 100 * 10 * 300 / 6000) < 1e-9
    f1_0, f1_2 = 200 * 1000 / 2700, 200 * (1000 + 250) / (1200 - 500 + 1500)
    assert abs(p['median_F1_base'] - f1_0) < 1e-9 and abs(p['median_F1_A2'] - f1_2) < 1e-9 and p['n_species_F1_improved_A2'] == 10
    assert X.verdict(p, 10)[0] == 'GO' and X.verdict(p, 3)[0].startswith('INCOMPLETE')


def test_verdict_branches():
    base = dict(recall10_gain_A2=5, median_F1_gain_A2=9, n_species_F1_improved_A2=10, recall10_A1_minus_A2=3)
    assert X.verdict(base, 10) == ('NO-GO', 'A1 gain over A2 >= 3 points: locus-proposal potential worth doing')
    assert X.verdict(dict(base, recall10_gain_A2=30, median_F1_gain_A2=2.0), 10)[0] == 'MIDDLE'
    assert X.verdict(dict(base, recall10_gain_A2=30, median_F1_gain_A2=3.0, n_species_F1_improved_A2=7), 10)[0] == 'MIDDLE'
    assert X.verdict(dict(base, recall10_gain_A2=10, median_F1_gain_A2=3.0), 10)[0] == 'MIDDLE'


def test_bootstrap_and_consistency():
    res = X.run(synth_rows(0.5), TOT, nboot=200)
    lo, hi = res['ci95']['recall10_gain_A2']
    assert lo <= res['point']['recall10_gain_A2'] <= hi
    assert res['n_windows'] == 500 and res['consistency']['diff'] == 0 and not res['consistency']['window_effect_flag']
