"""C4 面板判定（协议 42 §3.2 C4 行 + G06 + G09）。读冻结的 thresholds.json，不调任何参数。
usage: c4_eval.py <c3_data_root> <thresholds.json> <out_dir>
  c3_data_root/M34-NTV2-SCALEUP/panel/post_T2/<物种>/tau1/<contig>_<strand>.json ； c3_data_root/PANEL-P6/_refcache/ref_<contig>.pkl
判定：逐物种配对 dF1 = F1(C4) - F1(全局冻结阈值) 的中位 >= +0.75；G06：1 Mb 块配对 bootstrap 2,000 次（seed 20261125，逐物种在块上重抽，
统计量 = 逐物种配对差的中位数）CI 下界 > 0；护栏：合并召回(C4) - 合并召回(全局) >= -0.5。
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c4_core as C
import c4_io as IO

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
BLK, DRAWS, SEED = 1_000_000, 2000, 20261125
MIN_EFFECT, RECALL_GUARD = 0.75, -0.5


def blk(seq, k_exons):
    return (seq, k_exons[0][0] // BLK)


def main():
    root, thp, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    T = json.load(open(thp))
    th = T['thresholds']
    post_root = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    res = dict(thresholds=th, per_species={}, pooled={})
    boot_in = {}
    tot = defaultdict(float)
    for sp in CORE10:
        seqs = IO.seqs_in(post_root / sp / 'tau1')
        blocks = defaultdict(lambda: np.zeros(5))      # tp_g, pred_g, tp_c, pred_c, ref
        nref = 0
        for s in seqs:
            rk, _ = IO.ref_keys(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl')
            nref += len(rk)
            for k in rk:
                blocks[blk(s, k[2])][4] += 1
            for k, lp, st in IO.load_candidates(post_root / sp / 'tau1', s):
                hit = int(k in rk)
                b = blocks[blk(s, k[2])]
                if lp >= C.THR_GLOBAL:
                    b[0] += hit; b[1] += 1
                if lp >= th[st]:
                    b[2] += hit; b[3] += 1
        arr = np.array(list(blocks.values()))
        boot_in[sp] = arr
        s_ = arr.sum(0)
        res['per_species'][sp] = dict(n_ref=int(nref), F1_global=C.f1(s_[0], s_[1], nref), F1_c4=C.f1(s_[2], s_[3], nref),
                                      dF1=C.f1(s_[2], s_[3], nref) - C.f1(s_[0], s_[1], nref), recall_global=100 * s_[0] / nref, recall_c4=100 * s_[2] / nref,
                                      kept_global=int(s_[1]), kept_c4=int(s_[3]), n_blocks=len(arr))
        for i, n in enumerate(('tp_g', 'pred_g', 'tp_c', 'pred_c')):
            tot[n] += s_[i]
        tot['ref'] += nref
    d = np.array([res['per_species'][sp]['dF1'] for sp in CORE10])
    res['pooled'] = dict(F1_global=C.f1(tot['tp_g'], tot['pred_g'], tot['ref']), F1_c4=C.f1(tot['tp_c'], tot['pred_c'], tot['ref']),
                         recall_global=100 * tot['tp_g'] / tot['ref'], recall_c4=100 * tot['tp_c'] / tot['ref'],
                         precision_global=100 * tot['tp_g'] / tot['pred_g'], precision_c4=100 * tot['tp_c'] / tot['pred_c'])
    res['pooled']['dRecall'] = res['pooled']['recall_c4'] - res['pooled']['recall_global']
    res['median_dF1'] = float(np.median(d))
    res['n_species_not_worse'] = int((d >= 0).sum())
    rng = np.random.default_rng(SEED)
    meds = np.empty(DRAWS)
    for i in range(DRAWS):
        dd = []
        for sp in CORE10:
            a = boot_in[sp]
            r = a[rng.integers(0, len(a), len(a))].sum(0)
            dd.append(C.f1(r[2], r[3], r[4]) - C.f1(r[0], r[1], r[4]))
        meds[i] = np.median(dd)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    res['bootstrap'] = dict(draws=DRAWS, seed=SEED, block_bp=BLK, CI95=[float(lo), float(hi)], mean=float(meds.mean()))
    eff = res['median_dF1'] >= MIN_EFFECT
    ci = lo > 0
    guard = res['pooled']['dRecall'] >= RECALL_GUARD
    res['verdict'] = dict(effect_ge_0p75=bool(eff), ci_lower_gt_0=bool(ci), recall_guard_ok=bool(guard),
                          decision='GO' if (eff and ci and guard) else ('NO-GO' if (hi < MIN_EFFECT or not guard) else 'INCONCLUSIVE'))
    out.mkdir(parents=True, exist_ok=True)
    (out / 'panel_eval.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(dict(median_dF1=res['median_dF1'], CI=res['bootstrap']['CI95'], pooled=res['pooled'], verdict=res['verdict']), indent=1))


if __name__ == '__main__':
    main()
