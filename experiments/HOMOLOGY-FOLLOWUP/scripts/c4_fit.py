"""C4 拟合：只读 DEV（拟南芥 NC_003074.8 + 水稻 NC_089041.1 全染色体的 T2 基因级后验 + 项目参考），写 thresholds.json（冻结）。
usage: c4_fit.py <dev_post_root> <ref_dir> <out_dir>
  dev_post_root/<seq>/tau1/<seq>_<strand>.json ； ref_dir/ref_<seq>.pkl
本脚本不接受也不读取任何其他数据集。
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c4_core as C
import c4_io as IO

DEV = ('NC_003074.8', 'NC_089041.1')


def main():
    root, refd, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    rows, nref, per = [], 0, {}
    for s in DEV:
        rk, _ = IO.ref_keys(refd / f'ref_{s}.pkl')
        cands = IO.load_candidates(root / s / 'tau1', s)
        for k, lp, st in cands:
            rows.append((s, lp, int(k in rk), st))
        per[s] = dict(n_ref=len(rk), n_cand=len(cands), hits=sum(int(k in rk) for k, _, _ in cands))
        nref += len(rk)
    sp = np.array([r[0] for r in rows]); lp = np.array([r[1] for r in rows]); y = np.array([r[2] for r in rows]); st = np.array([r[3] for r in rows])
    fit = C.fit_thresholds(lp, y, st, nref)
    th = fit['thresholds']
    keep_g, keep_c = lp >= C.THR_GLOBAL, C.apply(lp, st, th)
    res = dict(objective='pooled DEV exact-chain F1 = 200*TP/(pred+ref), Dinkelbach; thresholds at observed log_p values; fallback < %d candidates -> global' % C.MIN_CAND,
               global_thr=C.THR_GLOBAL, thresholds=th, fallback=fit['fallback'], n_cand=fit['n_cand'], n_ref=nref, per_seq=per,
               hits_by_stratum={s: int(y[st == s].sum()) for s in C.STRATA},
               F1_unfiltered=C.f1(y.sum(), len(y), nref), F1_global_frozen=C.f1(y[keep_g].sum(), keep_g.sum(), nref), F1_c4_fit=C.f1(y[keep_c].sum(), keep_c.sum(), nref),
               recall_global=100 * y[keep_g].sum() / nref, recall_c4=100 * y[keep_c].sum() / nref, kept_frac_global=float(keep_g.mean()), kept_frac_c4=float(keep_c.mean()),
               fit_history=fit['history'], per_stratum={}, per_species={})
    for s in C.STRATA:
        m = st == s
        res['per_stratum'][s] = dict(n=int(m.sum()), hits=int(y[m].sum()), precision=100 * float(y[m].mean()) if m.any() else None,
                                     kept_global=int(keep_g[m].sum()), kept_c4=int(keep_c[m].sum()), hits_kept_global=int(y[m & keep_g].sum()), hits_kept_c4=int(y[m & keep_c].sum()))
    for s in DEV:
        m = sp == s; n = per[s]['n_ref']
        res['per_species'][s] = dict(F1_unfiltered=C.f1(y[m].sum(), m.sum(), n), F1_global=C.f1(y[m & keep_g].sum(), (m & keep_g).sum(), n), F1_c4=C.f1(y[m & keep_c].sum(), (m & keep_c).sum(), n))
    # 诊断（不参与判定）：在同一 DEV 上单一全局阈值重新拟合的结果
    t, _ = C.best_threshold(lp, y, C.f1(y[keep_g].sum(), keep_g.sum(), nref) / 200)
    res['diag_global_refit'] = dict(thr=t, F1=C.f1(y[lp >= t].sum(), (lp >= t).sum(), nref))
    out.mkdir(parents=True, exist_ok=True)
    (out / 'thresholds.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ('thresholds', 'fallback', 'n_cand', 'F1_unfiltered', 'F1_global_frozen', 'F1_c4_fit', 'recall_global', 'recall_c4')}, indent=1))
    print('sha256', hashlib.sha256((out / 'thresholds.json').read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
