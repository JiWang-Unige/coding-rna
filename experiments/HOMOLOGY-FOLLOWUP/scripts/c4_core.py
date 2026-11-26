"""C4（协议 42 §3.2）分层接受阈值：纯函数，不读任何文件。
4 层 = CDS 长度 < 300 bp / >= 300 bp  x  单外显子 / 多外显子；每层一个 log_p 阈值（保留 log_p >= 阈值）。
拟合目标（与 M33 的 thr* 一致，写在拟合之前）：DEV 合并集上的精确 CDS 链 F1 = 200*TP/(预测数+参考数)，
  对 4 个阈值联合最大化。F1 是比值，用 Dinkelbach 迭代：在当前 F 下每层独立最大化 sum(命中) - (F/200)*sum(预测)，
  直到 F 不再增加；每层阈值取自该层候选的实际 log_p 值（与 M33 thr* 的形式相同），并列时取较高阈值（保留较少）。
DEV 某层候选 < MIN_CAND(100) 时该层回退到全局阈值 THR_GLOBAL。
"""
import numpy as np

THR_GLOBAL = -1.400270636077039          # M33 冻结 thr*（报告 36）
MIN_CAND = 100
STRATA = ('short_single', 'short_multi', 'long_single', 'long_multi')   # short = CDS < 300 bp


def cds_len(exons):
    return int(sum(b - a for a, b in exons))


def stratum(exons):
    """exons: 预测链的 CDS 外显子 (start, end) 列表。CDS 长度 < 300 -> short；1 个外显子 -> single。"""
    long_ = cds_len(exons) >= 300
    multi = len(exons) > 1
    return STRATA[2 * int(long_) + int(multi)]


def f1(tp, pred, ref):
    return 200.0 * tp / max(pred + ref, 1)


def best_threshold(lp, y, lam):
    """最大化 sum(y[kept]) - lam*len(kept)，kept = lp >= t，t 取 lp 的实际值。并列取较高阈值。返回 (t, 目标值)。"""
    if len(lp) == 0:
        return None, 0.0
    o = np.argsort(-lp, kind='stable')
    s = lp[o]
    gain = np.cumsum(y[o] - lam)                 # 保留前 i+1 个
    last = np.r_[s[1:] != s[:-1], True]           # 只在并列组末尾截断
    gain = np.where(last, gain, -np.inf)
    top = float(gain.max())
    if top <= 1e-12:
        return float(s[0]) + 1.0, 0.0            # 一个都不保留
    i = int(np.flatnonzero(gain >= top - 1e-12)[0])          # 最早（最高阈值）达到最优
    return float(s[i]), top


def fit_thresholds(lp, y, strat, n_ref, global_thr=THR_GLOBAL, min_cand=MIN_CAND, max_iter=50):
    """lp, y, strat: DEV 候选的 log_p、是否命中、层名（等长数组）；n_ref: DEV 参考总数。返回 dict(thresholds, fallback, n_cand, F1_fit, history)。"""
    lp = np.asarray(lp, float); y = np.asarray(y, float); strat = np.asarray(strat)
    n_cand = {s: int((strat == s).sum()) for s in STRATA}
    fallback = {s: n_cand[s] < min_cand for s in STRATA}
    thr = {s: global_thr for s in STRATA}

    def total_f1(th):
        tp = pr = 0
        for s in STRATA:
            m = strat == s
            k = lp[m] >= th[s]
            tp += y[m][k].sum(); pr += k.sum()
        return f1(tp, pr, n_ref)

    F = total_f1(thr)
    hist = [F]
    for _ in range(max_iter):
        new = dict(thr)
        for s in STRATA:
            if fallback[s]:
                continue
            m = strat == s
            t, _ = best_threshold(lp[m], y[m], F / 200.0)
            new[s] = t
        Fn = total_f1(new)
        if Fn <= F + 1e-12:
            break
        thr, F = new, Fn
        hist.append(F)
    return dict(thresholds=thr, fallback=fallback, n_cand=n_cand, F1_fit=F, F1_global_on_fit=hist[0], history=hist)


def apply(lp, strat, thresholds):
    """逐候选的保留掩码（每层自己的阈值）。"""
    lp = np.asarray(lp, float); strat = np.asarray(strat)
    t = np.array([thresholds[s] for s in strat], float) if len(strat) else np.zeros(0)
    return lp >= t
