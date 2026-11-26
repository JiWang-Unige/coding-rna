"""协议 42 §3.2 C5-1：三臂线性探针与成对准确率（CPU）。冻结的实现定义（在任何探针结果之前写定）：

任务：给定一个切口（8 个槽位的特征），给出一个标量分数；成对准确率 = 真位点得分 > 竞争位点得分的比例（并列算 0.5）。供体、受体各训练一个探针（同样的方法）。
特征（每个位点；槽位 = 切口 c 周围 8 个碱基）：
  B0 = conv（8×32，T2 头自带的 DNA 卷积）+ pool 前 16 个主成分（8×16，T2 头看到的池化 token 向量）+ 切口 token 内偏移 one-hot（6）  = 390 维
  B1 = B0 + pool 第 17–32 个主成分（8×16）      = 518 维（同维度池化投影；与 B2 参数量完全相同）
  B2 = B0 + one 前 16 个主成分（8×16，未池化的 1-bp 特征）  = 518 维
训练：只用 DEV-fit 的基因座组；特征按 fit 位点的均值 / 标准差标准化；目标 = 组内等权的成对逻辑损失（每个组的权重和为 1）+ λ‖w‖²，无截距，L-BFGS；
  λ ∈ {1e-4, 1e-3, 1e-2, 1e-1, 1, 10}，三臂、两个角色用同一网格，在 DEV-select 上按组等权成对准确率选 λ（并列取更大的 λ）；
评估：DEV-gate（主），按基因（gene_id）聚类的 bootstrap 2,000 次，seed 20261125，三臂用同一组重抽样；组内等权，供体与受体合并后按组等权。
判定（G09 机械）：B2 − B1 >= +5.0 点且 CI 下界 > 0 → GO；CI 上界 < 5.0 → NO-GO；其余 INCONCLUSIVE；DEV-gate 或 DEV-fit 的基因座组 < 200 → INCONCLUSIVE（样本不足）。
描述（不进判定）：按 |偏移| = 3 nt 分层、按角色分层、以基因座组（而非基因）为单位的 bootstrap。
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c5_1_common as C                                   # noqa: E402

LAMBDAS = (1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0)
ARMS = ('B0', 'B1', 'B2')
D_POOL0, D_EXTRA = 16, 16
SEED_BOOT, N_BOOT, MIN_GROUPS, MIN_EFFECT = 20261125, 2000, 200, 5.0


def arm_matrix(F, rows, arm):
    """位点特征矩阵 [n, d]；arm 只决定要不要追加那 128 维。"""
    n = len(rows)
    conv = F['conv'][rows].astype(np.float32).reshape(n, -1)
    pool = F['pool'][rows].astype(np.float32)
    r = np.eye(6, dtype=np.float32)[F['r'][rows].astype(int)]
    parts = [conv, pool[:, :, :D_POOL0].reshape(n, -1), r]
    if arm == 'B1':
        parts.append(pool[:, :, D_POOL0:D_POOL0 + D_EXTRA].reshape(n, -1))
    elif arm == 'B2':
        parts.append(F['one'][rows].astype(np.float32)[:, :, :D_EXTRA].reshape(n, -1))
    elif arm != 'B0':
        raise ValueError(arm)
    return np.concatenate(parts, axis=1)


def build_pairs(groups, site_row):
    """[(group_index, true_row, comp_row, abs_offset)]，缺特征的位点丢弃（记数）。"""
    pairs, missing = [], 0
    for gi, g in enumerate(groups):
        rt = site_row.get((g['window'], g['true']))
        if rt is None:
            missing += 1
            continue
        for c, d in zip(g['comps'], g['deltas']):
            rc_ = site_row.get((g['window'], c))
            if rc_ is None:
                missing += 1
                continue
            pairs.append((gi, rt, rc_, abs(d)))
    return pairs, missing


def fit_probe(Xt, Xc, w_pair, lam):
    """min  sum_i w_i log(1+exp(-w·(xt-xc)))/sum w + lam ||w||^2 ；无截距。"""
    Dm = Xt - Xc
    sw = w_pair / w_pair.sum()

    def f(w):
        z = Dm @ w
        loss = np.logaddexp(0.0, -z)
        p = 1.0 / (1.0 + np.exp(z))
        return float(sw @ loss + lam * w @ w), -(Dm.T @ (sw * p)) + 2 * lam * w
    res = minimize(f, np.zeros(Dm.shape[1]), jac=True, method='L-BFGS-B', options=dict(maxiter=500))
    return res.x


def pair_win(s_t, s_c):
    return (s_t > s_c).astype(float) + 0.5 * (s_t == s_c)


def group_acc(pairs, win, n_groups):
    """每个组的成对准确率（组内竞争位点平均）；没有任何配对的组为 nan。"""
    num, den = np.zeros(n_groups), np.zeros(n_groups)
    for (gi, _, _, _), v in zip(pairs, win):
        num[gi] += v
        den[gi] += 1
    out = np.full(n_groups, np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def bootstrap_diff(acc_a, acc_b, cluster_ids, seed=SEED_BOOT, n_boot=N_BOOT):
    """按簇（基因）重抽样的配对差（点）；acc_a/acc_b 是逐组准确率（同一组集合）。返回 (point, lo, hi, 差的 bootstrap 序列)。"""
    ok = ~np.isnan(acc_a) & ~np.isnan(acc_b)
    a, b, cl = acc_a[ok], acc_b[ok], np.asarray(cluster_ids)[ok]
    _, inv = np.unique(cl, return_inverse=True)
    k = inv.max() + 1
    sa, sb, cnt = np.bincount(inv, a, k), np.bincount(inv, b, k), np.bincount(inv, minlength=k).astype(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, k, size=(n_boot, k))
    ra, rb, rn = sa[idx].sum(1), sb[idx].sum(1), cnt[idx].sum(1)
    diffs = 100.0 * (ra - rb) / rn
    point = 100.0 * (a.mean() - b.mean())
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return float(point), float(lo), float(hi), diffs


def verdict(point, lo, hi, n_gate, n_fit):
    if n_gate < MIN_GROUPS or n_fit < MIN_GROUPS:
        return 'INCONCLUSIVE (insufficient groups)'
    if point >= MIN_EFFECT and lo > 0:
        return 'GO'
    if hi < MIN_EFFECT:
        return 'NO-GO'
    return 'INCONCLUSIVE'


def load_features(path):
    z = np.load(path)
    F = {k: z[k] for k in ('win', 'cut', 'r', 'conv', 'pool', 'one')}
    site_row = {(w, int(c)): i for i, (w, c) in enumerate(zip(F['win'], F['cut']))}
    return F, site_row


def run(groups, F, site_row, n_boot=N_BOOT, seed=SEED_BOOT):
    by = {sp: [g for g in groups if g['split'] == sp] for sp in ('fit', 'select', 'gate')}
    res = dict(n_groups={sp: len(v) for sp, v in by.items()}, arms={}, lam={}, notes=[])
    per_role = {}
    for role in ('donor', 'acceptor'):
        sub = {sp: [g for g in by[sp] if g['role'] == role] for sp in by}
        pr = {sp: build_pairs(sub[sp], site_row) for sp in sub}
        res['notes'].append({role: {sp: dict(pairs=len(pr[sp][0]), missing=pr[sp][1]) for sp in pr}})
        fit_rows = sorted({r for _, rt, rc_, _ in pr['fit'][0] for r in (rt, rc_)})
        cnt_fit = defaultdict(int)
        for q in pr['fit'][0]:
            cnt_fit[q[0]] += 1
        gw_fit = np.array([1.0 / cnt_fit[q[0]] for q in pr['fit'][0]])                # 每组权重和为 1
        for arm in ARMS:
            Xfit_all = arm_matrix(F, fit_rows, arm)
            mu, sd = Xfit_all.mean(0), Xfit_all.std(0) + 1e-6

            def mat(rows):
                return (arm_matrix(F, rows, arm) - mu) / sd
            rows_of = {sp: sorted({r for _, rt, rc_, _ in pr[sp][0] for r in (rt, rc_)}) for sp in pr}
            X = {sp: mat(rows_of[sp]) for sp in pr}
            ix = {sp: {r: i for i, r in enumerate(rows_of[sp])} for sp in pr}

            def pair_scores(sp, w):
                s = X[sp] @ w
                return (np.array([s[ix[sp][rt]] for _, rt, _, _ in pr[sp][0]]), np.array([s[ix[sp][rc_]] for _, _, rc_, _ in pr[sp][0]]))
            Xt = X['fit'][[ix['fit'][rt] for _, rt, _, _ in pr['fit'][0]]]
            Xc = X['fit'][[ix['fit'][rc_] for _, _, rc_, _ in pr['fit'][0]]]
            best = None
            for lam in LAMBDAS:
                w = fit_probe(Xt, Xc, gw_fit, lam)
                st, sc = pair_scores('select', w)
                acc = np.nanmean(group_acc(pr['select'][0], pair_win(st, sc), len(sub['select'])))
                if best is None or acc >= best[0]:                     # 并列取更大的 λ（网格升序）
                    best = (acc, lam, w)
            _, lam, w = best
            res['lam'][f'{role}/{arm}'] = lam
            st, sc = pair_scores('gate', w)
            per_role[(role, arm)] = dict(pairs=pr['gate'][0], win=pair_win(st, sc), n=len(sub['gate']), groups=sub['gate'], dim=int(X['gate'].shape[1]))
    res['dims'] = {arm: per_role[('donor', arm)]['dim'] for arm in ARMS}
    gate_groups = per_role[('donor', 'B0')]['groups'] + per_role[('acceptor', 'B0')]['groups']
    acc = {}
    acc3 = {}
    for arm in ARMS:
        parts, parts3 = [], []
        for role in ('donor', 'acceptor'):
            d = per_role[(role, arm)]
            parts.append(group_acc(d['pairs'], d['win'], d['n']))
            p3 = [(q, v) for q, v in zip(d['pairs'], d['win']) if q[3] == 3]
            parts3.append(group_acc([q for q, _ in p3], np.array([v for _, v in p3]), d['n']))
        acc[arm], acc3[arm] = np.concatenate(parts), np.concatenate(parts3)
    genes = [g['gene'] for g in gate_groups]
    res['gate'] = {arm: dict(pairwise_acc=float(100 * np.nanmean(acc[arm])), groups_scored=int((~np.isnan(acc[arm])).sum())) for arm in ARMS}
    comps = {}
    for a, b in (('B2', 'B1'), ('B1', 'B0'), ('B2', 'B0')):
        point, lo, hi, _ = bootstrap_diff(acc[a], acc[b], genes, seed, n_boot)
        comps[f'{a}-{b}'] = dict(point=point, lo=lo, hi=hi)
    res['comparisons'] = comps
    res['primary'] = comps['B2-B1']
    res['verdict'] = verdict(comps['B2-B1']['point'], comps['B2-B1']['lo'], comps['B2-B1']['hi'], len(gate_groups), len(by['fit']))
    # 描述：3 nt 分层（只看每组的 3 nt 竞争位点）
    d3 = {}
    for a, b in (('B2', 'B1'),):
        if (~np.isnan(acc3[a])).sum() >= 2:
            point, lo, hi, _ = bootstrap_diff(acc3[a], acc3[b], genes, seed, n_boot)
            d3[f'{a}-{b}'] = dict(point=point, lo=lo, hi=hi, groups=int((~np.isnan(acc3[a])).sum()))
    res['descriptive_3nt'] = d3
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--groups', required=True)
    ap.add_argument('--features', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--n-boot', type=int, default=N_BOOT)
    args = ap.parse_args()
    groups = C.load_groups(args.groups)
    F, site_row = load_features(args.features)
    have = {w for w in F['win']}
    groups = [g for g in groups if g['window'] in have]                          # 只用已抽取的窗口（冒烟用）
    res = run(groups, F, site_row, args.n_boot)
    json.dump(res, open(args.out, 'w'), indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()
