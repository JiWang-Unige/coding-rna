"""协议 42 §3.2 C5-1：把原始槽位特征（fp16，1,536 维）降到每槽位 32 个主成分，便于拉回本地。纯 numpy。
PCA 只在 DEV-fit 窗口的位点上拟合（无监督，不用标签、不用 select / gate 的任何特征），分别对 pool 流和 one 流各拟合一个，8 个槽位共用同一基。
输出 DIR/features.npz：win, cut, r, edge, conv[N,8,32], pool[N,8,K], one[N,8,K]（fp16，已投影）、两个流的 mean / basis / 方差占比。
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c5_1_common as C                                   # noqa: E402


def shards(raw):
    return sorted(Path(raw).glob('s*.npz'))


def fit_pca(paths, key, is_fit, k, chunk=20000):
    """流式两遍：均值，再中心化协方差；返回 mean[D], basis[D,k], var_ratio[k], n_vec。"""
    s, n, D = None, 0, None
    for p in paths:
        z = np.load(p)
        m = is_fit(z['win'])
        if not m.any():
            continue
        x = z[key][m].reshape(-1, z[key].shape[-1]).astype(np.float64)
        D = x.shape[1]
        s = x.sum(0) if s is None else s + x.sum(0)
        n += len(x)
    if n < k + 1:
        raise ValueError(f'too few fit vectors for PCA: {n}')
    mean = s / n
    cov = np.zeros((D, D))
    for p in paths:
        z = np.load(p)
        m = is_fit(z['win'])
        if not m.any():
            continue
        x = z[key][m].reshape(-1, D).astype(np.float32) - mean.astype(np.float32)
        for i in range(0, len(x), chunk):
            xc = x[i:i + chunk]
            cov += (xc.T @ xc).astype(np.float64)
    cov /= (n - 1)
    w, v = np.linalg.eigh(cov)
    o = np.argsort(w)[::-1][:k]
    return mean.astype(np.float32), v[:, o].astype(np.float32), (w[o] / w.sum()).astype(np.float32), n


def project(z, key, mean, basis):
    x = z[key].astype(np.float32)
    N, S, D = x.shape
    y = (x.reshape(-1, D) - mean) @ basis
    return y.reshape(N, S, -1).astype(np.float16)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', required=True)
    ap.add_argument('--groups', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--k', type=int, default=32)
    args = ap.parse_args()
    groups = C.load_groups(args.groups)
    fit_windows = {g['window'] for g in groups if g['split'] == 'fit'}
    is_fit = lambda wins: np.array([w in fit_windows for w in wins])           # noqa: E731
    paths = shards(args.raw)
    assert paths, 'no raw shards'
    mean_p, basis_p, var_p, n_p = fit_pca(paths, 'pool', is_fit, args.k)
    mean_o, basis_o, var_o, n_o = fit_pca(paths, 'one', is_fit, args.k)
    out = {k: [] for k in ('win', 'cut', 'r', 'edge', 'conv', 'pool', 'one')}
    for p in paths:
        z = np.load(p)
        for k in ('win', 'cut', 'r', 'edge', 'conv'):
            out[k].append(z[k])
        out['pool'].append(project(z, 'pool', mean_p, basis_p))
        out['one'].append(project(z, 'one', mean_o, basis_o))
    cat = {k: np.concatenate(v) for k, v in out.items()}
    np.savez(Path(args.out) / 'features.npz', **cat, mean_pool=mean_p, basis_pool=basis_p, var_pool=var_p, mean_one=mean_o, basis_one=basis_o, var_one=var_o)
    meta = dict(sites=int(len(cat['win'])), fit_vectors_pool=n_p, fit_vectors_one=n_o, k=args.k, shards=len(paths),
                var_pool_top16=float(var_p[:16].sum()), var_pool_top32=float(var_p.sum()), var_one_top16=float(var_o[:16].sum()), var_one_top32=float(var_o.sum()))
    json.dump(meta, open(Path(args.out) / 'reduce_summary.json', 'w'), indent=1)
    print(json.dumps(meta), flush=True)


if __name__ == '__main__':
    main()
