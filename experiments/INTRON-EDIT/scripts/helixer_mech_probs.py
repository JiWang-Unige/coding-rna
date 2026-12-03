"""INTRON-EDIT helixer_mech (protocol 46 section 7.3), runs INSIDE the Helixer-0.3.7 SIF (python3 + h5py + numpy).
usage: helixer_mech_probs.py GENOME_H5 PRED_H5 INTERVALS_JSON SPECIES OUT_TSV OUT_NPZ
genic = 1 - P(intergenic) (predictions class 0) of the plus-strand chunks (start_ends start < end), reassembled per record; interior of the edited intron =
[istart + t, iend - t), t = 200 (primary) or 20 (descriptive variant).  Metrics: min, median, run01 (longest run genic < 0.1), frac01, wmin (min of the 100 bp sliding mean)."""
import json
import sys

import h5py
import numpy as np


def longest_run(mask):
    if not mask.any():
        return 0
    d = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    s, e = np.where(d == 1)[0], np.where(d == -1)[0]
    return int((e - s).max())


def stats(g, a, b):
    x = g[a:b].astype(np.float64)
    n = len(x)
    if n <= 0:
        return dict(n=0, min='', med='', run01='', frac01='', wmin='')
    low = x < 0.1
    w = ''
    if n >= 100:
        c = np.concatenate([[0], np.cumsum(x)])
        w = float(((c[100:] - c[:-100]) / 100).min())
    return dict(n=n, min=float(x.min()), med=float(np.median(x)), run01=longest_run(low), frac01=float(low.mean()), wmin=w)


def main():
    gh, ph, ivf, sp, out_tsv, out_npz = sys.argv[1:7]
    iv = {k: v for k, v in json.load(open(ivf)).items() if v['sp'] == sp}
    G = h5py.File(gh, 'r')
    P = h5py.File(ph, 'r')
    ids = [x.decode() for x in G['data/seqids'][:]]
    se = G['data/start_ends'][:]
    pred = P['predictions']
    assert pred.shape[0] == len(ids) == se.shape[0]
    gen = {name: np.full(v['rlen'], np.nan, dtype=np.float32) for name, v in iv.items()}
    for i, (name, (s, e)) in enumerate(zip(ids, se)):
        if name not in gen or s >= e:        # minus-strand chunks (start > end) are not used
            continue
        p0 = pred[i, :e - s, 0].astype(np.float32)
        gen[name][s:e] = 1.0 - p0
    cols = ['name', 'sp', 'sample', 'set', 'cond', 'rlen', 'ilen', 'nan_frac']
    metrics = ['n', 'min', 'med', 'run01', 'frac01', 'wmin']
    cols += [m for m in metrics] + [m + '_20' for m in metrics]
    with open(out_tsv, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for name in sorted(iv):
            v, g = iv[name], gen[name]
            s200, s20 = stats(g, v['istart'] + 200, v['iend'] - 200), stats(g, v['istart'] + 20, v['iend'] - 20)
            row = [name, sp, v['sample'], v['set'], v['cond'], v['rlen'], v['ilen'], float(np.isnan(g).mean())]
            row += [s200[m] for m in metrics] + [s20[m] for m in metrics]
            f.write('\t'.join(str(x) for x in row) + '\n')
    np.savez_compressed(out_npz, **{k: v.astype(np.float16) for k, v in gen.items()})
    print('probs', sp, len(gen), 'records')


if __name__ == '__main__':
    main()
