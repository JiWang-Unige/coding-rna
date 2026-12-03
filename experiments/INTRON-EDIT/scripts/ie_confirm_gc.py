"""C1 confirmation read-out for one tool from rows_<TOOL>_<species>_C.tsv (protocol 46 s8.3; same bootstrap as ie_stats.py: pooled over species, resampling samples within species, 2,000 draws, default_rng(0)).
Primary: sham_ins_8k - ext_8k whole-chain hit, 95 % CI lower bound > 0; also effect >= 10 pp, sham_ins_16k - ext_16k, and the edited-junction (junction column) version.
usage: ie_confirm_gc.py TOOL ROWS_DIR OUT_JSON"""
import json
import sys
from pathlib import Path

import numpy as np

tool, rows_dir, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
SP = ['eschscholzia_californica', 'themeda_triandra']
C = ['WT', 'ext_4k', 'ext_8k', 'sham_ins_8k', 'ext_16k', 'sham_ins_16k']
B = 2000


def load(sp, field):
    d = {}
    for l in open(rows_dir / f'rows_{tool}_{sp}_C.tsv').read().splitlines()[1:]:
        s, st, cond, hit, junc = l.split('\t')[:5]
        d.setdefault(s, {})[cond] = int(hit if field == 'hit' else junc)
    return np.array([[d[s][c] for c in C] for s in sorted(d)], dtype=float)


res = {}
for field in ('hit', 'junction'):
    M = {sp: load(sp, field) for sp in SP}
    ix = {c: i for i, c in enumerate(C)}
    f = {'sham8_minus_ext8': lambda v: v[ix['sham_ins_8k']] - v[ix['ext_8k']], 'sham16_minus_ext16': lambda v: v[ix['sham_ins_16k']] - v[ix['ext_16k']],
         'WT_minus_ext8': lambda v: v[ix['WT']] - v[ix['ext_8k']]}
    pool = np.concatenate(list(M.values())).mean(0)
    rng = np.random.default_rng(0)
    idx = {sp: rng.integers(0, len(a), (B, len(a))) for sp, a in M.items()}
    means = sum(a[idx[sp]].sum(1) for sp, a in M.items()) / sum(len(a) for a in M.values())
    r = dict(n={sp: len(a) for sp, a in M.items()}, mean={c: float(pool[ix[c]]) for c in C},
             mean_sp={sp: {c: float(a[:, ix[c]].mean()) for c in C} for sp, a in M.items()}, contrast={}, contrast_sp={})
    for k, g in f.items():
        dr = np.array([g(v) for v in means])
        r['contrast'][k] = dict(point=float(g(pool)), lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)))
        r['contrast_sp'][k] = {}
        for sp, a in M.items():
            m = a[np.random.default_rng(0).integers(0, len(a), (B, len(a)))].mean(1)
            dd = np.array([g(v) for v in m])
            r['contrast_sp'][k][sp] = dict(point=float(g(a.mean(0))), lo=float(np.percentile(dd, 2.5)), hi=float(np.percentile(dd, 97.5)))
    c = r['contrast']['sham8_minus_ext8']
    r['confirmed_lowerbound_gt0'] = bool(c['lo'] > 0)
    r['effect_ge_10pp'] = bool(c['point'] >= 0.10)
    res[field] = r
json.dump(res, open(out, 'w'), indent=1)
pc = lambda x: f'{100 * x:.1f}'
for field, r in res.items():
    print(tool, field, ' '.join(f'{c}={pc(r["mean"][c])}' for c in C), 'sham8-ext8', pc(r['contrast']['sham8_minus_ext8']['point']), [pc(r['contrast']['sham8_minus_ext8'][k]) for k in ('lo', 'hi')],
          'sham16-ext16', pc(r['contrast']['sham16_minus_ext16']['point']), 'confirmed', r['confirmed_lowerbound_gt0'], r['effect_ge_10pp'])
