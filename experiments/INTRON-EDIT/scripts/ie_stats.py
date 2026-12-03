"""INTRON-EDIT statistics (numpy): per tool hit rates, contrasts, paired bootstrap (2,000 draws, default_rng(0), resampling samples within species), G1, window consistency.
usage: ie_stats.py [--rows DIR] [--out DIR] [--tools T,T]   reads rows_<tool>_<species>.tsv written by ie_score.py"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SPECIES = ['hakea_prostrata', 'akebia_trifoliata', 'zizania_latifolia', 'dryas_octopetala']
TOOLS = ['Helixer', 'Vipsania_ft', 'Tiberius', 'CarbonA_unf', 'T2', 'ANNEVO']
L_CONDS = ['WT', 'short_2k', 'short_4k', 'sham_del', 'swap']
S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']
B, SEED = 2000, 0


def read(p):
    d = {}
    for line in open(p).read().splitlines()[1:]:
        s, st, cond, hit, junc, ng, npred, hg = line.split('\t')
        d.setdefault(s, dict(set=st, conds={}, hit_genome=None))
        d[s]['conds'][cond] = (int(hit), int(junc), int(ng), int(npred))
        if hg != '':
            d[s]['hit_genome'] = int(hg)
    return d


def strands(sp):
    return {l.split('\t')[0]: l.split('\t')[3] for l in open(HERE.parent / 'results' / 'windows' / f'samples_{sp}.tsv').read().splitlines()[1:]}


def load(rows_dir, tool, strand='all'):
    out = {}
    for sp in SPECIES:
        p = rows_dir / f'rows_{tool}_{sp}.tsv'
        if not p.exists():
            return None
        out[sp] = read(p)
        if strand != 'all':
            st = strands(sp)
            out[sp] = {k: v for k, v in out[sp].items() if st[k] == {'plus': '+', 'minus': '-'}[strand]}
    return out


def mats(data, sset, conds, field):
    """{species: array [n_samples, n_conds]} of one field (0 hit, 1 junction, 2 ngenes)"""
    out = {}
    for sp, d in data.items():
        ids = sorted(s for s in d if d[s]['set'] == sset)
        out[sp] = np.array([[d[s]['conds'][c][field] for c in conds] for s in ids], dtype=float)
    return out


def boot_pooled(M, stat, rng):
    """M {species: [n, k]}; stat(mean_vector[k]) -> value; pooled = mean over all samples (60 per species); draws resample within species. -> (point, lo, hi, draws)"""
    pt = stat(np.concatenate(list(M.values())).mean(0))
    sums = 0
    for sp, a in M.items():
        idx = rng.integers(0, len(a), (B, len(a)))
        sums = sums + a[idx].sum(1)                    # [B, k]
    tot = sum(len(a) for a in M.values())
    dr = np.array([stat(v) for v in sums / tot])
    return pt, np.percentile(dr, 2.5), np.percentile(dr, 97.5), dr


def boot_species(a, stat, rng):
    pt = stat(a.mean(0))
    idx = rng.integers(0, len(a), (B, len(a)))
    dr = np.array([stat(v) for v in a[idx].mean(1)])
    return pt, np.percentile(dr, 2.5), np.percentile(dr, 97.5)


def analyse(data):
    rng = np.random.default_rng(SEED)
    r = {}
    for sset, conds in (('S', S_CONDS), ('L', L_CONDS)):
        H = mats(data, sset, conds, 0)
        J = mats(data, sset, conds, 1)
        G = mats(data, sset, conds, 2)
        ix = {c: i for i, c in enumerate(conds)}
        res = dict(n={sp: len(a) for sp, a in H.items()})
        res['hit'] = {c: float(np.concatenate(list(H.values()))[:, ix[c]].mean()) for c in conds}
        res['hit_sp'] = {sp: {c: float(a[:, ix[c]].mean()) for c in conds} for sp, a in H.items()}
        res['junction'] = {c: float(np.concatenate(list(J.values()))[:, ix[c]].mean()) for c in conds}
        res['ngenes_mean'] = {c: float(np.concatenate(list(G.values()))[:, ix[c]].mean()) for c in conds}
        res['frac_split'] = {c: float((np.concatenate(list(G.values()))[:, ix[c]] >= 2).mean()) for c in conds}
        if sset == 'S':
            stats = {'induced_failure_ext8k': lambda v: v[ix['WT']] - v[ix['ext_8k']], 'induced_failure_ext4k': lambda v: v[ix['WT']] - v[ix['ext_4k']],
                     'induced_failure_ext16k': lambda v: v[ix['WT']] - v[ix['ext_16k']], 'induced_failure_sham_ins_8k': lambda v: v[ix['WT']] - v[ix['sham_ins_8k']],
                     'induced_failure_ext8k_shuf': lambda v: v[ix['WT']] - v[ix['ext_8k_shuf']],
                     'ext8k_minus_sham (failure excess)': lambda v: v[ix['sham_ins_8k']] - v[ix['ext_8k']],
                     'ext8k_minus_shuf (failure excess)': lambda v: v[ix['ext_8k_shuf']] - v[ix['ext_8k']]}
        else:
            stats = {'rescue_short2k': lambda v: v[ix['short_2k']] - v[ix['WT']], 'rescue_short4k': lambda v: v[ix['short_4k']] - v[ix['WT']],
                     'rescue_sham_del': lambda v: v[ix['sham_del']] - v[ix['WT']], 'rescue_swap': lambda v: v[ix['swap']] - v[ix['WT']],
                     'short2k_minus_sham_del': lambda v: v[ix['short_2k']] - v[ix['sham_del']], 'short2k_minus_swap': lambda v: v[ix['short_2k']] - v[ix['swap']]}
        # jointly drawn contrasts (the same resamples for every statistic of the set)
        draws = {}
        sums = 0
        state = np.random.default_rng(SEED)
        idxs = {sp: state.integers(0, len(a), (B, len(a))) for sp, a in H.items()}
        sums = sum(a[idxs[sp]].sum(1) for sp, a in H.items())
        tot = sum(len(a) for a in H.values())
        means = sums / tot
        res['contrast'] = {}
        pool = np.concatenate(list(H.values())).mean(0)
        for name, f in stats.items():
            dr = np.array([f(v) for v in means])
            res['contrast'][name] = dict(point=float(f(pool)), lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)))
        res['contrast_sp'] = {}
        for sp, a in H.items():
            idx = np.random.default_rng(SEED).integers(0, len(a), (B, len(a)))
            m = a[idx].mean(1)
            res['contrast_sp'][sp] = {name: dict(point=float(f(a.mean(0))), lo=float(np.percentile([f(v) for v in m], 2.5)), hi=float(np.percentile([f(v) for v in m], 97.5)))
                                      for name, f in stats.items()}
        r[sset] = res
    # window consistency over every WT record (L and S)
    wt, gen = [], []
    for sp, d in data.items():
        for s, x in d.items():
            wt.append(x['conds']['WT'][0]); gen.append(x['hit_genome'])
    r['window'] = dict(n=len(wt), wt_window=float(np.mean(wt)), genome=float(np.mean(gen)), diff_pp=float(100 * (np.mean(wt) - np.mean(gen))),
                       wt_window_L=None)
    for sset in 'LS':
        w = [x['conds']['WT'][0] for d in data.values() for x in d.values() if x['set'] == sset]
        g = [x['hit_genome'] for d in data.values() for x in d.values() if x['set'] == sset]
        r['window'][f'{sset}_window'] = float(np.mean(w)); r['window'][f'{sset}_genome'] = float(np.mean(g)); r['window'][f'{sset}_diff_pp'] = float(100 * (np.mean(w) - np.mean(g)))
    # G1
    S, L = r['S']['contrast'], r['L']['contrast']
    ga = S['ext8k_minus_sham (failure excess)']['point'] >= 0.10 and S['ext8k_minus_sham (failure excess)']['lo'] > 0
    gb = (L['short2k_minus_sham_del']['point'] >= 0.10 and L['short2k_minus_sham_del']['lo'] > 0 and L['short2k_minus_swap']['point'] >= 0.10 and L['short2k_minus_swap']['lo'] > 0)
    r['G1'] = dict(S_criterion=bool(ga), L_criterion=bool(gb), satisfied=bool(ga or gb))
    return r


def main():
    a = sys.argv[1:]
    rows_dir = Path(a[a.index('--rows') + 1]) if '--rows' in a else HERE.parent / 'results'
    out = Path(a[a.index('--out') + 1]) if '--out' in a else HERE.parent / 'results'
    tools = a[a.index('--tools') + 1].split(',') if '--tools' in a else TOOLS
    res = {}
    for t in tools:
        d = load(rows_dir, t, a[a.index('--strand') + 1] if '--strand' in a else 'all')
        if d is None:
            print('skip (rows incomplete)', t)
            continue
        res[t] = analyse(d)
    mode = a[a.index('--strand') + 1] if '--strand' in a else 'all'
    suffix = '' if mode == 'all' else '_' + mode
    json.dump(res, open(out / f'ie_stats{suffix}.json', 'w'), indent=1)
    pct = lambda x: f'{100 * x:.1f}'
    lines = ['| tool | set | ' + ' | '.join(['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']) + ' |', '|---|---|' + '---|' * 6]
    for t, r in res.items():
        lines.append(f'| {t} | S hit % | ' + ' | '.join(pct(r['S']['hit'][c]) for c in S_CONDS) + ' |')
    lines += ['', '| tool | set | WT | short_2k | short_4k | sham_del | swap |', '|---|---|---|---|---|---|---|']
    for t, r in res.items():
        lines.append(f'| {t} | L hit % | ' + ' | '.join(pct(r['L']['hit'][c]) for c in L_CONDS) + ' |')
    open(out / f'ie_hit_tables{suffix}.md', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    for t, r in res.items():
        print(t, mode, 'G1', r['G1'], 'window diff pp', round(r['window']['diff_pp'], 1))


if __name__ == '__main__':
    main()
