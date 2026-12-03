"""INTRON-EDIT section 8 statistics (numpy; new file, ie_stats.py is imported and not changed).
Same bootstrap as ie_stats.py: samples resampled within species, 2,000 draws, numpy default_rng(0), one joint draw per set (`idxs` per species in species order), pooled estimate = mean over all samples,
95% percentile CI; per-species CIs with default_rng(0) per species.  `selfcheck` reproduces the discovery numbers of results/ie_stats.json with this code.
usage:
  ie_stats2.py selfcheck                       compare to results/ie_stats.json (Tiberius, T2, ANNEVO; S and L contrasts)
  ie_stats2.py fair  [--rows DIR]              F1 / F2 / F3 -> results/fair/fair_stats.json + fair_tables.md
  ie_stats2.py confirm [--rows DIR]            C1 -> results/confirm/confirm_stats.json + confirm_tables.md
Rows: discovery rows in results/rows_<tool>_<species>.tsv; section 8 rows in <rows>/rows_<tool>_<species><tag>.tsv (tags _F _FO _W45 _FZ _C)."""
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_stats as ST                                         # noqa: E402

RES = HERE.parent / 'results'
B, SEED = ST.B, ST.SEED
DISC_SP = ST.SPECIES
CONF_SP = ['eschscholzia_californica', 'themeda_triandra']
S7 = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'sham_ins_16k', 'ext_8k_shuf']
OFFS = [0, 5120, 10240, 15360]


# ---------------------------------------------------------------------------------------------------------------------------------------
def load(tool, species, sources):
    """sources = [(rows_dir, tag), ...]; merges the per-sample condition dicts of the files (same sample id); a condition present in two files must agree"""
    out = {}
    for sp in species:
        d = {}
        for rdir, tag in sources:
            p = Path(rdir) / f'rows_{tool}_{sp}{tag}.tsv'
            if not p.exists():
                return None
            for s, x in ST.read(p).items():
                if s not in d:
                    d[s] = x
                else:
                    for c, v in x['conds'].items():
                        assert d[s]['conds'].get(c, v) == v, (tool, sp, s, c)
                        d[s]['conds'][c] = v
                    if d[s]['hit_genome'] is None:
                        d[s]['hit_genome'] = x['hit_genome']
        out[sp] = d
    return out


def mat(data, sset, conds, field, species):
    out = {}
    for sp in species:
        ids = sorted(s for s in data[sp] if data[sp][s]['set'] == sset and all(c in data[sp][s]['conds'] for c in conds))
        out[sp] = np.array([[data[sp][s]['conds'][c][field] for c in conds] for s in ids], dtype=float)
    return out


def contrasts(H, conds, defs):
    """H {species: [n, k]}; defs {name: f(v)}; -> pooled / per-species point + percentile CI (identical resampling scheme to ie_stats.analyse)"""
    ix = {c: i for i, c in enumerate(conds)}
    fs = {n: f(ix) for n, f in defs.items()}
    state = np.random.default_rng(SEED)
    idxs = {sp: state.integers(0, len(a), (B, len(a))) for sp, a in H.items()}
    sums = sum(a[idxs[sp]].sum(1) for sp, a in H.items())
    tot = sum(len(a) for a in H.values())
    means = sums / tot
    pool = np.concatenate(list(H.values())).mean(0)
    res = dict(n={sp: len(a) for sp, a in H.items()}, hit={c: float(pool[ix[c]]) for c in conds},
               hit_sp={sp: {c: float(a[:, ix[c]].mean()) for c in conds} for sp, a in H.items()}, contrast={}, contrast_sp={})
    for n, f in fs.items():
        dr = np.array([f(v) for v in means])
        res['contrast'][n] = dict(point=float(f(pool)), lo=float(np.percentile(dr, 2.5)), hi=float(np.percentile(dr, 97.5)))
    for sp, a in H.items():
        m = a[np.random.default_rng(SEED).integers(0, len(a), (B, len(a)))].mean(1)
        res['contrast_sp'][sp] = {n: dict(point=float(f(a.mean(0))), lo=float(np.percentile([f(v) for v in m], 2.5)), hi=float(np.percentile([f(v) for v in m], 97.5))) for n, f in fs.items()}
    return res


def sdefs(conds):
    """S-set contrasts (all as 'excess' = control - treatment, or induced failure = WT - treatment); only those whose conditions are present"""
    def need(*cs):
        return all(c in conds for c in cs)
    d = {}
    if need('sham_ins_8k', 'ext_8k'):
        d['sham8_minus_ext8'] = lambda ix: (lambda v: v[ix['sham_ins_8k']] - v[ix['ext_8k']])
    if need('sham_ins_16k', 'ext_16k'):
        d['sham16_minus_ext16'] = lambda ix: (lambda v: v[ix['sham_ins_16k']] - v[ix['ext_16k']])
    if need('sham_ins_8k', 'ext_8k_shuf'):
        d['shuf8_minus_ext8'] = lambda ix: (lambda v: v[ix['ext_8k_shuf']] - v[ix['ext_8k']])
    for c in ('ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'sham_ins_16k'):
        if need('WT', c):
            d[f'fail_{c}'] = (lambda c: lambda ix: (lambda v: v[ix['WT']] - v[ix[c]]))(c)
    return d


def s_analysis(data, species, conds, fields=(0, 1)):
    r = {}
    for fld, nm in zip(fields, ('hit', 'junction')):
        H = mat(data, 'S', conds, fld, species)
        r[nm] = contrasts(H, conds, sdefs(conds))
    # window consistency (WT window vs panel whole-genome prediction on the same references)
    wt = [x['conds']['WT'][0] for sp in species for x in data[sp].values() if 'WT' in x['conds']]
    gn = [x['hit_genome'] for sp in species for x in data[sp].values() if 'WT' in x['conds']]
    r['window'] = dict(n=len(wt), wt_window=float(np.mean(wt)), genome=float(np.mean(gn)), diff_pp=float(100 * (np.mean(wt) - np.mean(gn))))
    for sp in species:
        w = [x['conds']['WT'][0] for x in data[sp].values() if 'WT' in x['conds']]
        g = [x['hit_genome'] for x in data[sp].values() if 'WT' in x['conds']]
        r['window'][sp] = float(100 * (np.mean(w) - np.mean(g)))
    return r


def strand_window(data, species, strands, sset=None):
    out = {}
    for st in '+-':
        pick = [x for sp in species for s, x in data[sp].items() if 'WT' in x['conds'] and strands[s] == st and (sset is None or x['set'] == sset)]
        w = [x['conds']['WT'][0] for x in pick]
        g = [x['hit_genome'] for x in pick]
        out[st] = dict(n=len(w), wt_window=float(np.mean(w)), genome=float(np.mean(g)), diff_pp=float(100 * (np.mean(w) - np.mean(g))))
    return out


def strands_of(wdir, species, tag):
    d = {}
    for sp in species:
        for l in open(Path(wdir) / f'samples_{sp}{tag}.tsv').read().splitlines()[1:]:
            f = l.split('\t')
            d[f[0]] = f[3]
    return d


def subset(data, keep):
    return {sp: {s: x for s, x in d.items() if keep(s)} for sp, d in data.items()}


def pct(x):
    return f'{100 * x:.1f}'


def ci(c):
    return f"{100 * c['point']:+.1f} [{100 * c['lo']:.1f}, {100 * c['hi']:.1f}]"


# ---------------------------------------------------------------------------------------------------------------------------------------
def selfcheck():
    ref = json.load(open(RES / 'ie_stats.json'))
    bad = 0
    for tool in ('Tiberius', 'T2', 'ANNEVO'):
        data = load(tool, DISC_SP, [(RES, '')])
        S6 = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'ext_8k_shuf']
        mine = contrasts(mat(data, 'S', S6, 0, DISC_SP), S6, {'e': lambda ix: (lambda v: v[ix['sham_ins_8k']] - v[ix['ext_8k']])})['contrast']['e']
        old = ref[tool]['S']['contrast']['ext8k_minus_sham (failure excess)']
        ok = all(abs(mine[k] - old[k]) < 1e-12 for k in ('point', 'lo', 'hi'))
        bad += not ok
        print(tool, 'S ext8k_minus_sham', mine, old, 'OK' if ok else 'DIFF')
    print('selfcheck', 'PASS' if not bad else 'FAIL')


def fair(rows):
    out = {}
    mdir = rows / 'windows'
    # ---- F1: sham_ins_16k for every tool + ANNEVO offsets
    srcs = {'Tiberius': [(RES, ''), (rows, '_F')], 'CarbonA_unf': [(RES, ''), (rows, '_F')], 'T2': [(RES, ''), (rows, '_F')], 'ANNEVO': [(RES, ''), (rows, '_FO')],
            'Helixer_W45': [(rows, '_W45')], 'Vipsania_fz': [(rows, '_FZ')], 'Vipsania_pre': [(rows, '_FZ')]}
    for key, src in srcs.items():
        tool = 'Helixer' if key == 'Helixer_W45' else key
        data = load(tool, DISC_SP, src)
        if data is None:
            print('skip', key); continue
        conds = [c for c in S7 if all(c in x['conds'] for sp in DISC_SP for x in data[sp].values() if x['set'] == 'S')]
        out[key] = s_analysis(data, DISC_SP, conds)
        out[key]['conds'] = conds
    # ---- F1 ANNEVO offsets
    data = load('ANNEVO', DISC_SP, [(RES, ''), (rows, '_FO')])
    if data is not None:
        ids = {sp: [s for s, x in data[sp].items() if x['set'] == 'S' and 'ext_16k_o5120' in x['conds']] for sp in DISC_SP}
        for sp in DISC_SP:
            for s in ids[sp]:
                for c in ('WT', 'ext_16k'):
                    data[sp][s]['conds'][f'{c}_o0'] = data[sp][s]['conds'][c]
        oc = [f'{c}_o{o}' for c in ('WT', 'ext_16k') for o in OFFS] + ['sham_ins_16k']
        H = {sp: np.array([[data[sp][s]['conds'][c][0] for c in oc] for s in sorted(ids[sp])], dtype=float) for sp in DISC_SP}
        Hj = {sp: np.array([[data[sp][s]['conds'][c][1] for c in oc] for s in sorted(ids[sp])], dtype=float) for sp in DISC_SP}
        defs = {'sham16_minus_ext16_o0': lambda ix: (lambda v: v[ix['sham_ins_16k']] - v[ix['ext_16k_o0']])}
        for o in OFFS[1:]:
            defs[f'ext16_o{o}_minus_o0'] = (lambda o: lambda ix: (lambda v: v[ix[f'ext_16k_o{o}']] - v[ix['ext_16k_o0']]))(o)
            defs[f'WT_o{o}_minus_o0'] = (lambda o: lambda ix: (lambda v: v[ix[f'WT_o{o}']] - v[ix['WT_o0']]))(o)
            defs[f'sham16_minus_ext16_o{o}'] = (lambda o: lambda ix: (lambda v: v[ix['sham_ins_16k']] - v[ix[f'ext_16k_o{o}']]))(o)
        defs['ext16_range'] = lambda ix: (lambda v: max(v[ix[f'ext_16k_o{o}']] for o in OFFS) - min(v[ix[f'ext_16k_o{o}']] for o in OFFS))
        defs['WT_range'] = lambda ix: (lambda v: max(v[ix[f'WT_o{o}']] for o in OFFS) - min(v[ix[f'WT_o{o}']] for o in OFFS))
        out['ANNEVO_offsets'] = dict(conds=oc, hit=contrasts(H, oc, defs), junction=contrasts(Hj, oc, defs), n_samples={sp: len(ids[sp]) for sp in DISC_SP})
    # ---- F2: Helixer W45, full discovery analysis (all conditions; G1) + per-strand window consistency
    hd = load('Helixer', DISC_SP, [(rows, '_W45')])
    if hd is not None:
        a = ST.analyse(hd)
        out['Helixer_W45_discovery_analysis'] = a
        st = strands_of(mdir, DISC_SP, '_W45')
        out['Helixer_W45_strand_window'] = strand_window(hd, DISC_SP, st)
        out['Helixer_W45_strand_window_S'] = strand_window(hd, DISC_SP, st, 'S')
        out['Helixer_W45_strand_window_L'] = strand_window(hd, DISC_SP, st, 'L')
        for stn in '+-':
            sub = subset(hd, lambda s, stn=stn: st[s] == stn)
            out[f'Helixer_W45_strand{stn}'] = dict(S=s_analysis(sub, DISC_SP, S7)['hit'], G1=ST.analyse(sub)['G1'])
        disc = load('Helixer', DISC_SP, [(RES, '')])
        out['Helixer_discovery_windows_analysis'] = ST.analyse(disc)
    # ---- F3: Vipsania frozen / pre: full discovery analysis
    for key in ('Vipsania_fz', 'Vipsania_pre'):
        d = load(key, DISC_SP, [(rows, '_FZ')])
        if d is not None:
            out[f'{key}_discovery_analysis'] = ST.analyse(d)
    json.dump(out, open(rows.parent / 'fair_stats.json', 'w'), indent=1)
    return out


def confirm(rows):
    out = {}
    srcs = {'Helixer': [(rows, '_W45')], 'Tiberius': [(rows, '_C')], 'ANNEVO': [(rows, '_C')], 'CarbonA_unf': [(rows, '_C')], 'Vipsania_ft': [(rows, '_C')],
            'Vipsania_fz': [(rows, '_C')], 'Vipsania_pre': [(rows, '_C')], 'T2': [(rows, '_C')]}
    for tool, src in srcs.items():
        data = load(tool, CONF_SP, src)
        if data is None:
            print('skip', tool); continue
        C6 = ['WT', 'ext_4k', 'ext_8k', 'sham_ins_8k', 'ext_16k', 'sham_ins_16k']
        out[tool] = s_analysis(data, CONF_SP, C6)
    json.dump(out, open(rows.parent / 'confirm_stats.json', 'w'), indent=1)
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'selfcheck':
        selfcheck()
    elif a[0] == 'fair':
        fair(Path(a[a.index('--rows') + 1]) if '--rows' in a else RES / 'fair' / 'rows')
    elif a[0] == 'confirm':
        confirm(Path(a[a.index('--rows') + 1]) if '--rows' in a else RES / 'confirm' / 'rows')
