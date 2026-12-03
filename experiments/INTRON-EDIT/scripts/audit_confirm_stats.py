"""INTRON-EDIT audit (protocol 46 section 10.3 i): independent recomputation of the C1 sham_ins_8k - ext_8k contrasts directly from the per-sample rows
(does NOT import ie_stats / ie_stats2).  usage: audit_confirm_stats.py ROWS_DIR GENECAD_ROWS_DIR MANIFEST_DIR(contains <sp>_C/manifest.json) STORED_JSON OUT_DIR
Checks: row integrity (150 samples x 6 conditions per species and tool, binary hit, no duplicates, identical sample sets across tools), paired unit = sample (one reference gene),
sample / gene uniqueness and window non-overlap, recomputation of the pooled difference with (1) the section-3 scheme (resample within species, B=2000, default_rng(0), re-implemented here),
(2) a second seed, (3) a plain pooled (unstratified) bootstrap, (4) exact McNemar on the discordant pairs, Holm over the tools; comparison with confirm_stats.json."""
import json
import sys
from math import comb
from pathlib import Path

import numpy as np

CONF_SP = ['eschscholzia_californica', 'themeda_triandra']
CONDS = ['WT', 'ext_4k', 'ext_8k', 'sham_ins_8k', 'ext_16k', 'sham_ins_16k']
TOOLS = {'Helixer': ('Helixer', '_W45', 'Helixer'), 'Tiberius': ('Tiberius', '_C', 'Tiberius'), 'ANNEVO': ('ANNEVO', '_C', 'ANNEVO'), 'Carbon-A': ('CarbonA_unf', '_C', 'CarbonA_unf'),
         'Vipsania_ft': ('Vipsania_ft', '_C', 'Vipsania_ft'), 'T2': ('T2', '_C', 'T2'), 'Vipsania_fz': ('Vipsania_fz', '_C', 'Vipsania_fz'), 'Vipsania_pre': ('Vipsania_pre', '_C', 'Vipsania_pre')}
B = 2000


def read_rows(p):
    L = open(p).read().splitlines()
    assert L[0].split('\t') == ['sample', 'set', 'cond', 'hit', 'junction', 'ngenes', 'npred', 'hit_genome'], L[0]
    rows = []
    for l in L[1:]:
        f = l.split('\t')
        rows.append(dict(sample=f[0], set=f[1], cond=f[2], hit=int(f[3]), junction=int(f[4]), hit_genome=f[7]))
    return rows


def boot_strat(d, seed):
    """d {sp: array of per-sample differences}; one joint draw per species in order, B draws, pooled mean (section 3 scheme)"""
    rng = np.random.default_rng(seed)
    idx = {sp: rng.integers(0, len(a), (B, len(a))) for sp, a in d.items()}
    tot = sum(len(a) for a in d.values())
    m = sum(a[idx[sp]].sum(1) for sp, a in d.items()) / tot
    return float(np.concatenate(list(d.values())).mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def boot_pooled(x, seed):
    rng = np.random.default_rng(seed)
    m = x[rng.integers(0, len(x), (B, len(x)))].mean(1)
    return float(x.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def main():
    rows_dir, gc_dir, man_dir, stored, out = (Path(x) for x in sys.argv[1:6])
    out.mkdir(parents=True, exist_ok=True)
    stored = json.load(open(stored))
    res = dict(tools={}, integrity={}, samples={})
    # ---- manifests: unit, uniqueness, overlap
    ids_ref = {}
    for sp in CONF_SP:
        for tag in ('_C', '_W45'):
            m = json.load(open(man_dir / f'{sp}{tag}' / 'manifest.json'))
            S = m['samples']
            gids = [s['gene_id'] for s in S]
            rid = [s['ref_id'] for s in S]
            ids = [s['id'] for s in S]
            ov = 0
            by = {}
            for s in S:
                by.setdefault(s['contig'], []).append(tuple(s['win']))
            for c, v in by.items():
                v.sort()
                ov += sum(1 for i in range(len(v) - 1) if v[i][1] > v[i + 1][0])
            cds_ov = 0
            for c, v in by.items():
                pass
            res['samples'][f'{sp}{tag}'] = dict(n=len(S), unique_ids=len(set(ids)), unique_genes=len(set(gids)), unique_ref_ids=len(set(rid)), window_overlaps_same_contig=ov, contigs=len(by),
                                                 strands={st: sum(1 for s in S if s['strand'] == st) for st in '+-'}, stats=m['stats'], w45_flags=m.get('w45_flag_counts', m['stats'].get('w45_flag_counts')),
                                                 conds=sorted({c for s in S for c in s['recs']}))
            if tag == '_C':
                ids_ref[sp] = set(ids)
    # ---- rows
    sets_by_tool = {}
    for name, (tool, tag, _) in list(TOOLS.items()) + [('GeneCAD', ('GeneCAD', '_C', 'GeneCAD'))]:
        d, integ = {}, {}
        for sp in CONF_SP:
            p = (gc_dir if name == 'GeneCAD' else rows_dir) / f'rows_{tool}_{sp}{tag}.tsv'
            rows = read_rows(p)
            keys = [(r['sample'], r['cond']) for r in rows]
            samp = sorted({r['sample'] for r in rows})
            hit = {(r['sample'], r['cond']): r['hit'] for r in rows}
            full = [s for s in samp if all((s, c) in hit for c in CONDS)]
            integ[sp] = dict(n_rows=len(rows), dup_keys=len(keys) - len(set(keys)), n_samples=len(samp), n_complete=len(full), non_binary=sum(1 for r in rows if r['hit'] not in (0, 1)),
                             sets={r['set'] for r in rows} == {'S'}, ids_match_manifest=set(samp) == ids_ref[sp],
                             conds=sorted({r['cond'] for r in rows}), wt_hit_genome_present=sum(1 for r in rows if r['cond'] == 'WT' and r['hit_genome'] != ''))
            integ[sp]['sets'] = bool(integ[sp]['sets'])
            sets_by_tool.setdefault(sp, {})[name] = set(samp)
            d[sp] = (full, hit)
        res['integrity'][name] = integ
        # contrasts
        tr = {}
        for a, b, label in (('sham_ins_8k', 'ext_8k', 'sham8_minus_ext8'), ('sham_ins_16k', 'ext_16k', 'sham16_minus_ext16')):
            dd = {sp: np.array([hit[(s, a)] - hit[(s, b)] for s in full], dtype=float) for sp, (full, hit) in d.items()}
            x = np.concatenate(list(dd.values()))
            p0, l0, h0 = boot_strat(dd, 0)
            _, l1, h1 = boot_strat(dd, 12345)
            _, lp, hp = boot_pooled(x, 0)
            bc = sum(int(v == 1) for v in x), sum(int(v == -1) for v in x)
            per_sp = {sp: dict(point=float(v.mean()), ci=boot_strat({sp: v}, 0)[1:], n=len(v), sham_hit_ext_miss=int((v == 1).sum()), sham_miss_ext_hit=int((v == -1).sum())) for sp, v in dd.items()}
            tr[label] = dict(n=int(len(x)), point=p0, lo_seed0=l0, hi_seed0=h0, lo_seed12345=l1, hi_seed12345=h1, lo_pooled=lp, hi_pooled=hp, b_sham_hit_ext_miss=bc[0], c_sham_miss_ext_hit=bc[1],
                             mcnemar_p=mcnemar_exact(*bc), per_species=per_sp)
            skey = tool if tool in stored else name
            if skey in stored:
                s0 = stored[skey]['hit']['contrast'][label]
                tr[label]['stored'] = s0
                tr[label]['match_stored'] = bool(abs(s0['point'] - p0) < 1e-12 and abs(s0['lo'] - l0) < 1e-12 and abs(s0['hi'] - h0) < 1e-12)
        # window consistency recomputed
        wt = [hit[(s, 'WT')] for sp, (full, hit) in d.items() for s in full]
        res['tools'][name] = dict(contrasts=tr, wt_hit=float(np.mean(wt)), hit_rates={c: float(np.mean([hit[(s, c)] for sp, (full, hit) in d.items() for s in full])) for c in CONDS})
    # Holm over the 6 primary tools (mcnemar p of sham8 - ext8)
    prim = ['Helixer', 'Tiberius', 'ANNEVO', 'Carbon-A', 'Vipsania_ft', 'T2']
    ps = sorted((res['tools'][t]['contrasts']['sham8_minus_ext8']['mcnemar_p'], t) for t in prim)
    holm, run = {}, 0.0
    for i, (p, t) in enumerate(ps):
        run = max(run, min(1.0, p * (len(ps) - i)))
        holm[t] = run
    for t in prim:
        res['tools'][t]['contrasts']['sham8_minus_ext8']['mcnemar_p_holm6'] = holm[t]
    res['criterion'] = dict(n_tools_ci_lower_gt0=sum(1 for t in prim if res['tools'][t]['contrasts']['sham8_minus_ext8']['lo_seed0'] > 0),
                            n_tools_ci_lower_gt0_all_three_cis=sum(1 for t in prim if min(res['tools'][t]['contrasts']['sham8_minus_ext8'][k] for k in ('lo_seed0', 'lo_seed12345', 'lo_pooled')) > 0),
                            n_tools_ge10pp=sum(1 for t in prim if res['tools'][t]['contrasts']['sham8_minus_ext8']['point'] >= 0.10))
    res['sample_set_identical_across_tools'] = {sp: all(v == ids_ref[sp] for v in sets_by_tool[sp].values()) for sp in CONF_SP}
    json.dump(res, open(out / 'confirm_audit.json', 'w'), indent=1, default=list)
    # table
    L = ['| 工具 | n | 重算 sham8−ext8 (pp) | CI 种子 0（§3 同法） | CI 种子 12345 | CI 不分层 pooled | b / c | McNemar p | Holm p | 与存档逐位一致 |', '|---|---|---|---|---|---|---|---|---|---|']
    for t in prim + ['Vipsania_fz', 'Vipsania_pre', 'GeneCAD']:
        c = res['tools'][t]['contrasts']['sham8_minus_ext8']
        f = lambda a, b: f"[{100 * a:.1f}, {100 * b:.1f}]"
        L.append(f"| {t} | {c['n']} | {100 * c['point']:+.1f} | {f(c['lo_seed0'], c['hi_seed0'])} | {f(c['lo_seed12345'], c['hi_seed12345'])} | {f(c['lo_pooled'], c['hi_pooled'])} | {c['b_sham_hit_ext_miss']} / {c['c_sham_miss_ext_hit']} | "
                 f"{c['mcnemar_p']:.2g} | {c.get('mcnemar_p_holm6', float('nan')):.2g} | {c.get('match_stored', '无存档')} |")
    open(out / 'confirm_audit_table.md', 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))
    print(json.dumps(res['criterion']), res['sample_set_identical_across_tools'])
    print(json.dumps(res['samples'], indent=0)[:3000])
    print(json.dumps({t: res['integrity'][t] for t in res['integrity']}, default=list)[:6000])


if __name__ == '__main__':
    main()
