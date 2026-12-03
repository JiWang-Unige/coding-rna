"""INTRON-EDIT audit (protocol 46 section 10.3 ii): edit validity for the discovery (4 species) and confirmation (2 species, _C and _W45) windows.  Tool independent.
usage (ont, generanno python): audit_edits.py OUT_DIR [ROWS_DIR_CONFIRM] [ROWS_DIR_DISCOVERY]
For every edited record (not WT):
  nbhd   : the 100 bp around the donor-side and acceptor-side boundary of the edited intron ([b-50, b+50), contig coordinates, b = end of exon k / start of exon k+1) -
           (1) every base is present in the record and equals the WT record base at the same contig position ('same'),
           (2) the 100 bp are contiguous in the record, i.e. no inserted / deleted base inside the neighbourhood ('contig').  Insertions into introns shorter than 100 bp (midpoint
           insertion, L0 // 2 < 50) necessarily violate (2) although the original bases stay unchanged; these are counted and the main contrast is re-estimated without them.
  cds    : every CDS base of the target gene present and equal to WT.
  junction: every record position where adjacent pieces are not contiguous in the contig (edit junctions).  Window = record [J-10, J+10).  New candidate splice dinucleotide =
           the junction-spanning dinucleotide (record bases J-1, J) is GT (donor-like) or AG (acceptor-like); additionally any GT / AG start inside the window, and a GT ... AG pair
           (GT upstream of an AG, both inside the window).  Baseline = fraction of GT / AG among all dinucleotides of the WT window of the same sample.
Plus (confirm rows given): sham8 - ext8 contrast per tool in the strata 'insertion >= 50 bp from both boundaries' vs 'inside the +-50 bp neighbourhood'; and ext_8k failure among WT-hit samples
by presence of a junction-spanning GT/AG."""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_lib as E                                              # noqa: E402

NB = 50
W = 10
DISC = [(sp, E.OUT / 'windows' / sp) for sp in E.SPECIES]
CONF = [(f'{sp}{tag}', E.HOME / 'coding-rna' / 'outputs' / 'INTRON-EDIT_CONFIRM' / 'windows' / f'{sp}{tag}') for sp in ('eschscholzia_californica', 'themeda_triandra') for tag in ('_C', '_W45')]


def rec_map(pieces):
    """sorted list of (rec_start, rec_end, orig_start) of ORIGINAL pieces; returns dict-like lookup function contig -> record position"""
    P = [(s, e, o) for s, e, o in pieces if o >= 0]
    P.sort(key=lambda x: x[2])
    return P


def lookup(P, q):
    import bisect
    i = bisect.bisect_right([p[2] for p in P], q) - 1
    if i >= 0:
        s, e, o = P[i]
        if o <= q < o + (e - s):
            return s + q - o
    return None


def audit_dir(name, d):
    man = json.load(open(d / 'manifest.json'))
    names = {r['name'] for s in man['samples'] for r in s['recs'].values()}
    seqs = E.read_fasta_subset(d / 'records.fa', names)
    out = []
    for smp in man['samples']:
        recs = smp['recs']
        wt = seqs[recs['WT']['name']]
        w0 = recs['WT']['pieces'][0][2]
        k = smp['intron_idx']
        don, acc = smp['exons'][k][1], smp['exons'][k + 1][0]
        L0 = acc - don
        cds_pos = [(a, b) for a, b in smp['exons']]
        # WT dinucleotide baseline
        dn = [wt[i:i + 2].upper() for i in range(len(wt) - 1)]
        base = np.mean([x in ('GT', 'AG') for x in dn])
        baseGT, baseAG = np.mean([x == 'GT' for x in dn]), np.mean([x == 'AG' for x in dn])
        for cond, r in recs.items():
            if cond == 'WT':
                continue
            seq = seqs[r['name']]
            pcs = [tuple(p) for p in r['pieces']]
            P = rec_map(pcs)
            row = dict(set=name, species=smp['species'], sample=smp['id'], set_type=smp['set'], cond=cond, L0=L0)
            # nbhd
            same, contig, missing = True, True, 0
            for b in (don, acc):
                rp = [lookup(P, q) for q in range(b - NB, b + NB)]
                if any(x is None for x in rp):
                    missing += sum(1 for x in rp if x is None)
                    same = False
                    contig = False
                    continue
                if any(rp[i + 1] != rp[i] + 1 for i in range(len(rp) - 1)):
                    contig = False
                for q, x in zip(range(b - NB, b + NB), rp):
                    if seq[x] != wt[q - w0]:
                        same = False
            row.update(nbhd_same=same, nbhd_contig=contig, nbhd_missing=missing)
            # cds
            ok = True
            for a, b in cds_pos:
                for q in range(a, b):
                    x = lookup(P, q)
                    if x is None or seq[x] != wt[q - w0]:
                        ok = False
                        break
                if not ok:
                    break
            row['cds_same'] = ok
            # junctions
            J = []
            for (s1, e1, o1), (s2, e2, o2) in zip(pcs, pcs[1:]):
                if o1 >= 0 and o2 >= 0 and o2 == o1 + (e1 - s1):
                    continue
                J.append(s2)
            jr = []
            for j in J:
                a, b = j - W, j + W
                if a < 0 or b > len(seq):
                    continue
                win = seq[a:b].upper()
                span = seq[j - 1:j + 1].upper()
                gts = [i for i in range(len(win) - 1) if win[i:i + 2] == 'GT']
                ags = [i for i in range(len(win) - 1) if win[i:i + 2] == 'AG']
                pair = any(g + 2 <= x for g in gts for x in ags)
                jr.append(dict(span=span, span_gt=span == 'GT', span_ag=span == 'AG', n_gt=len(gts), n_ag=len(ags), pair=pair))
            row.update(n_junctions=len(jr), junctions=jr, base_gt_ag=float(base), base_gt=float(baseGT), base_ag=float(baseAG))
            out.append(row)
    return out


def main():
    outd = Path(sys.argv[1])
    outd.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, d in DISC + CONF:
        rows += audit_dir(name, d)
        print('done', name, len(rows), flush=True)
    json.dump(rows, open(outd / 'edit_audit_rows.json', 'w'))
    summ = {}
    by = defaultdict(list)
    for r in rows:
        grp = 'discovery' if r['set'] in E.SPECIES else ('confirm_C' if r['set'].endswith('_C') else 'confirm_W45')
        by[(grp, r['set_type'], r['cond'])].append(r)
    for (grp, st, cond), L in sorted(by.items()):
        J = [j for r in L for j in r['junctions']]
        nj = len(J)
        samples_gt_ag = sum(1 for r in L if any(j['span_gt'] or j['span_ag'] for j in r['junctions']))
        summ[f'{grp}/{st}/{cond}'] = dict(
            n_records=len(L), cds_same=sum(r['cds_same'] for r in L), nbhd_same=sum(r['nbhd_same'] for r in L), nbhd_contig=sum(r['nbhd_contig'] for r in L),
            nbhd_not_contig_L0_lt100=sum(1 for r in L if not r['nbhd_contig'] and r['L0'] < 100), nbhd_not_contig_L0_ge100=sum(1 for r in L if not r['nbhd_contig'] and r['L0'] >= 100),
            n_junctions=nj, span_gt=sum(j['span_gt'] for j in J), span_ag=sum(j['span_ag'] for j in J), span_gt_or_ag=sum(j['span_gt'] or j['span_ag'] for j in J),
            window_has_gt=sum(j['n_gt'] > 0 for j in J), window_has_ag=sum(j['n_ag'] > 0 for j in J), window_pair_gt_ag=sum(j['pair'] for j in J),
            samples_with_span_gt_or_ag=samples_gt_ag, baseline_gt_or_ag=float(np.mean([r['base_gt_ag'] for r in L])), baseline_gt=float(np.mean([r['base_gt'] for r in L])), baseline_ag=float(np.mean([r['base_ag'] for r in L])),
            mean_L0=float(np.mean([r['L0'] for r in L])))
    json.dump(summ, open(outd / 'edit_audit_summary.json', 'w'), indent=1)
    T = ['| 数据 | 集 | 条件 | 记录 | CDS 逐碱基相同 | ±50 bp 原碱基相同 | ±50 bp 连续无编辑 | 其中不连续（内含子 <100 bp / ≥100 bp） | 连接点数 | 跨连接点 GT（%） | AG（%） | GT 或 AG（%） | 基线 GT 或 AG（%） | ±10 窗内 GT…AG 对（%） |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for k, v in summ.items():
        g, st, c = k.split('/')
        nj = v['n_junctions']
        pc = lambda x: f"{100 * x / nj:.1f}" if nj else '-'
        T.append(f"| {g} | {st} | {c} | {v['n_records']} | {v['cds_same']} | {v['nbhd_same']} | {v['nbhd_contig']} | {v['nbhd_not_contig_L0_lt100']} / {v['nbhd_not_contig_L0_ge100']} | {nj} | {pc(v['span_gt'])} | {pc(v['span_ag'])} | "
                 f"{pc(v['span_gt_or_ag'])} | {100 * v['baseline_gt_or_ag']:.1f} | {pc(v['window_pair_gt_ag'])} |")
    open(outd / 'edit_audit_table.md', 'w').write('\n'.join(T) + '\n')
    print('\n'.join(T))
    # ---- stratified contrast + GT/AG vs failure (confirm and discovery S, from rows)
    if len(sys.argv) > 2:
        strat = {}
        info = {}
        for r in rows:
            if r['set_type'] == 'S':
                info[(r['set'], r['sample'], r['cond'])] = r
        for grp, rdir, sets, tag_of in (('confirm', Path(sys.argv[2]), [('eschscholzia_californica_C', 'eschscholzia_californica'), ('themeda_triandra_C', 'themeda_triandra')], lambda t: '_W45' if t == 'Helixer' else '_C'),
                                        ('discovery', Path(sys.argv[3]) if len(sys.argv) > 3 else None, [(sp, sp) for sp in E.SPECIES], lambda t: '')):
            if rdir is None:
                continue
            for tool in ('Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'Vipsania_ft', 'T2'):
                hit = {}
                for key, sp in sets:
                    p = rdir / f'rows_{tool}_{sp}{tag_of(tool)}.tsv'
                    if not p.exists():
                        break
                    for l in open(p).read().splitlines()[1:]:
                        f = l.split('\t')
                        if f[1] == 'S':
                            hit[(key if grp == 'confirm' else sp, f[0], f[2])] = int(f[3])
                else:
                    ks = sorted({(a, b) for a, b, c in hit if all((a, b, cc) in hit for cc in ('WT', 'ext_8k', 'sham_ins_8k'))})
                    res = {}
                    for sname, pick in (('insertion>=50bp_from_boundaries', lambda r: r['L0'] // 2 >= NB and r['L0'] - r['L0'] // 2 >= NB), ('insertion_within_50bp', lambda r: not (r['L0'] // 2 >= NB and r['L0'] - r['L0'] // 2 >= NB)), ('all', lambda r: True)):
                        sel = [(a, b) for a, b in ks if pick(info[(a, b, 'ext_8k')])]
                        if not sel:
                            continue
                        d = np.array([hit[(a, b, 'sham_ins_8k')] - hit[(a, b, 'ext_8k')] for a, b in sel], dtype=float)
                        rng = np.random.default_rng(0)
                        m = d[rng.integers(0, len(d), (2000, len(d)))].mean(1)
                        res[sname] = dict(n=len(d), point=float(d.mean()), lo=float(np.percentile(m, 2.5)), hi=float(np.percentile(m, 97.5)))
                    # failure vs spanning GT/AG among WT-hit samples
                    g = {True: [0, 0], False: [0, 0]}
                    for a, b in ks:
                        if hit[(a, b, 'WT')] != 1:
                            continue
                        r = info[(a, b, 'ext_8k')]
                        has = any(j['span_gt'] or j['span_ag'] for j in r['junctions'])
                        g[has][0] += 1
                        g[has][1] += 1 - hit[(a, b, 'ext_8k')]
                    res['ext8_failure_among_WT_hit_by_spanGTAG'] = {('with_spanGTAG' if k_ else 'without'): dict(n=v[0], failed=v[1], rate=(v[1] / v[0] if v[0] else None)) for k_, v in g.items()}
                    strat[f'{grp}/{tool}'] = res
        json.dump(strat, open(outd / 'edit_audit_strata.json', 'w'), indent=1)
        T = ['| 数据 | 工具 | 全部 sham8−ext8 (pp) | 插入点距两端 ≥ 50 bp | 插入点在 ±50 bp 邻域内 | ext_8k 失败率（WT 命中者）：跨连接点出现 GT/AG vs 无 |', '|---|---|---|---|---|---|']
        f = lambda x: f"{100 * x['point']:+.1f} [{100 * x['lo']:.1f}, {100 * x['hi']:.1f}] (n={x['n']})" if x else '-'
        for k, v in strat.items():
            g_, t_ = k.split('/')
            fl = v['ext8_failure_among_WT_hit_by_spanGTAG']
            fs = ' vs '.join(f"{fl[x]['failed']}/{fl[x]['n']}" if fl[x]['n'] else '-' for x in ('with_spanGTAG', 'without'))
            T.append(f"| {g_} | {t_} | {f(v.get('all'))} | {f(v.get('insertion>=50bp_from_boundaries'))} | {f(v.get('insertion_within_50bp'))} | {fs} |")
        open(outd / 'edit_audit_strata.md', 'w').write('\n'.join(T) + '\n')
        print('\n'.join(T))


if __name__ == '__main__':
    main()
