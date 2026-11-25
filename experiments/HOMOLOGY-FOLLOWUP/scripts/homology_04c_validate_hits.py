"""D0 的命中口径验证：用 04b 的解析函数在整个面板上重算 T2 / ANNEVO 的精确 CDS 链 F1，与 P6 面板表（report 31）对比。无需标签。"""
import glob, pickle, sys
from pathlib import Path
import homology_04b_d0 as D
R = Path.home() / 'c3-data'
tab = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open('/Users/jiwang/Desktop/coding-rna-reorg/experiments/PANEL-P6/results/p6_panel_table.tsv')}
for sp in D.PANEL:
    refs, t2, an = set(), set(), set()
    for pk in sorted((R / 'PANEL-P6/_refcache').glob('ref_*.pkl')):
        ref = pickle.load(open(pk, 'rb'))
        if ref['species'] != sp: continue
        s = ref['seq']
        for r in ref['refs']:
            ex = tuple(sorted((int(a), int(b)) for a, b, *_ in r['CDS']))
            if sum(b - a for a, b in ex) >= 96: refs.add((s, r['strand'], ex))
        t2 |= D.chains_from_t2(R / 'M34-NTV2-SCALEUP/panel/post_T2', sp, s)
        an |= D.chains_from_gff(R / f'HOMOLOGY-FOLLOWUP/annevo/{sp}/{s}/prediction/full_grammar.gff3', s)
    f = lambda p: round(100 * 2 * len(refs & p) / (len(refs) + len(p)), 2)
    print(sp, len(refs), 'T2', f(t2), 'table', tab[sp][1], 'ANNEVO', f(an), 'table', tab[sp][4], flush=True)
