"""协议 42 D0 的匹配协变量（ont 上跑，读 panel 元数据 + refcache + 基因组；输出 TSV）。
每条参考：CDS 长度、外显子数、基因组跨度（首 CDS 起点到末 CDS 终点）、跨度内 GC（大写基因组，只数 ACGT）、重复含量（软屏蔽基因组里跨度内小写比例）、
内含子长度中位数（CDS 之间的间隔；单外显子记空）、参考质量三项（partial 标志、无起始 M、翻译内部终止）。
"""
import pickle
import statistics
import sys
from pathlib import Path

HOME = Path.home()
OUT = HOME / 'coding-rna/data/homology_followup'
P6 = HOME / 'coding-rna/outputs/PANEL-P6'
PANEL = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
         'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']


def read_fasta(path):
    d, name, buf = {}, None, []
    for line in open(path):
        if line[0] == '>':
            if name:
                d[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    d[name] = ''.join(buf)
    return d


def main():
    for sp in PANEL:
        up = read_fasta(P6 / f'genomes/{sp}.nuclear.upper.fa')
        soft = read_fasta(P6 / f'genomes/{sp}.nuclear.fa')
        meta = {}
        for l in list(open(OUT / f'proteins/panel/{sp}.tsv'))[1:]:
            p = l.rstrip('\n').split('\t')
            meta[p[0]] = p
        rows = []
        seen = set()
        for pk in sorted((P6 / '_refcache').glob('ref_*.pkl')):
            ref = pickle.load(open(pk, 'rb'))
            if ref['species'] != sp:
                continue
            s = ref['seq']
            for r in ref['refs']:
                if r['id'] not in meta or r['id'] in seen:
                    continue
                seen.add(r['id'])
                cds = sorted((int(a), int(b)) for a, b, *_ in r['CDS'])
                a, b = cds[0][0], cds[-1][1]
                su, ss = up[s][a:b], soft[s][a:b]
                acgt = sum(su.count(c) for c in 'ACGT')
                gc = (su.count('G') + su.count('C')) / acgt if acgt else float('nan')
                rep = sum(1 for c in ss if c.islower()) / max(1, len(ss))
                introns = [cds[i + 1][0] - cds[i][1] for i in range(len(cds) - 1)]
                m = meta[r['id']]
                rows.append([sp, r['id'], r['gene_id'], s, r['strand'], len(cds), sum(y - x for x, y in cds), b - a, f'{gc:.4f}', f'{rep:.4f}',
                             '' if not introns else statistics.median(introns), m[7], m[8], m[9], m[10]])
        with open(OUT / f'covariates_{sp}.tsv', 'w') as f:
            f.write('species\tref_id\tgene_id\tseqid\tstrand\tn_exon\tcds_bp\tspan_bp\tgc\trepeat_frac\tmedian_intron\tpartial\tinternal_stop\tstarts_M\tends_stop\n')
            for r in rows:
                f.write('\t'.join(map(str, r)) + '\n')
        print(sp, len(rows), flush=True)


if __name__ == '__main__':
    main()
