"""D1 的源结构：拟南芥 / 水稻 train_primary 蛋白对应的 CDS（从 RefSeq GFF），输出 JSON {protein_id: {strand, seqid, cds:[[a,b,phase]...]}}（0 基半开，转录方向无关，按坐标升序）。
ont 上跑；只读。
"""
import json
import sys
from pathlib import Path

HOME = Path.home()
R = HOME / 'coding-rna/data/homology_followup'
GFF = {'arabidopsis_thaliana': HOME / 'coding-rna/data/m1_screen/arabidopsis_thaliana/reference.gff3',
       'oryza_sativa': HOME / 'coding-rna/data/m1_screen/oryza_sativa/reference.full.gff3'}


def main():
    out = {}
    for sp, gff in GFF.items():
        want = {l[1:].split()[0].split('|', 1)[1] for l in open(R / f'proteins/train_primary/{sp}.faa') if l[0] == '>'}
        d = {}
        for line in open(gff):
            if line[0] == '#':
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9 or p[2] != 'CDS':
                continue
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            q = at.get('protein_id')
            if q in want:
                e = d.setdefault(q, dict(strand=p[6], seqid=p[0], cds=[]))
                e['cds'].append([int(p[3]) - 1, int(p[4]), p[7]])
        for q in d:
            d[q]['cds'].sort()
        out[sp] = d
        print(sp, len(want), len(d))
    json.dump(out, open(R / 'src_structures.json', 'w'))


if __name__ == '__main__':
    main()
