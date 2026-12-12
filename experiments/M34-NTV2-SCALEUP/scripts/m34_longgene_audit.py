"""M34 gene-first sampler coverage audit (CPU, reads ont catalogs + GFF).  Counts transcripts whose CDS span is not fully covered by
the (<=5) gene-first cells of `m34_common.gene_cells` (M30 rule), i.e. bases that a gene-first draw can never show for that gene.
usage (ont): python m34_longgene_audit.py ~/coding-rna <out.json>   (legacy species; reproduces the 28,469 CDS parents of the Codex audit)"""
import bisect, json, sys
from collections import defaultdict
W, S = 24576, 12288
def starts(L):
    if L <= W: return [0]
    v = list(range(0, L - W + 1, S))
    if v[-1] != L - W: v.append(L - W)
    return v
def cells_m30(span, L):
    st = starts(L); cells = [(a, min(L, a + W)) for a in st]
    i = bisect.bisect_right(st, span[0]) - 1
    return [(a, b) for a, b in cells[max(0, i - 2):min(len(cells), i + 3)] if a < span[1] and b > span[0]]
def cells_all(span, L):
    st = starts(L); cells = [(a, min(L, a + W)) for a in st]
    return [(a, b) for a, b in cells if a < span[1] and b > span[0]]
def uncovered(span, cells):
    # bp of [s,e) not inside union(cells); cells sorted, overlapping
    s, e = span; cur = s; miss = 0
    for a, b in sorted(cells):
        if a > cur: miss += min(a, e) - cur; cur = min(a, e)
        cur = max(cur, min(b, e))
    return miss + max(0, e - cur)
LEG = {'arabidopsis_thaliana': ['NC_003070.9', 'NC_003076.8'], 'oryza_sativa': ['NC_089043.1', 'NC_089046.1']}
root = sys.argv[1]
out = {}
for sp, train in LEG.items():
    summ = json.load(open(f'{root}/data/m34_train/catalog/{sp}/summary.json'))
    L = summ['contigs']
    rows = [json.loads(l) for l in open(f'{root}/data/m34_train/catalog/{sp}/transcripts.jsonl')]
    res = dict(catalog_transcripts=len(rows))
    for label, sel in (('eligible_train', lambda t: t['eligible'] and t['seqid'] in train), ('all_catalog_train', lambda t: t['seqid'] in train)):
        ts = [t for t in rows if sel(t)]
        aff = []
        for t in ts:
            c = cells_m30(t['span'], L[t['seqid']])
            m = uncovered(t['span'], c)
            if m:
                aff.append(dict(id=t['id'], gene=t['gene_id'], span_bp=t['span'][1] - t['span'][0], uncovered_bp=m, n_cells_m30=len(c),
                                n_cells_all=len(cells_all(t['span'], L[t['seqid']])), strand=t['strand'], eligible=t['eligible']))
            assert not uncovered(t['span'], cells_all(t['span'], L[t['seqid']]))
        spans = sorted(t['span'][1] - t['span'][0] for t in ts)
        res[label] = dict(n=len(ts), affected=len(aff), affected_list=aff, max_span=spans[-1] if spans else None,
                          n_span_ge_24576=sum(x >= 24576 for x in spans), n_span_ge_36864=sum(x >= 36864 for x in spans))
    # raw GFF: mRNA (CDS parents) on training contigs, CDS span per parent
    cds = defaultdict(lambda: [10**12, -1, None, None])
    for line in open(f'{root}/data/m1_screen/{sp}/reference.gff3'):
        if line[0] == '#': continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9 or p[2] != 'CDS' or p[0] not in train: continue
        par = [x[7:] for x in p[8].split(';') if x.startswith('Parent=')][0]
        r = cds[par]; r[0] = min(r[0], int(p[3]) - 1); r[1] = max(r[1], int(p[4])); r[2] = p[0]; r[3] = p[6]
    aff = [dict(id=k, span_bp=v[1] - v[0], uncovered_bp=uncovered((v[0], v[1]), cells_m30((v[0], v[1]), L[v[2]])), contig=v[2])
           for k, v in cds.items() if uncovered((v[0], v[1]), cells_m30((v[0], v[1]), L[v[2]]))]
    res['gff_cds_parents_train'] = dict(n=len(cds), affected=len(aff), affected_list=aff,
                                        n_span_ge_36864=sum(v[1] - v[0] >= 36864 for v in cds.values()))
    out[sp] = res
tot = {k: sum(out[s][k]['n'] for s in out) for k in ('eligible_train', 'all_catalog_train', 'gff_cds_parents_train')}
taff = {k: sum(out[s][k]['affected'] for s in out) for k in tot}
out['_total'] = dict(n=tot, affected=taff)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
print(json.dumps(out['_total']))
for s in LEG:
    for k in ('eligible_train', 'all_catalog_train', 'gff_cds_parents_train'):
        print(s, k, out[s][k]['n'], out[s][k]['affected'], [(a['id'], a['span_bp'], a['uncovered_bp']) for a in out[s][k]['affected_list']])
