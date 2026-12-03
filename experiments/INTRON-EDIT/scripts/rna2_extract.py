"""Protocol 46 §10.1 (R2), stage 1 (ont, generanno python): akebia reference introns with coordinates + 7-tool junction hits.
Same junction key / hit definition as experiments/PANEL-STRATA/scripts/rna_support.py (key = (strand, exon_i end, exon_{i+1} start), CDS introns of the M26 main transcript).
usage: rna2_extract.py <species> <out.json.gz>
"""
import gzip, json, pickle, sys
from pathlib import Path
EXPS = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EXPS / 'PANEL-STRATA' / 'scripts'))
import panel_strata as PS            # noqa: E402
TOOLS = ['T2', 'Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'Vipsania_ft', 'Vipsania_pre']
sp, outp = sys.argv[1], sys.argv[2]
P, M29 = PS.P, PS.M29
rows = []
for s in P.lengths(sp):
    ref = pickle.load(open(P.OUT / '_refcache' / f'ref_{s}.pkl', 'rb'))
    M29.SEQ2SPECIES[s], M29.LENGTH[s] = sp, ref['length']
    jset = {}
    for t in TOOLS:
        J = set()
        for c in PS.load_chains(t, sp, s).values():
            ex = sorted(c['exons'])
            for i in range(len(ex) - 1):
                J.add((c['strand'], ex[i][1], ex[i + 1][0]))
        jset[t] = J
    for r in ref['refs']:
        Er = sorted((a, b) for a, b, _ in r['CDS'])
        if len(Er) < 2:
            continue
        st = r['strand']
        iv = [(st, Er[i][1], Er[i + 1][0]) for i in range(len(Er) - 1)]
        rows.append(dict(contig=s, id=r['id'], strand=st, introns=[[a, b] for _, a, b in iv], il=[b - a for _, a, b in iv],
                         t={t: [1 if x in jset[t] else 0 for x in iv] for t in TOOLS}))
json.dump(dict(species=sp, tools=TOOLS, rows=rows), gzip.open(outp, 'wt'))
print('wrote', outp, len(rows), 'genes', sum(len(r['il']) for r in rows), 'introns')
