"""All 10 M34 species, eligible training-contig genes: window_excluded = >=1 overlapping grid cell missing from gene_cells; bases_never_shown =
CDS-span bases outside every gene_cells cell.  usage (ont): python m34_longgene_audit_allspecies.py <out.json>"""
import json, os, sys
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'm34_longgene_audit.py')).read().split("LEG = {")[0]
out_path = sys.argv[1]
sys.argv = sys.argv[:1] + ['', '']
exec(src)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m34_common as C
tab = C.species_table()
out = {}
for key, sp in tab.items():
    tr = set(sp['train'])
    rows = [json.loads(l) for l in open(C.CATALOG / key / 'transcripts.jsonl')]
    el = [t for t in rows if t['eligible'] and t['seqid'] in tr]
    L = sp['lengths']
    win = [t for t in el if len(cells_all(t['span'], L[t['seqid']])) > len(cells_m30(t['span'], L[t['seqid']]))]
    unc = [(t['id'], t['span'][1]-t['span'][0], uncovered(t['span'], cells_m30(t['span'], L[t['seqid']]))) for t in el if uncovered(t['span'], cells_m30(t['span'], L[t['seqid']]))]
    out[key] = dict(eligible_train=len(el), window_excluded=len(win), bases_never_shown=len(unc), uncovered=unc,
                    span_ge_24576=sum(t['span'][1]-t['span'][0] >= 24576 for t in el))
    print(key, out[key]['eligible_train'], out[key]['window_excluded'], out[key]['bases_never_shown'], out[key]['span_ge_24576'], unc[:5], flush=True)
json.dump(out, open(out_path, 'w'), indent=1)
