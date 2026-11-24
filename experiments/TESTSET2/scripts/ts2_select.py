"""TESTSET2: mechanical species selection of the new pre-specified independent plant test set (protocol docs/review_20261016/40 §2-§5).
Stdlib only; network = NCBI Datasets v2 public API; no model, no genome download.

usage:  python3 -I ts2_select.py fetch     # pull the NCBI pool + taxonomy into results/ncbi_cache/ (dated)
        python3 -I ts2_select.py select    # apply E1-E4, Q1-Q4, tiers, slots, ranking -> results/{candidates.tsv, selection.json}
"""
import gzip
import json
import random
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent / 'results'
CACHE = RES / 'ncbi_cache'
API = 'https://api.ncbi.nlm.nih.gov/datasets/v2'
SEED = 20261125
EMBRYOPHYTA = 3193
TH_DATE, CARBON_DATE = '2026-05-01', '2026-02-23'
# clade taxids (names are verified against NCBI in `fetch`, see CLADES_CHECK)
CLADES = dict(Liliopsida=4447, commelinids=4734, Poales=38820, eudicotyledons=71240, rosids=71275, fabids=91835, asterids=71274, lamiids=91888,
              Magnoliopsida=3398, Acrogymnospermae=1437180, Polypodiopsida=241806,
              Amborellales=261009, Nymphaeales=261007, Austrobaileyales=82956, Magnoliidae=232347, Chloranthales=261008, Ceratophyllales=91811)
# slot B is defined positively (protocol §5: ANA grade, magnoliids, Chloranthales, Ceratophyllales): NCBI's lineage places Ranunculales/Proteales directly under
# Mesangiospermae without 'eudicotyledons', so "Magnoliopsida minus eudicotyledons" would wrongly put basal eudicots into B.
B_CLADES = ('Amborellales', 'Nymphaeales', 'Austrobaileyales', 'Magnoliidae', 'Chloranthales', 'Ceratophyllales')
SLOTS = ['M1', 'M2', 'M3', 'R1', 'R2', 'T1', 'T2', 'E', 'B', 'X']
TOOLS = ['tiberius', 'helixer', 'annevo_paper', 'plantgeneann', 'genecad', 'vipsania', 'carbon_a']


def get(url, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'testset2-selector/1.0', 'Accept': 'application/json'})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as e:                      # noqa: BLE001
            if i == tries - 1:
                raise
            time.sleep(3 * (i + 1))
            print('retry', url[:120], e, file=sys.stderr)


def paged(url):
    out, tok = [], None
    while True:
        u = url + (('&page_token=' + urllib.parse.quote(tok)) if tok else '')
        d = get(u)
        out += d.get('reports', [])
        tok = d.get('next_page_token')
        if not tok:
            return out, d.get('total_count')
        time.sleep(0.4)


def tax_reports(keys):
    """taxonomy dataset_report for taxids or names, in batches"""
    res = {}
    keys = list(dict.fromkeys(str(k) for k in keys))
    for i in range(0, len(keys), 50):
        batch = keys[i:i + 50]
        try:
            reps = get(f"{API}/taxonomy/taxon/{urllib.parse.quote(','.join(batch))}/dataset_report?page_size=1000", tries=2).get('reports', [])
        except Exception:                                          # noqa: BLE001  one bad name fails the batch -> one by one
            reps = []
            for k in batch:
                try:
                    reps += get(f"{API}/taxonomy/taxon/{urllib.parse.quote(k)}/dataset_report", tries=2).get('reports', [])
                except Exception as e:                             # noqa: BLE001
                    print('taxonomy failed', k, e, file=sys.stderr)
        for r in reps:
            q = r.get('query', [None])[0]
            if 'taxonomy' in r:
                res[q] = r['taxonomy']
            else:
                res[q] = None
        time.sleep(0.4)
    return res


def cmd_fetch():
    CACHE.mkdir(parents=True, exist_ok=True)
    base = f"{API}/genome/taxon/{EMBRYOPHYTA}/dataset_report?page_size=1000&filters.assembly_version=all_assemblies"
    ann, n_ann = paged(base + '&filters.has_annotation=true')
    ref, n_ref = paged(base + '&filters.assembly_source=refseq')
    print('annotated assemblies', len(ann), n_ann, '| refseq assemblies', len(ref), n_ref)
    lists = json.load(open(HERE / 'ts2_exposure_lists.json'))
    names = sorted({s for v in lists.values() for s in v.get('species', [])} | {g for v in lists.values() for g in v.get('genera', [])})
    taxids = sorted({r['organism']['tax_id'] for r in ann + ref})
    tx = tax_reports(taxids)
    tn = tax_reports(names)
    cl = tax_reports(list(CLADES.values()))
    meta = dict(query_date=date.today().isoformat(), query_time=time.strftime('%Y-%m-%dT%H:%M:%S%z'), annotated_url=base + '&filters.has_annotation=true',
                refseq_url=base + '&filters.assembly_source=refseq', n_annotated=len(ann), n_refseq=len(ref),
                clades_check={k: (cl.get(str(v)) or {}).get('current_scientific_name', {}).get('name') for k, v in CLADES.items()})
    json.dump(dict(meta=meta, annotated=ann, refseq=ref, tax_by_id=tx, tax_by_name=tn), gzip.open(CACHE / 'pool.json.gz', 'wt'))
    print(json.dumps(meta, indent=1))
    unresolved = [n for n in names if not tn.get(n)]
    print('unresolved exposure names:', unresolved)


# ----------------------------------------------------------------------------------------------------------------------------------
def species_of(t):
    c = (t or {}).get('classification', {})
    return c.get('species', {}).get('id') or t.get('tax_id'), c.get('species', {}).get('name') or t.get('current_scientific_name', {}).get('name')


def genus_of(t):
    return (t or {}).get('classification', {}).get('genus', {}).get('id')


def slot_of(t):
    p = set(t.get('parents', [])) | {t.get('tax_id')}
    C = CLADES
    if C['Liliopsida'] in p:
        if C['Poales'] in p:
            return 'M1'
        return 'M2' if C['commelinids'] in p else 'M3'
    if C['rosids'] in p:
        return 'R1' if C['fabids'] in p else 'R2'
    if C['asterids'] in p:
        return 'T1' if C['lamiids'] in p else 'T2'
    if any(C[b] in p for b in B_CLADES):
        return 'B'
    if C['Magnoliopsida'] in p:
        return 'E'                                    # remaining eudicots (Ranunculales, Proteales, Caryophyllales, Saxifragales, ...)
    if C['Acrogymnospermae'] in p or C['Polypodiopsida'] in p:
        return 'X'
    return None


def ann_date(r):
    a = r.get('annotation_info', {})
    return a.get('release_date') or r.get('assembly_info', {}).get('release_date')


def cmd_select():
    D = json.load(gzip.open(CACHE / 'pool.json.gz', 'rt'))
    meta, tx, tn = D['meta'], D['tax_by_id'], D['tax_by_name']
    lists = json.load(open(HERE / 'ts2_exposure_lists.json'))

    def sp_set(key):
        out = set()
        for n in lists[key].get('species', []):
            t = tn.get(n)
            if t:
                out.add(species_of(t)[0])
        return out

    def gen_set(key):
        out = set()
        for n in lists[key].get('species', []) + lists[key].get('genera', []):
            t = tn.get(n)
            if t:
                out.add(genus_of(t) if t.get('rank') != 'GENUS' else t['tax_id'])
        return out

    # species-level first dates over every annotated assembly (GCF + GCA, all versions)
    first_ann, first_gcf = {}, {}
    for r in D['annotated'] + D['refseq']:
        t = tx.get(str(r['organism']['tax_id']))
        if not t:
            continue
        s = species_of(t)[0]
        d = ann_date(r)
        if d and r.get('annotation_info'):
            first_ann[s] = min(first_ann.get(s, '9999'), d)
        if r['accession'].startswith('GCF_') and d:
            first_gcf[s] = min(first_gcf.get(s, '9999'), d)
    carbon_sp = {s for s, d in first_gcf.items() if d < CARBON_DATE}
    carbon_gen = {genus_of(tx[str(r['organism']['tax_id'])]) for r in D['refseq'] if str(r['organism']['tax_id']) in tx
                  and species_of(tx[str(r['organism']['tax_id'])])[0] in carbon_sp}
    E1s, E1g = sp_set('E1_project'), gen_set('E1_project')
    E2g = gen_set('E2_plantcad2')
    tool_sp = {'tiberius': sp_set('E3_tiberius'), 'helixer': sp_set('E3_helixer'), 'annevo_paper': sp_set('E3_annevo_paper'),
               'plantgeneann': sp_set('E3_plantgeneann'), 'genecad': sp_set('E3_genecad'), 'vipsania': sp_set('E3_vipsania'), 'carbon_a': carbon_sp}
    tool_gen = {'tiberius': gen_set('E3_tiberius'), 'helixer': gen_set('E3_helixer'), 'annevo_paper': gen_set('E3_annevo_paper'),
                'plantgeneann': gen_set('E3_plantgeneann'), 'genecad': gen_set('E3_genecad'), 'vipsania': gen_set('E3_vipsania'), 'carbon_a': carbon_gen}
    test_sp = {k: sp_set(k) for k in lists if k.startswith('T_')}

    cands, reasons = [], Counter()
    for r in D['annotated']:
        ai, an, st = r.get('assembly_info', {}), r.get('annotation_info', {}), r.get('assembly_stats', {})
        t = tx.get(str(r['organism']['tax_id']))
        if not t:
            reasons['no taxonomy'] += 1
            continue
        s, sname = species_of(t)
        g = genus_of(t)
        gname = t.get('classification', {}).get('genus', {}).get('name')
        cl = t.get('classification', {})
        pcg = (an.get('stats', {}).get('gene_counts', {}) or {}).get('protein_coding')
        tot = int(st.get('total_sequence_length', 0) or 0)
        busco = (an.get('busco') or {}).get('complete')
        src = 'RefSeq' if r['accession'].startswith('GCF_') else 'GenBank'
        slot = slot_of(t)
        row = dict(accession=r['accession'], assembly_name=ai.get('assembly_name'), organism=r['organism']['organism_name'], species_taxid=s, species=sname,
                   genus=gname, family=cl.get('family', {}).get('name'), order=cl.get('order', {}).get('name'), order_id=cl.get('order', {}).get('id'), slot=slot,
                   source=src, level=ai.get('assembly_level'), status=ai.get('assembly_status'), assembly_type=ai.get('assembly_type'),
                   diploid_role=ai.get('diploid_role'), assembly_date=ai.get('release_date'), submitter=ai.get('submitter'),
                   annotation_name=an.get('name'), annotation_date=ann_date(r), annotation_provider=an.get('provider'), annotation_method=an.get('method'),
                   pcg=pcg, total_bp=tot, contig_n50=st.get('contig_n50'), busco_complete=busco, busco_lineage=(an.get('busco') or {}).get('busco_lineage'),
                   first_annotation_species=first_ann.get(s), first_gcf_species=first_gcf.get(s),
                   paired=r.get('paired_accession'))
        # ---- exclusion, first failing rule ----
        why = None
        if s in E1s or g in E1g:
            why = 'E1 project species/genus'
        elif g in E2g:
            why = 'E2 PlantCAD2 genus'
        else:
            hit = [k for k, v in tool_sp.items() if s in v]
            if hit:
                why = 'E3 ' + ','.join(hit)
        if not why:
            if slot is None:
                why = 'no slot (not angiosperm/gymnosperm/fern)'
            elif ai.get('assembly_status') != 'current':
                why = 'Q1 not current'
            elif ai.get('assembly_level') not in ('Chromosome', 'Complete Genome'):
                why = 'Q1 not chromosome-level'
            elif (ai.get('diploid_role') or '').lower().startswith('alternate') or 'alternate' in (ai.get('assembly_type') or '').lower():
                why = 'Q1 alternate haplotype'
            elif not pcg or not (15000 <= pcg <= 60000):
                why = f'Q2 protein-coding genes {pcg}'
            elif tot > (5.0e9 if slot == 'X' else 3.0e9):
                why = 'Q3 size'
            elif (st.get('contig_n50') or 0) < 1_000_000:
                why = 'Q4 contig N50 < 1 Mb'
            elif src == 'RefSeq' and (busco is None or busco < 0.90):
                why = f'Q4 RefSeq BUSCO {busco}'
        row['exclusion'] = why or ''
        fa = first_ann.get(s, '9999')
        if src == 'RefSeq':
            tier = 'A' if fa >= TH_DATE else ('C' if fa >= CARBON_DATE else 'D*')
            # D*: RefSeq annotation but the species already had an (GenBank) annotation before 2026-02-23 -> not a time hold-out; protocol §3 has no
            # tier for it; ranked like D (source hold-out only) and listed as a rule gap in protocol §9.
        else:
            tier = 'B' if fa >= TH_DATE else 'D'
        row['tier'] = tier
        row['genus_exposure'] = [k for k in TOOLS if g in tool_gen[k]]
        row['n_genus_exposure'] = len(row['genus_exposure'])
        row['in_tool_test'] = [k for k, v in test_sp.items() if s in v]
        reasons[why or 'PASS'] += 1
        cands.append(row)

    # one assembly per species: RefSeq first, newer annotation, larger contig N50
    ok = [c for c in cands if not c['exclusion']]
    best = {}
    for c in sorted(ok, key=lambda c: (c['source'] != 'RefSeq', '' if not c['annotation_date'] else ''.join(chr(255 - ord(x)) for x in c['annotation_date']), -(c['contig_n50'] or 0))):
        best.setdefault(c['species_taxid'], c)
    for c in ok:
        if best[c['species_taxid']] is not c:
            c['exclusion'] = 'duplicate assembly of species (not preferred)'
    rng = random.Random(SEED)
    sp_rows = sorted(best.values(), key=lambda c: c['species_taxid'])
    for c in sp_rows:                       # one random draw per species, in taxid order -> deterministic tie-break key
        c['tiebreak'] = rng.random()
    tier_rank = {'A': 0, 'B': 1, 'C': 2, 'D': 3, 'D*': 3}
    key = lambda c: (tier_rank[c['tier']], c['n_genus_exposure'], bool(c['in_tool_test']), c['total_bp'], c['tiebreak'])
    by_slot = defaultdict(list)
    for c in sp_rows:
        by_slot[c['slot']].append(c)
    chosen, used_orders, selection = [], set(), {}
    for sl in SLOTS:
        ranked = sorted(by_slot.get(sl, []), key=key)
        eligible = [c for c in ranked if c['order_id'] not in used_orders]
        pick = eligible[0] if eligible else None
        if pick:
            used_orders.add(pick['order_id'])
            chosen.append(pick)
        selection[sl] = dict(pick=pick['accession'] if pick else None, species=pick['species'] if pick else None,
                             reserves=[dict(accession=c['accession'], species=c['species'], tier=c['tier'], order=c['order']) for c in eligible[1:4]],
                             n_candidates=len(ranked), ranked_top10=[(c['species'], c['accession'], c['tier'], c['n_genus_exposure'], round(c['total_bp'] / 1e6, 1)) for c in ranked[:10]])
    RES.mkdir(parents=True, exist_ok=True)
    cols = ['slot', 'tier', 'species', 'species_taxid', 'accession', 'assembly_name', 'source', 'level', 'assembly_date', 'annotation_name', 'annotation_date',
            'annotation_provider', 'first_annotation_species', 'first_gcf_species', 'pcg', 'total_bp', 'contig_n50', 'busco_complete', 'busco_lineage', 'genus',
            'family', 'order', 'n_genus_exposure', 'genus_exposure', 'in_tool_test', 'exclusion', 'submitter']
    with open(RES / 'candidates.tsv', 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for c in sorted(cands, key=lambda c: (c['exclusion'] != '', c['slot'] or 'Z', key(c) if not c['exclusion'] else (9,), c['species'] or '')):
            f.write('\t'.join(str(c.get(k, '')) if not isinstance(c.get(k), list) else ','.join(c[k]) for k in cols) + '\n')
    out = dict(meta=meta, seed=SEED, th_date=TH_DATE, carbon_date=CARBON_DATE, exclusion_counts=dict(reasons), n_species_passing=len(sp_rows),
               slots=selection, chosen=chosen, carbon_a_inferred_species=len(carbon_sp))
    json.dump(out, open(RES / 'selection.json', 'w'), indent=1, default=str)
    print(json.dumps(dict(reasons), indent=1))
    for sl in SLOTS:
        s = selection[sl]
        print(sl, s['n_candidates'], '->', s['species'], s['pick'], '| top:', s['ranked_top10'][:5])


if __name__ == '__main__':
    {'fetch': cmd_fetch, 'select': cmd_select}[sys.argv[1]]()
