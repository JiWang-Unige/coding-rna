"""TESTSET2 derived inputs (CPU only, no model):  same code paths as the panel, re-pointed by ts2_common.
  prep     panel_prep.prepare     -> prepared/<key>/{genome.fa, reference.gff3, lengths.json, splits.json}   (report 25 §3 main-sequence rule)
  stats    panel_prep.stats       -> prepared/<key>/reference_stats.json  (frozen ruler, M34 Labeler)  + protocol 40 §4 Q5 check
  genomes  p6_genomes.build       -> genomes/<key>.nuclear.fa (soft-masked) / .nuclear.upper.fa + genomes_manifest.json   (report 31 §1.3)
  refcache M26 CDS-assessable primary references, the p6_score.build_reference_panel code path -> refcache/ref_<seq>.pkl + refcache_counts.json
usage (ont):  nice -n 19 ~/envs/generanno/bin/python ts2_prep.py prep|stats|genomes|refcache [key ...]
"""
import json
import pickle
import sys
import time

import ts2_common as T
import panel_prep as PPrep
import p6_genomes as G


def q5(key):
    """protocol 40 §4 Q5 (reference annotation only)"""
    sp = json.load(open(T.PREP / key / 'splits.json'))
    st = json.load(open(T.PREP / key / 'reference_stats.json'))
    pc_kept = sp['gene_biotypes'].get('protein_coding', 0)
    pc_all = pc_kept + sp['dropped_annotated_genes']          # dropped genes are counted over all biotypes -> conservative (lower) kept fraction
    single = int(st['exon_count_hist'].get('1', 0))
    r = dict(kept_pc_fraction=pc_kept / max(pc_all, 1), assessable_fraction=st['cds_assessable_references'] / max(st['coding_genes_parsed'], 1),
             nonstandard_splice=st['nonstandard_splice_fraction'], single_exon_fraction=single / max(st['cds_assessable_references'], 1))
    r['pass'] = dict(kept_pc=r['kept_pc_fraction'] >= 0.85, assessable=r['assessable_fraction'] >= 0.90, splice=r['nonstandard_splice'] <= 0.05,
                     single_exon=r['single_exon_fraction'] <= 0.30)
    r['PASS'] = all(r['pass'].values())
    return r


def refcache(key):
    sys.path.insert(0, str(T.EXP / 'M30-HOLDOUT-ADAPT' / 'scripts'))
    import m30_common as M
    M29 = M.register()
    C = M29.C
    T.REFCACHE.mkdir(parents=True, exist_ok=True)
    lens = {k: int(v) for k, v in json.load(open(T.PREP / key / 'lengths.json')).items()}
    n = 0
    for seq, length in lens.items():
        p = T.REFCACHE / f'ref_{seq}.pkl'
        if not p.exists():                                   # body identical to p6_score.build_reference_panel (path -> testset2)
            path = T.PREP / key
            sequences = C.M.read_allowed(path / 'genome.fa', {seq: length})
            coding = C.S.E.parse_annotation(path / 'reference.gff3', {seq: length}, protein_coding_only=True)
            annotation = C.S.E.parse_annotation(path / 'reference.gff3', {seq: length})
            with (path / 'reference.gff3').open() as handle:
                _, _, raw_cds, _ = C.P.raw_features(handle, seq)
            refs, isoforms = C.select_reference(coding, raw_cds, sequences)
            genes = [(g['start'], g['end']) for g in annotation['genes'].values()]
            p.write_bytes(pickle.dumps(dict(seq=seq, species=key, length=length, refs=refs, isoforms=isoforms, gene_spans=genes, annotation=annotation), protocol=4))
        n += len(pickle.loads(p.read_bytes())['refs'])
    st = json.load(open(T.PREP / key / 'reference_stats.json'))['cds_assessable_references']
    return dict(refs=n, reference_stats=st, equal=n == st)


def main():
    cmd, keys = sys.argv[1], sys.argv[2:]
    rows = T.species()
    keys = keys or list(rows)
    T.PREP.mkdir(parents=True, exist_ok=True)
    if cmd == 'genomes':
        T.GENOMES.mkdir(parents=True, exist_ok=True)
        mp = T.GENOMES / 'genomes_manifest.json'
        man = json.load(open(mp)) if mp.exists() else {}
    res = {}
    for k in keys:
        t0 = time.time()
        if cmd == 'prep':
            PPrep.prepare(k, rows[k])
        elif cmd == 'stats':
            PPrep.stats(k)
            res[k] = q5(k)
            print(k, 'Q5', json.dumps(res[k]), flush=True)
        elif cmd == 'genomes':
            man[k] = G.build(k)
            man[k]['build_seconds'] = round(time.time() - t0, 1)
            json.dump(man, open(mp, 'w'), indent=1)
            r = man[k]
            print(f"{k}: {r['n_sequences']} seqs {r['total_bp']:,} bp main {r['main_sequences']}/{r['main_bp']:,} soft-masked {r['soft_masked_fraction']}", flush=True)
        elif cmd == 'refcache':
            res[k] = refcache(k)
            print(k, 'refcache', json.dumps(res[k]), flush=True)
        else:
            raise SystemExit(__doc__)
    if cmd in ('stats', 'refcache'):
        p = T.TS2 / f'{cmd}_summary.json'
        old = json.load(open(p)) if p.exists() else {}
        old.update(res)
        json.dump(old, open(p, 'w'), indent=1)
    print('TS2_PREP_DONE', cmd, flush=True)


if __name__ == '__main__':
    main()
