"""Report 43: cross-tool panel stratification (descriptive; criteria fixed in docs/review_20261016/43 §3 before any result).
Reads the PANEL-P6 converted predictions (runs/<tool>/<sp>/<contig>/prediction/full_grammar.gff3; T2 from p6_common.T2_PANEL) with the P6 scoring path
(m30_score.load_gff_chains cds96=True, exact CDS chain vs _refcache references), classifies every reference gene per tool with long_gene_strata.classify.
usage (ont, generanno python): panel_strata.py <out_dir> [--procs 4]
"""
import glob
import gzip
import json
import pickle
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPS = HERE.parents[1]
sys.path.insert(0, str(EXPS / 'PANEL-P6' / 'scripts'))
sys.path.insert(0, str(EXPS / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import p6_common as P                                    # noqa: E402
import m30_common as M30                                 # noqa: E402,F401
import m29_common as M29                                 # noqa: E402
import m29_r4_error_types as R4                          # noqa: E402

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
TOOLS = ['T2', 'Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'CarbonA_filt', 'Vipsania_ft', 'Vipsania_pre', 'T2_post_tau1']
MIN_BP = R4.MIN_BP


def classify(r, k, Er, pred_idx, preds, ref_index, iso_keys):          # verbatim from experiments/C3-CALIB/scripts/long_gene_strata.py
    if k in preds:
        return 'hit'
    if len(Er) < 2:
        return 'single_exon_miss'
    strand = r['strand']
    lo, hi = Er[0][0], Er[-1][1]
    cands = [(R4.ov_bp(c['exons'], Er), c) for c in pred_idx.query(strand, lo, hi)]
    cands = [(o, c) for o, c in cands if o > 0]
    if any(c['key'] in iso_keys and c['key'] != k for o, c in cands):
        return 'other_isoform'
    if not cands:
        other = '-' if strand == '+' else '+'
        oc = [c for c in pred_idx.query(other, lo, hi) if R4.ov_bp(c['exons'], Er) > 0]
        return 'wrong_strand_only' if oc else 'absent_no_call'
    cands.sort(key=lambda x: -x[0])
    best = cands[0][1]
    others = [x for x in ref_index.query(strand, best['exons'][0][0], best['exons'][-1][1]) if x['id'] != r['id'] and R4.ov_bp(x['exons'], best['exons']) >= MIN_BP]
    if others:
        return 'merge'
    if len([c for o, c in cands if o >= MIN_BP]) >= 2:
        return 'split'
    return R4.classify_local(Er, best['exons'], strand)[0]


def gff_for(tool, sp, contig):
    if tool == 'T2':
        return P.T2_PANEL / sp / contig / 'prediction' / 'full_grammar.gff3'
    return P.RUNS / tool / sp / contig / 'prediction' / 'full_grammar.gff3'


def load_chains(tool, sp, contig):
    """-> {key: dict(key, strand, exons)} (CDS >= 96 bp, unique exact chains)"""
    out = {}
    if tool == 'T2_post_tau1':
        d = P.OUT.parent / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2' / sp / 'tau1'
        for st in '+-':
            for g in json.load(open(d / f'{contig}_{st}.json'))['genes']:
                ex = [(int(a), int(b)) for a, b in g['exons']]
                if sum(b - a for a, b in ex) >= 96:
                    k = (contig, st, tuple(ex))
                    out.setdefault(k, dict(key=k, strand=st, exons=ex))
        return out
    p = gff_for(tool, sp, contig)
    assert p.exists(), p
    for tx in M29.load_txs(str(p), contig):
        ex = [(a, b) for a, b, _ in tx['CDS']]
        if sum(b - a for a, b in ex) >= 96:
            k = M29.key(tx)
            out.setdefault(k, dict(key=k, strand=tx['strand'], exons=ex))
    return out


def do_species(sp):
    rows, counts = [], {t: [0, 0, 0] for t in TOOLS}                  # rows: (contig, nex, span, longest_intron, cds_bp, [cat per tool])
    for s in P.lengths(sp):
        ref = pickle.load(open(P.OUT / '_refcache' / f'ref_{s}.pkl', 'rb'))
        M29.SEQ2SPECIES[s], M29.LENGTH[s] = sp, ref['length']
        chains = {t: load_chains(t, sp, s) for t in TOOLS}
        idx = {t: R4.Index(list(chains[t].values())) for t in TOOLS}
        iso = defaultdict(set)
        for t in ref['isoforms']:
            iso[t['gene_id']].add(M29.key(t))
        ref_index = R4.Index([dict(strand=t['strand'], exons=[(a, b) for a, b, _ in t['CDS']], id=t['id']) for t in ref['refs']])
        refkeys = {M29.key(r) for r in ref['refs']}
        for t in TOOLS:
            counts[t][0] += sum(1 for k in chains[t] if k in refkeys)
            counts[t][1] += len(chains[t])
            counts[t][2] += len(refkeys)
        for r in ref['refs']:
            k = M29.key(r)
            Er = [(a, b) for a, b, _ in r['CDS']]
            cats = [classify(r, k, Er, idx[t], chains[t], ref_index, iso[r['gene_id']]) for t in TOOLS]
            li = max((Er[i + 1][0] - Er[i][1] for i in range(len(Er) - 1)), default=0)
            rows.append((s, len(Er), Er[-1][1] - Er[0][0], li, sum(b - a for a, b in Er), cats))
        print(sp, s, 'done', len(rows), flush=True)
    return sp, rows, counts


def main():
    out = Path(sys.argv[1])
    procs = int(sys.argv[sys.argv.index('--procs') + 1]) if '--procs' in sys.argv else 4
    out.mkdir(parents=True, exist_ok=True)
    with Pool(min(procs, 4)) as pool:
        res = pool.map(do_species, CORE10, chunksize=1)
    allrows = {sp: rows for sp, rows, _ in res}
    counts = {sp: {t: dict(tp=c[0], pred=c[1], ref=c[2]) for t, c in cnt.items()} for sp, _, cnt in res}
    with gzip.open(out / 'rows.json.gz', 'wt') as f:
        json.dump(dict(tools=TOOLS, species=CORE10, rows=allrows, counts=counts), f)
    print('wrote', out / 'rows.json.gz')


if __name__ == '__main__':
    main()
