"""PANEL-ALTREF step 2: score every existing panel prediction against the panel reference (R1, _refcache) and against the second annotation (R2) on the identical sequences.
Reference construction for R2 = PANEL-P6 build_reference_panel (M29 build_reference + common_ruler.select_reference, CDS>=96 bp in load_chains) pointed at the altref prepared dir.
No tool is re-run.  usage (ont, generanno python): altref_score.py <key> <altref_prepared_dir> <out_json>
"""
import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPS = HERE.parents[1]
sys.path.insert(0, str(EXPS / 'PANEL-P6' / 'scripts'))
sys.path.insert(0, str(EXPS / 'PANEL-STRATA' / 'scripts'))
import p6_score as PS                                     # noqa: E402  (registers the panel contigs, patches M29.build_reference)
import panel_strata as ST                                 # noqa: E402
P, M29, PC = PS.P, PS.M29, PS.PC


def build_ref_alt(seq, key, path, cache):
    p = cache / f'ref_{seq}.pkl'
    if p.exists():
        return pickle.loads(p.read_bytes())
    C, length = M29.C, M29.LENGTH[seq]
    sequences = C.M.read_allowed(path / 'genome.fa', {seq: length})
    coding = C.S.E.parse_annotation(path / 'reference.gff3', {seq: length}, protein_coding_only=True)
    annotation = C.S.E.parse_annotation(path / 'reference.gff3', {seq: length})
    with (path / 'reference.gff3').open() as handle:
        _, _, raw_cds, _ = C.P.raw_features(handle, seq)
    refs, isoforms = C.select_reference(coding, raw_cds, sequences)
    obj = dict(seq=seq, species=key, refs=refs, isoforms=isoforms, length=length)
    cache.mkdir(parents=True, exist_ok=True)
    p.write_bytes(pickle.dumps(obj, protocol=4))
    return obj


def f1(tp, pred, ref):
    return 200 * tp / max(pred + ref, 1)


def main():
    key, alt, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    tools = [t for t in ST.TOOLS if t != 'T2_post_tau1']
    contigs = list(P.lengths(key))
    res = dict(key=key, tools=tools, per_contig={}, totals={})
    tot = {t: dict(R1=[0, 0, 0], R2=[0, 0, 0]) for t in tools}
    rr = dict(inter=0, r1=0, r2=0)
    for s in contigs:
        r1 = pickle.load(open(P.OUT / '_refcache' / f'ref_{s}.pkl', 'rb'))
        M29.SEQ2SPECIES[s], M29.LENGTH[s] = key, r1['length']
        r2 = build_ref_alt(s, key, alt, alt / '_refcache')
        k1 = {M29.key(r) for r in r1['refs']}
        k2 = {M29.key(r) for r in r2['refs']}
        rr['inter'] += len(k1 & k2); rr['r1'] += len(k1); rr['r2'] += len(k2)
        for t in tools:
            ch = ST.load_chains(t, key, s)
            for nm, ks in (('R1', k1), ('R2', k2)):
                a = tot[t][nm]
                a[0] += sum(1 for k in ch if k in ks); a[1] += len(ch); a[2] += len(ks)
        print(key, s, len(k1), len(k2), len(k1 & k2), flush=True)
    res['totals'] = {t: {nm: dict(tp=v[0], pred=v[1], ref=v[2], F1=f1(*v), precision=100 * v[0] / max(v[1], 1), recall=100 * v[0] / max(v[2], 1)) for nm, v in d.items()} for t, d in tot.items()}
    res['ref_vs_ref'] = dict(rr, F1_sym=f1(rr['inter'], rr['r1'], rr['r2']), R2_as_pred_vs_R1_precision=100 * rr['inter'] / max(rr['r2'], 1), recall=100 * rr['inter'] / max(rr['r1'], 1))
    json.dump(res, open(out, 'w'), indent=1)
    print('wrote', out)


main()
