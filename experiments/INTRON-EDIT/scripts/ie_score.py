"""INTRON-EDIT scoring (generanno env, CPU): native tool GFF -> per-record layout (M38 vip_score.convert) -> exact CDS chains mapped back to contig coordinates -> per-sample rows.
usage:
  ie_score.py convert TOOL SPECIES        tools Helixer Tiberius ANNEVO CarbonA_unf Vipsania_ft ; T2 needs no conversion
  ie_score.py rows TOOL SPECIES [--tag T] [--subset N]   -> results/rows_<TOOL>_<SPECIES>.tsv (+ whole-genome hit of the same references, panel runs)
Row: sample, set, cond, hit, junction (edited junction exactly present in some predicted gene's primary chain), ngenes (predicted genes overlapping the reference CDS span, same strand), npred."""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ie_lib as E                                           # noqa: E402
EXPS = HERE.parents[1]
sys.path.insert(0, str(EXPS / 'PANEL-P6' / 'scripts'))
sys.path.insert(0, str(EXPS / 'PANEL-STRATA' / 'scripts'))
import p6_score as S                                         # noqa: E402
import panel_strata as PS                                    # noqa: E402
import pickle                                                # noqa: E402
M29, V = S.M29, S.V
RUNS = E.OUT / 'runs'


def native_gff(tool, sp):
    if tool in ('Helixer', 'Tiberius', 'ANNEVO'):
        return E.OUT / 'native' / tool / sp / 'prediction.gff3'
    if tool == 'CarbonA_unf':
        return E.OUT / 'carbonA' / sp / 'records' / 'prediction.gff'
    if tool == 'Vipsania_ft':
        return E.OUT / 'vipsania' / sp / 'ft' / 'vipsania.gff3'
    if tool in ('Vipsania_fz', 'Vipsania_pre'):          # section 8.2 F3: frozen panel checkpoint / pretrained model, no finetuning on the windows
        return E.OUT / 'vipsania' / sp / tool.split('_')[1] / 'vipsania.gff3'
    raise KeyError(tool)


GENOME_TOOL = {'Vipsania_fz': 'Vipsania_ft'}               # whole-genome panel run of the same model (frozen = the weights of the panel ft run); others map to themselves


def run_dir(tool, sp):
    return E.OUT / 'T2' / sp if tool == 'T2' else RUNS / tool / sp


def manifest(sp, tag=''):
    return json.load(open(E.OUT / 'windows' / (sp + tag) / 'manifest.json'))


def convert(tool, sp, tag=''):
    man = manifest(sp, tag)
    names = [r['name'] for s in man['samples'] for r in s['recs'].values()]
    out = run_dir(tool, sp)
    rep = V.convert(str(native_gff(tool, sp)), out, names)
    json.dump(dict(tool=tool, species=sp, gff=str(native_gff(tool, sp)), sha256=S.sha256(native_gff(tool, sp)), n_records=len(names),
                   records_with_chains=sum(1 for v in rep.values() if v['chains']), genes=sum(v['genes'] for v in rep.values())), open(out / 'CONVERTED.json', 'w'), indent=1)
    print(tool, sp, 'converted', len(names), 'records', sum(v['genes'] for v in rep.values()), 'genes')


def gff_of(base, rec):
    return base / rec / 'prediction' / 'full_grammar.gff3'


def rows(tool, sp, tag='', subset=None):
    man = manifest(sp, tag)
    base = run_dir(tool, sp)
    ref = {}
    for c in {s['contig'] for s in man['samples']}:
        ref[c] = {r['id']: r for r in pickle.load(open(S.REFCACHE / f'ref_{c}.pkl', 'rb'))['refs']}
    gen = {}                                                  # whole-genome chains of the tool, per contig
    out = []
    samples = man['samples'][:subset] if subset else man['samples']
    for smp in samples:
        c, strand = smp['contig'], smp['strand']
        r = ref[c][smp['ref_id']]
        want = tuple((a, b) for a, b in smp['exons'])
        assert M29.key(r) == (c, strand, want), (M29.key(r), want)
        if c not in gen:
            gen[c] = PS.load_chains(GENOME_TOOL.get(tool, tool), sp, c)
        hit_genome = int(M29.key(r) in gen[c])
        k = smp['intron_idx']
        don, acc = smp['exons'][k][1], smp['exons'][k + 1][0]
        lo, hi = smp['cds_span0']
        for cond, rec in smp['recs'].items():
            name = rec['name']
            g = gff_of(base, name)
            M29.SEQ2SPECIES[name], M29.LENGTH[name] = sp, rec['len']
            pcs = [tuple(p) for p in rec['pieces']]
            hit, junc, ngen, npred = 0, 0, 0, 0
            if g.exists():
                for tx in M29.load_txs(str(g), name):
                    ex = [(a, b) for a, b, _ in tx['CDS']]
                    if sum(b - a for a, b in ex) < 96:
                        continue
                    npred += 1
                    ch = E.map_chain(pcs, ex)
                    if ch is not None and tx['strand'] == strand and ch == want:
                        hit = 1
                    # junction: consecutive exons (record coords) whose mapped end / start equal donor / acceptor
                    if tx['strand'] == strand:
                        for (a1, b1), (a2, b2) in zip(ex, ex[1:]):
                            x, y = E.map_back(pcs, b1 - 1), E.map_back(pcs, a2)
                            if x is not None and y is not None and x + 1 == don and y == acc:
                                junc = 1
                    # overlap with the reference CDS span (mapped end points; unmapped ones ignored)
                    if tx['strand'] == strand:
                        pts = [m for m in (E.map_back(pcs, ex[0][0]), E.map_back(pcs, ex[-1][1] - 1)) if m is not None]
                        if pts and min(pts) < hi and max(pts) + 1 > lo:
                            ngen += 1
            out.append((smp['id'], smp['set'], cond, hit, junc, ngen, npred, hit_genome if cond == 'WT' else ''))
    d = Path(os.environ['IE_ROWS_DIR']) if os.environ.get('IE_ROWS_DIR') else HERE.parent / 'results'     # default unchanged; section 8 runs set IE_ROWS_DIR
    d.mkdir(parents=True, exist_ok=True)
    p = d / f'rows_{tool}_{sp}{tag}.tsv'
    with open(p, 'w') as f:
        f.write('sample\tset\tcond\thit\tjunction\tngenes\tnpred\thit_genome\n')
        for x in out:
            f.write('\t'.join(map(str, x)) + '\n')
    print('wrote', p, len(out))
    return p


if __name__ == '__main__':
    a = sys.argv[1:]
    tag = a[a.index('--tag') + 1] if '--tag' in a else ''
    if a[0] == 'convert':
        convert(a[1], a[2], tag)
    elif a[0] == 'rows':
        rows(a[1], a[2], tag, int(a[a.index('--subset') + 1]) if '--subset' in a else None)
