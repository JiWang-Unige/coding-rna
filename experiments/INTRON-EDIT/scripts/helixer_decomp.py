"""INTRON-EDIT helixer_decomp (protocol 46 section 10.2; zero GPU).  Network-output decomposition of the edited intron, from the h5 kept by job 14733059.
  helixer_decomp.py regions              (ont, python3 stdlib)  -> $IE_OUT/mech/in/decomp_regions.json
  helixer_decomp.py probs GENOME_H5 PRED_H5 REGIONS SPECIES OUT_TSV   (inside the Helixer SIF; python3 + h5py + numpy)
  helixer_decomp.py analyse DIR_WITH_REGIONS_AND_PROBS OUT_DIR        (local, numpy)  -> helixer_decomp.json / helixer_decomp_tables.md
Regions (record coordinates; plus-strand S-set samples; conditions WT ext_4k ext_8k ext_16k sham_ins_8k):
  orig   : original (WT-present, kept after editing) bases of the edited intron           (a)
  orig_mid: orig minus 50 bp at each end (descriptive, disjoint from don/acc)
  fill   : newly inserted bases (ext_*: inside the intron; sham: in the upstream flank)      (b)
  don/acc: ORIGINAL bases of contig [donor-50, donor+50) / [acceptor-50, acceptor+50) (50 bp exon side + 50 bp intron side), mapped to the record   (c)
  far    : bases of the other + strand reference introns (primary transcripts of all genes of the contig; no CDS of any reference/isoform inside; fully in the window) whose
           contig distance to the target intron AND to the sham insertion point is > 5 kb                                        (d)
Classes (HelixerPost rater.rs): 0 intergenic, 1 UTR, 2 CDS, 3 intron; probabilities from the forward (+ strand) chunks."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
CLS = ['intergenic', 'UTR', 'CDS', 'intron']
CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']
REGIONS = ['orig', 'orig_mid', 'fill', 'don', 'acc', 'far']
FAR = 5000
NB = 50


def _map_interval(pieces, a, b):
    """contig [a, b) -> list of record intervals made of ORIGINAL bases only"""
    out = []
    for s, e, o in pieces:
        if o < 0:
            continue
        lo, hi = max(a, o), min(b, o + (e - s))
        if lo < hi:
            out.append([s + lo - o, s + hi - o])
    return out


def _merge(iv):
    iv = sorted(iv)
    m = []
    for a, b in iv:
        if m and a <= m[-1][1]:
            m[-1][1] = max(m[-1][1], b)
        else:
            m.append([a, b])
    return m


def regions():
    import pickle
    import ie_lib as E
    refs_by_contig = {}
    out = {}
    stat = {}
    for sp in E.SPECIES:
        man = json.load(open(E.OUT / 'windows' / sp / 'manifest.json'))
        for smp in man['samples']:
            if smp['strand'] != '+' or smp['set'] != 'S':
                continue
            c = smp['contig']
            if c not in refs_by_contig:
                o = pickle.load(open(E.P6 / '_refcache' / f'ref_{c}.pkl', 'rb'))
                iv = []
                for t in list(o['refs']) + list(o['isoforms']):
                    iv += [(a, b) for a, b, _ in t['CDS']]
                refs_by_contig[c] = (o['refs'], E.Merged(iv))
            refs, cdsm = refs_by_contig[c]
            w0, w1 = smp['win']
            k = smp['intron_idx']
            don, acc = smp['exons'][k][1], smp['exons'][k + 1][0]
            shp = smp['sham']['pos0']
            far = []
            for r in refs:
                if r['strand'] != '+' or r['id'] == smp['ref_id']:
                    continue
                cds = sorted((a, b) for a, b, _ in r['CDS'])
                for s, e in E.introns_of(cds):
                    if s < w0 or e > w1 or cdsm.overlaps(s, e):
                        continue
                    if max(0, max(s, don) - min(e, acc)) <= FAR or max(0, max(s, shp) - min(e, shp)) <= FAR:
                        continue
                    far.append((s, e))
            for cond in CONDS:
                rec = smp['recs'][cond]
                pcs = [tuple(p) for p in rec['pieces']]
                orig = _merge(_map_interval(pcs, don, acc))
                mid = _merge(_map_interval(pcs, don + NB, acc - NB)) if acc - don > 2 * NB else []
                fill = [[s, e] for s, e, o in pcs if o < 0]
                dn = _merge(_map_interval(pcs, don - NB, don + NB))
                ac = _merge(_map_interval(pcs, acc - NB, acc + NB))
                fr = _merge([x for s, e in far for x in _map_interval(pcs, s, e)])
                # far bases must also be > 5 kb (record coordinates) from any inserted piece
                if fill:
                    fr = [x for x in fr if all(x[1] <= f[0] - FAR or x[0] >= f[1] + FAR for f in fill)]
                out[rec['name']] = dict(sp=sp, sample=smp['id'], set='S', cond=cond, rlen=rec['len'],
                                        orig=orig, orig_mid=mid, fill=fill if cond != 'WT' else [], don=dn, acc=ac, far=fr)
            stat[smp['id']] = len(far)
    d = E.OUT / 'mech' / 'in'
    json.dump(out, open(d / 'decomp_regions.json', 'w'))
    n_far = sum(1 for v in out.values() if v['cond'] == 'WT' and v['far'])
    print(len(out), 'records;', 'samples with far introns', n_far, 'of', len(stat), '; total far introns/sample mean', sum(stat.values()) / len(stat))


def probs(argv):
    import h5py
    import numpy as np
    gh, ph, rg, sp, out_tsv = argv
    R = {k: v for k, v in json.load(open(rg)).items() if v['sp'] == sp}
    G, P = h5py.File(gh, 'r'), h5py.File(ph, 'r')
    ids = [x.decode() for x in G['data/seqids'][:]]
    se = G['data/start_ends'][:]
    pred = P['predictions']
    arr = {n: np.full((v['rlen'], 4), np.nan, dtype=np.float32) for n, v in R.items()}
    for i, (name, (s, e)) in enumerate(zip(ids, se)):
        if name in arr and s < e:
            arr[name][s:e] = pred[i, :e - s, :].astype(np.float32)
    cols = ['name', 'sp', 'sample', 'set', 'cond', 'region', 'n', 'nan'] + ['p_' + c for c in CLS] + ['am_' + c for c in CLS]
    with open(out_tsv, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for n in sorted(R):
            v, a = R[n], arr[n]
            for rname in REGIONS:
                iv = v[rname]
                if not iv:
                    continue
                x = np.concatenate([a[s:e] for s, e in iv])
                nn = int(np.isnan(x[:, 0]).sum())
                x = x[~np.isnan(x[:, 0])]
                if len(x) == 0:
                    continue
                am = np.bincount(np.argmax(x, axis=1), minlength=4) / len(x)
                f.write('\t'.join(map(str, [n, sp, v['sample'], v['set'], v['cond'], rname, len(x), nn] + [float(m) for m in x.mean(0)] + [float(m) for m in am])) + '\n')
    print('decomp probs', sp, len(R))


# ---------------------------------------------------------------------------------------------------------------------------------------
def analyse(argv):
    import numpy as np
    d, outd = Path(argv[0]), Path(argv[1])
    outd.mkdir(parents=True, exist_ok=True)
    B, SEED = 2000, 0
    SPECIES = ['hakea_prostrata', 'akebia_trifoliata', 'zizania_latifolia', 'dryas_octopetala']
    rows = []
    for sp in SPECIES:
        L = open(d / f'decomp_probs_{sp}.tsv').read().splitlines()
        h = L[0].split('\t')
        rows += [dict(zip(h, l.split('\t'))) for l in L[1:]]
    num = ['p_' + c for c in CLS] + ['am_' + c for c in CLS]
    for r in rows:
        for k in num:
            r[k] = float(r[k])
        r['n'] = int(r['n'])
    reg = json.load(open(d / 'decomp_regions.json'))
    samples = {}
    for v in reg.values():
        samples.setdefault(v['sp'], set()).add(v['sample'])
    spids = {sp: sorted(samples[sp]) for sp in SPECIES}
    tab = {}
    for r in rows:
        tab.setdefault((r['cond'], r['region']), {})[(r['sp'], r['sample'])] = r
    # records per cell as (sp, sample) -> row; macro mean over records, species-stratified paired bootstrap
    rng = np.random.default_rng(SEED)
    idx = {sp: rng.integers(0, len(v), (B, len(v))) for sp, v in spids.items()}

    def boot(vecs):
        """vecs {sp: array over spids[sp] (nan = undefined)} -> (est, lo, hi, n)"""
        pt_n = sum(np.nansum(vecs[sp]) for sp in SPECIES)
        pt_d = sum((~np.isnan(vecs[sp])).sum() for sp in SPECIES)
        if pt_d == 0:
            return None
        bn = sum(np.nansum(vecs[sp][idx[sp]], axis=1) for sp in SPECIES)
        bd = sum((~np.isnan(vecs[sp][idx[sp]])).sum(1) for sp in SPECIES)
        ok = bd > 0
        bt = bn[ok] / bd[ok]
        return dict(est=float(pt_n / pt_d), lo=float(np.percentile(bt, 2.5)), hi=float(np.percentile(bt, 97.5)), n=int(pt_d))

    def vec(cond, region, k, mask=None):
        cell = tab.get((cond, region), {})
        out = {}
        for sp in SPECIES:
            out[sp] = np.array([cell[(sp, s)][k] if (sp, s) in cell else np.nan for s in spids[sp]])
        return out

    metrics = ['p_intron', 'am_intron', 'am_intergenic', 'am_CDS', 'am_UTR', 'p_intergenic']
    res = dict(cells={}, diffs={})
    for cond in CONDS:
        for region in REGIONS:
            if (cond, region) not in tab:
                continue
            c = {}
            for k in metrics + ['am_CDS', 'am_UTR']:
                b = boot(vec(cond, region, k))
                if b:
                    c[k] = b
            c['n_records'] = len(tab[(cond, region)])
            c['median_bases'] = float(np.median([r['n'] for r in tab[(cond, region)].values()]))
            res['cells'][f'{cond}/{region}'] = c
    pairs = [('ext_4k', 'WT'), ('ext_8k', 'WT'), ('ext_16k', 'WT'), ('sham_ins_8k', 'WT'), ('ext_8k', 'sham_ins_8k')]
    for a, b in pairs:
        for region in ['orig', 'orig_mid', 'don', 'acc', 'far']:
            if (a, region) not in tab or (b, region) not in tab:
                continue
            for k in metrics:
                va, vb = vec(a, region, k), vec(b, region, k)
                dv = {sp: va[sp] - vb[sp] for sp in SPECIES}
                r = boot(dv)
                if r:
                    res['diffs'][f'{a}-{b}/{region}/{k}'] = r
    json.dump(res, open(outd / 'helixer_decomp.json', 'w'), indent=1)
    # tables
    f = lambda x: f"{100 * x['est']:.1f} [{100 * x['lo']:.1f}, {100 * x['hi']:.1f}]"
    g = lambda x: f"{x['est']:.3f} [{x['lo']:.3f}, {x['hi']:.3f}]"
    T = ['# Helixer 网络输出分解（协议 46 §10.2；+ 链 S 集，h5 来自 ±20 kb 窗口、64,152 bp 子序列）\n']
    T.append('记录宏平均，物种内重抽样的样本级 bootstrap（2,000 次，seed 0）95% CI；argmax 与 P 来自 + 链 forward chunk；区域定义见 helixer_decomp.py 文件头。\n')
    for region in REGIONS:
        T.append(f'\n## 区域 {region}\n')
        T.append('| 条件 | 记录数 | 中位碱基数 | P(intron) | argmax intron % | argmax intergenic % | argmax CDS % | argmax UTR % |')
        T.append('|---|---|---|---|---|---|---|---|')
        for cond in CONDS:
            c = res['cells'].get(f'{cond}/{region}')
            if not c:
                continue
            T.append(f"| {cond} | {c['n_records']} | {c['median_bases']:.0f} | {g(c['p_intron'])} | {f(c['am_intron'])} | {f(c['am_intergenic'])} | {f(c['am_CDS'])} | {f(c['am_UTR'])} |")
    T.append('\n## 配对差（百分点；仅 P(intron) 为概率差）\n')
    T.append('| 比较 | 区域 | n | ΔP(intron) | Δargmax intron (pp) | Δargmax intergenic (pp) |')
    T.append('|---|---|---|---|---|---|')
    for a, b in pairs:
        for region in ['orig', 'orig_mid', 'don', 'acc', 'far']:
            p = res['diffs'].get(f'{a}-{b}/{region}/p_intron')
            if not p:
                continue
            ai, ag = res['diffs'][f'{a}-{b}/{region}/am_intron'], res['diffs'][f'{a}-{b}/{region}/am_intergenic']
            T.append(f"| {a} − {b} | {region} | {p['n']} | {g(p)} | {f(ai)} | {f(ag)} |")
    open(outd / 'helixer_decomp_tables.md', 'w').write('\n'.join(T) + '\n')
    print('\n'.join(T))


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'regions':
        regions()
    elif m == 'probs':
        probs(sys.argv[2:])
    elif m == 'analyse':
        analyse(sys.argv[2:])
