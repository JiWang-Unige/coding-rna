"""INTRON-EDIT helixer_mech_cls (protocol 46 section 7.7; reading fixed before computing).
  helixer_mech_cls.py intervals   (ont, python3.12)      -> $IE_OUT/mech/in/regions.json  (edited intron, filler pieces, ref exons k / k+1 in RECORD coordinates)
  helixer_mech_cls.py probs GENOME_H5 PRED_H5 REGIONS SPECIES OUT_TSV     (inside the Helixer SIF; python3 + h5py + numpy): four-class mean probability / argmax fractions per region
  helixer_mech_cls.py analyse     (ont, generanno env)    -> results/helixer_mech_cls.json, results/helixer_mech_cls_tables.md  (aggregation + failure classification)
Classes (HelixerPost rater.rs): 0 Intergenic, 1 UTR, 2 Coding, 3 Intron."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
CLS = ['intergenic', 'UTR', 'CDS', 'intron']


def intervals():
    import ie_lib as E
    from helixer_mech_subset import rec_of
    iv = json.load(open(E.OUT / 'mech' / 'in' / 'intervals.json'))
    out = {}
    for sp in E.SPECIES:
        man = json.load(open(E.OUT / 'windows' / sp / 'manifest.json'))
        for smp in man['samples']:
            if smp['strand'] != '+':
                continue
            k = smp['intron_idx']
            ex = smp['exons']
            for cond, rec in smp['recs'].items():
                if rec['name'] not in iv:
                    continue
                pcs = [tuple(p) for p in rec['pieces']]
                v = iv[rec['name']]
                fill = [[s, e] for s, e, o in pcs if o < 0]
                ek, ek1 = [rec_of(pcs, ex[k][0]), rec_of(pcs, ex[k][1] - 1) + 1], [rec_of(pcs, ex[k + 1][0]), rec_of(pcs, ex[k + 1][1] - 1) + 1]
                out[rec['name']] = dict(sp=sp, sample=smp['id'], set=smp['set'], cond=cond, rlen=rec['len'], istart=v['istart'], iend=v['iend'], tlo=v['tlo'], thi=v['thi'],
                                        fill=fill if cond != 'WT' and not cond.startswith('short') else [], exk=ek, exk1=ek1)
    json.dump(out, open(E.OUT / 'mech' / 'in' / 'regions.json', 'w'))
    print(len(out), 'records; with filler', sum(1 for v in out.values() if v['fill']))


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
    cols = ['name', 'sp', 'sample', 'set', 'cond', 'region', 'n'] + ['p_' + c for c in CLS] + ['am_' + c for c in CLS]
    with open(out_tsv, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for n in sorted(R):
            v, a = R[n], arr[n]
            regs = {'int200': a[v['istart'] + 200:v['iend'] - 200], 'int20': a[v['istart'] + 20:v['iend'] - 20]}
            if v['fill']:
                regs['fill'] = np.concatenate([a[s:e] for s, e in v['fill']])
            for rname, x in regs.items():
                if len(x) == 0:
                    continue
                am = np.bincount(np.argmax(x, axis=1), minlength=4) / len(x)
                f.write('\t'.join(map(str, [n, sp, v['sample'], v['set'], v['cond'], rname, len(x)] + [float(m) for m in x.mean(0)] + [float(m) for m in am])) + '\n')
    print('cls probs', sp, len(R))


# ---------------------------------------------------------------------------------------------------------------------------------------
def analyse():
    import numpy as np
    import ie_score as SC
    import ie_lib as E
    M29, V = SC.M29, SC.V
    RES = HERE.parent / 'results'
    MECH = E.OUT / 'mech'
    SPECIES = E.SPECIES
    reg = json.load(open(MECH / 'in' / 'regions.json'))
    B, SEED = 2000, 0
    # ---- 7.7.1
    rows = []
    for sp in SPECIES:
        L = open(MECH / 'out' / sp / 'cls_probs.tsv').read().splitlines()
        h = L[0].split('\t')
        rows += [dict(zip(h, l.split('\t'))) for l in L[1:]]
    num = ['p_' + c for c in CLS] + ['am_' + c for c in CLS]
    for r in rows:
        for k in num:
            r[k] = float(r[k])
        r['n'] = int(r['n'])
    groups = {}
    for r in rows:
        groups.setdefault((r['set'], r['cond'], r['region']), {})[(r['sp'], r['sample'])] = r
    samples = {}
    for v in reg.values():
        samples.setdefault((v['set'], v['sp']), set()).add(v['sample'])
    probs = {}
    for (sset, cond, region), d in sorted(groups.items()):
        rng = np.random.default_rng(SEED)
        spids = {sp: sorted(samples[(sset, sp)]) for sp in SPECIES}
        idx = {sp: rng.integers(0, len(v), (B, len(v))) for sp, v in spids.items()}
        cell = dict(n_records=len(d))
        for k in num:
            vec = {sp: np.array([d[(sp, s)][k] if (sp, s) in d else np.nan for s in spids[sp]]) for sp in SPECIES}
            pt = sum(np.nansum(vec[sp]) for sp in SPECIES) / sum((~np.isnan(vec[sp])).sum() for sp in SPECIES)
            bn = sum(np.nansum(vec[sp][idx[sp]], axis=1) for sp in SPECIES)
            bd = sum((~np.isnan(vec[sp][idx[sp]])).sum(1) for sp in SPECIES)
            ok = bd > 0
            bt = bn[ok] / bd[ok]
            cell[k] = dict(est=float(pt), lo=float(np.percentile(bt, 2.5)), hi=float(np.percentile(bt, 97.5)))
        probs[f'{sset}/{cond}/{region}'] = cell
    # ---- 7.7.2 failure classification
    def classify(sp, name, v):
        g = SC.gff_of(MECH / 'runs' / 'edge_0.1' / sp, name)
        txs = []
        if g.exists():
            M29.SEQ2SPECIES[name], M29.LENGTH[name] = sp, v['rlen']
            for tx in M29.load_txs(str(g), name):
                ex = sorted((a, b) for a, b, _ in tx['CDS'])
                if sum(b - a for a, b in ex) >= 96:
                    txs.append((tx['strand'], ex))
        ov = lambda a, b, x, y: a < y and x < b            # noqa: E731
        fill = v['fill']
        cov_k = {i for i, (st, ex) in enumerate(txs) if st == '+' and any(ov(a, b, *v['exk']) for a, b in ex)}
        cov_k1 = {i for i, (st, ex) in enumerate(txs) if st == '+' and any(ov(a, b, *v['exk1']) for a, b in ex)}
        if any(ov(a, b, s, e) for st, ex in txs for a, b in ex for s, e in fill):
            sub = 'split_two_genes' if (cov_k and cov_k1 and not (cov_k & cov_k1)) else ('single_gene_both_flanks' if cov_k & cov_k1 else ('one_flank' if (cov_k or cov_k1) else 'no_flank'))
            return 'a:' + sub, txs
        if cov_k and cov_k1:
            return ('c' if cov_k & cov_k1 else 'b'), txs
        if cov_k or cov_k1:
            return 'd', txs
        return 'e', txs

    FL = ['edge', 'sample', 'species', 'set', 'cond', 'tj', 'left', 'right', 'other_hit', 'other_n', 'ngenes', 'nall', 'off_target', 'hit']
    rowsj = [dict(zip(FL, l.split('\t'))) for l in open(RES / 'helixer_mech_rows.tsv').read().splitlines()[1:]]
    fails = {}
    tjmap = {}
    for r in rowsj:
        if r['edge'] == '0.1' and r['set'] == 'S':
            tjmap[(r['sample'], r['cond'])] = int(r['tj'])
    names = {(v['sample'], v['cond']): n for n, v in reg.items()}
    cls = {}
    for cond in ['ext_8k', 'sham_ins_8k', 'ext_4k', 'ext_16k', 'WT']:
        cnt = {k: [] for k in 'abcde'}
        tot = 0
        subc = {}
        for (smp, c), tj in sorted(tjmap.items()):
            if c != cond:
                continue
            tot += 1
            if tj:
                continue
            n = names[(smp, c)]
            v = reg[n]
            k, txs = classify(v['sp'], n, v)
            sub = k[2:] if k.startswith('a:') else None
            k = k[0]
            if sub:
                subc.setdefault(sub, 0)
                subc[sub] += 1
            gl = [f"{st}:{ex[0][0]}-{ex[-1][1]}({len(ex)}ex)" for st, ex in txs if ex[0][0] < v['thi'] + 2000 and ex[-1][1] > v['tlo'] - 2000]
            cnt[k].append(dict(record=n, intron=[v['istart'], v['iend']], fill=v['fill'], genes_near_target=gl[:6]))
        nf = sum(len(x) for x in cnt.values())
        cls[cond] = dict(n_samples=tot, n_fail=nf, a_substructure=subc, counts={k: len(x) for k, x in cnt.items()}, pct={k: round(100 * len(x) / nf, 1) if nf else None for k, x in cnt.items()},
                         examples={k: x[:3] for k, x in cnt.items()})
    # ---- reading
    def pc(key, kk):
        c = probs[key]
        return c[kk]['est']
    e8, sh = 'S/ext_8k/fill', 'S/sham_ins_8k/fill'
    cdsutr = lambda key: pc(key, 'am_CDS') + pc(key, 'am_UTR')      # noqa: E731
    f8 = cls['ext_8k']
    ab = (f8['counts']['a'] + f8['counts']['b']) / f8['n_fail'] if f8['n_fail'] else 0
    diff = 100 * (cdsutr(e8) - cdsutr(sh))
    intron_dom = pc(e8, 'am_intron') > 0.5 and pc(e8, 'am_intron') == max(pc(e8, 'am_' + c) for c in CLS)
    bmaj = f8['counts']['b'] > 0.5 * f8['n_fail']
    verdict = ('network reads filler as coding/transcribed' if (ab >= 0.6 and diff >= 10) else
               ('HMM/post-processing length cost' if (bmaj and intron_dom) else 'neither prewritten reading satisfied; descriptive'))
    reading = dict(ab_fraction=round(ab, 3), cds_utr_argmax_diff_pp_ext8k_minus_sham_fill=round(diff, 2), ext8k_fill_intron_argmax_dominant=bool(intron_dom), b_majority=bool(bmaj), verdict=verdict)
    R = dict(probs=probs, classes=cls, reading=reading, B=B, seed=SEED)
    json.dump(R, open(RES / 'helixer_mech_cls.json', 'w'), indent=1)
    # ---- markdown
    def f(x):
        return f"{x['est']:.3f} [{x['lo']:.3f}, {x['hi']:.3f}]"
    o = ['# INTRON-EDIT 四类概率与失败样本分类（协议 46 §7.7；事后分析）\n', '+ 链；方括号 = 95% bootstrap CI（2,000 次，seed 0，物种内重抽样）。\n',
         '## 四类平均概率与 argmax 比例\n', '| 集/条件/区域 | 记录数 | P intergenic | P UTR | P CDS | P intron | argmax intergenic | argmax UTR | argmax CDS | argmax intron |', '|---|---|---|---|---|---|---|---|---|---|']
    for k, c in probs.items():
        o.append(f"| {k} | {c['n_records']} | " + ' | '.join(f(c['p_' + x]) for x in CLS) + ' | ' + ' | '.join(f(c['am_' + x]) for x in CLS) + ' |')
    o.append('\n`int200` = 内含子内部（去两端各 200 bp）；`int20` = 去各 20 bp；`fill` = 填充区（插入碱基）。\n')
    o.append('## 目标 junction 失败样本分类（edge 0.1，S 集 + 链）\n\n(a) 填充区内有预测 CDS；(b) 基因在内含子处断成两段（两侧各一个基因）；(c) 单基因覆盖两侧但 junction 不精确；(d) 仅一侧外显子被覆盖；(e) 其他。\n')
    o.append('| 条件 | 样本 | 失败 | a | b | c | d | e |\n|---|---|---|---|---|---|---|---|')
    for c, v in cls.items():
        o.append(f"| {c} | {v['n_samples']} | {v['n_fail']} | " + ' | '.join(f"{v['counts'][k]} ({v['pct'][k]}%)" for k in 'abcde') + ' |')
    o.append('\n(a) 内部结构（描述性补充：填充区内有预测的样本中，外显子 k / k+1 两侧的覆盖情况）：' + '；'.join(f"{c}: {v['a_substructure']}" for c, v in cls.items()))
    for c in ['ext_8k', 'sham_ins_8k']:
        o.append(f'\n### {c} 例子（记录坐标）\n')
        for k in 'abcde':
            for ex in cls[c]['examples'][k]:
                o.append(f"- ({k}) {ex['record']}：目标内含子 {ex['intron']}，填充 {ex['fill']}，目标附近预测基因 {ex['genes_near_target']}")
    o.append(f"\n## 预写读法（§7.7.3）\n\n(a)+(b) 占 ext_8k 失败 = {reading['ab_fraction']:.1%}；ext_8k 填充区 CDS+UTR argmax 比例 − sham 填充区 = {reading['cds_utr_argmax_diff_pp_ext8k_minus_sham_fill']:.1f} pp；ext_8k 填充区 intron argmax 主导 = {reading['ext8k_fill_intron_argmax_dominant']}；(b) 占多数 = {reading['b_majority']}。\n\n**判定：{reading['verdict']}**\n")
    (RES / 'helixer_mech_cls_tables.md').write_text('\n'.join(o) + '\n')
    print(json.dumps(reading), {c: v['counts'] for c, v in cls.items()})


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'intervals':
        intervals()
    elif m == 'probs':
        probs(sys.argv[2:])
    elif m == 'analyse':
        analyse()
