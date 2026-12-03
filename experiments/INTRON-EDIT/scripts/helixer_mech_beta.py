"""INTRON-EDIT helixer_mech_beta (protocol 46 section 7.8; definitions, grid and reading fixed before computing).
  helixer_mech_beta.py transform PRED_H5_IN PRED_H5_OUT BETA      (inside the Helixer SIF; python3 + h5py + numpy): global position-independent intron-class bias, then renormalise
  helixer_mech_beta.py segments                                   (ont, python3.12): real-scenario input = 5 x 1 Mb hakea segments -> $IE_OUT/mech/in/real_hakea.fa + real_meta.json
  helixer_mech_beta.py score                                      (ont, generanno env): S/L edited records and the real-scenario segments, per beta -> results/helixer_mech_beta.json / _tables.md
Classes 0 intergenic, 1 UTR, 2 CDS, 3 intron."""
import json
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BETAS = ['0', '0.1', '0.25', '0.5', '1.0']
SEG_LEN = 1_000_000


def transform(a, b, beta):
    import shutil
    import h5py
    import numpy as np
    beta = float(beta)
    shutil.copyfile(a, b)
    if beta == 0:
        return
    with h5py.File(b, 'r+') as f:
        d = f['predictions']
        for i in range(0, d.shape[0], 4):
            x = d[i:i + 4].astype(np.float32)
            x[..., 3] *= (1 + beta)
            s = x.sum(-1, keepdims=True)
            x = np.where(s > 0, x / np.where(s > 0, s, 1), x)
            d[i:i + 4] = x.astype(d.dtype)
    print('transformed', b, beta)


def segments():
    import ie_lib as E
    genome = E.P6 / 'genomes' / 'hakea_prostrata.nuclear.upper.fa'
    lens, cur = {}, None
    with open(genome) as f:
        for line in f:
            if line[0] == '>':
                cur = line[1:].split()[0]
                lens[cur] = 0
            else:
                lens[cur] += len(line.strip())
    elig = sorted(c for c, n in lens.items() if n >= SEG_LEN and (E.P6 / '_refcache' / f'ref_{c}.pkl').exists())     # panel references exist for chromosome-level contigs only
    rng = random.Random(0)
    pick = rng.sample(elig, min(5, len(elig)))
    seqs = E.read_fasta_subset(genome, set(pick))
    meta = []
    with open(E.OUT / 'mech' / 'in' / 'real_hakea.fa', 'w') as f:
        for i, c in enumerate(pick):
            st = rng.randrange(0, lens[c] - SEG_LEN + 1)
            name = f'real_hakea_{i}_{c}_{st}'
            s = seqs[c][st:st + SEG_LEN]
            f.write('>' + name + '\n')
            for j in range(0, len(s), 80):
                f.write(s[j:j + 80] + '\n')
            meta.append(dict(name=name, contig=c, start=st, len=len(s), n_N=sum(ch not in 'ACGT' for ch in s)))
    json.dump(dict(n_eligible=len(elig), segments=meta), open(E.OUT / 'mech' / 'in' / 'real_meta.json', 'w'), indent=1)
    print(len(elig), 'eligible contigs;', meta)


# ---------------------------------------------------------------------------------------------------------------------------------------
def score():
    import pickle
    import numpy as np
    import ie_score as SC
    import ie_lib as E
    from helixer_mech_subset import rec_of
    M29, V = SC.M29, SC.V
    RES = HERE.parent / 'results'
    MECH = E.OUT / 'mech'
    SPECIES = E.SPECIES
    B, SEED = 2000, 0
    iv = json.load(open(MECH / 'in' / 'intervals.json'))
    S_CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k']
    L_CONDS = ['WT', 'short_2k']
    ov = lambda a, b, x, y: a < y and x < b                       # noqa: E731
    refcache = {}

    def refs_of(c):
        if c not in refcache:
            refcache[c] = pickle.load(open(SC.S.REFCACHE / f'ref_{c}.pkl', 'rb'))['refs']
        return refcache[c]

    def read_txs(g, name, rlen, sp):
        out = []
        if g.exists():
            M29.SEQ2SPECIES[name], M29.LENGTH[name] = sp, rlen
            for tx in M29.load_txs(str(g), name):
                ex = tuple(sorted((a, b) for a, b, _ in tx['CDS']))
                if sum(b - a for a, b in ex) >= 96:
                    out.append((tx['strand'], ex))
        return out

    def cost(txs, refg):
        """refg: [(gene_id, strand, exons)] in the same coordinates -> (npred, off_ref, merges, exact)"""
        off = mer = ex_n = 0
        chains = {(st, ex) for gid, st, ex in refg}
        for st, ex in txs:
            hit = {gid for gid, rs, rex in refg if rs == st and any(ov(a, b, x, y) for a, b in ex for x, y in rex)}
            if not hit:
                off += 1
            if len(hit) >= 2:
                mer += 1
            if (st, ex) in chains:
                ex_n += 1
        return len(txs), off, mer, ex_n

    # ---------------- S / L edited records
    rows = []
    for beta in BETAS:
        for sp in SPECIES:
            man = SC.manifest(sp)
            names = [n for n, v in iv.items() if v['sp'] == sp]
            base = MECH / 'runs' / f'beta_{beta}' / sp
            V.convert(str(MECH / 'out' / sp / 'beta' / f'b{beta}.gff3'), base, names)
            for smp in man['samples']:
                if smp['strand'] != '+':
                    continue
                ex_ref = [tuple(x) for x in smp['exons']]
                k = smp['intron_idx']
                don, acc = ex_ref[k][1], ex_ref[k + 1][0]
                want = tuple(ex_ref)
                w0, w1 = smp['win']
                rl = [r for r in refs_of(smp['contig']) if r['CDS'] and min(a for a, b, _ in r['CDS']) >= w0 and max(b for a, b, _ in r['CDS']) <= w1]
                for cond in (S_CONDS if smp['set'] == 'S' else L_CONDS):
                    rec = smp['recs'][cond]
                    name = rec['name']
                    pcs = [tuple(p) for p in rec['pieces']]
                    refg = []
                    for r in rl:
                        ex = []
                        for a, b, _ in sorted(r['CDS']):
                            x, y = rec_of(pcs, a), rec_of(pcs, b - 1)
                            if x is None or y is None:
                                ex = None
                                break
                            ex.append((x, y + 1))
                        if ex:
                            refg.append((r['gene_id'], r['strand'], tuple(ex)))
                    txs = read_txs(SC.gff_of(base, name), name, rec['len'], sp)
                    tj = hit = 0
                    for st, ex in txs:
                        if st != '+':
                            continue
                        ch = E.map_chain(pcs, list(ex))
                        if ch is not None and ch == want:
                            hit = 1
                        for (a1, b1), (a2, b2) in zip(ex, ex[1:]):
                            x, y = E.map_back(pcs, b1 - 1), E.map_back(pcs, a2)
                            if x is not None and y is not None and x + 1 == don and y == acc:
                                tj = 1
                    n, off, mer, exn = cost(txs, refg)
                    rows.append(dict(beta=beta, sample=smp['id'], sp=sp, set=smp['set'], cond=cond, tj=tj, hit=hit, npred=n, off_ref=off, merge=mer, exact=exn, nref=len(refg)))
    with open(RES / 'helixer_mech_beta_rows.tsv', 'w') as f:
        cols = list(rows[0])
        f.write('\t'.join(cols) + '\n')
        for r in rows:
            f.write('\t'.join(str(r[c]) for c in cols) + '\n')

    def agg(sset, conds):
        by = {}
        for r in rows:
            if r['set'] == sset:
                by.setdefault((r['sp'], r['sample']), {})[(r['beta'], r['cond'])] = r
        ids = {sp: sorted(s for (p, s) in by if p == sp) for sp in SPECIES}
        rng = np.random.default_rng(SEED)
        idx = {sp: rng.integers(0, len(v), (B, len(v))) for sp, v in ids.items()}

        def vec(beta, cond, fld):
            return {sp: np.array([by[(sp, s)][(beta, cond)][fld] for s in ids[sp]], dtype=float) for sp in SPECIES}

        def mean(v):
            n = sum(len(x) for x in v.values())
            return sum(x.sum() for x in v.values()) / n, sum(x[idx[sp]].sum(1) for sp, x in v.items()) / n

        def ratio(vn, vd):
            nn, dd = sum(x.sum() for x in vn.values()), sum(x.sum() for x in vd.values())
            bn, bd = sum(x[idx[sp]].sum(1) for sp, x in vn.items()), sum(x[idx[sp]].sum(1) for sp, x in vd.items())
            ok = bd > 0
            return (nn / dd if dd else float('nan')), bn[ok] / bd[ok], ok

        def ci(pt, tot, scale=1.0):
            return dict(est=round(scale * float(pt), 3), lo=round(scale * float(np.percentile(tot, 2.5)), 3), hi=round(scale * float(np.percentile(tot, 97.5)), 3))
        res = dict(n=sum(len(v) for v in ids.values()), cells={}, change={})
        base = {}
        for beta in BETAS:
            for c in conds:
                cell = {}
                m = {fld: mean(vec(beta, c, fld)) for fld in ['tj', 'hit', 'npred', 'off_ref']}
                for fld in ['tj', 'hit']:
                    cell[fld] = ci(*m[fld], 100)
                for fld in ['npred', 'off_ref']:
                    cell[fld] = ci(*m[fld])
                mr = ratio(vec(beta, c, 'merge'), vec(beta, c, 'npred'))
                pr = ratio(vec(beta, c, 'exact'), vec(beta, c, 'npred'))
                cell['merge_rate'] = ci(mr[0], mr[1], 100)
                cell['chain_precision'] = ci(pr[0], pr[1], 100)
                res['cells'][f'{beta}/{c}'] = cell
                base[(beta, c)] = dict(m=m, mr=mr, pr=pr)
        for beta in BETAS[1:]:
            for c in conds:
                b0, b1 = base[('0', c)], base[(beta, c)]
                ch = {}
                for fld in ['tj', 'hit']:
                    ch[fld] = ci(b1['m'][fld][0] - b0['m'][fld][0], b1['m'][fld][1] - b0['m'][fld][1], 100)
                for fld in ['npred', 'off_ref']:
                    ch[fld] = ci(b1['m'][fld][0] - b0['m'][fld][0], b1['m'][fld][1] - b0['m'][fld][1])
                ok = b0['mr'][2] & b1['mr'][2]
                ch['merge_rate'] = ci(b1['mr'][0] - b0['mr'][0], (b1['mr'][1] - b0['mr'][1]) if len(b1['mr'][1]) == len(b0['mr'][1]) else np.array([np.nan]), 100)
                ch['chain_precision'] = ci(b1['pr'][0] - b0['pr'][0], (b1['pr'][1] - b0['pr'][1]) if len(b1['pr'][1]) == len(b0['pr'][1]) else np.array([np.nan]), 100)
                res['change'][f'{beta}/{c}'] = ch
        if sset == 'S':
            # pooled merge rate over sham_ins_8k + WT (unedited targets)
            pool = {}
            for beta in BETAS:
                vn = {sp: vec(beta, 'sham_ins_8k', 'merge')[sp] + vec(beta, 'WT', 'merge')[sp] for sp in SPECIES}
                vd = {sp: vec(beta, 'sham_ins_8k', 'npred')[sp] + vec(beta, 'WT', 'npred')[sp] for sp in SPECIES}
                pool[beta] = ratio(vn, vd)
            res['pooled_sham_wt_merge'] = {beta: dict(rate=ci(pool[beta][0], pool[beta][1], 100), change_vs_0=ci(pool[beta][0] - pool['0'][0], pool[beta][1] - pool['0'][1], 100) if beta != '0' else None) for beta in BETAS}
        return res
    R = dict(B=B, seed=SEED, betas=BETAS, S=agg('S', S_CONDS), L=agg('L', L_CONDS))
    # reading
    S = R['S']
    rec = {b: S['change'][f'{b}/ext_8k']['tj']['est'] for b in BETAS[1:]}
    shd = {b: S['change'][f'{b}/sham_ins_8k']['tj']['est'] for b in BETAS[1:]}
    wtd = {b: S['change'][f'{b}/WT']['tj']['est'] for b in BETAS[1:]}
    mgd = {b: S['pooled_sham_wt_merge'][b]['change_vs_0']['est'] for b in BETAS[1:]}
    ok = [b for b in BETAS[1:] if rec[b] >= 22 and shd[b] >= -3 and wtd[b] >= -3 and mgd[b] < 2]
    best = max(rec.values())
    verdict = (f'supported; candidate beta = {ok[0]}' if ok else ('not supported (no beta recovers >= 10 pp)' if best < 10 else 'partial / with cost'))
    R['reading'] = dict(recovery_ext8k_pp=rec, sham_tj_change=shd, wt_tj_change=wtd, merge_rate_change_sham_wt_pp=mgd, betas_meeting=ok, max_recovery=best, verdict=verdict)

    # ---------------- real scenario
    meta = json.load(open(MECH / 'in' / 'real_meta.json'))['segments']
    real = {}
    if (MECH / 'out' / 'real_hakea' / 'beta').exists():
        for beta in BETAS:
            names = [m['name'] for m in meta]
            base = MECH / 'runs' / f'beta_{beta}' / 'real_hakea'
            V.convert(str(MECH / 'out' / 'real_hakea' / 'beta' / f'b{beta}.gff3'), base, names)
            per = []
            for m in meta:
                refg = []
                for r in refs_of(m['contig']):
                    if r['CDS'] and min(a for a, b, _ in r['CDS']) >= m['start'] and max(b for a, b, _ in r['CDS']) <= m['start'] + m['len']:
                        refg.append((r['gene_id'], r['strand'], tuple((a - m['start'], b - m['start']) for a, b, _ in sorted(r['CDS']))))
                txs = read_txs(SC.gff_of(base, m['name']), m['name'], m['len'], 'hakea_prostrata')
                n, off, mer, exn = cost(txs, refg)
                per.append(dict(name=m['name'], nref=len(refg), npred=n, off_ref=off, merge=mer, exact=exn))
            real[beta] = per
        # aggregate over the 5 segments, bootstrap over segments
        rng = np.random.default_rng(SEED)
        draw = rng.integers(0, len(meta), (B, len(meta)))

        def metrics(per, ix):
            nr, npd, ex, mg, of = (sum(per[i][k] for i in ix) for k in ['nref', 'npred', 'exact', 'merge', 'off_ref'])
            rc = ex / nr if nr else float('nan')
            pr = ex / npd if npd else float('nan')
            return dict(recall=rc, precision=pr, f1=2 * rc * pr / (rc + pr) if rc + pr else float('nan'), merge_rate=mg / npd if npd else float('nan'), off_ref=of, npred=npd, nref=nr)
        out = {}
        for beta in BETAS:
            pt = metrics(real[beta], range(len(meta)))
            bs = [metrics(real[beta], d) for d in draw]
            b0 = [metrics(real['0'], d) for d in draw]
            p0 = metrics(real['0'], range(len(meta)))
            cell = {}
            for k in ['recall', 'precision', 'f1', 'merge_rate']:
                cell[k] = dict(est=round(100 * pt[k], 2), lo=round(100 * float(np.nanpercentile([x[k] for x in bs], 2.5)), 2), hi=round(100 * float(np.nanpercentile([x[k] for x in bs], 97.5)), 2))
                if beta != '0':
                    dd = [x[k] - y[k] for x, y in zip(bs, b0)]
                    cell[k + '_change_pp'] = dict(est=round(100 * (pt[k] - p0[k]), 2), lo=round(100 * float(np.nanpercentile(dd, 2.5)), 2), hi=round(100 * float(np.nanpercentile(dd, 97.5)), 2))
            cell['off_ref'], cell['npred'], cell['nref'] = pt['off_ref'], pt['npred'], pt['nref']
            out[beta] = cell
        R['real'] = dict(segments=meta, per_segment=real, summary=out)
    else:
        R['real'] = dict(note='real-scenario outputs not available; no whole-genome precision check')
    json.dump(R, open(RES / 'helixer_mech_beta.json', 'w'), indent=1)
    write_md(R)
    print('verdict', R['reading'])


def f(x):
    return f"{x['est']:.1f} [{x['lo']:.1f}, {x['hi']:.1f}]"


def f2(x):
    return f"{x['est']:.2f} [{x['lo']:.2f}, {x['hi']:.2f}]"


def write_md(R):
    o = ['# INTRON-EDIT 全局 intron 偏置 β 的后处理缓解测试（协议 46 §7.8；事后分析）\n', 'β：p_intron ← p_intron·(1+β) 后四类重新归一化（全局、位置无关）；HelixerPost 默认参数。+ 链；方括号 = 95% bootstrap CI（样本级，2,000 次，seed 0，物种内重抽样）。\n']
    for tag, name in [('S', 'S 集（延长）'), ('L', 'L 集（缩短）')]:
        S = R[tag]
        o.append(f"\n## {name}，n = {S['n']}\n\n| β | 条件 | tj % | 整链 hit % | 预测基因数/记录 | off_ref/记录 | 错误合并率 % | 整链精度 % |\n|---|---|---|---|---|---|---|---|")
        for k, c in S['cells'].items():
            b, cd = k.split('/', 1)
            o.append(f"| {b} | {cd} | {f(c['tj'])} | {f(c['hit'])} | {f2(c['npred'])} | {f2(c['off_ref'])} | {f2(c['merge_rate'])} | {f(c['chain_precision'])} |")
        o.append("\n相对 β = 0 的配对变化（pp / 基因数）：\n\n| β | 条件 | Δ tj | Δ hit | Δ 预测基因数 | Δ off_ref | Δ 错误合并率 | Δ 整链精度 |\n|---|---|---|---|---|---|---|---|")
        for k, c in S['change'].items():
            b, cd = k.split('/', 1)
            o.append(f"| {b} | {cd} | {f(c['tj'])} | {f(c['hit'])} | {f2(c['npred'])} | {f2(c['off_ref'])} | {f2(c['merge_rate'])} | {f2(c['chain_precision'])} |")
        if tag == 'S':
            o.append("\nS 集 sham_ins_8k + WT 合并的错误合并率：\n")
            for b, v in S['pooled_sham_wt_merge'].items():
                o.append(f"- β = {b}：{f2(v['rate'])} %" + (f"；较 β = 0：{f2(v['change_vs_0'])} pp" if v['change_vs_0'] else ''))
    r = R['reading']
    o.append(f"\n## 预写读法（§7.8.4）\n\next_8k tj 恢复（pp）：{r['recovery_ext8k_pp']}；sham tj 变化：{r['sham_tj_change']}；WT tj 变化：{r['wt_tj_change']}；sham+WT 错误合并率变化（pp）：{r['merge_rate_change_sham_wt_pp']}。满足全部条件的 β：{r['betas_meeting']}；最大恢复 {r['max_recovery']} pp。\n\n**判定：{r['verdict']}**\n")
    rl = R['real']
    if 'summary' in rl:
        o.append("\n## 真实场景：hakea 5 × 1 Mb 区段（两条链；仅 5 个区段，CI 仅作参照；不是全基因组检查）\n\n| β | 召回 % | 精度 % | F1 % | 错误合并率 % | off_ref | 预测基因 | 参考基因 | Δ F1 pp | Δ 精度 pp | Δ 召回 pp |\n|---|---|---|---|---|---|---|---|---|---|---|")
        for b, c in rl['summary'].items():
            d = lambda k: f(c[k + '_change_pp']) if k + '_change_pp' in c else '-'          # noqa: E731
            o.append(f"| {b} | {f(c['recall'])} | {f(c['precision'])} | {f(c['f1'])} | {f(c['merge_rate'])} | {c['off_ref']} | {c['npred']} | {c['nref']} | {d('f1')} | {d('precision')} | {d('recall')} |")
        o.append('\n区段：' + '；'.join(f"{m['name']}（N 碱基 {m['n_N']}）" for m in rl['segments']))
    else:
        o.append('\n未做全基因组精度检查（真实场景输出不可用）。\n')
    (HERE.parent / 'results' / 'helixer_mech_beta_tables.md').write_text('\n'.join(o) + '\n')


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'transform':
        transform(*sys.argv[2:5])
    elif m == 'segments':
        segments()
    elif m == 'score':
        score()
