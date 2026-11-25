"""协议 42 §2：G01（DEV 基因组块划分）与 G02 的 DEV 窗口清单（Mac CPU；划分不看任何模型输出）。
总体：DEV（拟南芥 NC_003074.8、水稻 NC_089041.1）中 CDS >= 96 bp、按 CDS 链键去重、CDS 跨度 < 10 kb 的全部参考（不抽样）。
窗口 = CDS 跨度 +- 20 kb，裁到 contig 边界，只算参考链（与 gatec_prep.py 同口径）。
G01：每个 contig 内先把互相重叠的窗口（不分链，按基因组坐标）并成连通簇，再沿坐标扫描，在簇与簇之间切块，每块 >= 1 Mb（末块不足 1 Mb 并入前一块）；
     每个物种内把块按 numpy default_rng(0) 洗牌，按窗口数累计 60/20/20 分给 fit/select/gate。重叠窗口必在同一块内。
输出 results/dev_split/manifest.json、manifest.tsv，data/dev_windows_manifest.json、data/dev_windows_request.tsv（给 ont 切序列）、data/dev_totals.json。
备选（mode=buffer，只作比较，不是主方案）：每 1 Mb 一块的等距网格，跨块边界的窗口记为 dropped（不属任何子集）。
用法： python dev_prep.py <ref_pkl_dir> <out_root> [cluster|buffer]        （out_root = experiments/HOMOLOGY-FOLLOWUP）
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import m30_common as _M30                                # noqa: E402,F401
import m29_common as M29                                 # noqa: E402

DEV = [('arabidopsis_thaliana', 'NC_003074.8'), ('oryza_sativa', 'NC_089041.1')]
MIN_CDS, SPAN_MAX, FLANK, SEED, BLOCK_MIN = 96, 10000, 20000, 0, 1_000_000
FRAC = (('fit', 0.6), ('select', 0.2), ('gate', 0.2))


def cds_of(r):
    return sorted((int(a), int(b)) for a, b, _ in r['CDS'])


def make_blocks(wins, L):
    """wins: [(ws, we)]。返回 [(a, b)] 块边界（半开），切点落在重叠簇之间；每块 >= BLOCK_MIN，末块并入前一块。"""
    iv = sorted((w['ws'], w['we']) for w in wins)
    clusters, cur = [], None
    for a, b in iv:
        if cur is None or a >= cur[1]:
            cur = [a, b]
            clusters.append(cur)
        else:
            cur[1] = max(cur[1], b)
    cuts, start = [], 0
    for a, b in clusters:                                  # 簇终点处可切：下一块从该点起，没有窗口跨过
        if b - start >= BLOCK_MIN:
            cuts.append((start, b))
            start = b
    blocks = cuts
    if L - start > 0:
        if blocks and L - start < BLOCK_MIN:
            blocks[-1] = (blocks[-1][0], L)
        else:
            blocks.append((start, L))
    return blocks


def assign_splits(per_sp_blocks, windows, blocks_all):
    """块 -> fit/select/gate：默认 default_rng(0) 的随机赋值序列中，取按窗口数衡量最接近 60/20/20 的一个（总体偏差 + 0.5 * 各物种偏差），
    且每个物种的三个子集都至少有 1 块。只用窗口数，不看任何模型输出。"""
    keys = [(sp, i) for sp, (seq, blocks, wl) in per_sp_blocks.items() for i in range(len(blocks))]
    nwin = {k: sum(w['_bi'] == k[1] and w['species'] == k[0] and not w['dropped'] for w in windows) for k in keys}
    names = [n for n, _ in FRAC]
    tgt = np.array([f for _, f in FRAC])
    rng = np.random.default_rng(SEED)
    best, bestv = None, 9e9
    for _ in range(200000):
        lab = rng.choice(3, size=len(keys), p=tgt)
        ok, v = True, 0.0
        for grp in [None] + list(per_sp_blocks):
            idx = [j for j, k in enumerate(keys) if grp is None or k[0] == grp]
            cnt = np.array([sum(nwin[keys[j]] for j in idx if lab[j] == c) for c in range(3)], float)
            if grp is not None and (np.array([sum(lab[j] == c for j in idx) for c in range(3)]) == 0).any():
                ok = False
                break
            v += (1.0 if grp is None else 0.5) * np.abs(cnt / cnt.sum() - tgt).sum()
        if ok and v < bestv:
            best, bestv = lab.copy(), v
    sub = {k: names[best[j]] for j, k in enumerate(keys)}
    for w in windows:
        w['split'] = 'dropped' if w['dropped'] else sub[(w['species'], w['_bi'])]
    for sp, (seq, blocks, wl) in per_sp_blocks.items():
        for i, (a, b) in enumerate(blocks):
            blocks_all.append(dict(block=f'{seq}:{i}', species=sp, seqid=seq, start=a, end=b, mb=round((b - a) / 1e6, 3), split=sub[(sp, i)], n_windows=nwin[(sp, i)]))
    print('split objective', round(bestv, 4))


def grid_blocks(L):
    n = max(1, L // BLOCK_MIN)
    return [(i * BLOCK_MIN, (i + 1) * BLOCK_MIN if i < n - 1 else L) for i in range(n)]


def main():
    pkl, out = Path(sys.argv[1]), Path(sys.argv[2])
    mode = sys.argv[3] if len(sys.argv) > 3 else 'cluster'
    sfx = '' if mode == 'cluster' else '_buffer'
    (out / 'results' / 'dev_split').mkdir(parents=True, exist_ok=True)
    (out / 'data').mkdir(exist_ok=True)
    windows, blocks_all, totals, wid = [], [], {}, 0
    per_sp_blocks = {}
    for sp, seq in DEV:
        ref = pickle.load(open(pkl / f'ref_{seq}.pkl', 'rb'))
        L = ref['length']
        iso = {}
        for t in ref['isoforms']:
            iso.setdefault(t['gene_id'], []).append(cds_of(t))
        by_strand = {'+': [], '-': []}
        for r in ref['refs']:
            by_strand[r['strand']].append((r['id'], cds_of(r)))
        seen, cand, n_ref = set(), [], 0
        for r in ref['refs']:
            k = M29.key(r)
            if k in seen:
                continue
            seen.add(k)
            ex = cds_of(r)
            if sum(b - a for a, b in ex) < MIN_CDS:
                continue
            n_ref += 1
            span = ex[-1][1] - ex[0][0]
            if span < SPAN_MAX:
                cand.append((r, ex, span))
        cand.sort(key=lambda c: (c[1][0][0], c[0]['id']))
        wl = []
        for r, ex, span in cand:
            ws, we = max(0, ex[0][0] - FLANK), min(L, ex[-1][1] + FLANK)
            nb = [dict(id=i2, exons=e) for i2, e in by_strand[r['strand']] if i2 != r['id'] and e[0][0] < we and e[-1][1] > ws]
            wid += 1
            wl.append(dict(id=f'e{wid:04d}', species=sp, stratum='D', seqid=seq, contig_len=L, ws=ws, we=we, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'],
                           cds=ex, span=span, longest_intron=max((ex[i + 1][0] - ex[i][1] for i in range(len(ex) - 1)), default=0), n_exons=len(ex),
                           other_isoforms=[e for e in iso.get(r['gene_id'], []) if e != ex], neighbors=nb))
        blocks = make_blocks(wl, L) if mode == 'cluster' else grid_blocks(L)
        # 窗口 -> 块：按 ws 落在哪块；断言整窗在块内
        for w in wl:
            bi = next(i for i, (a, b) in enumerate(blocks) if a <= w['ws'] < b)
            if mode == 'cluster':
                assert w['we'] <= blocks[bi][1], (w['id'], bi)
            w['block'] = f'{seq}:{bi}'
            w['dropped'] = w['we'] > blocks[bi][1]
        for i in range(len(blocks)):
            pass
        for w in wl:
            w['_bi'] = int(w['block'].split(':')[1])
        per_sp_blocks[sp] = (seq, blocks, wl)
        totals[sp] = dict(seqid=seq, contig_len=L, n_ref_cds96=n_ref, n_windows_lt10kb=len(wl), n_blocks=len(blocks), bp_single_strand=sum(w['we'] - w['ws'] for w in wl))
        print(sp, totals[sp], flush=True)
        windows += wl
    assign_splits(per_sp_blocks, windows, blocks_all)
    # 一致性：不同块的窗口互不重叠；总参考数
    for sp, seq in DEV:
        ws_ = sorted((w['ws'], w['we'], w['block']) for w in windows if w['seqid'] == seq and not w['dropped'])
        by_block = {}
        for a, b, k in ws_:
            by_block.setdefault(k, []).append((a, b))
        spans = sorted((min(a for a, _ in v), max(b for _, b in v), k) for k, v in by_block.items())
        assert all(spans[i][1] <= spans[i + 1][0] for i in range(len(spans) - 1)), 'blocks overlap'
    n_ref_total = sum(t['n_ref_cds96'] for t in totals.values())
    summ = {}
    nkeep = sum(not w['dropped'] for w in windows)
    summ['dropped'] = sum(w['dropped'] for w in windows)
    for s in ('fit', 'select', 'gate'):
        ws_ = [w for w in windows if w['split'] == s]
        summ[s] = dict(blocks=sum(b['split'] == s for b in blocks_all), windows=len(ws_), frac=round(len(ws_) / nkeep, 4),
                       per_species={sp: sum(w['species'] == sp for w in ws_) for sp, _ in DEV})
    print('n_ref_total', n_ref_total, 'windows', len(windows), json.dumps(summ))
    prm = dict(min_cds=MIN_CDS, span_max=SPAN_MAX, flank=FLANK, seed=SEED, block_min_bp=BLOCK_MIN, frac=dict(FRAC), expected_n_ref_rule_off=7728)
    json.dump(dict(params=prm, totals=totals, summary=summ, blocks=blocks_all, windows=[dict(id=w['id'], block=w['block'], split=w['split'], seqid=w['seqid'], ws=w['ws'], we=w['we'],
              strand=w['strand'], ref_id=w['ref_id'], dropped=w['dropped']) for w in windows]), open(out / 'results' / 'dev_split' / f'manifest{sfx}.json', 'w'), indent=1)
    with open(out / 'results' / 'dev_split' / f'manifest{sfx}.tsv', 'w') as f:
        f.write('window_id\tspecies\tseqid\tws\twe\tstrand\tref_id\tblock\tsplit\n')
        for w in windows:
            f.write(f"{w['id']}\t{w['species']}\t{w['seqid']}\t{w['ws']}\t{w['we']}\t{w['strand']}\t{w['ref_id']}\t{w['block']}\t{w['split']}\n")
    for w in windows:
        w.pop('_bi', None); w.pop('dropped', None)
    json.dump(dict(params=prm, windows=windows), open(out / 'data' / f'dev_windows_manifest{sfx}.json', 'w'))
    json.dump(totals, open(out / 'data' / f'dev_totals{sfx}.json', 'w'), indent=1)
    with open(out / 'data' / f'dev_windows_request{sfx}.tsv', 'w') as f:
        for w in windows:
            f.write(f"{w['id']}\t{w['species']}\t{w['seqid']}\t{w['ws']}\t{w['we']}\n")


if __name__ == '__main__':
    main()
