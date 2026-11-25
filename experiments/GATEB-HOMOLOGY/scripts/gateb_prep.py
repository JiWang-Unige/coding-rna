"""协议 41 §4、§5.1、§5.2 的抽样与清单（Mac CPU，只读本地 ~/c3-data 与 data/dev_truth.json）。
  1. 面板随机块（§5.1）：每物种 40 个 250 kb 核心区，default_rng(0)；计分 contig 按名字排序首尾相接，起点在总长上均匀抽，跨 contig 端或与已抽块重叠则重抽；侧翼 ±20 kb。
     每块记录：核心区内（CDS 跨度起点落在核心区）的参考键，以及全基因组 T2 预测键（一致性检查用）。
  2. 长基因窗口（§5.2）：每物种从 CDS 跨度 >= 10 kb 的参考里抽 min(150, N10)，default_rng(0)，候选按 (contig, 首 CDS 起点, 参考 id) 排序；窗口 = 跨度 ±20 kb。
     记录格式与 gatea_prep 相同（cds、neighbors、other_isoforms、full_genome_hit），以便直接用 gatea_score.score_window 打分。
  3. DEV 切块（§4）：拟南芥 / 水稻验证染色体，连续 250 kb 核心区（最后一段较短），侧翼 ±20 kb。
输出 data/blocks_manifest.json、long_manifest.json、dev_manifest.json、request.tsv（id code seqid ws we，给 CAU 切序列）、species_codes.json。
用法： python gateb_prep.py <c3_data_root>
"""
import glob
import json
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP.parent / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import m30_common as _M30                                # noqa: E402,F401
import m29_common as M29                                 # noqa: E402

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
CODES = {sp: f'v{i + 1:02d}' for i, sp in enumerate(CORE10)} | {'arabidopsis_thaliana': 'v11', 'oryza_sativa': 'v12'}
MIN_CDS, FLANK, SEED = 96, 20000, 0
NBLOCK, CORE = 40, 250000
NLONG, SPAN10 = 150, 10000


def cds_of(r):
    return sorted((int(a), int(b)) for a, b, *_ in r['CDS'])


def sample_blocks(contigs, rng, nblock=NBLOCK, core=CORE):
    """contigs：[(名字, 长度)]（已排序）。返回 [(contig, 核心起点)]，按抽中顺序。"""
    offs = np.cumsum([0] + [L for _, L in contigs])
    total = int(offs[-1])
    picked = []
    tries = 0
    while len(picked) < nblock:
        tries += 1
        assert tries < 100000, 'cannot place blocks'
        x = int(rng.integers(0, total))
        k = int(np.searchsorted(offs, x, side='right') - 1)
        name, L = contigs[k]
        a = x - int(offs[k])
        if a + core > L:
            continue
        if any(c == name and a < b0 + core and b0 < a + core for c, b0 in picked):
            continue
        picked.append((name, a))
    return picked


def main():
    root = Path(sys.argv[1])
    outd = EXP / 'data'
    post_root = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    blocks, longs, req = [], [], []
    for sp in CORE10:
        code = CODES[sp]
        seqs = sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(post_root / sp / 'tau1' / '*.json'))})
        refd, predk, lens, cand = {}, {}, {}, []
        for s in seqs:
            ref = pickle.load(open(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl', 'rb'))
            lens[s] = int(ref['length'])
            pred = set()
            for st in '+-':
                for g in json.load(open(post_root / sp / 'tau1' / f'{s}_{st}.json'))['genes']:
                    ex = tuple((int(a), int(b)) for a, b in g['exons'])
                    if sum(b - a for a, b in ex) >= MIN_CDS:
                        pred.add((s, st, ex))
            predk[s] = pred
            iso = {}
            for t in ref['isoforms']:
                iso.setdefault(t['gene_id'], []).append(cds_of(t))
            by_strand = {'+': [], '-': []}
            for r in ref['refs']:
                by_strand[r['strand']].append((r['id'], cds_of(r)))
            uniq = {}
            for r in ref['refs']:
                k = M29.key(r)
                if k in uniq:
                    continue
                ex = cds_of(r)
                if sum(b - a for a, b in ex) < MIN_CDS:
                    uniq[k] = None
                    continue
                uniq[k] = (r, ex)
                if ex[-1][1] - ex[0][0] >= SPAN10:
                    cand.append(dict(seqid=s, L=lens[s], ref=r, ex=ex, key=k, pred=pred, iso=iso, by_strand=by_strand))
            refd[s] = [v for v in uniq.values() if v is not None]
        # 1. 随机块
        rng = np.random.default_rng(SEED)
        for j, (s, a) in enumerate(sample_blocks([(s, lens[s]) for s in seqs], rng)):
            b = a + CORE
            ws, we = max(0, a - FLANK), min(lens[s], b + FLANK)
            rk = sorted([r['strand'], [list(e) for e in ex]] for r, ex in refd[s] if a <= ex[0][0] < b)
            pk = sorted([st, [list(e) for e in ex]] for (_, st, ex) in predk[s] if a <= ex[0][0] < b)
            bid = f'b{code[1:]}{j:02d}'
            blocks.append(dict(id=bid, species=sp, code=code, seqid=s, contig_len=lens[s], ws=ws, we=we, core=[a, b], refs=rk, full_genome_preds=pk))
            req.append((bid, code, s, ws, we))
        # 2. 长基因窗口
        cand.sort(key=lambda c: (c['seqid'], c['ex'][0][0], c['ref']['id']))
        rng = np.random.default_rng(SEED)
        pick = sorted(rng.choice(len(cand), size=min(NLONG, len(cand)), replace=False).tolist())
        for j, i in enumerate(pick):
            c = cand[i]
            r, ex = c['ref'], c['ex']
            ws, we = max(0, ex[0][0] - FLANK), min(c['L'], ex[-1][1] + FLANK)
            nb = [dict(id=i2, exons=e) for i2, e in c['by_strand'][r['strand']] if i2 != r['id'] and e[0][0] < we and e[-1][1] > ws]
            lid = f'l{code[1:]}{j:03d}'
            longs.append(dict(id=lid, species=sp, code=code, seqid=c['seqid'], contig_len=c['L'], ws=ws, we=we, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'],
                              cds=ex, span=ex[-1][1] - ex[0][0], n_exons=len(ex), longest_intron=max(ex[k + 1][0] - ex[k][1] for k in range(len(ex) - 1)) if len(ex) > 1 else 0,
                              full_genome_hit=int((c['seqid'], r['strand'], tuple(ex)) in c['pred']),
                              other_isoforms=[e for e in c['iso'].get(r['gene_id'], []) if e != ex], neighbors=nb))
            req.append((lid, code, c['seqid'], ws, we))
        nb_ref = sum(len(x['refs']) for x in blocks if x['species'] == sp)
        print(f'{sp:26s} {code} contigs {len(seqs):3d} blocks {NBLOCK} refs_in_cores {nb_ref:5d}  span>=10kb {len(cand):5d} sampled {len(pick)}', flush=True)
    # 3. DEV
    dev = []
    truth = json.load(open(outd / 'dev_truth.json'))
    for sp in ('arabidopsis_thaliana', 'oryza_sativa'):
        code = CODES[sp]
        for s, L in truth[sp]['val_contigs'].items():
            refs = {}
            for r in truth[sp]['refs']:
                ex = sorted((int(a), int(b)) for a, b in r['CDS'])
                if r['seqid'] == s and sum(b - a for a, b in ex) >= MIN_CDS:
                    refs[(r['strand'], tuple(ex))] = 1
            for j, a in enumerate(range(0, L, CORE)):
                b = min(a + CORE, L)
                ws, we = max(0, a - FLANK), min(L, b + FLANK)
                rk = sorted([st, [list(e) for e in ex]] for st, ex in refs if a <= ex[0][0] < b)
                did = f'd{code[1:]}{j:03d}'
                dev.append(dict(id=did, species=sp, code=code, seqid=s, contig_len=L, ws=ws, we=we, core=[a, b], refs=rk))
                req.append((did, code, s, ws, we))
            print(f'{sp:26s} {code} {s} L {L} tiles {sum(d["seqid"] == s for d in dev)} refs {len(refs)}')
    prm = dict(min_cds=MIN_CDS, flank=FLANK, seed=SEED, nblock=NBLOCK, core=CORE, nlong=NLONG, span10=SPAN10)
    json.dump(dict(params=prm, windows=blocks), open(outd / 'blocks_manifest.json', 'w'))
    json.dump(dict(params=prm, windows=longs), open(outd / 'long_manifest.json', 'w'))
    json.dump(dict(params=prm, windows=dev), open(outd / 'dev_manifest.json', 'w'))
    json.dump(CODES, open(outd / 'species_codes.json', 'w'), indent=1)
    with open(outd / 'request.tsv', 'w') as f:
        for r in req:
            f.write('\t'.join(map(str, r)) + '\n')
    bp = lambda xs: sum(x['we'] - x['ws'] for x in xs) / 1e6           # noqa: E731
    print(f'blocks {len(blocks)} ({bp(blocks):.1f} Mb)  long {len(longs)} ({bp(longs):.1f} Mb)  dev {len(dev)} ({bp(dev):.1f} Mb)')


if __name__ == '__main__':
    main()
