"""协议 39 §2/§3 数据准备（Mac CPU，只读本地 ~/c3-data）。由关卡 A 的 gatea_prep.py 复制改写，只改总体与分层：
  1. 总体：每物种 CDS 跨度 < 10,000 bp 的参考（CDS >= 96 bp，按 CDS 链键去重），分漏层 M（全基因组 T2 未精确命中）与中层 H；
     同时输出面板 T2 总量（tp / n_pred / n_ref）用于与报告 31 核对。
  2. 抽样：每物种每层 min(200, N) 条，numpy default_rng(0)，先 M 后 H，同一生成器；候选按 (contig, 首 CDS 起点, 参考 id) 排序。
     窗口 = CDS 跨度 ±20 kb（裁到 contig 边界）。
  3. 输出 data/panel_totals.json、data/windows_manifest.json、data/windows_request.tsv（给 ont 切序列用）。
用法： python gatea_prep.py <c3_data_root> <out_dir>
"""
import glob
import json
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'M30-HOLDOUT-ADAPT' / 'scripts'))  # 同 gatea_prep
import m30_common as _M30                                # noqa: E402,F401
import m29_common as M29                                 # noqa: E402

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
MIN_CDS, SPAN_MAX, FLANK, NSAMP, SEED = 96, 10000, 20000, 200, 0


def cds_of(r):
    return sorted((int(a), int(b)) for a, b, _ in r['CDS'])


def longest_intron(ex):
    return max((ex[i + 1][0] - ex[i][1] for i in range(len(ex) - 1)), default=0)


def main():
    root, outd = Path(sys.argv[1]), Path(sys.argv[2])
    outd.mkdir(parents=True, exist_ok=True)
    post_root = root / 'M34-NTV2-SCALEUP' / 'panel' / 'post_T2'
    totals, windows, wid = {}, [], 0
    for sp in CORE10:
        seqs = sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(post_root / sp / 'tau1' / '*.json'))})
        tp = n_pred = n_ref = 0
        cand = []
        for s in seqs:
            ref = pickle.load(open(root / 'PANEL-P6' / '_refcache' / f'ref_{s}.pkl', 'rb'))
            L = ref['length']
            rk = {M29.key(t) for t in ref['refs']}
            n_ref += len(rk)
            pred = set()
            for st in '+-':
                for g in json.load(open(post_root / sp / 'tau1' / f'{s}_{st}.json'))['genes']:
                    ex = tuple((int(a), int(b)) for a, b in g['exons'])
                    if sum(b - a for a, b in ex) >= MIN_CDS:
                        pred.add((s, st, ex))
            n_pred += len(pred)
            tp += len(pred & rk)
            iso = {}
            for t in ref['isoforms']:
                iso.setdefault(t['gene_id'], []).append(cds_of(t))
            by_strand = {'+': [], '-': []}
            for r in ref['refs']:
                by_strand[r['strand']].append((r['id'], cds_of(r)))
            seen_keys = set()
            for r in ref['refs']:
                ex = cds_of(r)
                if M29.key(r) in seen_keys:
                    continue                                  # 同一 CDS 链的重复转录本只算一条（键唯一）
                seen_keys.add(M29.key(r))
                if sum(b - a for a, b in ex) < MIN_CDS:
                    continue
                span = ex[-1][1] - ex[0][0]
                li = longest_intron(ex)
                if span < SPAN_MAX:
                    cand.append(dict(seqid=s, L=L, ref=r, ex=ex, span=span, li=li, key=M29.key(r), pred=pred, iso=iso, by_strand=by_strand))
        # 注意 cand 里的 pred/iso/by_strand 是同一 contig 的引用；按 contig 保存即可
        cand.sort(key=lambda c: (c['seqid'], c['ex'][0][0], c['ref']['id']))
        strata = {'M': [c for c in cand if c['key'] not in c['pred']], 'H': [c for c in cand if c['key'] in c['pred']]}
        totals[sp] = dict(tp=tp, n_pred=n_pred, n_ref=n_ref, F1=200 * tp / (n_pred + n_ref), N_lt10kb=len(cand), N_M=len(strata['M']), N_H=len(strata['H']))
        rng = np.random.default_rng(SEED)
        pick = []
        for lay in ('M', 'H'):
            idx = sorted(rng.choice(len(strata[lay]), size=min(NSAMP, len(strata[lay])), replace=False).tolist())
            pick += [(lay, strata[lay][i]) for i in idx]
        totals[sp].update(n_M=sum(l == 'M' for l, _ in pick), n_H=sum(l == 'H' for l, _ in pick))
        for lay, c in pick:
            r, ex = c['ref'], c['ex']
            lo, hi = ex[0][0], ex[-1][1]
            ws, we = max(0, lo - FLANK), min(c['L'], hi + FLANK)
            nb = [dict(id=i2, exons=e) for i2, e in c['by_strand'][r['strand']] if i2 != r['id'] and e[0][0] < we and e[-1][1] > ws]
            wid += 1
            windows.append(dict(id=f'c{wid:04d}', species=sp, stratum=lay, seqid=c['seqid'], contig_len=c['L'], ws=ws, we=we, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'],
                                cds=ex, span=c['span'], longest_intron=c['li'], n_exons=len(ex),
                                full_genome_hit=int((c['seqid'], r['strand'], tuple(ex)) in c['pred']),
                                other_isoforms=[e for e in c['iso'].get(r['gene_id'], []) if e != ex], neighbors=nb))
        t = totals[sp]
        print(f"{sp:26s} n_ref {t['n_ref']:6d} n_pred {t['n_pred']:6d} tp {t['tp']:6d} F1 {t['F1']:.2f} N<10kb {t['N_lt10kb']:6d} M {t['N_M']:6d} H {t['N_H']:6d} "
              f"sampled M {t['n_M']} H {t['n_H']}", flush=True)
    json.dump(totals, open(outd / 'panel_totals.json', 'w'), indent=1)
    json.dump(dict(params=dict(min_cds=MIN_CDS, span_max=SPAN_MAX, flank=FLANK, nsamp=NSAMP, seed=SEED), windows=windows), open(outd / 'windows_manifest.json', 'w'))
    with open(outd / 'windows_request.tsv', 'w') as f:
        for w in windows:
            f.write(f"{w['id']}\t{w['species']}\t{w['seqid']}\t{w['ws']}\t{w['we']}\n")
    print('windows', len(windows), 'bp', sum(w['we'] - w['ws'] for w in windows))


if __name__ == '__main__':
    main()
