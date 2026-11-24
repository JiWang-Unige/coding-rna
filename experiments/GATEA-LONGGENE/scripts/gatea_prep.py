"""协议 38 §2/§4.1 数据准备（Mac CPU，只读本地 ~/c3-data）：
  1. 面板 T2 总量（tp / n_pred / n_ref，每物种）与 §4.4 外推所需的总体计数（最长内含子 >4 kb 的参考数 N_s、跨度 >=10 kb 的参考数）；
     tp/n_pred/n_ref 的口径与 c3_calib.py 相同（tau1 基因 CDS>=96 bp 的不同键 ∩ 参考键），并用报告 31 的 T2 F1 表核对。
  2. 抽样：每物种 min(200, N_s) 条最长内含子 >4 kb 的参考，seed 0；窗口 = CDS 跨度 ±20 kb（裁到 contig 边界）。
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
sys.path.insert(0, str(HERE.parents[1] / 'M30-HOLDOUT-ADAPT' / 'scripts'))
import m30_common as _M30                                # noqa: E402,F401
import m29_common as M29                                 # noqa: E402

CORE10 = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
          'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']
MIN_CDS, LONG_INTRON, FLANK, NSAMP, SEED = 96, 4000, 20000, 200, 0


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
        cand, n_span10 = [], 0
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
                n_span10 += span >= 10000
                li = longest_intron(ex)
                if li > LONG_INTRON:
                    cand.append(dict(seqid=s, L=L, ref=r, ex=ex, span=span, li=li, key=M29.key(r), pred=pred, iso=iso, by_strand=by_strand))
        # 注意 cand 里的 pred/iso/by_strand 是同一 contig 的引用；按 contig 保存即可
        totals[sp] = dict(tp=tp, n_pred=n_pred, n_ref=n_ref, F1=200 * tp / (n_pred + n_ref), N_gt4kb=len(cand), n_span10=n_span10,
                          N_gt4kb_span10=sum(c['span'] >= 10000 for c in cand))
        cand.sort(key=lambda c: (c['seqid'], c['ex'][0][0], c['ref']['id']))
        rng = np.random.default_rng(SEED)
        pick = sorted(rng.choice(len(cand), size=min(NSAMP, len(cand)), replace=False).tolist())
        for i in pick:
            c = cand[i]
            r, ex = c['ref'], c['ex']
            lo, hi = ex[0][0], ex[-1][1]
            ws, we = max(0, lo - FLANK), min(c['L'], hi + FLANK)
            nb = [dict(id=i2, exons=e) for i2, e in c['by_strand'][r['strand']] if i2 != r['id'] and e[0][0] < we and e[-1][1] > ws]
            wid += 1
            windows.append(dict(id=f'w{wid:04d}', species=sp, seqid=c['seqid'], contig_len=c['L'], ws=ws, we=we, strand=r['strand'], ref_id=r['id'], gene_id=r['gene_id'],
                                cds=ex, span=c['span'], longest_intron=c['li'], n_exons=len(ex),
                                introns_gt4kb=[[ex[j][1], ex[j + 1][0]] for j in range(len(ex) - 1) if ex[j + 1][0] - ex[j][1] > LONG_INTRON],
                                full_genome_hit=int((c['seqid'], r['strand'], tuple(ex)) in c['pred']),
                                other_isoforms=[e for e in c['iso'].get(r['gene_id'], []) if e != ex], neighbors=nb))
        t = totals[sp]
        print(f"{sp:26s} n_ref {t['n_ref']:6d} n_pred {t['n_pred']:6d} tp {t['tp']:6d} F1 {t['F1']:.2f} N>4kb {t['N_gt4kb']:5d} span>=10kb {t['n_span10']:5d} sampled {len(pick)}", flush=True)
    json.dump(totals, open(outd / 'panel_totals.json', 'w'), indent=1)
    json.dump(dict(params=dict(min_cds=MIN_CDS, long_intron=LONG_INTRON, flank=FLANK, nsamp=NSAMP, seed=SEED), windows=windows), open(outd / 'windows_manifest.json', 'w'))
    with open(outd / 'windows_request.tsv', 'w') as f:
        for w in windows:
            f.write(f"{w['id']}\t{w['species']}\t{w['seqid']}\t{w['ws']}\t{w['we']}\n")
    print('windows', len(windows), 'bp', sum(w['we'] - w['ws'] for w in windows))


if __name__ == '__main__':
    main()
