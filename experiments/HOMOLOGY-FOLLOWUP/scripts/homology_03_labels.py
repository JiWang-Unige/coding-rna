"""协议 42 §3.2 D0 行：把 MMseqs2 的 m8 结果切成同源层标签（判据逐字照协议，不改）。
  高同源   存在命中：一致度 >= 70%，query 覆盖 >= 80% 且 target 覆盖 >= 80%（E <= 1e-5）
  无同源   E <= 1e-5 且 query、target 覆盖都 >= 50% 的命中一个也没有
  中间     其余
覆盖度 = 比对区长度 / 序列长度（m8 的 qstart..qend / tstart..tend）。
用法：homology_03_labels.py <m8> <panel proteins dir> <out_prefix> [lib_name]
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

ID_HI, COV_HI, COV_LO, EVAL = 70.0, 0.8, 0.5, 1e-5
PANEL = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'zizania_latifolia', 'themeda_triandra', 'juncus_effusus',
         'rhynchospora_breviuscula', 'acorus_gramineus', 'amborella_trichopoda']


def classify(hits):
    """hits：[(target, pident%, qcov, tcov, evalue, bits)]。返回 (label, best 的摘要)。"""
    ok = [h for h in hits if h[4] <= EVAL]
    filt = [h for h in ok if h[2] >= COV_LO and h[3] >= COV_LO]
    hi = [h for h in filt if h[1] >= ID_HI and h[2] >= COV_HI and h[3] >= COV_HI]
    if hi:
        return 'high', max(hi, key=lambda h: h[5])
    if not filt:
        return 'none', (max(ok, key=lambda h: h[5]) if ok else None)
    return 'mid', max(filt, key=lambda h: h[5])


def main(m8, pdir, prefix, lib='full'):
    hits = defaultdict(list)
    for line in open(m8):
        q, t, pid, aln, ql, tl, qs, qe, ts, te, ev, bits = line.rstrip('\n').split('\t')
        hits[q].append((t, float(pid), (int(qe) - int(qs) + 1) / int(ql), (int(te) - int(ts) + 1) / int(tl), float(ev), float(bits)))
    mx = max((h[1] for v in hits.values() for h in v), default=100.0)
    if mx <= 1.0:        # 某些 MMseqs2 版本把 pident 输出为 0-1 小数
        hits = {q: [(t, p * 100, a, b, c, d) for t, p, a, b, c, d in v] for q, v in hits.items()}
    rows, summ = [], {}
    for sp in PANEL:
        meta = [l.rstrip('\n').split('\t') for l in open(Path(pdir) / f'{sp}.tsv')]
        cols = meta[0]
        cnt = defaultdict(int)
        n_weak = 0
        for m in meta[1:]:
            d = dict(zip(cols, m))
            q = f'{sp}|{d["ref_id"]}'
            lab, best = classify(hits.get(q, []))
            cnt[lab] += 1
            weak = int(lab == 'none' and best is not None)          # 有 E<=1e-5 命中但覆盖度不够（仍按协议归无同源）
            n_weak += weak
            rows.append([sp, d['ref_id'], d['gene_id'], d['seqid'], d['strand'], d['n_exon'], d['cds_bp'], d['aa_len'], lab,
                         '' if best is None else best[0], '' if best is None else f'{best[1]:.1f}', '' if best is None else f'{best[2]:.3f}',
                         '' if best is None else f'{best[3]:.3f}', '' if best is None else f'{best[4]:.2e}', weak])
        n = sum(cnt.values())
        summ[sp] = dict(n=n, high=cnt['high'], mid=cnt['mid'], none=cnt['none'], frac_high=round(cnt['high'] / n, 4), frac_mid=round(cnt['mid'] / n, 4),
                        frac_none=round(cnt['none'] / n, 4), none_with_weak_hit=n_weak)
    tot = {k: sum(summ[s][k] for s in PANEL) for k in ('n', 'high', 'mid', 'none', 'none_with_weak_hit')}
    summ['ALL'] = tot
    hdr = ['species', 'ref_id', 'gene_id', 'seqid', 'strand', 'n_exon', 'cds_bp', 'aa_len', 'label', 'best_target', 'best_pident', 'best_qcov', 'best_tcov', 'best_evalue',
           'none_but_weak_hit']
    with open(f'{prefix}_labels_{lib}.tsv', 'w') as f:
        f.write('\t'.join(hdr) + '\n')
        for r in rows:
            f.write('\t'.join(map(str, r)) + '\n')
    json.dump(dict(lib=lib, rule=dict(high=f'pident>={ID_HI}, qcov>={COV_HI}, tcov>={COV_HI}, E<={EVAL}', none=f'no hit with E<={EVAL}, qcov>={COV_LO}, tcov>={COV_LO}'),
                   summary=summ), open(f'{prefix}_summary_{lib}.json', 'w'), indent=1)
    for sp in PANEL + ['ALL']:
        print(sp, summ[sp])


if __name__ == '__main__':
    main(*sys.argv[1:5])
