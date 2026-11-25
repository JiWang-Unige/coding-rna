"""协议 42 C1-1：枚举 DEV（缓冲版，去掉 dropped）与关卡 C 全部候选，翻译并去重蛋白。
蛋白 = 基因方向 CDS 按 3 碱基翻译，在第一个终止密码子处截断并去掉 '*'（H.protein 的约定去掉末尾 '*'）。N 密码子 = X。
输出（OUT 目录）：
  proteins.fa        去重蛋白，id = sha1(蛋白串)[:16]，按 id 排序
  prot_len.tsv       id, 长度
  cand_map.tsv.gz    set, window_id, 候选结构(JSON), protein_id, vit_protein_id(同基因座 Viterbi 蛋白，无则 -), diff_lo, diff_hi（候选蛋白里与 Viterbi 蛋白不同的区间 [lo,hi)，无 Viterbi 或相同则空）, vit_diff_hi（该差异区在 Viterbi 蛋白里的终点）
  local_tasks.tsv    局部 ESM 打分任务：蛋白 id, 中心位置（0 基残基号；候选取 (lo+hi)//2，Viterbi 取 (lo+vit_hi)//2）
  stats.json         条数与长度分布
用法： ~/gatea-venv/bin/python c1_1_enum.py OUT_DIR
"""
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import g03_common as G
import hf_common as H


def prot_of(dna):
    p = H.translate(dna)
    i = p.find('*')
    return (p if i < 0 else p[:i])


def pid(p):
    return hashlib.sha1(p.encode()).hexdigest()[:16]


def diff_span(pc, pv):
    n = min(len(pc), len(pv))
    a = 0
    while a < n and pc[a] == pv[a]:
        a += 1
    s = 0
    while s < n - a and pc[len(pc) - 1 - s] == pv[len(pv) - 1 - s]:
        s += 1
    return a, len(pc) - s, len(pv) - s     # 候选蛋白里的差异区 [a, len(pc)-s)；Viterbi 蛋白里的差异区 [a, len(pv)-s)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    prots, rows = {}, []
    def do(setname, recs, res_dir, seqs):
        for rec in recs:
            loc = G.Locus(rec, G.load_locus(rec, res_dir))
            s = seqs[rec['id']]
            P = {e: prot_of(H.cds_dna(s, rec['ws'], e, rec['strand'])) for e in loc.cands}
            vp = [P[e] for e in loc.vit if e in P]
            vpp = vp[0] if vp else None
            for e in loc.cands:
                p = P[e]; k = pid(p); prots[k] = p
                lo = hi = vhi = ''
                if vpp is not None and p != vpp:
                    lo, hi, vhi = diff_span(p, vpp)
                rows.append((setname, rec['id'], json.dumps(e), k, pid(vpp) if vpp is not None else '-', lo, hi, vhi))
    dev_seqs = G.read_fasta_any(G.EXP / 'data' / 'dev_windows.fa.gz')
    do('dev', G.load_dev(), G.DEV_RES, dev_seqs)
    recs, _ = G.load_gatec()
    do('gatec', recs, G.GC_RES, G.read_fasta_any(H.GATEC / 'data' / 'windows.fa'))
    keys = sorted(prots)
    with open(out / 'proteins.fa', 'w') as f:
        for k in keys:
            f.write(f'>{k}\n{prots[k]}\n')
    with open(out / 'prot_len.tsv', 'w') as f:
        for k in keys:
            f.write(f'{k}\t{len(prots[k])}\n')
    with gzip.open(out / 'cand_map.tsv.gz', 'wt') as f:
        f.write('set\twindow_id\tstruct\tprotein_id\tvit_protein_id\tdiff_lo\tdiff_hi\tvit_diff_hi\n')
        for r in rows:
            f.write('\t'.join(map(str, r)) + '\n')
    L = np.array([len(prots[k]) for k in keys])
    loc_pairs = {(r[3], r[4], r[5], r[6], r[7]) for r in rows if r[5] != ''}
    tasks = set()                                       # 局部打分任务：(蛋白 id, 中心)；候选与其 Viterbi 蛋白各一个，按 (id, 中心) 去重
    for (c, v, lo, hi, vhi) in loc_pairs:
        tasks.add((c, (lo + hi) // 2)); tasks.add((v, (lo + vhi) // 2))
    with open(out / 'local_tasks.tsv', 'w') as f:
        for c, m in sorted(tasks):
            f.write(f'{c}\t{m}\n')
    st = dict(n_candidates=len(rows), n_unique_protein=len(keys), n_unique_cds_note='见 g03 PSAURON：105,987 条唯一 CDS',
              len_mean=float(L.mean()), len_median=float(np.median(L)), len_pcts={str(q): float(np.percentile(L, q)) for q in (1, 5, 25, 50, 75, 90, 95, 99, 100)},
              n_gt1022=int((L > 1022).sum()), residues_total=int(L.sum()), residues_gt1022=int(L[L > 1022].sum()),
              n_local_pairs=len(loc_pairs), n_local_tasks=len(tasks), n_local_unique_cand_prot=len({x[0] for x in loc_pairs}))
    json.dump(st, open(out / 'stats.json', 'w'), indent=1)
    print(json.dumps(st, indent=1))


if __name__ == '__main__':
    main()
