"""协议 42 §3.2 C5-1：竞争剪接基序基因座组的构建（DEV 缓冲版划分，参考真值；本地 CPU；不读任何模型输出）。

定义（在任何探针结果之前写定）：
* 对象 = DEV 每条主参考（窗口）里，CDS 内相邻外显子之间的每个内含子的供体边界和受体边界。内含子两端必须自身合法：供体 GT 或 GC，受体 AG（基因方向）；
  否则该边界不构成基因座组（计入 skipped_true_noncanonical）。真 CDS 必须是合法 ORF：长度是 3 的倍数、只有末尾一个终止密码子，否则整条参考跳过。
* 竞争位点 = 同一内含子的同一端，在 ±30 nt（不含 0）内移动一个边界后，满足：
    1. 新位点本身是合法基序（供体 GT/GC，受体 AG；无 N）；
    2. 保持可行阅读框：只移动这一个边界，新的完整 CDS 长度是 3 的倍数、且只有末尾一个终止密码子（等价于只留下 |偏移| 是 3 的倍数且没有新生终止密码子的位点）；
    3. 外显子长度 >= 3 nt，新内含子长度 >= 20 nt；
    4. 不是同一基因其他异构体（other_isoforms）已注释的同类边界。
* 基因座组 = (真位点, 竞争位点集合)，至少 1 个竞争位点才成组。同一基因组内的多条异构体共享的同一真边界只保留第一次出现（按窗口 id 升序）。
* 组按 DEV 子集（fit / select / gate）归类，窗口已按缓冲版划分隔离。
输出：results/c5_1/groups.json.gz（每组一行）、results/c5_1/groups_summary.json。
坐标：全部用基因方向（oriented）坐标；cut c = 位于 oriented[c-1] 与 oriented[c] 之间的切口；供体 c = 内含子第一个碱基下标，受体 c = 内含子末碱基之后的下标（= 下一个外显子起点）。
"""
import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hf_common as H                                     # noqa: E402

EXP = HERE.parent
MAX_SHIFT = 30
MIN_INTRON = 20
MIN_EXON = 3
DONORS = ('GT', 'GC')
ACCEPTOR = 'AG'


def oriented_exons(rec, L):
    """基因组局部外显子 [a,b) -> 基因方向 [s,e)（按基因方向升序）。"""
    ex = [(a - rec['ws'], b - rec['ws']) for a, b in rec['cds']]
    if rec['strand'] == '+':
        return ex
    return [(L - b, L - a) for a, b in reversed(ex)]


def orf_ok(cds):
    p = H.translate(cds)
    return len(cds) % 3 == 0 and len(cds) >= 6 and p.endswith('*') and '*' not in p[:-1]


def cds_of(O, exons):
    return ''.join(O[s:e] for s, e in exons)


def legal(O, role, c):
    if role == 'donor':
        return 0 <= c and c + 2 <= len(O) and O[c:c + 2] in DONORS
    return 2 <= c <= len(O) and O[c - 2:c] == ACCEPTOR


def other_cuts(rec, L, role):
    """同一基因其他异构体的已注释同类边界（oriented cut 集合）。"""
    out = set()
    for iso in rec.get('other_isoforms', []):
        sub = dict(rec, cds=iso)
        ex = oriented_exons(sub, L)
        for j in range(len(ex) - 1):
            out.add(ex[j][1] if role == 'donor' else ex[j + 1][0])
    return out


def window_groups(rec, seq, stats):
    L = len(seq)
    O = seq.upper() if rec['strand'] == '+' else H.rc(seq.upper())
    ex = oriented_exons(rec, L)
    if len(ex) < 2:
        return []
    if not orf_ok(cds_of(O, ex)):
        stats['ref_bad_orf'] += 1
        return []
    groups = []
    for j in range(len(ex) - 1):
        for role in ('donor', 'acceptor'):
            c0 = ex[j][1] if role == 'donor' else ex[j + 1][0]
            if not legal(O, role, c0):
                stats['skipped_true_noncanonical'] += 1
                continue
            known = other_cuts(rec, L, role)
            comps = []
            for d in range(-MAX_SHIFT, MAX_SHIFT + 1):
                if d == 0:
                    continue
                c = c0 + d
                stats['cand_shifts'] += 1
                if not legal(O, role, c):
                    stats['rej_motif'] += 1
                    continue
                if c in known:
                    stats['rej_annotated'] += 1
                    continue
                new = list(ex)
                if role == 'donor':
                    new[j] = (ex[j][0], c)
                    intron = ex[j + 1][0] - c
                    exon = c - ex[j][0]
                else:
                    new[j + 1] = (c, ex[j + 1][1])
                    intron = c - ex[j][1]
                    exon = ex[j + 1][1] - c
                if exon < MIN_EXON or intron < MIN_INTRON:
                    stats['rej_geometry'] += 1
                    continue
                if not orf_ok(cds_of(O, new)):
                    stats['rej_orf' if d % 3 == 0 else 'rej_frame'] += 1
                    continue
                comps.append(c)
            if not comps:
                stats['no_competitor'] += 1
                continue
            g_cut = c0 if rec['strand'] == '+' else L - c0
            groups.append(dict(window=rec['id'], species=rec['species'], gene=rec['gene_id'], ref=rec['ref_id'], split=rec['split'], strand=rec['strand'],
                               role=role, intron=j, n_introns=len(ex) - 1, L=L, true=c0, comps=comps, deltas=[c - c0 for c in comps],
                               key=f"{rec['seqid']}:{rec['strand']}:{role}:{rec['ws'] + g_cut}"))
    return groups


def summarize(groups, stats):
    def dist(gs):
        cnt = Counter(abs(d) for g in gs for d in g['deltas'])
        return {str(k): cnt[k] for k in sorted(cnt)}
    out = dict(params=dict(max_shift=MAX_SHIFT, min_intron=MIN_INTRON, min_exon=MIN_EXON, donors=list(DONORS), acceptor=ACCEPTOR),
               stats=dict(stats), n_groups=len(groups), subsets={})
    for sp in ('fit', 'select', 'gate'):
        gs = [g for g in groups if g['split'] == sp]
        cnt = Counter(abs(d) for g in gs for d in g['deltas'])
        n_pairs = sum(len(g['comps']) for g in gs)
        out['subsets'][sp] = dict(
            groups=len(gs), genes=len({g['gene'] for g in gs}), windows=len({g['window'] for g in gs}), pairs=n_pairs,
            by_species=dict(Counter(g['species'] for g in gs)), by_role=dict(Counter(g['role'] for g in gs)),
            competitors_per_group=dict(sorted(Counter(len(g['comps']) for g in gs).items())),
            abs_offset_pairs={str(k): cnt[k] for k in sorted(cnt)},
            groups_with_3nt=sum(1 for g in gs if any(abs(d) == 3 for d in g['deltas'])),
            groups_3nt_only=sum(1 for g in gs if all(abs(d) == 3 for d in g['deltas'])),
            donors_3nt=sum(1 for g in gs if g['role'] == 'donor' and any(abs(d) == 3 for d in g['deltas'])),
            acceptors_3nt=sum(1 for g in gs if g['role'] == 'acceptor' and any(abs(d) == 3 for d in g['deltas'])))
    out['overall_abs_offset_pairs'] = dist(groups)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(EXP / 'results' / 'c5_1'))
    ap.add_argument('--limit', type=int, default=0, help='只处理前 N 个窗口（测试用）')
    args = ap.parse_args()
    sys.path.insert(0, str(HERE))
    import g03_common as G
    recs = sorted(G.load_dev(), key=lambda r: r['id'])
    if args.limit:
        recs = recs[:args.limit]
    fa = G.read_fasta_any(EXP / 'data' / 'dev_windows.fa.gz')
    stats, groups, seen = Counter(), [], set()
    for rec in recs:
        seq = fa[rec['id']]
        assert len(seq) == rec['we'] - rec['ws'], rec['id']
        for g in window_groups(rec, seq, stats):
            if g['key'] in seen:
                stats['dup_across_isoforms'] += 1
                continue
            seen.add(g['key'])
            groups.append(g)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / 'groups.json.gz', 'wt') as f:
        for g in groups:
            f.write(json.dumps(g) + '\n')
    summ = summarize(groups, stats)
    json.dump(summ, open(out / 'groups_summary.json', 'w'), indent=1, ensure_ascii=False)
    print(json.dumps(summ, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()
