"""Protocol 47 §3.1-3.3: candidate runs for the cross-window joiner, from a baseline prediction with per-gene log_p.  CPU only, reads no reference.
usage: join_prep.py <post_dir_glob_root> <out_runs.jsonl> [--species a,b] [--t -1] [--gap-min 1000] [--gap-max 16000] [--flank 2000] [--kmax 6]
  <post_dir_glob_root>/<species>/tau1/<contig>_<strand>.json   {genes:[{exons,gain,log_p}]}   (panel post_T2 layout; DEV uses species key 'dev')
  contig lengths: from a json {contig: length} given by --lengths (needed to clip the region)
Output: one json per line: id, species, seq, strand, ws, we, genes (list of exon lists, left to right), seams (list of dict gap, min_logp, opp), k
A run is a maximal chain of consecutive candidate pairs; k > kmax runs are written with skip=true (kept unchanged, counted).
"""
import argparse
import glob
import json
from bisect import bisect_left
from pathlib import Path


def load_genes(path):
    out = []
    for g in json.load(open(path))['genes']:
        ex = [(int(a), int(b)) for a, b in g['exons']]
        if sum(b - a for a, b in ex) >= 96:
            out.append(dict(ex=ex, lo=ex[0][0], hi=ex[-1][1], logp=float(g['log_p'])))
    # unique chains (same exon chain listed twice counts once, as in the scorers)
    seen, uniq = set(), []
    for g in sorted(out, key=lambda g: (g['lo'], g['hi'])):
        k = tuple(g['ex'])
        if k not in seen:
            seen.add(k)
            uniq.append(g)
    return uniq


def opp_inside(opp, lo, hi):
    """any opposite-strand gene fully inside (lo, hi); opp sorted by lo"""
    i = bisect_left([g['lo'] for g in opp], lo)
    return any(g['hi'] <= hi for g in opp[i:] if g['lo'] < hi)


def seg_intervals(genes, mask):
    """genomic [lo, hi) intervals where background is forbidden, for seam bitmask `mask` (bit s = seam between gene s and s+1)"""
    k = len(genes)
    out, i = [], 0
    while i < k:
        j = i
        while j < k - 1 and (mask >> j) & 1:
            j += 1
        if j > i:
            out.append((genes[i][0][0], max(e[-1][1] for e in genes[i:j + 1])))
        i = j + 1
    return out


def runs_for(genes, opp, t, gmin, gmax):
    """-> list of runs, each a list of gene indices (consecutive), and seam info"""
    opp = sorted(opp, key=lambda g: g['lo'])
    cand = []
    for i in range(len(genes) - 1):
        a, b = genes[i], genes[i + 1]
        gap = b['lo'] - a['hi']
        ok = gmin <= gap < gmax and min(a['logp'], b['logp']) < t and not opp_inside(opp, a['hi'], b['lo'])
        cand.append(ok)
    runs, cur = [], None
    for i, ok in enumerate(cand):
        if ok:
            if cur is None:
                cur = [i, i + 1]
            else:
                cur.append(i + 1)
        else:
            if cur:
                runs.append(cur)
            cur = None
    if cur:
        runs.append(cur)
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('out')
    ap.add_argument('--lengths', required=True)
    ap.add_argument('--species', default='')
    ap.add_argument('--t', type=float, default=-1.0)
    ap.add_argument('--gap-min', type=int, default=1000)
    ap.add_argument('--gap-max', type=int, default=16000)
    ap.add_argument('--flank', type=int, default=2000)
    ap.add_argument('--kmax', type=int, default=6)
    a = ap.parse_args()
    L = json.load(open(a.lengths))
    root = Path(a.root)
    species = a.species.split(',') if a.species else sorted(p.name for p in root.iterdir() if p.is_dir())
    n = dict(runs=0, skipped=0, genes=0, bp=0)
    with open(a.out, 'w') as fo:
        for sp in species:
            seqs = sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(root / sp / 'tau1' / '*.json'))})
            for s in seqs:
                g = {st: load_genes(root / sp / 'tau1' / f'{s}_{st}.json') for st in '+-'}
                for st in '+-':
                    genes = g[st]
                    for r in runs_for(genes, g['-' if st == '+' else '+'], a.t, a.gap_min, a.gap_max):
                        gs = [genes[i] for i in r]
                        ws, we = max(0, gs[0]['lo'] - a.flank), min(L[s], max(x['hi'] for x in gs) + a.flank)
                        seams = [dict(gap=y['lo'] - x['hi'], min_logp=min(x['logp'], y['logp'])) for x, y in zip(gs, gs[1:])]
                        rid = f'{s}_{st}_{gs[0]["lo"]}'
                        rec = dict(id=rid, species=sp, seq=s, strand=st, ws=ws, we=we, k=len(gs), genes=[x['ex'] for x in gs], logp=[x['logp'] for x in gs],
                                   seams=seams, skip=len(gs) > a.kmax)
                        fo.write(json.dumps(rec) + '\n')
                        n['runs'] += 1
                        n['skipped'] += rec['skip']
                        n['genes'] += len(gs)
                        n['bp'] += 0 if rec['skip'] else we - ws
            print(sp, json.dumps(n), flush=True)
    print(json.dumps(n))


if __name__ == '__main__':
    main()
