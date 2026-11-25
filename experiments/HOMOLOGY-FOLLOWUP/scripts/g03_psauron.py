"""PSAURON（salzberg-lab，MIT；pip 包 psauron 1.1.3，本地 CPU，CLI 默认六框打分逻辑：框内概率 + 5 个框外概率）对 DEV 与关卡 C 的全部候选 CDS 打分。
包以 --no-deps 装在 ~/psauron-pkg（不动 gatea-venv）。结果按 DNA 的 sha1 键存 JSONL，可续跑。
用法： python g03_psauron.py enum            （只统计候选数与 DNA 总长）
       python g03_psauron.py run SHARD NSHARD THREADS
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, '/Users/jiwang/psauron-pkg')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import g03_common as G
import hf_common as H

OUT = G.EXP / 'results' / 'g03' / 'psauron'


def enumerate_dna():
    """返回 {key: dna}。DEV（fit/select/gate）+ 关卡 C 全部候选。"""
    out = {}
    dev_seqs = G.read_fasta_any(G.EXP / 'data' / 'dev_windows.fa.gz')
    for rec in G.load_dev():
        loc = G.Locus(rec, G.load_locus(rec, G.DEV_RES))
        s = dev_seqs[rec['id']]
        for e in loc.cands:
            dna = H.cds_dna(s, rec['ws'], e, rec['strand'])
            out[G.dna_key(dna)] = dna
    recs, _ = G.load_gatec()
    gseqs = G.read_fasta_any(H.GATEC / 'data' / 'windows.fa')
    for rec in recs:
        loc = G.Locus(rec, G.load_locus(rec, G.GC_RES))
        s = gseqs[rec['id']]
        for e in loc.cands:
            dna = H.cds_dna(s, rec['ws'], e, rec['strand'])
            out[G.dna_key(dna)] = dna
    return out


def load_all():
    ps = {}
    for p in sorted(OUT.glob('shard_*.jsonl')):
        for line in open(p):
            k, orf, arf = json.loads(line)
            ps[k] = (orf, np.array(arf))
    return ps


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mode = sys.argv[1]
    allv = enumerate_dna()
    keys = sorted(allv)
    print('unique CDS', len(keys), 'mean len', np.mean([len(allv[k]) for k in keys]), flush=True)
    if mode == 'enum':
        return
    shard, nshard, threads = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    import torch
    torch.set_num_threads(threads)
    import psauron.psauron as P
    model = P.load_model(True)
    mine = keys[shard::nshard]
    fp = OUT / f'shard_{shard}.jsonl'
    done = set()
    if fp.exists():
        done = {json.loads(l)[0] for l in open(fp)}
    todo = [k for k in mine if k not in done]
    print('shard', shard, 'todo', len(todo), flush=True)
    t0 = time.time()
    for i in range(0, len(todo), 100):
        ks = todo[i:i + 100]
        seq = [allv[k].upper().replace('N', 'A') for k in ks]
        orf_aa = [P.translate(x).replace('*', '') for x in seq]
        arf_aa = []
        for x in seq:
            rc = P.reverse_complement(x)
            arf_aa += [P.translate(y).replace('*', '') or 'GALDALFELVIS' for y in (x[1:], x[2:], rc, rc[1:], rc[2:])]
        # psauron CLI 的最小长度 5 aa 过滤：短于 5 aa 的给 NaN（候选 CDS >= 96 bp，实际不会触发）
        orf, _ = P.score_seq(orf_aa, model, True, False, False)
        arf, _ = P.score_seq(arf_aa, model, True, False, False)
        arf = np.asarray(arf).reshape(-1, 5)
        with open(fp, 'a') as f:
            for k, o, a in zip(ks, orf, arf):
                f.write(json.dumps([k, float(o), [float(v) for v in a]]) + '\n')
        el = time.time() - t0
        print(f'shard {shard} {i + len(ks)}/{len(todo)} {el:.0f}s', flush=True)


if __name__ == '__main__':
    main()
