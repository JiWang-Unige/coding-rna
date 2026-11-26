"""C4 读数据：候选链（T2 基因级后验文件）与参考键。与 experiments/C3-CALIB/scripts/c3_calib.py 同一计数规则：
按精确 CDS 链去重（两条链合并），只保留 CDS >= 96 bp；命中 = 链键属于该序列的参考键集合。"""
import glob
import json
import pickle
from pathlib import Path

import c4_core as C


def ref_keys(ref_pkl):
    r = pickle.load(open(ref_pkl, 'rb'))
    seq = r.get('seq')
    ks = set()
    for t in r['refs']:
        ks.add((t['seqid'], t['strand'], tuple(sorted((int(a), int(b)) for a, b, _ in t['CDS']))))
    return ks, r['length']


def load_candidates(post_dir, seq):
    """-> list of (key, log_p, stratum)；post_dir/<seq>_{+,-}.json"""
    seen = {}
    for st in '+-':
        d = json.load(open(Path(post_dir) / f'{seq}_{st}.json'))
        for g in d['genes']:
            ex = tuple(sorted((int(a), int(b)) for a, b in g['exons']))
            if C.cds_len(ex) < 96:
                continue
            k = (seq, st, ex)
            if k not in seen:
                seen[k] = float(g['log_p'])
    return [(k, lp, C.stratum(k[2])) for k, lp in seen.items()]


def seqs_in(post_dir):
    return sorted({Path(f).name.rsplit('_', 1)[0] for f in glob.glob(str(Path(post_dir) / '*.json'))})
