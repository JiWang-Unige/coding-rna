"""冒烟结果检查：DEV 的 res/*.json 与关卡 C 的 res/*.json 键集、类型一致；每窗口 64 个样本；窗口数齐全；吞吐汇总。
用法： python dev_check_res.py <dev_res_dir> <gatec_res_dir> <dev_windows_manifest.json> <run_summary.json>"""
import json
import sys
from pathlib import Path

dev, ref, man, summ = map(Path, sys.argv[1:5])
rkeys = None
for p in sorted(ref.glob('*.json'))[:1]:
    r = json.load(open(p))
    rkeys = {k: type(v).__name__ for k, v in r.items()}
W = {w['id']: w for w in json.load(open(man))['windows']}
n, bad = 0, []
for p in sorted(dev.glob('*.json')):
    d = json.load(open(p))
    n += 1
    if {k: type(v).__name__ for k, v in d.items()} != rkeys:
        bad.append((p.name, 'keys'))
    if len(d['samples']) != 64 or len(d['sample_scores']) != 64:
        bad.append((p.name, 'K'))
    w = W[d['id']]
    if (d['start'], d['end'], d['strand']) != (w['ws'], w['we'], w['strand']):
        bad.append((p.name, 'coords'))
print('res files', n, 'format mismatches', bad, 'ref keys', sorted(rkeys))
s = json.load(open(summ))
print({k: s[k] for k in ('windows', 'windows_run', 'kb_single_strand', 'wall_seconds', 'encode_seconds', 'ffbs_seconds', 'viterbi_seconds', 'extract_seconds', 'peak_gpu_alloc_GB')})
for b in s['batches']:
    print(b)
