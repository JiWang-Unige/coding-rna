"""描述性规则（§3，文档 45）：读 score_<species>.json -> RS_m、排名翻转、|RS| 离群。stdlib。 usage: altref_rules.py <out.json> <score1.json> [score2.json ...]"""
import itertools
import json
import statistics as st
import sys
out, files = sys.argv[1], sys.argv[2:]
res = {}
for f in files:
    d = json.load(open(f))
    T = d['totals']
    tools = list(T)
    rs = {t: T[t]['R1']['F1'] - T[t]['R2']['F1'] for t in tools}
    flips = [(a, b) for a, b in itertools.combinations(tools, 2)
             if (T[a]['R1']['F1'] - T[b]['R1']['F1']) * (T[a]['R2']['F1'] - T[b]['R2']['F1']) < 0]
    outl = {t: abs(rs[t]) - st.median([abs(rs[u]) for u in tools if u != t]) for t in tools}
    res[d['key']] = dict(RS=rs, flips=flips, absRS_minus_median_others=outl, rule_flip=bool(flips), rule_outlier=[t for t, v in outl.items() if v >= 3],
                         rank_R1=sorted(tools, key=lambda t: -T[t]['R1']['F1']), rank_R2=sorted(tools, key=lambda t: -T[t]['R2']['F1']),
                         ref_vs_ref=d['ref_vs_ref'])
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps({k: {x: v[x] for x in ('flips', 'rule_flip', 'rule_outlier')} | {'out': {t: round(a, 2) for t, a in v['absRS_minus_median_others'].items()}} for k, v in res.items()}, indent=1))
