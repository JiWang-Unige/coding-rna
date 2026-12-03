"""T2 vs T2+homology hint (report 41 sampled blocks) scored against R1 and R2 for one species. stdlib.
usage: altref_hint_D.py <species> <refkeys.json> <blocks_manifest.json> <chains_dir> <wstar.json> <out.json>
Block rule of report 41 / gateb_score: pred = chains on both strands with CDS>=96 and first CDS start in the core; ref = ref keys with first CDS start in the core."""
import json
import sys
sp, rk, bm, cd, ws, out = sys.argv[1:7]
RK = json.load(open(rk))
wst = json.load(open(ws))['wstar'] if 'wstar' in json.load(open(ws)) else None
blocks = [b for b in json.load(open(bm))['windows'] if b['species'] == sp]


def pk(d, core):
    a, b = core
    o = set()
    for st, x in d['strands'].items():
        for c in x['chains']:
            ex = tuple((int(p), int(q)) for p, q in c['exons'])
            if sum(q - p for p, q in ex) >= 96 and a <= ex[0][0] < b:
                o.add((st, ex))
    return o


def f1(tp, p, r):
    return 200 * tp / (p + r) if p + r else float('nan')


res = {'wstar': wst, 'n_blocks': len(blocks)}
tot = {c: {r: [0, 0, 0] for r in ('R1', 'R2')} for c in ('T2', 'H')}
for b in blocks:
    a, e = b['core']
    for r in ('R1', 'R2'):
        ks = {(st, tuple(tuple(x) for x in ex)) for st, ex in RK[b['seqid']][r] if a <= ex[0][0] < e}
        b[r] = ks
    for c in ('T2', 'H'):
        d = json.load(open(f"{cd}/{b['id']}_{c}.json"))
        p = pk(d, b['core'])
        for r in ('R1', 'R2'):
            t = tot[c][r]
            t[0] += len(p & b[r]); t[1] += len(p); t[2] += len(b[r])
res['counts'] = tot
res['F1'] = {c: {r: f1(*v) for r, v in d.items()} for c, d in tot.items()}
res['D_H_minus_T2'] = {r: res['F1']['H'][r] - res['F1']['T2'][r] for r in ('R1', 'R2')}
inter = sum(len(b['R1'] & b['R2']) for b in blocks)
res['ref_in_blocks'] = dict(R1=sum(len(b['R1']) for b in blocks), R2=sum(len(b['R2']) for b in blocks), both=inter)
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
