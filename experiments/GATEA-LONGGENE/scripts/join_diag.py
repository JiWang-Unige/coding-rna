"""Protocol 47 §6 (descriptive, after the verdict): for accepted joins whose two pieces overlap one reference (same_ref seams), does the re-decoded joined
gene hit the reference exactly, and if not, is the bridged reference intron (the one containing the original gap) present exactly in the joined gene?
usage: join_diag.py <post_root> <refcache> <runs.jsonl> <res_dir> <t> <delta> <out.json>"""
import json, sys
from collections import Counter
import join_score as J

post, refdir, runs_p, res, t, dl, outp = sys.argv[1:8]
t, dl = float(t), float(dl)
base, sp_of = J.load_base(post)
refs = J.load_refs(refdir, sorted(base))
runs = J.load_runs(runs_p, res)
byseq = {}
for s, rows in refs.items():
    for st, k, span in rows:
        byseq.setdefault((s, st), []).append(k)
c, jfrac = Counter(), []
uref, uhit = set(), set()          # unique references behind same-reference seams (review R1, N-2)
for run in runs:
    seg = J.choose(run, t, dl)
    if seg is None:
        continue
    R = byseq.get((run['seq'], run['strand']), [])
    chains = [tuple(tuple(e) for e in ch['exons']) for ch in seg['chains']]
    for i in range(run['k'] - 1):
        if not (seg['mask'] >> i) & 1:
            continue
        a, b = run['genes'][i], run['genes'][i + 1]
        ra = [k for k in R if k[0][0] < a[-1][1] and k[-1][1] > a[0][0] and J.ov_bp(k, a) >= J.MIN_BP]
        rb = [k for k in R if k[0][0] < b[-1][1] and k[-1][1] > b[0][0] and J.ov_bp(k, b) >= J.MIN_BP]
        both = [k for k in ra if k in rb]
        if not both:
            continue
        r = both[0]
        jg = max(chains, key=lambda ch: J.ov_bp(ch, r)) if chains else None
        if jg is None or J.ov_bp(jg, r) == 0:
            c['no_joined_gene'] += 1
            continue
        uref.add((run['seq'], run['strand'], r))
        if jg == r:
            c['exact_hit'] += 1
            uhit.add((run['seq'], run['strand'], r))
            continue
        rint = [(r[x][1], r[x + 1][0]) for x in range(len(r) - 1)]
        jint = {(jg[x][1], jg[x + 1][0]) for x in range(len(jg) - 1)}
        gap_mid = (a[-1][1] + b[0][0]) // 2
        bridged = [iv for iv in rint if iv[0] <= gap_mid < iv[1]]
        jfrac.append(sum(iv in jint for iv in rint) / max(len(rint), 1))
        if not bridged:
            c['miss_gap_not_in_ref_intron'] += 1
        elif bridged[0] in jint:
            c['miss_bridged_intron_exact_other_error'] += 1
        else:
            left_ok = any(x[0] == bridged[0][0] for x in jint)
            right_ok = any(x[1] == bridged[0][1] for x in jint)
            # genomic-ascending intron (left, right): '+' strand left = donor, '-' strand left = acceptor (fixed 2026-12-15 after ChatGPT review R1, N-1)
            don_ok, acc_ok = (left_ok, right_ok) if run['strand'] == '+' else (right_ok, left_ok)
            c['miss_bridged_intron_wrong_' + ('donor_ok' if don_ok else 'acceptor_ok' if acc_ok else 'both_wrong')] += 1
out = dict(t=t, delta=dl, unit='same-reference seam (not unique gene)', counts=dict(c), n_unique_refs=len(uref), n_unique_refs_exact=len(uhit), mean_ref_intron_recovered_in_missed=sum(jfrac) / max(len(jfrac), 1), n_missed=len(jfrac))
json.dump(out, open(outp, 'w'), indent=1)
print(json.dumps(out, indent=1))
