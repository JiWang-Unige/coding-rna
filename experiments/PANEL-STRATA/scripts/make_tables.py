"""Report 43: aggregate rows.json.gz -> panel_strata.json + tables.md (criteria of report 43 §3, fixed before the results).
usage: make_tables.py <results_dir>   (stdlib only)"""
import gzip
import itertools
import json
import statistics as st
import sys
from collections import Counter
from pathlib import Path

R = Path(sys.argv[1])
D = json.load(gzip.open(R / 'rows.json.gz', 'rt'))
TOOLS, SPEC, ROWS, CNT = D['tools'], D['species'], D['rows'], D['counts']
MAIN = [t for t in TOOLS if t != 'T2_post_tau1']
REFSEQ = ['dryas_octopetala', 'eschscholzia_californica', 'akebia_trifoliata', 'hakea_prostrata', 'amborella_trichopoda']
GENB = ['zizania_latifolia', 'themeda_triandra', 'juncus_effusus', 'rhynchospora_breviuscula', 'acorus_gramineus']
SPANB = [('<2kb', 0, 2000), ('2-5kb', 2000, 5000), ('5-10kb', 5000, 10000), ('10-20kb', 10000, 20000), ('20-50kb', 20000, 50000), ('>=50kb', 50000, 10**12)]
INTB = [('<1kb', 0, 1000), ('1-2kb', 1000, 2000), ('2-4kb', 2000, 4000), ('4-6kb', 4000, 6000), ('6-8kb', 6000, 8000), ('8-12kb', 8000, 12000), ('12-20kb', 12000, 20000), ('>=20kb', 20000, 10**12)]
EXB = [('1', 1, 2), ('2', 2, 3), ('3-5', 3, 6), ('6-9', 6, 10), ('10-19', 10, 20), ('20+', 20, 10**6)]
ti = {t: i for i, t in enumerate(TOOLS)}


def f1(tp, pred, ref):
    return 200 * tp / max(pred + ref, 1)


def med(x):
    return st.median(x)


def recall_bins(rows, bins, key, cond=lambda r: True):
    out = {}
    for nm, a, b in bins:
        sub = [r for r in rows if cond(r) and a <= key(r) < b]
        out[nm] = dict(n=len(sub), **{t: (100 * sum(r[5][ti[t]] == 'hit' for r in sub) / len(sub) if sub else None) for t in TOOLS})
    return out


allrows = [r for sp in SPEC for r in ROWS[sp]]
res = dict(n_ref=len(allrows))
# ---- 2. species table + check vs p6_panel_table.tsv
sp_tab = {sp: {t: dict(CNT[sp][t], F1=f1(**CNT[sp][t]), precision=100 * CNT[sp][t]['tp'] / max(CNT[sp][t]['pred'], 1), recall=100 * CNT[sp][t]['tp'] / max(CNT[sp][t]['ref'], 1)) for t in TOOLS} for sp in SPEC}
res['species_table'] = sp_tab
res['panel_median_F1'] = {t: med([sp_tab[sp][t]['F1'] for sp in SPEC]) for t in TOOLS}
tsv = Path(sys.argv[2]) if len(sys.argv) > 2 else None
chk = {}
if tsv and tsv.exists():
    lines = [l.rstrip('\n').split('\t') for l in tsv.read_text().splitlines()]
    hdr = lines[0]
    for l in lines[1:]:
        if l[0] in SPEC:
            for j, h in enumerate(hdr[1:], 1):
                if h in sp_tab[l[0]]:
                    chk[f'{l[0]}|{h}'] = dict(mine=round(sp_tab[l[0]][h]['F1'], 2), p6=float(l[j]), same=round(sp_tab[l[0]][h]['F1'], 2) == float(l[j]))
    res['p6_check'] = chk
    res['p6_check_all_same'] = all(v['same'] for v in chk.values())
    res['p6_check_mismatch'] = {k: v for k, v in chk.items() if not v['same']}
# hit-count consistency: recall from classify == tp/ref
res['hit_vs_tp'] = {sp: {t: (sum(r[5][ti[t]] == 'hit' for r in ROWS[sp]), CNT[sp][t]['tp'], len(ROWS[sp]), CNT[sp][t]['ref']) for t in TOOLS} for sp in SPEC}
# ---- 1. bins
span = lambda r: r[2]
li = lambda r: r[3]
ex = lambda r: r[1]
res['bins'] = {}
for scope, rows in [('pooled', allrows)] + [(sp, ROWS[sp]) for sp in SPEC] + [('RefSeq5', [r for sp in REFSEQ for r in ROWS[sp]]), ('GenBank5', [r for sp in GENB for r in ROWS[sp]])]:
    res['bins'][scope] = dict(span=recall_bins(rows, SPANB, span), longest_intron=recall_bins(rows, INTB, li, lambda r: r[1] >= 2), exons=recall_bins(rows, EXB, ex))
# ---- 5. pre-registered criteria
cl = {}
for t in TOOLS:
    b = res['bins']['pooled']['longest_intron']
    drop = b['4-6kb'][t] - b['2-4kb'][t]
    hi = {k: b[k][t] for k in ('8-12kb', '12-20kb', '>=20kb')}
    cond1 = drop <= -15
    cond2 = all(v is not None and v < 20 for v in hi.values())
    sb = res['bins']['pooled']['span']
    def pooled_recall(names):
        n = sum(sb[k]['n'] for k in names)
        return sum(sb[k][t] * sb[k]['n'] / 100 for k in names) / n * 100, n
    lo_r, lo_n = pooled_recall(['<2kb', '2-5kb'])
    hi_r, hi_n = pooled_recall(['10-20kb', '20-50kb', '>=50kb'])
    cl[t] = dict(drop_4_6_minus_2_4=drop, recall_ge8kb_bins=hi, cond_drop_ge15=cond1, cond_ge8kb_lt20=cond2, cliff=bool(cond1 and cond2),
                 recall_span_lt5=lo_r, n_span_lt5=lo_n, recall_span_ge10=hi_r, n_span_ge10=hi_n, ratio_ge10_over_lt5=hi_r / lo_r if lo_r else None)
res['cliff'] = cl
# ---- 3. annotation source strata
def stratum(sps):
    m = {t: med([sp_tab[sp][t]['F1'] for sp in sps]) for t in TOOLS}
    order = sorted(MAIN, key=lambda t: -m[t])
    return dict(median_F1=m, rank={t: order.index(t) + 1 for t in MAIN}, order=order)
ss = dict(RefSeq=stratum(REFSEQ), GenBank=stratum(GENB), all=stratum(SPEC))
flips = []
for a, b in itertools.combinations(MAIN, 2):
    da = ss['RefSeq']['median_F1'][a] - ss['RefSeq']['median_F1'][b]
    db = ss['GenBank']['median_F1'][a] - ss['GenBank']['median_F1'][b]
    if da * db < 0:
        flips.append(dict(pair=[a, b], RefSeq_diff=da, GenBank_diff=db))
diff = {t: ss['RefSeq']['median_F1'][t] - ss['GenBank']['median_F1'][t] for t in MAIN}
rule_b = [t for t in MAIN if abs(diff[t]) >= 5 and all(abs(diff[o]) < 2 for o in MAIN if o != t)]
ss['rank_flips'] = flips
ss['median_diff_RefSeq_minus_GenBank'] = diff
ss['rule_b_tools'] = rule_b
ss['effect_by_rule'] = bool(flips or rule_b)
ss['per_species_rank'] = {sp: {t: sorted(MAIN, key=lambda x: -sp_tab[sp][x]['F1']).index(t) + 1 for t in MAIN} for sp in SPEC}
ss['mean_rank'] = {lay: {t: st.mean(ss['per_species_rank'][sp][t] for sp in sps) for t in MAIN} for lay, sps in (('RefSeq', REFSEQ), ('GenBank', GENB))}
def flips_of(tools, A, B):
    out = []
    for a, b in itertools.combinations(tools, 2):
        da = st.median([sp_tab[sp][a]['F1'] for sp in A]) - st.median([sp_tab[sp][b]['F1'] for sp in A])
        db = st.median([sp_tab[sp][a]['F1'] for sp in B]) - st.median([sp_tab[sp][b]['F1'] for sp in B])
        if da * db < 0:
            out.append([a, b])
    return out
PUB = [t for t in MAIN if t != 'T2']
ss['rank_flips_public_tools_only'] = flips_of(PUB, REFSEQ, GENB)
REFSEQ4 = [sp for sp in REFSEQ if sp != 'amborella_trichopoda']
ss['RefSeq4_no_amborella'] = stratum(REFSEQ4)
ss['rank_flips_RefSeq4_vs_GenBank5_all8'] = flips_of(MAIN, REFSEQ4, GENB)
ss['rank_flips_RefSeq4_vs_GenBank5_public'] = flips_of(PUB, REFSEQ4, GENB)
res['source'] = ss
# ---- 4. error classes
res['errors'] = {}
for nm, cond in (('span>=10kb', lambda r: r[2] >= 10000), ('span<10kb', lambda r: r[2] < 10000)):
    sub = [r for r in allrows if cond(r)]
    res['errors'][nm] = dict(n=len(sub), tools={t: dict(Counter(r[5][ti[t]] for r in sub).most_common()) for t in TOOLS})
json.dump(res, open(R / 'panel_strata.json', 'w'), indent=1)

# ---- markdown
def fmt(v, d=1):
    return '-' if v is None else f'{v:.{d}f}'
M = []
M.append('### 4.1 面板分数对账\n')
M.append(f"与 p6_panel_table.tsv 逐位（两位小数）比较，共 {len(chk)} 格（{len(SPEC)} 种 × {len([t for t in TOOLS if t in sp_tab[SPEC[0]] and t!='T2_post_tau1'])} 个工具）：全部一致 = {res.get('p6_check_all_same')}；不一致格：{res.get('p6_check_mismatch')}\n")
M.append('### 4.2 每工具每物种精确链 F1 / 精度 / 召回（%）\n')
M.append('| 物种 | 来源 | ' + ' | '.join(TOOLS) + ' |\n|---|---|' + '---|' * len(TOOLS))
for sp in SPEC:
    M.append(f"| {sp} | {'RefSeq' if sp in REFSEQ else 'GenBank'} | " + ' | '.join(f"{fmt(sp_tab[sp][t]['F1'])} / {fmt(sp_tab[sp][t]['precision'])} / {fmt(sp_tab[sp][t]['recall'])}" for t in TOOLS) + ' |')
M.append('| 面板中位 F1 | | ' + ' | '.join(fmt(res['panel_median_F1'][t]) for t in TOOLS) + ' |')
def binbl(title, key, extra=''):
    M.append(f'\n### {title}\n')
    for scope in ['pooled']:
        b = res['bins'][scope][key]
        M.append('| 箱 | n | ' + ' | '.join(TOOLS) + ' |\n|---|---|' + '---|' * len(TOOLS))
        for nm, v in b.items():
            M.append(f"| {nm} | {v['n']} | " + ' | '.join(fmt(v[t]) for t in TOOLS) + ' |')
binbl('4.3 合并召回（%）按最长内含子分箱（≥2 外显子）', 'longest_intron')
binbl('4.4 合并召回（%）按 CDS 跨度分箱', 'span')
binbl('4.5 合并召回（%）按外显子数分箱', 'exons')
M.append('\n### 4.6 预写判读：长内含子断崖与长/短跨度召回比\n')
M.append('| 工具 | 4–6 减 2–4 kb（点） | 8–12 / 12–20 / ≥20 kb 召回 | 条件1 降幅≥15 | 条件2 ≥8kb 全<20 | 断崖 | 召回 跨度<5kb | 召回 跨度≥10kb | 比值 |\n|---|---|---|---|---|---|---|---|---|')
for t in TOOLS:
    c = cl[t]
    M.append(f"| {t} | {fmt(c['drop_4_6_minus_2_4'])} | {' / '.join(fmt(v) for v in c['recall_ge8kb_bins'].values())} | {c['cond_drop_ge15']} | {c['cond_ge8kb_lt20']} | {c['cliff']} | {fmt(c['recall_span_lt5'])} (n={c['n_span_lt5']}) | {fmt(c['recall_span_ge10'])} (n={c['n_span_ge10']}) | {fmt(c['ratio_ge10_over_lt5'],2)} |")
M.append('\n### 4.7 注释来源分层：物种 F1 的层内中位数（%）与排名（8 个工具，不含 T2_post_tau1）\n')
M.append('| 工具 | RefSeq 5 种中位 F1 | 排名 | GenBank 5 种中位 F1 | 排名 | 差（RefSeq−GenBank） |\n|---|---|---|---|---|---|')
for t in MAIN:
    M.append(f"| {t} | {fmt(ss['RefSeq']['median_F1'][t])} | {ss['RefSeq']['rank'][t]} | {fmt(ss['GenBank']['median_F1'][t])} | {ss['GenBank']['rank'][t]} | {fmt(diff[t])} |")
M.append(f"\n排名翻转的工具对（层内中位 F1 的先后顺序相反）：{[f['pair'] for f in flips] or '无'}；规则（b）命中的工具：{rule_b or '无'}。\n")
M.append(f"仅公开工具（不含 T2）的翻转对：{ss['rank_flips_public_tools_only'] or '无'}。敏感性（RefSeq 去掉 Tiberius 适用范围外的 amborella，4 种 vs GenBank 5 种）：翻转对（含 T2）{ss['rank_flips_RefSeq4_vs_GenBank5_all8'] or '无'}；仅公开工具 {ss['rank_flips_RefSeq4_vs_GenBank5_public'] or '无'}；RefSeq4 层中位 F1 " + ', '.join(f"{t} {fmt(ss['RefSeq4_no_amborella']['median_F1'][t])}" for t in MAIN) + '。\n')
M.append('逐物种排名（1 = 最高 F1，8 个工具）：\n')
M.append('| 物种 | ' + ' | '.join(MAIN) + ' |\n|---|' + '---|' * len(MAIN))
for sp in SPEC:
    M.append(f"| {sp} ({'RefSeq' if sp in REFSEQ else 'GenBank'}) | " + ' | '.join(str(ss['per_species_rank'][sp][t]) for t in MAIN) + ' |')
M.append('| 平均名次 RefSeq | ' + ' | '.join(fmt(ss['mean_rank']['RefSeq'][t]) for t in MAIN) + ' |')
M.append('| 平均名次 GenBank | ' + ' | '.join(fmt(ss['mean_rank']['GenBank'][t]) for t in MAIN) + ' |')
M.append('\n### 4.8 错误分类：长基因（CDS 跨度≥10 kb）与其余基因（占该组参考基因的 %）\n')
cats = sorted({c for g in res['errors'].values() for t in TOOLS for c in g['tools'][t]}, key=lambda c: (c != 'hit', c))
for nm in ('span>=10kb', 'span<10kb'):
    g = res['errors'][nm]
    M.append(f"\n{nm}（n = {g['n']}）\n")
    M.append('| 类别 | ' + ' | '.join(TOOLS) + ' |\n|---|' + '---|' * len(TOOLS))
    for c in cats:
        M.append(f'| {c} | ' + ' | '.join(fmt(100 * g['tools'][t].get(c, 0) / g['n']) for t in TOOLS) + ' |')
M.append('\n### 4.9 逐物种按最长内含子（≥6 kb 合并）与跨度（≥10 kb）召回（%）\n')
M.append('| 物种 | 工具 → | ' + ' | '.join(TOOLS) + ' |\n|---|---|' + '---|' * len(TOOLS))
for sp in SPEC:
    b = res['bins'][sp]
    lg = [r for r in ROWS[sp] if r[1] >= 2 and r[3] >= 6000]
    sg = [r for r in ROWS[sp] if r[2] >= 10000]
    sh = [r for r in ROWS[sp] if r[1] >= 2 and 2000 <= r[3] < 6000]
    M.append(f"| {sp} | 最长内含子 2–6 kb (n={len(sh)}) | " + ' | '.join(fmt(100 * sum(r[5][ti[t]] == 'hit' for r in sh) / max(len(sh), 1)) for t in TOOLS) + ' |')
    M.append(f"| | 最长内含子 ≥6 kb (n={len(lg)}) | " + ' | '.join(fmt(100 * sum(r[5][ti[t]] == 'hit' for r in lg) / max(len(lg), 1)) for t in TOOLS) + ' |')
    M.append(f"| | 跨度 ≥10 kb (n={len(sg)}) | " + ' | '.join(fmt(100 * sum(r[5][ti[t]] == 'hit' for r in sg) / max(len(sg), 1)) for t in TOOLS) + ' |')
(R / 'tables.md').write_text('\n'.join(M) + '\n')
print('\n'.join(M))
