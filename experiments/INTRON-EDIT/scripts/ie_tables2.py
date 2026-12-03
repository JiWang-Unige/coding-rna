"""Markdown tables for the section 8.2 / 8.3 reports from results/fair/fair_stats.json and results/confirm/confirm_stats.json (numbers only come from those files).
usage: ie_tables2.py            -> results/fair/fair_tables.md, results/confirm/confirm_tables.md"""
import json
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / 'results'
p = lambda x: f'{100 * x:.1f}'
cs = lambda c: f"{100 * c['point']:+.1f} [{100 * c['lo']:.1f}, {100 * c['hi']:.1f}]"
CONDS = ['WT', 'ext_4k', 'ext_8k', 'ext_16k', 'sham_ins_8k', 'sham_ins_16k', 'ext_8k_shuf']


def tool_table(res, keys, field='hit', conds=CONDS):
    L = ['| 工具/方案 | ' + ' | '.join(conds) + ' | sham8-ext8 | sham16-ext16 | 窗口一致性差(pp) |', '|---|' + '---|' * (len(conds) + 3)]
    for k in keys:
        if k not in res:
            continue
        r = res[k]
        h = r[field]
        L.append(f'| {k} | ' + ' | '.join(p(h['hit'][c]) if c in h['hit'] else '-' for c in conds) + ' | ' + (cs(h['contrast']['sham8_minus_ext8']) if 'sham8_minus_ext8' in h['contrast'] else '-') + ' | '
                 + (cs(h['contrast']['sham16_minus_ext16']) if 'sham16_minus_ext16' in h['contrast'] else '-') + f" | {r['window']['diff_pp']:+.1f} |")
    return '\n'.join(L)


def per_species(res, keys, cond_pairs=(('ext_8k', 'sham_ins_8k'),)):
    L = ['| 工具 | 物种 | n | WT | ext_8k | sham_ins_8k | sham8-ext8 [95% CI] | ext_16k | sham_ins_16k | sham16-ext16 [95% CI] |', '|---|---|---|---|---|---|---|---|---|---|']
    for k in keys:
        if k not in res:
            continue
        h = res[k]['hit']
        for sp, hs in h['hit_sp'].items():
            c = h['contrast_sp'][sp]
            L.append(f"| {k} | {sp} | {h['n'][sp]} | {p(hs['WT'])} | {p(hs['ext_8k'])} | {p(hs['sham_ins_8k'])} | {cs(c['sham8_minus_ext8'])} | {p(hs['ext_16k'])} | {p(hs['sham_ins_16k'])} | {cs(c['sham16_minus_ext16'])} |")
    return '\n'.join(L)


def main():
    out = []
    fp = RES / 'fair' / 'fair_stats.json'
    if fp.exists():
        f = json.load(open(fp))
        out += ['## F1/F2/F3 整链命中率（%，合并四物种；S 集 n=240）与对照差（百分点，95% CI）', tool_table(f, ['Helixer_W45', 'Tiberius', 'CarbonA_unf', 'T2', 'ANNEVO', 'Vipsania_fz', 'Vipsania_pre']), '',
                '## 被编辑 junction（tj）命中率（%）', tool_table(f, ['Helixer_W45', 'Tiberius', 'CarbonA_unf', 'T2', 'ANNEVO', 'Vipsania_fz', 'Vipsania_pre'], 'junction'), '']
        if 'ANNEVO_offsets' in f:
            o = f['ANNEVO_offsets']
            h = o['hit']
            out += ['## F1 ANNEVO 窗口起点平移（S 集 n=%s）' % sum(o['n_samples'].values()), '| 条件 | ' + ' | '.join(['0', '5120', '10240', '15360']) + ' |', '|---|---|---|---|---|',
                    '| WT 命中 % | ' + ' | '.join(p(h['hit'][f'WT_o{x}']) for x in (0, 5120, 10240, 15360)) + ' |',
                    '| ext_16k 命中 % | ' + ' | '.join(p(h['hit'][f'ext_16k_o{x}']) for x in (0, 5120, 10240, 15360)) + ' |', '',
                    f"ext_16k 极差 {cs(h['contrast']['ext16_range'])}；WT 极差 {cs(h['contrast']['WT_range'])}；sham_ins_16k 命中 {p(h['hit']['sham_ins_16k'])}；sham16 - ext16(offset 0) {cs(h['contrast']['sham16_minus_ext16_o0'])}", '']
            for x in (5120, 10240, 15360):
                out.append(f"- offset {x}: ext_16k 相对 offset 0 {cs(h['contrast'][f'ext16_o{x}_minus_o0'])}；sham16 - ext16(offset {x}) {cs(h['contrast'][f'sham16_minus_ext16_o{x}'])}")
            out.append('')
        if 'Helixer_W45_discovery_analysis' in f:
            a = f['Helixer_W45_discovery_analysis']
            d = f['Helixer_discovery_windows_analysis']
            out += ['## F2 Helixer ±45 kb（全部参考，两条链）', f"- 窗口一致性（全部 WT 窗口 vs 面板全基因组）：{a['window']['diff_pp']:+.1f} pp（n={a['window']['n']}；±20 kb 旧窗口 {d['window']['diff_pp']:+.1f} pp）",
                    f"- 分链：{json.dumps(f['Helixer_W45_strand_window'], ensure_ascii=False)}", f"- 分链（S 集）：{json.dumps(f['Helixer_W45_strand_window_S'], ensure_ascii=False)}；分链（L 集）：{json.dumps(f['Helixer_W45_strand_window_L'], ensure_ascii=False)}",
                    '- S 集命中 %：' + json.dumps({c: round(100 * v, 1) for c, v in a['S']['hit'].items()}) + '；L 集：' + json.dumps({c: round(100 * v, 1) for c, v in a['L']['hit'].items()}),
                    '- S 对比：' + '; '.join(f"{k} {cs(v)}" for k, v in a['S']['contrast'].items() if k in ('ext8k_minus_sham (failure excess)', 'induced_failure_ext8k')),
                    '- L 对比：' + '; '.join(f"{k} {cs(v)}" for k, v in a['L']['contrast'].items() if k in ('short2k_minus_sham_del', 'short2k_minus_swap', 'rescue_short2k')),
                    f"- G1：{a['G1']}（±20 kb 旧窗口：{d['G1']}）", f"- 仅 + 链 G1：{f['Helixer_W45_strand+']['G1']}；仅 − 链 G1：{f['Helixer_W45_strand-']['G1']}", '']
        for key in ('Vipsania_fz', 'Vipsania_pre'):
            k = f'{key}_discovery_analysis'
            if k in f:
                a = f[k]
                out += [f'## F3 {key}（完整发现集分析）', f"- 窗口一致性 {a['window']['diff_pp']:+.1f} pp", '- S 集命中 %：' + json.dumps({c: round(100 * v, 1) for c, v in a['S']['hit'].items()}) + '；L 集：' + json.dumps({c: round(100 * v, 1) for c, v in a['L']['hit'].items()}),
                        '- S：' + '; '.join(f"{k_} {cs(v)}" for k_, v in a['S']['contrast'].items() if k_ in ('ext8k_minus_sham (failure excess)',)), '- L：' + '; '.join(f"{k_} {cs(v)}" for k_, v in a['L']['contrast'].items() if k_ in ('short2k_minus_sham_del', 'short2k_minus_swap')),
                        f"- G1：{a['G1']}", '']
        (RES / 'fair' / 'fair_tables.md').write_text('\n'.join(out) + '\n')
    cp = RES / 'confirm' / 'confirm_stats.json'
    if cp.exists():
        c = json.load(open(cp))
        keys = ['Helixer', 'Tiberius', 'ANNEVO', 'CarbonA_unf', 'Vipsania_ft', 'Vipsania_fz', 'Vipsania_pre', 'T2']
        conf = ['WT', 'ext_4k', 'ext_8k', 'sham_ins_8k', 'ext_16k', 'sham_ins_16k']
        o = ['## 整链命中率（%，合并两物种，n=300）', tool_table(c, keys, 'hit', conf), '', '## 被编辑 junction（tj）命中率（%）', tool_table(c, keys, 'junction', conf), '', '## 分物种', per_species(c, keys), '']
        (RES / 'confirm' / 'confirm_tables.md').write_text('\n'.join(o) + '\n')


if __name__ == '__main__':
    main()
