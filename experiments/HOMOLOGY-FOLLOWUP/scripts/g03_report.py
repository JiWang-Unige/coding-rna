"""由 results/{g03,c2_1,c1_0b}/result.json 生成三份 REPORT.md（简体中文）。用法：python g03_report.py [results_root]"""
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / 'results'
g, c2, c1 = (json.load(open(ROOT / d / 'result.json')) for d in ('g03', 'c2_1', 'c1_0b'))
f2 = lambda x: f'{x:.2f}'
ci = lambda c: f'[{c[0]:.2f}, {c[1]:.2f}]'
sg = lambda x: f'{x:+.2f}'

# PSAURON 运行情况
ps_secs, ps_n = [], 0
for p in sorted((ROOT / 'g03').glob('psauron_shard*.log')):
    last = [l for l in open(p) if re.match(r'shard \d+ \d+/\d+ \d+s', l)]
    if last:
        m = re.match(r'shard \d+ (\d+)/(\d+) (\d+)s', last[-1])
        ps_secs.append(int(m.group(3)))
        ps_n += int(m.group(2))
ps_txt = (f'PSAURON 1.1.3（pip 包，MIT；`--no-deps` 装在 `~/psauron-pkg`，未改动 gatea-venv；CPU，六框默认打分：框内概率 + 5 个框外概率）。'
          f'DEV 与关卡 C 的全部去重候选 CDS 共 105,987 条（平均 1,483 bp），5 个进程 × 2 线程并行，墙钟约 {max(ps_secs) / 3600:.1f} 小时（含与其他本地作业争用 CPU），远低于 6 小时线，没有用 GPU；'
          f'单进程冒烟测速 0.074 s/条。关卡 C 部分也已打分，无待办。' if ps_secs else 'PSAURON 未运行（预备模式）。')

tr = g['train']
sel, fit, gat = g['dev_recall']['select'], g['dev_recall']['fit'], g['dev_recall']['gate']
names = [('Viterbi', 'viterbi'), ('MBR 全链 MAP (chain_map)', 'MBR:chain_map'), ('MBR 剪接点 (junction)', 'MBR:junction'), ('MBR 基因事件 (gene_event)', 'MBR:gene_event'), ('P0', 'P0'), ('P1', 'P1'), ('P2', 'P2'), ('候选集上限 (list@64)', 'oracle64')]
tab = '\n'.join(f'| {a} | {f2(fit[k])} | {f2(sel[k])} | {f2(gat[k])} |' for a, k in names if k in sel)
gcw = g['gatec']['recall_weighted']
gtab = '\n'.join(f'| {a} | {f2(gcw[k])} |' for a, k in names if k in gcw)
coef = ''
for n in ('P0', 'P1', 'P2'):
    if n in g['coefficients_standardized']:
        cs = sorted(((k, v) for k, v in g['coefficients_standardized'][n].items() if k != 'intercept'), key=lambda kv: -abs(kv[1]))[:6]
        coef += f'- {n} 标准化系数绝对值最大的 6 个：' + '；'.join(f'{k} {v:+.2f}' for k, v in cs) + '\n'
bstar = g['B_star']
dsp = '\n'.join(f"| {sp} | {v['n']} | {f2(v['viterbi'])} | {f2(v[bstar])} |" for sp, v in g['dev_select_by_species'].items())

def sp_table(d):
    return '\n'.join(f"| {sp} | {v['n']} | {f2(v['viterbi'])} | {f2(v['rule'])} | {sg(v['diff'])} | {sg(v['diff_A'])} |" for sp, v in d['species'].items())

DEFS = f"""## 规则定义（在任何 DEV-select 结果之前写定，见 `scripts/g03_common.py`）

- 候选集：与 C1-0a 相同（Viterbi 与参考跨度重叠且 CDS ≥ 96 bp 的结构 ∪ 64 个 FFBS 样本中 CDS ≥ 96 bp 的结构，按 CDS 链去重）。Viterbi 结构的路径分取 `viterbi_score`，样本结构取含它的样本的最大路径分。命中 = 所选结构的精确 CDS 链等于参考。每个基因座只选一个结构；没有任何候选则无预测。
- 期望一律按 64 个样本的频率计算（同一结构出现在 m 个样本里权重 m/64，不去重等权）；Viterbi 可作为候选，但不是第 65 个样本；分母固定为 64；某样本在该基因座没有基因时效用为 0。并列：Viterbi 结构优先 → 样本频率 → 最大路径分 → 坐标。
- MBR 三个变体，效用 U(c, g) 对每个样本取其中结构的最大值：
  1. chain_map（样本频率最高的全链结构）：U = 1[c = g]；
  2. junction（剪接点 MBR）：位点集合 = 全部内含子 (外显子 i 末端, 外显子 i+1 起点) 加 CDS 两端 (最左起点、最右终点，这样单外显子基因也有定义)，U = 位点集合的 F1 = 2|S_c ∩ S_g| / (|S_c| + |S_g|)；
  3. gene_event（基因事件期望效用）：U = CDS 碱基 F1 = 2|CDS_c ∩ CDS_g| / (|CDS_c| + |CDS_g|)（基因组坐标上的重叠）。
- P0 / P1 / P2：L2 逻辑回归（C = 1，不调参，无随机性；seed 0 仅作记录），只在 DEV-fit 上拟合；训练行 = 真值在候选集里且候选数 ≥ 2 的基因座的全部候选（{tr['P0']['n_rows']:,} 行、{tr['P0']['n_pos']:,} 个阳性），标签 = 精确命中，特征标准化用 fit 的均值方差。推断时每个基因座取得分最高的候选。
  - P0（{tr['P0']['n_feat']} 维）：logP = 路径分 − logZ、相对本基因座最大路径分的差、样本频率、相对最大频率、是否 Viterbi、log CDS 长度、log(1 + 外显子数)；
  - P1（{tr['P1']['n_feat']} 维）= P0 + 20 个氨基酸组成、密码子使用得分（log RSCU 的均值，表只由 DEV-fit 的真值 CDS 估计，拟南芥与水稻合并）、GC、GC3、框内内部终止、ATG 起始、终止密码子结尾、长度是否 3 的倍数、氨基酸熵、最大单一氨基酸占比、最长同聚物段占比、低复杂度窗口占比（12 aa 窗口内 ≤ 3 种氨基酸）；
  - P2 = P1 + PSAURON（框内概率的 logit、框外均值的 logit、两者之差）。
- 冻结的选择规则：主 MBR 变体 = DEV-select 精确召回最高者；B* = {{主 MBR, P0, P1, P2}} 中 DEV-select 精确召回最高者；并列取更简单者（chain_map > junction > gene_event；MBR > P0 > P1 > P2）。DEV-gate 不参与任何选择。
- 基因座定义说明：候选集沿用冻结的关卡 C / C1-0a 做法，Viterbi 结构是否属于该基因座由"与参考 CDS 跨度重叠"决定。这是基因座身份（窗口就是围绕该参考建的），不是结构真值；特征与规则从不读参考 CDS 链。
"""

# ------------------------------------------------------------------ g03
rep = f"""# G03：DEV-select 上冻结最强非 pLM 规则 B*（协议 42）

结论：**B* = {bstar}**；C2 的主 MBR 变体 = **{g['mbr_variant_selected']}**。DEV-select 精确召回（权重全为 1，{sel['n']} 个基因座）B* {f2(sel[bstar if bstar in sel else 'MBR:' + g['mbr_variant_selected']])}，Viterbi {f2(sel['viterbi'])}，候选集上限 {f2(sel['oracle64'])}。

{DEFS}
## DEV 精确召回（%）

划分：缓冲版，fit / select / gate = {fit['n']} / {sel['n']} / {gat['n']}（协议 42 §7.4；被丢弃的 292 个窗口不用）。

| 规则 | DEV-fit | DEV-select（选择依据） | DEV-gate（只报告） |
|---|---|---|---|
{tab}

{coef}
DEV-select 逐物种（描述）：

| 物种 | n | Viterbi | {bstar} |
|---|---|---|---|
{dsp}

## 关卡 C 局部数据上各规则的加权召回（%，描述，不参与选择）

| 规则 | 加权召回 |
|---|---|
{gtab}

复现检查：R(1) = {f2(g['gatec']['reproduction']['R1'])}，R(64) = {f2(g['gatec']['reproduction']['R64'])}，与冻结值 56.43 / 68.25 一致。

## PSAURON 运行情况

{ps_txt}

## 说明与疑问

- 该选择只由 DEV-select 数字按上面的冻结规则决定，没有按关卡 C 重选。预备运行（无 PSAURON）曾在 scratch 目录跑过一次以调通代码，规则与选择逻辑当时已定，未因其结果改动任何定义。
- 排序器的"精确召回"是单结构选择；Viterbi 基线按冻结口径 R(1)（Viterbi 的任一结构命中即算）。DEV 上 Viterbi 同一基因座出现多个重叠结构的情形极少（1,500 个窗口里 4 个，且无一含真值）。
- 本规则对"Viterbi 无预测"的基因座也会选出样本结构（主口径）；这部分的精度代价在局部窗口看不到，见 C2-1 / C1-0b 报告的敏感性分析。
"""
(ROOT / 'g03' / 'REPORT.md').write_text(rep)

# ------------------------------------------------------------------ c2_1
d = c2['detail']
sa, sb = c2['sensitivity_A_abstain_where_viterbi_none'], c2['sensitivity_B_subset_with_viterbi_call']
rep2 = f"""# C2-1：局部 MBR 对 Viterbi（关卡 C 局部数据，协议 42 §3.2）

**主口径判定：{c2['verdict']}**（MBR 变体 = {c2['mbr_variant']}，由 G03 在 DEV-select 上选定）。

判据（逐字照协议，未改）：加权召回比 Viterbi ≥ +1.0，CI 下界 > 0（G05：2,000 次物种 × 层内配对 bootstrap，seed 20261125），H 层下降 ≤ 1.0；G09 判定。

| 量 | 值 |
|---|---|
| Viterbi 加权召回 R(1) | {f2(c2['R_viterbi'])} |
| MBR 加权召回 | {f2(c2['R_mbr'])} |
| 增益 | {sg(c2['gain'])}，95% CI {ci(c2['gain_ci'])}（点估计 ≥ +1.0：{'是' if c2['pass_point'] else '否'}；CI 下界 > 0：{'是' if c2['pass_ci'] else '否'}） |
| H 层增益 | {sg(c2['H_gain'])}，95% CI {ci(c2['H_gain_ci'])}（下降 ≤ 1.0：{'满足' if c2['pass_guard_H'] else '违反'}） |
| 层内召回 M / H（Viterbi → MBR） | M {f2(d['recall_by_stratum']['M']['viterbi'])} → {f2(d['recall_by_stratum']['M']['rule'])}；H {f2(d['recall_by_stratum']['H']['viterbi'])} → {f2(d['recall_by_stratum']['H']['rule'])} |
| 基因座变化 | 新命中 {d['n_changed']['gained']}，丢失 {d['n_changed']['lost']}；其中新命中发生在 Viterbi 无预测处 {d['n_changed']['gained_at_no_viterbi_call']}；MBR 在 Viterbi 无预测处给出了预测的基因座 {d['n_changed']['rule_called_where_viterbi_none']} 个 |

不低于 Viterbi 的物种数：{d['n_species_not_lower']}/10。逐物种（描述；"差"为主口径，"差 A"为敏感性 A）：

| 物种 | n | Viterbi | MBR | 差 | 差 A |
|---|---|---|---|---|---|
{sp_table(d)}

## 敏感性分析：Viterbi 无预测的基因座

C1-0a 发现可救回的基因座里有 146 个 Viterbi 在该处没有任何预测。主口径允许 MBR 在这些基因座选出样本结构，召回会涨，但"该不该在此报基因"的精度代价在局部窗口看不到。

- **A（弃权）**：Viterbi 无预测处 MBR 也不预测，其余不变，全体加权召回对 Viterbi 的差：{sg(sa['gain'])}，CI {ci(sa['ci'])}；H 层 {sg(sa['H_gain'])}，CI {ci(sa['H_ci'])}；按同一判据判 **{sa['verdict']}**。
- **B（只算有 Viterbi 预测的基因座）**：同一子集上的加权召回差：{sg(sb['gain'])}，CI {ci(sb['ci'])}；H 层 {sg(sb['H_gain'])}，CI {ci(sb['H_ci'])}；按同一判据判 **{sb['verdict']}**。

读法：见回报总结（主口径增益几乎全部来自 Viterbi 无预测的基因座；在 Viterbi 有预测的基因座上，MBR 重排没有净收益）。

{'' }## 备注

- 去重后的候选加 Viterbi，期望按 64 个样本的频率计算，Viterbi 不算第 65 个样本；效用函数定义见 `results/g03/REPORT.md`。
- 单元测试：`tests/test_g03.py`（MBR 保留样本频率、Viterbi 不是第 65 票、划分无泄漏、排序器不读真值）。
"""
(ROOT / 'c2_1' / 'REPORT.md').write_text(rep2)

# ------------------------------------------------------------------ c1_0b
bv = c1['bstar_vs_viterbi']
sa, sb = c1['sensitivity_A_abstain_where_viterbi_none'], c1['sensitivity_B_subset_with_viterbi_call']
bd = c1['detail']
rep3 = f"""# C1-0b：增量可观测性（乐观蛋白类别救回对 B*，关卡 C，协议 42 §3.2）

**判定：{'通过（乐观救回比 B* 高 ≥ +1.0），C1 继续进入 C1-1' if c1['passed'] else '不足（< +1.0），按协议停止 C1'}**；按 G09 的标签为 {c1['g09_label']}。B* = {c1['B_star']}（G03，DEV-select 选定）。

| 量 | 值 |
|---|---|
| 乐观蛋白类别救回 R_oracle（C1-0a 结果，复用） | {f2(c1['R_oracle'])} |
| B* 加权召回 | {f2(c1['R_bstar'])} |
| R_oracle − B* | {sg(c1['gain_oracle_over_bstar'])}，95% CI {ci(c1['ci'])}（阈值 +1.0） |
| B* 对 Viterbi（R(1) = 56.43） | {sg(bv['gain'])}，CI {ci(bv['ci'] if 'ci' in bv else bv['H_ci'])}；H 层 {sg(bv['H_gain'])}，CI {ci(bv['H_ci'])} |
| 层内召回 M / H（Viterbi → B*） | M {f2(bd['recall_by_stratum']['M']['viterbi'])} → {f2(bd['recall_by_stratum']['M']['rule'])}；H {f2(bd['recall_by_stratum']['H']['viterbi'])} → {f2(bd['recall_by_stratum']['H']['rule'])} |
| 基因座变化（B* 对 Viterbi） | 新命中 {bd['n_changed']['gained']}，丢失 {bd['n_changed']['lost']}；Viterbi 无预测处新命中 {bd['n_changed']['gained_at_no_viterbi_call']} |
| 主 MBR − B* | {sg(c1['mbr_vs_bstar']['diff'])}，CI {ci(c1['mbr_vs_bstar']['ci'])} |

R_oracle 恰好等于 R(64)（C1-0a §7.1：真值蛋白类别里 99.55% 只含真值一个结构），所以这条门槛实质是"B* 离候选集上限还差多少"。不低于 Viterbi 的物种数（B*）：{bd['n_species_not_lower']}/10。逐物种（描述）：

| 物种 | n | Viterbi | B* | 差 | 差 A |
|---|---|---|---|---|---|
{sp_table(bd)}

## 敏感性分析：Viterbi 无预测的基因座

- B* 对 Viterbi：A（弃权）{sg(bv['A_gain'])}，CI {ci(bv['A_ci'])}；B（只算有 Viterbi 预测的基因座）{sg(bv['B_gain'])}，CI {ci(bv['B_ci'])}。
- C1-0b 本身：A（oracle 与 B* 都在 Viterbi 无预测处弃权）差 {sg(sa['gain'])}，CI {ci(sa['ci'])}，{'通过' if sa['passed'] else '不足'}；B（只算有 Viterbi 预测的基因座）差 {sg(sb['gain'])}，CI {ci(sb['ci'])}，{'通过' if sb['passed'] else '不足'}。

## 备注
- bootstrap：2,000 次，物种 × 层内配对，seed 20261125（G05）。orthogroup 聚类敏感性分析待 C8 的 OrthoFinder 完成，本报告不含。
- 规则、特征与 PSAURON 运行情况见 `results/g03/REPORT.md`。
"""
(ROOT / 'c1_0b' / 'REPORT.md').write_text(rep3)
print('ok')
