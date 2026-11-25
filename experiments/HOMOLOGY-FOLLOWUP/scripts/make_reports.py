"""由 results/c1_0a/result.json 与 results/c5_0/result.json 生成两份 REPORT.md（只格式化，不重算）。"""
import json
from pathlib import Path

R = Path(__file__).resolve().parents[1] / 'results'
f1 = lambda x: f'{x:.2f}'
SP = lambda s: s.replace('_', ' ')


def c1():
    r = json.load(open(R / 'c1_0a' / 'result.json'))
    d, ci, rp = r['descriptive'], r['CI95'], r['reproduction']
    L = []
    A = L.append
    A('# C1-0a：蛋白可观测性 / 乐观蛋白类别救回 oracle（协议 42 §3.2，2026-11-25，本地 CPU）\n')
    A('代码：`experiments/HOMOLOGY-FOLLOWUP/scripts/c1_0a.py`（复用冻结的 `gatec_score.score_ref/aggregate`），数据：关卡 C 4,000 个窗口（`GATEC-KBEST/results/full/res`），权重、层、R4 类别与协议 39 完全相同。\n')
    A('## 1. 复现检查\n')
    A(f"- R(1) = {f1(rp['R1_here'])}（冻结值 56.43），R(64) = {f1(rp['R64_here'])}（冻结值 68.25）；与冻结 `aggregate` 逐位一致：**{'通过' if rp['ok'] else '失败'}**。\n")
    A('## 2. 定义（照协议 42 §3.2 C1-0a 与 ChatGPT 第 4 轮）\n')
    A('- **候选集**：list@64 = Viterbi 的 top-1 结构 ∪ 64 个 FFBS 样本的结构；只保留与参考 CDS 跨度重叠、CDS ≥ 96 bp 的结构；按 CDS 链去重。')
    A('- **翻译**：窗口序列按外显子（基因组半开区间）拼接，负链整体反向互补，从第一个 CDS 碱基按标准密码子翻译，到第一个终止密码子（含）为止。全部 4,000 条参考与全部 44,943 个候选结构（去重、与参考跨度重叠、CDS ≥ 96 bp）均是完整 ORF（ATG 开头、末尾终止、无内部终止、长度为 3 的倍数），所以不需要相位修正。')
    A('- **蛋白等价类**：候选中翻译出完全相同蛋白串的结构集合。')
    A(f"- **类别内冻结的 DNA 排序（不看真值）**：{r['tie_break']}。")
    A('- **乐观 oracle**：完美选中真值所属的蛋白类别，取类别内排序第一的结构；该结构等于真值链才算命中。Viterbi 已命中的基因座保持命中；真值不在候选里的基因座保持未命中。')
    A('- 加权：协议 39 的 N/n；bootstrap 2,000 次，物种 × 层内配对重抽，seed 20261125（G05、G08）。\n')
    A('## 3. 主结果与判定\n')
    A('| 量 | 点估计 (%) | 95% CI |\n|---|---|---|')
    A(f"| R(1)（Viterbi） | {f1(r['R1'])} | {f1(ci['R1'][0])}–{f1(ci['R1'][1])} |")
    A(f"| R(64)（list@64 含真值） | {f1(r['R64'])} | {f1(ci['R64'][0])}–{f1(ci['R64'][1])} |")
    A(f"| **R_oracle（蛋白类别救回）** | **{f1(r['R_oracle'])}** | {f1(ci['Rorc'][0])}–{f1(ci['Rorc'][1])} |")
    A(f"| **增益 = R_oracle − R(1)（点）** | **{f1(r['gain'])}** | **{f1(ci['gain'][0])}–{f1(ci['gain'][1])}** |\n")
    A(f"- 阈值 ≥ +{r['threshold_gain']:.1f} 点：点估计 {f1(r['gain'])} 满足，CI 下界 {f1(ci['gain'][0])} {'也' if r['ci_lower_ge_threshold'] else '不'} ≥ {r['threshold_gain']:.1f}（CI 下界 > 0 同样满足）。")
    A(f"- **判定（按 G09 机械应用）：{r['verdict']}** —— C1-0a 通过，pLM 的 GPU 打分不被这个上界挡住。判定规则：{r['verdict_note']}")
    A(f"- **重要读法**：R_oracle 等于 R(64)（增益与「list@64 里有真值」的增益完全相同）。原因见 §4：真值的蛋白类别几乎总是只含真值一个结构，类别内 DNA 排序不构成损失。所以 C1-0a 的上界等价于候选集覆盖率，并没有提供比协议 39 更多的信息；它只证明「蛋白层面可观测」，不证明 pLM 能选对。\n")
    A('## 4. 蛋白可观测性（描述）\n')
    A('| 项 | 数 / 加权 % |\n|---|---|')
    A(f"| 真值蛋白 == Viterbi 蛋白（全部 4,000） | {d['prot_same_all_n']} 个，加权 {f1(d['prot_same_all'])}%（DNA 命中 R(1) = {f1(r['R1'])}%） |")
    A(f"| Viterbi 的 DNA 结构未命中时，蛋白仍相同 | {d['prot_same_given_dna_miss_n']} / {d['n_dna_miss']} 个，加权 {f1(d['prot_same_given_dna_miss'])}% |")
    A(f"| 蛋白层面的召回：Viterbi / list@64 | {f1(d['prot_level_R1'])}% / {f1(d['prot_level_R64'])}%（结构层面 {f1(r['R1'])}% / {f1(r['R64'])}%） |")
    A(f"| 候选集的不同结构数 / 不同蛋白类别数（均值，中位数） | {f1(d['n_struct_mean'])}, {d['n_struct_median']:.0f} / {f1(d['n_class_mean'])}, {d['n_class_median']:.0f}；≥ 2 类的基因座占 {f1(d['n_class_ge2_pct'])}% |")
    A(f"| 真值结构在 list@64 的基因座 | {d['truth_struct_in_list64_n']} 个 |")
    A(f"| 其中真值蛋白在候选中唯一（类别大小 = 1） | {d['truth_class_unique_n']} 个，加权 {f1(d['truth_class_unique_pct'])}%；类别大小均值 {d['truth_class_size_mean']:.3f}，最大 {d['truth_class_size_max']} |")
    A(f"| 类别内 DNA 排序能否选对（真值排第一） | {d['truth_class_first_n']} / {d['truth_struct_in_list64_n']}（加权 {f1(d['truth_class_first_pct'])}%） |")
    A(f"| 可救回基因座（Viterbi 未命中、真值在 list@64） | {d['rescuable_n']} 个，加权 {f1(d['rescuable_weighted_pct_of_all'])}% 的总体；oracle 全部救回（{d['rescued_n']}），类别内排序损失 {d['lost_in_class_n']}，破坏原本正确的基因座 {d['broke_correct_n']} |")
    A(f"| 可救回基因座中，真值蛋白与 Viterbi 蛋白相同（纯蛋白分数无法区分） | {d['rescuable_prot_same_as_vit_n']} 个 |")
    A(f"| 敏感性：类别内改成频率优先（Viterbi 命中仍保持） | R_oracle {f1(d['orc_freqfirst_R'])}%，增益 {f1(d['orc_freqfirst_gain'])} 点（相同） |")
    A(f"| **可救回基因座里「Viterbi 在该处有预测」** | {d['rescuable_with_viterbi_call_n']} 个，贡献增益 {f1(d['gain_restricted_to_loci_with_viterbi_call'])} 点 |")
    A(f"| **可救回基因座里「Viterbi 在该处完全无预测」** | {d['rescuable_without_viterbi_call_n']} 个，贡献增益 {f1(d['gain_loci_without_viterbi_call'])} 点（这部分需要「是否报告基因」的接受/拒绝决策，纯类别间重排序做不到） |\n")
    A('## 5. 真值对 Viterbi 的蛋白差异类型\n')
    A('差异类型（互斥；Viterbi 对应结构 = 与真值 CDS 重叠最大的 top-1 结构；去最长公共前后缀后看剩余）：`aa_1_2` = 剩余 ≤ 2 aa（1–2 个替换或 ≤ 2 aa 的 indel）；`n_trunc/c_trunc` = N/C 端纯截断或延伸（> 2 aa）；`indel_le10/indel_gt10` = 内部纯插入/缺失（≤ / > 10 aa，> 10 aa 多为缺或多外显子）；`internal_rewrite` = 内部一段被替换且公共后缀 ≥ 10 aa（阅读框恢复）；`divergent` = 其余（移码、下游整体不同）；`no_viterbi_call` = 该处 Viterbi 无预测。\n')
    names = ['identical', 'aa_1_2', 'n_trunc', 'c_trunc', 'indel_le10', 'indel_gt10', 'internal_rewrite', 'divergent', 'no_viterbi_call']
    A('| 类型 | 全部 4,000：n（加权%） | Viterbi DNA 未命中 1,924：n（加权%） | 其中可救回 555：n（加权%） |\n|---|---|---|---|')
    for t in names:
        a, b, c = (r['diff_types'][k][t] for k in ('all_loci', 'viterbi_miss', 'rescuable_list64'))
        A(f"| {t} | {a['n']}（{f1(a['weighted_pct'])}） | {b['n']}（{f1(b['weighted_pct'])}） | {c['n']}（{f1(c['weighted_pct'])}） |")
    A('\n说明：N/C 端纯截断为 0，因为所有预测和参考都以 ATG 开头、以终止密码子结尾（语法强制），端点错误表现为内部 indel。\n')
    A('按 top-1 的 R4 类别，Viterbi 未命中的差异类型计数（未加权）：\n')
    A('| R4 类别 | ' + ' | '.join(names) + ' |\n|' + '---|' * (len(names) + 1))
    for cat, v in r['diff_types']['viterbi_miss_by_R4'].items():
        A(f'| {cat} | ' + ' | '.join(str(v[t]) for t in names) + ' |')
    A('\n## 6. 分层（加权 %；n 为抽样数）\n')
    for title, key in (('层 M/H', 'stratum'), ('物种', 'species'), ('top-1 的 R4 类别', 'top1_cat')):
        A(f'**{title}**\n')
        A('| 组 | n | R(1) | R(64) | R_oracle | 增益 | 蛋白相同 |\n|---|---|---|---|---|---|---|')
        for k, v in r['stratified'][key].items():
            A(f"| {SP(k)} | {v['n']} | {f1(v['R1'])} | {f1(v['R64'])} | {f1(v['Rorc'])} | {f1(v['gain'])} | {f1(v['prot_same_pct'])} |")
        A('')
    A('注：按 R4 类别分层时 R(1) 在类别 `hit` 外必为 0（类别按 top-1 定义），该处「增益」即该类别的可回收比例（协议 39 §8.4）。\n')
    A('## 7. 疑问 / 局限（不改判据，仅记录）\n')
    A(f"1. **oracle 与候选覆盖率重合**：R_oracle = R(64)。「完美选中蛋白类别」把全部选择难度藏在了类别选择里（候选集平均约 {f1(d['n_class_mean'])} 个蛋白类别，中位 {d['n_class_median']:.0f}）；§3.2 的 +2.0 点门槛因此很低，对 C1-1（比 B* ≥ +1.0、比 Viterbi ≥ +2.0）的信息量有限。C1-0b（乐观救回比 B* ≥ +1.0）才是有区分力的上界，需要 B*（DEV 上选定）。")
    A(f"2. **{d['rescuable_without_viterbi_call_n']}/{d['rescuable_n']} 个可救回基因座 Viterbi 在该处无预测**（增益里 {f1(d['gain_loci_without_viterbi_call'])} 点）。重排序要救这部分，需要把「空（不报基因）」作为一个候选并有接受/拒绝机制；按协议原文的 oracle 它们计入增益。若 C1 只做「已有预测时在候选间重排序」，上界为 {f1(d['gain_restricted_to_loci_with_viterbi_call'])} 点（仍 ≥ 2.0）。")
    A('3. **「纯蛋白分数」对 DNA 结构的区分力**：真值与 Viterbi 蛋白相同但结构不同的基因座只有 2 个（均为 DNA 未命中、蛋白相同），可救回集合里为 0，所以「完全相同的蛋白得相同分数」这一约束在本数据上几乎不损失上界。依赖剪接锚点的局部 ESM 分数不在此上界内（协议规定）。')
    A('4. 判定里「CI 下界」我按两种读法都报告了（> 0 与 ≥ 2.0），结论相同；如协议意图是别的读法请指出。')
    A('5. 窗口效应（协议 39 §8.4）沿用：R(1) 是窗口内 Viterbi 的命中，漏层 M 里有约 5% 在窗口内已被 Viterbi 解对（本表 M 层 R(1) = 5.2%），增益是窗口内增益。')
    open(R / 'c1_0a' / 'REPORT.md', 'w').write('\n'.join(L) + '\n')


def c5():
    r = json.load(open(R / 'c5_0' / 'result.json'))
    pl, pe, ci = r['per_locus'], r['per_event'], r['bootstrap_CI95']
    L = []
    A = L.append
    fe = lambda d: f"{d['n']}（{f1(d['weighted_pct'])}%）"
    A('# C5-0：单剪接点偏移的几何描述（协议 42 §3.2，2026-11-25，本地 CPU；只描述，不设门槛）\n')
    A('代码：`experiments/HOMOLOGY-FOLLOWUP/scripts/c5_0.py`。对象 = top-1（Viterbi）的 R4 类别为 `single_junction_shift` 的抽样参考，共 **225 个**（未加权计数；加权总体 {:.0f}）。加权 = 协议 39 的 N/n，括号里的 % 为加权，n 为未加权计数。\n'.format(r['N_weighted']))
    A('## 方法与近似\n')
    A('- 预测结构 = 与真值 CDS 重叠最大的 top-1 结构；差异剪接点 = 真值与预测各有恰一个不同的剪接点（R4 定义）。其中 {} 个基因座只有一侧边界不同（供体或受体）、{} 个两侧都不同，共 {} 个「边界事件」。{} 个（加权 {}%）还带端点差异（`+endpoint`）。'.format(r['n_loci_sides']['1'], r['n_loci_sides']['2'], pe['n_events'], r['endpoint_also']['n'], f1(r['endpoint_also']['weighted_pct'])))
    A('- 偏移 = 基因方向有符号位移（> 0 = 预测边界更靠基因下游）。「外显子侧碱基」= 紧挨内含子的外显子碱基；token 比较用它。')
    A('- **token 边界是精确还原的**，不是近似：关卡 C 把每个 ±20 kb 窗口序列当作一个 contig（`gatec_infer.py`：`region_potentials` 在窗口序列上自行按 8,192 / 6,144 切网格，局部坐标从窗口起点 0 起算）。编码窗口的起点 = `manifest.starts`，碱基归属 = 最近中心（`context_segments`），两者逐字复制自冻结代码；token 从归属编码窗口的**定向**起点起算（+ 链：窗口左端；− 链：窗口右端，因为 pc2 对 − 链用整体翻转后的特征再按 6 碱基分组）。')
    A('- 「同一 token」= 真值与预测的外显子侧碱基属于同一归属窗口且 token 号相同。另报告「相邻 token 以内」。「边界在 token 内位置」= 真值外显子侧碱基在其 token 内的位置 0–5（0 = token 第一个碱基，定向）；也给出切口位置 mod 6。')
    A('- 窗口边缘距离 = 真值外显子侧碱基到其归属 8,192 编码窗口两端的最近距离；并给出到归属段（相邻窗口特征拼接缝）的距离。\n')
    A('## 结果\n')
    A('### 偏移距离\n')
    A(f"- 每个基因座取其差异边界的最大偏移：**≤ 6 nt 的比例 = {fe(pl['le6'])}**（bootstrap 95% CI {f1(ci['le6_per_locus'][0])}–{f1(ci['le6_per_locus'][1])}）；按边界事件算 {fe(pe['le6'])}。未加权中位数偏移 {pl['median_max_dist_unweighted']:.0f} nt。")
    A('- 偏移距离分布（nt，基因座级取最大值 | 边界事件级）：\n')
    A('| 距离 | 基因座 n（加权%） | 事件 n（加权%） |\n|---|---|---|')
    for k in pl['dist_max_bins']:
        A(f"| {k} | {fe(pl['dist_max_bins'][k])} | {fe(pe['dist_bins'][k])} |")
    A(f"\n- **3 nt 偏移占绝对多数**：事件级距离 = 3 的有 {pe['dist_bins']['3']['n']} 个（{f1(pe['dist_bins']['3']['weighted_pct'])}%）；距离 1、2 极少（{pe['dist_bins']['2']['n']} 个），可能与剪接位点需保持 GT/AG 的约束有关（推测，未检验）。绝对偏移模 3 = 0 的占 {f1(pe['mod3_abs']['0']['weighted_pct'])}%（保持阅读框）。")
    A(f"- 边界角色：供体 {fe(pe['role']['donor'])}、受体 {fe(pe['role']['acceptor'])}。方向：预测边界在真值下游 {fe(pe['direction']['downstream(+)'])}、上游 {fe(pe['direction']['upstream(-)'])}。")
    A(f"- 这些基因座在 list@64 里能找回的比例（协议 39）：全部 {fe(r['in_list64'])}；偏移 ≤ 6 nt 的 {pl['in_list64_by_le6']['le6']['n']} 个里 {f1(pl['in_list64_by_le6']['le6']['list64_pct'])}%，> 6 nt 的 {pl['in_list64_by_le6']['gt6']['n']} 个里 {f1(pl['in_list64_by_le6']['gt6']['list64_pct'])}%。\n")
    A('### 同一 token 竞争\n')
    A(f"- 事件级：真值与预测边界落在**同一个 6-bp token**的占 {fe(pe['same_token'])}；只看偏移 ≤ 6 nt 的 {pe['same_token_given_le6']['of']} 个事件，同 token 占 {pe['same_token_given_le6']['n']}（{f1(pe['same_token_given_le6']['weighted_pct'])}%）。")
    A(f"- 对照（偶然）：假设外显子侧碱基在 token 内位置均匀，给定实际偏移 k，同 token 概率为 (6−k)/6（k ≥ 6 为 0）。全部事件的期望为 {f1(pe['same_token_chance_expected_weighted_pct'])}%，偏移 ≤ 6 nt 者的期望为 {f1(pe['same_token_chance_given_le6_weighted_pct'])}%，观测 {f1(pe['same_token_given_le6']['weighted_pct'])}%（比均匀位置的期望高约 {f1(pe['same_token_given_le6']['weighted_pct'] - pe['same_token_chance_given_le6_weighted_pct'])} 点；该期望假设 token 内位置均匀且与偏移独立，样本小，未做检验，只作描述）。")
    A(f"- 基因座级（所有差异边界都同 token）：{fe(pl['all_same_token'])}，CI {f1(ci['same_token_per_locus'][0])}–{f1(ci['same_token_per_locus'][1])}；相邻 token 以内：{fe(pl['all_adjacent_token'])}，CI {f1(ci['adjacent_token_per_locus'][0])}–{f1(ci['adjacent_token_per_locus'][1])}。事件中真值与预测落在不同归属编码窗口的仅 {pe['n_events'] - pe['same_owner_window']['n']} 个。\n")
    A('### 偏移模 6、边界在 token 内的位置\n')
    A('| 值 | |偏移| mod 6（事件） | 偏移 mod 6（有符号，事件） | 真值外显子侧碱基的 token 内位置 | 真值切口位置 mod 6 | 预测外显子侧碱基的 token 内位置 |\n|---|---|---|---|---|---|')
    for k in range(6):
        k = str(k)
        A(f"| {k} | {fe(pe['mod6_abs'][k])} | {fe(pe['mod6_signed'][k])} | {fe(pe['true_pos_in_token'][k])} | {fe(pe['true_cut_mod6'][k])} | {fe(pe['pred_pos_in_token'][k])} |")
    A(f"\n- |偏移| mod 6 = 3 占 {f1(pe['mod6_abs']['3']['weighted_pct'])}%，是 3 nt 偏移的直接结果；mod 6 = 0（偏移 6、12…）占 {f1(pe['mod6_abs']['0']['weighted_pct'])}%。")
    A('- 真值边界在 token 内的位置没有明显集中在 token 边缘（位置 0 最少，约 10%）；预测边界位置分布更不均匀（位置 5 最多、位置 3 最少），不作解释。\n')
    A('### 离 8,192 编码窗口边缘\n')
    A('| 距离 (bp) | 到窗口两端（事件） | 到归属段拼接缝（事件） |\n|---|---|---|')
    for k in pe['edge_dist_to_8192_window']:
        A(f"| {k} | {fe(pe['edge_dist_to_8192_window'][k])} | {fe(pe['seam_dist_to_owned_segment'][k])} |")
    A(f"\n- 到归属 8,192 窗口边缘的最小距离 {pe['edge_dist_min_unweighted']} bp，中位数 {pe['edge_dist_median_unweighted']:.0f} bp：因为按最近中心归属，所有事件都离窗口边缘 > 1 kb，窗口边缘效应不是单剪接点偏移的成因。到拼接缝 < 256 bp 的只有 {pe['seam_dist_to_owned_segment']['0-63']['n'] + pe['seam_dist_to_owned_segment']['64-255']['n']} 个事件。\n")
    A('### 分层（基因座，加权%）\n')
    for key in ('stratum', 'strand', 'sides', 'endpoint_also', 'species'):
        A(f"- {key}：" + '；'.join(f"{SP(k)} {fe(v)}" for k, v in r['strata'][key].items()))
    A('\n## 疑问 / 局限\n')
    A('1. 「同一 token」用外显子侧碱基定义；若协议想用「切口」（两个碱基之间）定义，边缘处的归属会不同，我同时给了切口位置 mod 6，但没有把切口当作 token 归属单位。')
    A('2. 样本只有 225 个基因座（M 层 185、H 层 40），按物种再分很稀（themeda 仅 8 个），分层只作描述。')
    A('3. 3 nt 偏移高度集中（NAGNAG 类的受体 3 nt 偏移是常见的真实可变剪接类型），其中有多少是参考异构体选择而非预测错误，本诊断不区分。')
    open(R / 'c5_0' / 'REPORT.md', 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    c1()
    c5()
