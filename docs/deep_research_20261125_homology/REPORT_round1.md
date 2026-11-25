# 第 1 轮合并报告：训练 / 预训练时利用同源性（2026-11-25）

来源：`deep_research/20261125_homology-training_ChatGPT_R1.md`（ChatGPT 深度研究，10 分钟，40 条引用）、`deep_research/20261125_homology-training_Gemini_R1.md`（Gemini Deep Research）。两家只拿到中立问题，不知道我们的结果。

## 0. 结论先行

- **两家都认为"训练期利用同源、推理只看单序列"在完整基因结构注释上没有直接先例**，但都强调这是"检索缺口，不是证明无人做过"。
- 各零件都已有人做过：
  - 训练期用系统发育、推理单序列：PhyloGPN（arXiv 2503.03773，2025，已核实）；
  - ortholog 作对比学习正例：Orthrus（Nat Methods 2026，PMID 41998407，已核实；对象是成熟 RNA，不是基因组结构）；
  - MSA 教师 → 单序列学生：trRosettaX-Single（Nat Comput Sci 2022，PMID 38177395，已核实）、Contact-Distil（AAAI-22，【未核实】）。
- **两家都把"重新按同源组预训练"排在后面**：成本最高，撞车最重（GPN/PhyloGPN、Orthrus、PlantCAD 团队）。
- **两家都要求"物种留出 × 同源组留出"二维评测**；否则无法区分"学到基因语法"和"记住家族"。
- 反面约束：PhyloGPN-X 在 BEND Gene Finding 上 MCC 0.68，与 Nucleotide Transformer 持平，低于 AUGUSTUS 0.80（ChatGPT 引；数值【未逐条核实】）。也就是说，训练期压进系统发育信息，并不会自动提升基因预测。

## 1. 三种范式（两家一致）
| 范式 | 例子 | 对我们的意义 |
|---|---|---|
| (a) 只在推理时用同源 | CESAR 2.0、TOGA/TOGA2、GeMoMa、miniprot | 证明同源信息量大；不是用户的问题 |
| (b) 只在训练 / 预训练时用，推理单序列 | PhyloGPN、Orthrus、trRosettaX-Single、Contact-Distil | **用户的问题** |
| (c) 训练和推理都用 | TWINSCAN、N-SCAN、CONTRAST、AUGUSTUS-CGP、GALBA、BRAKER3、GPN-MSA | 上界 / 教师；关卡 B 属于 (a)(c) 一侧 |

比较基因预测的收益主要在边界：CONTRAST 比 N-SCAN 精确基因 Sn 35.6→58.6%；AUGUSTUS-CGP 中约 57% 的精确假阴性外显子其实离正确边界很近（ChatGPT 引）。两家据此认为：可蒸馏的信号主要是供体 / 受体选择、相位、起止和"同源外显子是否存在"，而不是整段表征。

## 2. 两家的排序

| 名次 | ChatGPT | Gemini |
|---|---|---|
| 1 | **同源组一致性微调**：在监督 CRF 损失外，对比对可靠的同源剪接位点 / 相位的 CRF 边际加软一致性；按家族平衡采样；λ = 0 的同采样器为必加对照。门槛：held-out 物种精确基因 F1 +2.0，未见同源组层 +1.0，外显子精度降幅 ≤ 0.5。预期 +2–5 | **比较教师 → 单序列学生（LUPI 蒸馏）**：教师用 AUGUSTUS-CGP / BRAKER3 / Tiberius-evidence 的局部边界后验，蒸馏到 gLM+LoRA+CRF |
| 2 | **比较教师 → 单序列 CRF 学生**：教师 = WGA + CESAR/TOGA + 同源蛋白比对生成软证据，投影到同一 CRF 状态空间。先测教师相对基线的差距，< 3 点直接停；学生要保留 60–70% 的差距，且在未见物种 × 未见同源组上 +1.5 | **同源组锚定 MSA 的 PhyloGPN 式 LoRA 持续预训练**（F81 替换似然 + 混入普通 MLM），门槛 exon/CDS F1 +1.5 或 transcript F1 +2.0 |
| 3 | **以同源组为单位的基因组预训练**（同算力匹配），门槛 +1.5 | **同源结构一致性做训练标签清洗 / 加权**（在 GeneCAD 的 MMLR 清洗之上），门槛再 +1.5 transcript F1，孤儿基因不降 |

一致的不推荐：
- 在编码器隐状态上强制 ortholog 表征一致（会抹掉物种特异的密码子偏好 / GC 对比，而这些正是 ab initio 的判别线索）；
- 把 orthogroup ID / 家族嵌入当输入；
- 只用切碎的同源组片段训练（丢掉基因间区负样本）；
- 用同源投影既当训练信号又当真值（循环评估）；
- 把 BRAKER3 / GALBA 当公平的单序列基线。

## 3. 资源（详见第 3 轮 REPOS 表）
OrthoFinder v3（ChatGPT 称 Nat Methods 2026，【未核实】）、PLAZA 5.0（134 个植物基因组）、Ensembl Compara / Plants（植物大家族同源关系不完整）、Brassicaceae 23 物种 Progressive Cactus HAL 与配套 OrthoFinder 结果（ChatGPT 称 2026-08 / 2026-11 发布，Zenodo 检索未找到，【未核实】）、Orthrus 代码（MIT）、PhyloGPN 损失写法、TOGA/CESAR2、MTDP。

## 4. 事实问题与可疑点
- Gemini 称 GeneCAD 训练"5 个 MMLR 清洗物种"、比 Helixer / BRAKER3 transcript F1 高约 9%：与我们的笔记（`notes/GENECAD_arch_compare.md`）一致，但模型卡写 8 个基因组。
- Gemini 称 Tiberius（2026 多支系预印本，10.64898/2026.04.24.720536，已核实存在）在 Mesangiospermae 等支系与 BRAKER3 差 < 3 点。数字【未核实】。
- Gemini 称 Contact-Distil 在 CAMEO-L 上"反超 AlphaFold2 13.3%"：【未核实】。
- ChatGPT 引 TAPE：random-family 0.45 → held-out family 0.35 → held-out clan 0.28。数量级合理，未逐条核实。
- Gemini 报告里"编码器采用长上下文"等假设与我们不符（它不知道我们是 8 kb），影响其第 2 名的成本估计。

## 5. 主持人的初步判断（详见 `discussion/20261125_homology-training_Claude_R2.md`）
两家的第 1 名都有一个它们不知道的反证：
- 我们把训练物种从 2 加到 10，没有增益（T10，−0.96）。也就是说，"让模型看到更多同家族、不同物种的带标签基因"本身不帮忙。
- 我们在目标基因组上用蛋白证据种子做适配，比零样本低 5.8–7.7 点（M36 S2）。也就是说，"同源推出来的伪标签"作为训练信号是有害的。

一致性损失在两个都有真标签的物种之间，信息上和监督损失冗余；它只有在作用于无标签物种时才可能有新信息，而那正是 M36 失败的设置。所以第 2 轮要求两家针对这两个结果重新论证。
