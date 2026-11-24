# 本地 v0 报告：借鉴 LLM 新方法改进 gLM 基因结构注释（2026-11-24）

依据：本地三个子代理的笔记（`notes/A_sota_annotators.md`、`B_llm_ideas.md`、`C_strand_phylo_crossdomain.md`），以及 Claude 对用户 8 点意见的逐条判断（`notes/CLAUDE_v0_user_points.md`）。三家网页端报告回来后合并成 v1。

核对状态：
- GeneDecoder（arXiv 2505.03377，2025-05-06，Marin、Pultz、Boomsma）和 Attention Residuals（arXiv 2603.15031，2026-03-16）已用 arXiv API 核实存在。
- 其余数字均来自子代理的网页摘要，标注出处，未逐条回原文核对。

## 1. 结论先行

1. **我们的主要短板和"缺少 LLM 新架构"关系不大，和感受野关系很大。**
   - PlantCAD2-Small 的编码器窗口是 8,192 bp 硬上限，每个碱基最多看到约 ±4 kb。我们的 CRF 是一阶的。
   - 对比各家：ANNEVO 约 40 kb；PlantGeneAnn 41 kb；Carbon-A 98 kb；GENATATOR 250 kb；Tiberius 训练用 9,999 bp、推理用 500,004 bp（中间是 LSTM + HMM）；OrionGeno 推理输出 640 kb；NTv3 1 Mb。
   - GeneCAD 和我们同为 PlantCAD2 8 kb，同样承认超过窗口的内含子会被拆开，并靠合并步骤修复。
   - 所以"长基因被拆分"最可能的原因是 8 kb 感受野加一阶 CRF。这是可以直接干预验证的假说。
2. **LLM 的深度与残差改进（注意力残差、hyper-connections、DenseFormer）证据都来自预训练规模。**
   - 例如注意力残差：48B 总参数 / 3B 激活、1.4T token，GPQA-Diamond 36.9 → 44.4，仓库只有伪代码。
   - 我们只在冻结或 LoRA 的骨干上训练头，这类改动发挥不出来。唯一便宜的落地是"对骨干多层隐藏态做可学习加权"（几行代码）。
3. **动态分词（BLT、H-Net、MxDNA、DNAChunker）需要重做预训练。**这些工作只报 hg38 perplexity，没有基因注释结果。我们没有预训练预算，不推荐。
4. **ANNEVO 确实是 MoE，而且消融显示 MoE 最重要。**
   - 结构：5 个 clade 各一个网络，每个网络有 8 个子谱系 EvoExpert，加一个控制器加权。
   - 去掉 MoE 而参数量不变，三项指标分别降 2.3%、7.8%、6.3%。
   - 它的 gene F1 口径是"蛋白覆盖 > 70%、bit 分数 ≥ 50"，比精确链匹配宽松。
   - 对我们而言，"按谱系分 LoRA 或分专家"是低成本可试项，但它不是新 claim：ANNEVO 已经做了。
5. **与我们几乎同构的已有工作有两个，立题前必须对照：**
   - **GeneDecoder**（学习嵌入 + 精确潜变量 CRF 解码，2025 预印本）；
   - **GeneCAD**（PlantCAD2 + CRF，植物，5 种平均转录本 F1 0.44，预印本）。

   "gLM + CRF 语法"本身不再是新点。我们剩下的差异是：边缘化未知位置的部分标签训练（C2），以及基因级后验（C3）。

## 2. 候选方向（v0 排序）

### 第 1 名：长程结构头，解决长基因拆分
- **假设**：拆分来自 8 kb 编码器感受野和一阶 CRF。在 6 碱基 token 上加一个跨窗口的长程层，让同一基因的远端外显子互相可见，就能修复 ≥ 10 kb 基因的召回，骨干不动。长程层可选：Mamba / SSM、稀疏或分块注意力、Transformer-XL 式循环。
- **为什么还没人做**：
  - 别人或者直接用长骨干（Carbon-A 98 kb、NTv3 1 Mb），或者用 LSTM 头（Tiberius）；
  - 没有人在"短窗口 gLM + 精确 CRF"上做受控的长程头干预，并按基因跨度分层报告。
  - GeneCAD 同样是 8 kb，靠后处理合并。
- **最小实验**：
  1. 零成本诊断：按"最长内含子 / 基因跨度相对 8 kb"分层召回，看断崖是否落在约 8 kb；同时看断点位置是在窗口拼接处，还是在窗口内长内含子中段。
  2. 在 T2 冻结特征上训练一个长程头（只训头，几个 GPU 天），在 DEV 和面板长基因物种（Hakea、Amborella、Akebia）上比较。
- **门槛（先写死）**：≥ 10 kb 基因召回提高 ≥ 10 点，且整体精确链 F1 不下降超过 0.5。
- **最强基线**：Tiberius（植物模型，LSTM 长程），ANNEVO（40 kb）。
- **意义**：
  - 若成立，是一个机制明确的发现："短窗口 gLM 的长程连接瓶颈，可以用轻量头解决"。它适用于所有 8 kb 级 gLM，包括 PlantCAD2 与 GeneCAD 这一系。
  - 若不成立，也能排除"感受野"解释。

### 第 2 名：段级结构与边界精修（借鉴视频动作分割的"过分割"修复）
- 视频动作分割中，"一个长动作被切成多段"与长基因被拆分同构。验证过的方法：
  - MS-TCN 的平滑损失；
  - ASRF 的边界头精修（edit 分数最多 +13.7%，上限值）；
  - ActionFormer 的"到起止点距离"回归。
- 结构化一侧：semi-CRF（段级势，长内含子用显式长度分布）。Flash-SemiCRF（2026 预印本）支持超过 10 万个位置的精确推断，但没有基因组实验。
- 这一条可以和第 1 名合并成"长程连接"一章。

### 第 3 名：把 C2 和 C3 放进一个"实用"故事
- 按谱系分 LoRA；带后验过滤的自训练（用 C3 的后验挑伪标签，用 C2 的边缘化处理没被挑中的位置）。
- 新基因组适配是 Tiberius、ANNEVO 都没有的能力。但 M36（自训练 / 蛋白种子适配）已经是阴性，需要先弄清楚 M36 为什么失败，再决定是否重启。

### 低优先或不推荐
| 方向 | 理由 |
|---|---|
| 注意力残差 / hyper-connections / DenseFormer | 只有预训练规模证据；我们只训头 |
| 动态分词（BLT、H-Net、MxDNA、DNAChunker） | 需要重新预训练，没有注释任务证据 |
| 单纯加 MoE | ANNEVO 已经做了，不构成新 claim |
| 测试时训练 / RL 目标 | 没有基因注释证据，风险高 |
| 双链联合解码 | 骨干已 RC 等变；植物同位点双链基因少，先统计占比 |
| 训练时用多序列比对 | Tiberius + ClaMSA 已有（哺乳类）；数据准备成本高。"训练时用比对、推理单序列"（PhyloGPN 思路）可作远期方向 |

## 3. 对用户 8 点的直接回应（摘要；全文见 `notes/CLAUDE_v0_user_points.md`）
- 第 5 点"输入大小"：最可能的解释，见第 1 名。
- 第 3 点"不是首创"：属实，近邻是 GeneDecoder、GeneCAD、Carbon-A。
- 第 7 点"软件对比不足"：
  - 面板已有 Helixer、Tiberius、ANNEVO、Carbon-A、Vipsania；
  - 缺 GeneCAD、BRAKER3 / AUGUSTUS、Tiberius v2 的新植物模型，以及动物物种。
  - 动物可用的基准：Tiberius 哺乳类（人、牛、白鲸）、Tiberius v2 的 33 个测试种（其中 17 个被 Helixer 用于训练或验证），以及 G3PO。
- 第 8 点"借鉴 LLM"：对症的是长上下文 / 长程头，不是 MoE 或残差。

## 4. 未核实
- Helixer、ANNEVO 的链处理方式；Carbon-A 的长度分层结果；OrionGeno 的绝对 F1；Tiberius v2 的 ClaMSA 是否覆盖植物。
- Tiberius、Helixer 仓库的现路径与最近 push。
