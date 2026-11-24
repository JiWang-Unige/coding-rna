# B 线：LLM / 序列模型新架构与训练思路 对 gLM+CRF 基因结构注释器的适用性

日期 2026-11-24。仅用公开网页与文献；GitHub 仓库 last push 用 `api.github.com`（本机无 gh CLI，未认证 API）。标注：【预印本】未经同行评审；【未核实】=没有拿到原文数字。

## 0. 结论先行

注释器的已知弱点是 >=10 kb 的基因被切碎。训练窗口约 24.6 kb，所以先分清两个可能的原因：
- (a) 模型/窗口看不到：基因+内含子本身 > 窗口，或窗口边缘效应。这是一个纯工程问题（推理窗口、拼接、重叠），不需要新架构。
- (b) 模型看得到但特征不携带远距离信息：长内含子内部缺乏局部信号，需要「我还在同一个基因里」的状态。这才可能受益于长上下文/记忆/段级（semi-CRF）建模。

**我没有找到任何文献直接证明「上下文长度导致长基因断裂」**（Helixer、Tiberius 的检索都没有按基因长度/内含子长度的分层结果，见 §1.4）。所以第一步是在自己的数据上按基因长度分层诊断，才有资格选方法。

排序（价值/成本）：
1. **推理期长窗口 + 重叠拼接 + 诊断分层**（零成本，先做）
2. **段级 semi-CRF / 显式内含子长度先验（Flash-SemiCRF）**：直接对应「长内含子」，推荐试
3. **RoPE/位置外推到更长窗口再微调（NTv3 式阶段加倍）**：对 Transformer 主干的 gLM 才适用；对 Mamba 系（PlantCAD2）意义不同
4. **自训练/伪标签适配新基因组**：中等价值，成本低
5. AttnRes / Hyper-Connections / DenseFormer：证据都在大模型预训练，LoRA 微调场景基本用不上，**不推荐**
6. 动态分词（H-Net、DNAChunker、MxDNA）：需要重做预训练，对 LoRA 不可行，**不推荐**（概念上与「单碱基输出」冲突）
7. MoE：小规模无证据，**不推荐**
8. RL/序列级目标：CRF 已经是序列级训练，边际价值低，**暂不推荐**

---

## 1. 长上下文

### 1.1 各模型的实际/标称上下文

| 模型 | 标称上下文 | 备注与来源 |
|---|---|---|
| PlantCAD2 | 8192 bp（硬上限），88M/311M/694M | Caduceus 骨架换 Mamba2；双向、RC 等变。预训练 240k step。[GitHub](https://github.com/plantcad/plantcad)；bioRxiv【预印本】[10.1101/2025.08.27.672609](https://www.biorxiv.org/content/10.1101/2025.08.27.672609.full.pdf) |
| Caduceus | 131k | [arXiv 2403.03234](https://arxiv.org/pdf/2403.03234) |
| HyenaDNA | 至多 1M | [arXiv 2306.15794](https://arxiv.org/pdf/2306.15794) |
| Evo 2 | 1M（7b/20b/40b）；base 版 8K | [Evo2 README](https://raw.githubusercontent.com/ArcInstitute/evo2/main/README.md)；论文称全上下文检索有效，但没找到「有效上下文」的专门测量【未核实】 |
| GENERator | 98k，1.2B，6-mer | [arXiv 2502.07272](https://arxiv.org/html/2502.07272v5)【预印本】 |
| NTv3 | 1 Mb，U-Net+Transformer，650M | [bioRxiv 2025.12.22.695963](https://www.biorxiv.org/content/10.64898/2025.12.22.695963.full.pdf)【预印本】 |
| SegmentNT | 30-50 kb | NT + 1D U-Net，[Nature Methods 2025](https://link.springer.com/10.1038/s41592-025-02881-2) |
| AlphaGenome | 1 Mb 输入，bp 分辨率 | [PubMed 41606153](https://pubmed.ncbi.nlm.nih.gov/41606153/) |

### 1.2 「标称」不等于「有用」
- PlantCAD2 自己的消融：零样本保守性 AUROC 随上下文上升并在 **4096 bp 饱和**（Fig. S2）；染色质可及性 600 -> 4600 bp，maize AUPRC 0.587 -> 0.711，barley 0.398 -> 0.479；基因表达 1 kb -> 4 kb，AUROC 0.8221 -> 0.8455。作者自己承认 60-70 kb 的远端增强子超出 8 kb 窗口。（来源同上 bioRxiv【预印本】）这说明 gLM 预训练的有用上下文大致在几 kb，**预训练骨架对 >10 kb 的结构几乎不会提供「原生」信息**。
- DNALongBench（5 个长程任务，最长 1M bp）：专家模型在所有任务上都优于微调的 HyenaDNA/Caduceus 基础模型。[bioRxiv 2025.01.06.631595](https://www.biorxiv.org/content/10.1101/2025.01.06.631595.full.pdf)，后发表于 [Nat Commun 2025](https://www.nature.com/articles/s41467-025-65077-4)。
- BEND：DNA LM 嵌入只捕获有限的长程信息。[arXiv 2311.12570](https://arxiv.org/pdf/2311.12570)
- 对「SSM 上下文外推」：Caduceus/Hawk 报告可处理比训练长 10-100 倍的上下文，单卡 1M token。[arXiv 2504.06304](https://arxiv.org/abs/2504.06304)（摘要层面；外推后的任务精度【未核实】）。

### 1.3 上下文扩展方法
- **阶段加倍 + 混入短窗口**：NTv3 预训练主阶段约 10.5T token 的 1-8 kb 窗口，然后每约 50B token 一档加倍到 1 Mb，并保留短窗口防遗忘；post-training 从 131 kb 到 1 Mb。NTv3 基因注释在 30 kb 与 1 Mb 都评估，1 Mb 推理对人类和部分物种有提升（最大增益在 enhancer/promoter/lncRNA/CTCF，而非 exon），指标是 MCC 而非 exon/gene F1。（NTv3 bioRxiv【预印本】，只读了前 100k 字符）
- **RoPE/YaRN**：[YaRN arXiv 2309.00071](https://arxiv.org/pdf/2309.00071) 是 LLM 方法（约少 10 倍 token、2.5 倍 step）。基因组侧：Gene42 从 4096 bp 预训练后调 RoPE 参数扩到 192k（[arXiv 2503.16565](https://arxiv.org/pdf/2503.16565)，二手摘要，数字【未核实】）。没有找到 DNA 上 YaRN vs NTK vs 线性插值的对照实验。
- **滑窗/分块注意力**：Helixer/Tiberius 一类用滑窗拼接是实践标准。Tiberius 训练 T=9999，推理 T=500,004（默认）；用 TF>2.10 时建议 `--seq_len 259992`，文档称可能略降精度。[Tiberius PMC11645249](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11645249/)；[web server 文档](https://bioinf.uni-greifswald.de/tiberius/)。**即：Tiberius 是「训练短、推理很长」，靠 LSTM+HMM 外推**，这是对我们的 24.6 kb 训练窗口很有参考价值的反例/可用做法。
- **Transformer-XL / 记忆 token / Titans**：Titans 在摘要中含 genomics 结果，称与 SOTA 相当（二手社区摘要，未核实）。[arXiv 2501.00663](https://arxiv.org/abs/2501.00663)。没有找到把它用在基因注释的工作。对 LoRA 微调的现成 gLM 不可直接嫁接。
- **RAGenome**：检索式基因组 LM 到长上下文（[arXiv 2610.11761](https://arxiv.org/pdf/2610.11761)，只看到标题，细节【未核实】）。

### 1.4 上下文长度与长基因断裂的证据
- 没有找到按基因长度/内含子长度分层的 Helixer / Tiberius / SegmentNT 结果。Tiberius 论文仅一般性地指出人类约一半基因至少有一个 >=10 kb 的内含子。JOBIM 2026 一个昆虫气味受体（短外显子长内含子）案例称 fine-tuned Helixer 比默认更好，仅轶事。（[Tiberius](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11645249/)，[JOBIM 2026](https://pepi-ibis.inrae.fr/sites/pepi-ibis/files/PoleAnnotationGenome/JOBIM2026/05_JOBIM2026_Legeai-Chathuant.pdf)）
- Galaxy 的 Helixer 教程建议对大基因基因组增大 subsequence length。[Galaxy tutorial](https://galaxyproject.github.io/training-material/topics/genome-annotation/tutorials/helixer/tutorial.html)，是间接证据支持 (a)。
- 结论：**需要自己做诊断**——按基因跨度/最长内含子分层，看断裂是否集中在窗口边缘（(a)）还是窗口中部长内含子内（(b)）。

### 1.5 判断
- 值得做（零成本）：推理期用 > 24.6 kb 窗口（若 LoRA 特征层是卷积/Mamba/相对位置，才能外推；若是绝对位置的 Transformer 则不行，需验证）；重叠窗口 + 在 CRF 层做全局解码，而不是对窗口各自解码再拼接。
- 值得试：把窗口再加倍训练（NTv3 式混合长度，保留短窗口）。成本：显存/时间随窗口线性（Mamba）或二次（注意力）。
- 不推荐：在 PlantCAD2 上硬上 YaRN——它是 Mamba2，没有 RoPE；其 8 kb 是「硬上限」（README），需要的是把 gLM 特征按块分别提取再由 CRF/上层模块跨块整合。

---

## 2. 残差/深度创新

### 2.1 Kimi 「Attention Residuals」（精确出处）
- **Kimi Team（Moonshot AI），arXiv:2603.15031，2026-03-16 提交，cs.CL。**【预印本】[abs](https://arxiv.org/abs/2603.15031)
- 主张：PreNorm 残差以固定单位权重累加所有层输出，导致隐藏态随深度增长、稀释各层贡献；AttnRes 用对先前层输出的 softmax 注意力（输入相关权重）取代固定加法；Block AttnRes 对块级表示做注意力，内存/通信由 O(Ld) 降为 O(Nd)，号称保留大部分收益。（abs）
- 数字（来自官方 README，[GitHub](https://github.com/MoonshotAI/Attention-Residuals)，last push 2026-03-17，3.5k star）：Block AttnRes 达到「多用 1.25 倍算力基线」的损失；Kimi Linear 48B（激活 3B），1.4T token：GPQA-Diamond 36.9 -> 44.4，Math 53.5 -> 57.1，HumanEval 59.1 -> 62.2，MMLU 73.5 -> 74.6；约 8 块；开销「marginal」未给数字。**仓库只有伪代码，没有可训练代码和小模型配置。**
- 判断：证据全在 3B 激活/1.4T token 的预训练；对「LoRA 微调的冻结 gLM」没有任何意义（需要改架构并重新预训练）。不推荐。唯一可借鉴的是「对多层特征做可学习加权」——这在我们这里等价于对 gLM 多层隐藏态做 learned layer-mix（ELMo 式 scalar mix / 多层 probe），成本极低；Evo 2 README 也指出中间层嵌入优于末层。[Evo2 README](https://raw.githubusercontent.com/ArcInstitute/evo2/main/README.md)。这是 AttnRes 思想在我们体系里唯一现实的落地，**值得试**（几行代码）。
### 2.2 Hyper-Connections / mHC / DenseFormer
- Hyper-Connections：ByteDance，Zhu et al. 2024（arXiv 编号我没核到，【未核实】）。mHC：DeepSeek-AI，[arXiv 2512.24880](https://arxiv.org/pdf/2512.24880v2)，ICML 2026，用 Sinkhorn-Knopp 把残差混合矩阵投影到双随机矩阵；据二手来源 DeepSeek V4 采用 4 条残差流【未核实】。
- DenseFormer：[arXiv 2402.02622](https://arxiv.org/abs/2402.02622)，NeurIPS 2024，EPFL，每块后做对先前表示的深度加权平均；repo [epfml/DenseFormer](https://github.com/epfml/DenseFormer) 最后 push 2024-04-16（已停更）。
- AttnRes 自引了 HC、mHC、DenseFormer、MUDDFormer 作为对比（PDF 引用键，具体对比数字【未核实】）。
- 小模型微调的证据：**没有找到**。全部是预训练规模；lucidrains/hyper-connections 有实现（last push 2026-05-13），但要改架构。不推荐。

---

## 3. 动态分词

- **H-Net**（Hwang, Wang, Gu，[arXiv 2507.07955](https://arxiv.org/pdf/2507.07955)，ICLR 2026）：DNA（HG38）上相同预训练 perplexity 约少 3.6 倍数据；终 perplexity：Transformer(29M) 2.769，Mamba-2(33M) 2.757，H-Net(64M/66M) 2.705/2.697；目标降采样 N=3。注意：3.6x 来自稳定训练期而非终点；H-Net 参数约 2 倍，非参数匹配。[repo goombalab/hnet](https://github.com/goombalab/hnet) last push 2025-11-20。
- **BLT**（Meta）：按下一字节熵分补丁，[repo facebookresearch/blt](https://github.com/facebookresearch/blt) last push 2025-11-03；DNA 结果【未核实】。
- **MrT5**：删除门缩短序列 up to 75%（v3）/80%（v1），[arXiv 2410.20771](https://arxiv.org/abs/2410.20771v3)；NLP，无 DNA。
- **MxDNA**（NeurIPS 2024，稀疏卷积专家+可变形卷积），repo [qiaoqiaoLF/MxDNA](https://github.com/qiaoqiaoLF/MxDNA) last push 2025-04-02；**VQDNA**（ICML 2024，向量量化词表，约 110M），[arXiv 2405.10812](https://arxiv.org/html/2405.10812v2)；**DNAChunker**（[arXiv 2601.03019](https://arxiv.org/pdf/2601.03019)，ICLR/ICML 2026；hg38 预训练；外显子/启动子处用小块，重复区用大块），repo [ychuest/DNAChunker](https://github.com/ychuest/DNAChunker) last push 2025-09-25。LDARNet（[arXiv 2606.04552](https://arxiv.org/pdf/2606.04552)）指出前两者没有对照经典基因组标志验证学到的边界（单一二手来源）。
- gLM 分词器现状：k-mer（NT-v2，AgroNT，GENERator 6-mer）、BPE（DNABERT-2）、单核苷酸（Caduceus，HyenaDNA，PlantCAD2，Evo 2）。PlantCAD2 论文本身指出 AgroNT 的非重叠 k-mer 无法做需要单碱基分辨率的零样本任务。
- **对我们的瓶颈**：动态分词能压缩序列，理论上可让长基因在同样算力下覆盖更长窗口（H-Net 约 3 碱基/块 = 3x）；但需要从头预训练，且与 per-base CRF 输出（需要上采样回 bp 级）冲突。基准都是人类 hg38 上的 perplexity 或 NT 基准，没有基因注释结果。**不推荐**；如要压缩序列，用更便宜的做法：CRF 前对 per-base 特征做固定步长（如 8-16 bp）下采样 + 段级 semi-CRF（见 §6），即「模型外」的压缩。

---

## 4. 基因组中的 MoE
- **ANNEVO**：MoE gLM，针对远距依赖与跨物种联合进化建模；Nature Methods 2026（vol 23, pp 740-748, DOI 10.1038/s41592-026-03036-7）；566 个物种上基准；按进化类群训练 5 个模型；三个模块：Distal Information Modeling / Joint Evolutionary Modeling / Multi-task Learning。[Research Square rs-6402260](https://sciety.org/articles/activity/10.21203/rs.3.rs-6402260/v1)；[Springer Community](https://communities.springernature.com/posts/closing-the-annotation-gap-with-annevo)。repo [xjtu-omics/ANNEVO](https://github.com/xjtu-omics/ANNEVO) last push 2026-08-11。**窗口长度、专家数、MoE vs 稠密消融：没拿到原文（PMC 被验证码拦），【未核实】**。
- 其他：SPACE（MoE profile 预测器，[arXiv 2506.01833](https://arxiv.org/html/2506.01833v1)【预印本】），CodonMoE（[arXiv 2508.04739](https://arxiv.org/pdf/2508.04739)）。均无「小模型 MoE vs 稠密」对照。
- 小规模 MoE 有害的机制性证据只有 NLP 侧：专家数太多时每个簇数据不足而欠拟合（[arXiv 2402.01093](https://arxiv.org/pdf/2402.01093)，语境不同）。
- 判断：LoRA 微调场景（数据量有限、固定主干）MoE 没有现成的杠杆；若要利用类群特异性，更便宜的是 **按类群训练不同 LoRA 适配器**（ANNEVO 的 5 个类群模型本质也是这个思路），**值得试**，MoE 本体不推荐。

---

## 5. 训练思路
- **测试时训练/适配**：没有找到把 TTT 用到 gLM/基因注释的工作。Titans 是通用序列模型（NeurIPS 2025）。最接近的现实做法是**对新基因组用高置信预测做自训练**。经典先例：GeneMark-ET / Seqping 用自训练 HMM（[PMC4150757](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4150757/)，[PMC5333190](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5333190/)）。深度学习侧：基于保守性的伪标签预训练在调控序列预测上与 DNABERT-2 相当或更好（[PMC11531863](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11531863/)），任务特异的自预训练也有益（[arXiv 2506.17766](https://arxiv.org/abs/2506.17766)，ICML 2025）。无基因注释上的直接证据【未核实】。
  - 判断：**值得试（中等）**。成本低（只更新 LoRA + CRF，无需新算力级别）；风险是自强化错误，尤其会固化「断裂」——所以要用跨窗口一致性 / RNA-seq / 蛋白证据过滤伪标签，而不是单靠模型置信度。
- **RL / 序列级目标**：GRPO 在 DNA 上的工作都是生成/设计（质粒 GRPO：QC 通过率 71.6% vs 预训练 4.3% vs SFT 11.0%，关键奖励是「启动子->CDS->终止子」排布奖励，[ICML 2026 poster](https://icml.cc/virtual/2026/poster/60994)）。没有找到用于基因注释的。我们已经用 CRF 做序列级（整条路径）似然训练，若要对 exon/gene-level F1 直接优化，可用 minimum-risk training，但没有证据，**暂不推荐**。
- **蒸馏**：把大 gLM（Evo 2 7B / NTv3）或集成的结构预测蒸馏到小模型：没找到相关工作【未核实】，不评价。

---

## 6. LM 上的结构化预测

- **semi-Markov CRF**（Sarawagi & Cohen, [NeurIPS 2004](https://proceedings.neurips.cc/paper_files/paper/2004/file/eb06b9db06012a7a4179b8f3cb5384d3-Paper.pdf)）：显式段长度建模，精确推断多项式时间。基因预测里的经典先例 CONRAD、CRAIG 用手工特征和 CPU Viterbi。
- **Flash-SemiCRF**（[arXiv 2604.18780](https://arxiv.org/abs/2604.18780)，2026-04-20，【预印本】）：融合 Triton kernel，用前缀和按需计算边势，流式 forward-backward 使工作内存对序列长度亚线性，精确梯度，支持 >100,000 位置；摘要没给绝对内存/速度数字、没给基因组实验。repo [biobenkj/flash-semicrf](https://github.com/biobenkj/flash-semicrf) last push 2026-04-07，2 star（很不成熟）。**直接对应瓶颈**：内含子的长度分布（长内含子）变成显式的段长度势，而不是每个碱基的自转移概率；同时避免「逐碱基自环」对长段的指数性惩罚。值得试，但先评估 kernel 可用性（成熟度低，需自己验证精确性）。
- **GeneDecoder**（Marin, Pultz, Boomsma，[arXiv 2505.03377](https://arxiv.org/abs/2505.03377)，2025-05-06，【预印本】）：学习嵌入 + 精确潜变量 CRF 解码，与 SOTA 持平、训练更稳健、无需手工拟合长度分布；摘要无数字、未列代码。与我们的方案几乎同构，应作为必读的对比文献。
- **Tiberius**：CNN+LSTM+可微 HMM 层，端到端，人类上「三分之二基因的外显子-内含子结构完全正确」。（[PMC11645249](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11645249/)）；repo 在 GitHub 上的路径我用 `hjjansen/Tiberius` 查不到（404），实际仓库 last push 【未核实】。
- **Helixer**：双向 LSTM + HMM 后处理（Nature Methods 2025，DOI 10.1038/s41592-025-02939-1，据 Zenn 页面）；repo 路径 `weberlab-hhu/Helixer` 已移动，last push 【未核实】。
- **可微解码 / 校准**：没有专门的基因注释校准文献被我检出（【未核实】）。通用做法：对 CRF 的边缘概率做温度缩放 + 用 posterior 的段级边缘概率做伪标签过滤（衔接 §5），成本很低。

---

## 7. 汇总表

| 想法 | 对应瓶颈 | 最佳证据 | 代码（last push） | 成本 | 结论 |
|---|---|---|---|---|---|
| 推理长窗口+重叠+全局解码 | 窗口边缘/拼接 | Tiberius 训 9,999 / 推 500,004 | — | 0 | **先做** |
| 按基因长度分层诊断 | 判断是 (a) 还是 (b) | 无文献，需自测 | — | 低 | **先做** |
| 阶段加倍长窗口微调 | 长跨度看不到 | NTv3（1 Mb>30 kb，MCC，偏调控元件）| nucleotide-transformer 2026-11-02 | 中 | 值得试 |
| semi-CRF 段长度势 | 长内含子 | Flash-SemiCRF（无基因组实验），GeneDecoder | flash-semicrf 2026-04-07 | 中 | **值得试** |
| 多层特征可学习加权 | 特征层选择 | Evo2 中间层优于末层；AttnRes 思想 | — | 极低 | 值得试 |
| 按类群 LoRA | 跨类群差异 | ANNEVO 5 类群模型 | ANNEVO 2026-08-11 | 低 | 值得试 |
| 自训练/伪标签 | 新基因组适配 | 经典 GeneMark-ET；调控序列伪标签 | — | 低 | 值得试（要过滤） |
| AttnRes | 深度信息流 | 48B/1.4T 预训练，GPQA +7.5 | Attention-Residuals 2026-03-17（仅伪码） | 高 | 不推荐 |
| HC / mHC / DenseFormer | 同上 | 预训练规模 | DenseFormer 2024-04-16 | 高 | 不推荐 |
| H-Net / DNAChunker / MxDNA | 序列压缩 | hg38 perplexity | hnet 2025-11-20；DNAChunker 2025-09-25 | 需重预训练 | 不推荐 |
| MoE | 容量 | 无小规模证据 | — | 高 | 不推荐 |
| TTT / Titans | 新基因组适应 | 无基因注释证据 | — | 高 | 不推荐 |
| RL / GRPO | 序列级指标 | 仅质粒生成 | — | 高 | 暂不推荐 |

## 8. 本次未能核实的项目（需要二次确认）
- AttnRes PDF 中与 HC/mHC/DenseFormer 的对比数字、开销数字（只得到 README 汇总）。
- ANNEVO 全文：窗口长度、专家数、MoE 消融。
- Evo 2 / HyenaDNA 的「有效上下文」定量测量。
- NTv3 基因注释的 exon/gene 级 F1（只读到 MCC，且只读了前 100k 字符）。
- Helixer、Tiberius 按基因长度分层的结果；两个 repo 的 last push。
- Hyper-Connections 原论文 arXiv 号。
