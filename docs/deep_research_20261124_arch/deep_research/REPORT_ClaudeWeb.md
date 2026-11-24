# 基于 gLM 的真核 ab initio 基因结构注释：还剩哪些可发表的创新？（截至 2026-11-24）

**结论先行：仅凭“LoRA 微调的 gLM 加一个全基因语法 CRF”，你们的系统已经算不上新架构了。GeneCAD、PlantGeneAnn、Carbon-A、NTv3 和 OrionGeno 在 2025–2026 年都已经用过“预训练 DNA 模型 + 结构化解码”这个范式。真正还空着、也最可能支撑一篇论文的，是三类问题：(1) 多个相关基因组联合解码，也就是比较基因组式的 gLM 注释；(2) 显式的多 isoform 预测；(3) 在控制系统发育泄漏的前提下，解决长基因被拆碎的问题以及“基因级而非外显子级”的瓶颈。** 把 MoE、Attention Residuals、动态分词这类 LLM 组件直接移植过来，按现有证据很难带来可发表的增益。

## TL;DR

- 2026 年这个领域已经很拥挤。ANNEVO（Nature Methods，2026-03）、Helixer（Nature Methods，2026-04）、多支系 Tiberius、OrionGeno、PlantGeneAnn、Vipsania 和 Carbon-A（后五个是 2026 年的 preprint 或技术报告）都在同一赛道。各家在外显子级已接近证据型流程，主要差距在基因级和转录本级：Tiberius 作者自己指出，主要局限是“complete gene structures”的重建，而不是外显子边界。
- LLM 架构技巧里，有证据支持的只有两项，证据都来自 GENATATORs（Shmelev、Fishman 等，bioRxiv preprint，2026-06）。一是长上下文：以 4,096 bp 为基线加长输入是增益最大的单项改动，原文为“approximately 1.6–2× gains across models”。二是双链处理：即使是架构上已强制 RC 等变的 Caduceus-PS，测试时 RC 增强仍带来“≈1.5× improvement”，原因是两种朝向的分块不同，平均起来相当于集成。MoE、深度方向的注意力残差、动态分块，目前在基因注释上都没有直接证据。
- 推荐三个项目，按优先级排列：① 多基因组（系统发育）联合解码的 gLM 注释器；② 用长读长转录组作真值的多 isoform 结构化解码；③ 控制系统发育距离的长基因与基因级误差诊断，再加基因级风险训练。不值得做的方向：“只加 MoE”、“只换 AttnRes 或 H-Net 分词”、“只做无监督或测试时自适应”（Vipsania 已经做了）、“只做基因级置信度”（Carbon-A 已经做了）。

## Key Findings

### A. 现状（2023–2026）：工具逐项对比

| 工具 | 状态与日期 | 架构 / 上下文 | 输出 | 训练与评测 | 已报告的准确度 |
|---|---|---|---|---|---|
| Helixer | Nature Methods 23:732–739，2026 年 4 月（2025-11-24 在线） | CNN+BiLSTM 逐碱基预测，加独立的 HMM 后处理（HelixerPost） | 主转录本基因模型，含 UTR | 四个谱系模型：fungi、land_plant、vertebrate、invertebrate | 在 Tiberius 的 33 物种基准中落后 Tiberius 12–37 个百分点（基因级 F1）。33 个测试物种中有 17 个在 Helixer 的训练或验证集里 |
| Tiberius | Bioinformatics 40(12):btae685，2024；多支系版为 bioRxiv preprint，2026-04（v3） | CNN+LSTM，可微 HMM 层端到端训练，使用 F1-loss；约 8M 参数 | 每个位点一个 CDS 转录本，不预测 UTR | 原版只训练哺乳动物，测试 human、cow、beluga；2026 年扩展到被子植物、真菌、脊椎动物、昆虫、绿藻、硅藻 | 哺乳动物基因级 F1 55.1%、外显子级 89.7%（Helixer 为 19.3% / 72.9%）；人类 62%。用 ClaMSA 比较证据的 de novo 模式在人类达到基因级 65.5%。去掉 F1 部分只用交叉熵，基因级下降 8.8 个百分点 |
| ANNEVO | Nature Methods 23:740–748，2026-03-12 | 注意力加 MoE 的“genomic language model”，HMM 解码；约 15M 参数 | 单 isoform 的 CDS 基因模型 | 宣称在 566 个物种上做了基准 | 在 Tiberius 的独立基准中落后 Tiberius 10–22 个百分点（基因级）。真菌这一组训练集相同，是最干净的比较，Tiberius 仍然领先 |
| SegmentNT | Nature Methods，2025-10-29 | NT 编码器加 1D U-Net，30 kb 输入，可外推到 50 kb | 14 类元件的逐碱基概率，不是基因模型 | 先在人类训练，后做多物种 | 只报逐碱基指标 |
| NTv3 | bioRxiv preprint，2025-12（v1）、2026（v2） | U-Net 式下采样加 Transformer，单碱基分词，1 Mb 上下文 | v1 只有 exon、intron、splice_acceptor、start_codon 四类逐碱基标签；v2 自称能解码双链完整基因模型并输出 GFF3（mammals、plants、insects） | 9 万亿 bp 预训练 | v2 声称在留出的哺乳动物、植物、昆虫基因组上，基因级和 CDS 级都超过 Tiberius，并“reduced fragmentation of long genes”。我们没找到具体的基因级 F1 数值 |
| GeneCAD | bioRxiv preprint，2025-10/11（v4） | 冻结的 PlantCAD2 表征，加 ModernBERT 编码器，加染色体级 CRF，再用 ReelProtein 蛋白语言模型过滤 | 每个基因一个规范转录本，含 UTR | 留出 5 个被子植物基因组：Juglans regia、Coffea arabica、Phaseolus vulgaris、Nicotiana sylvestris、N. tabacum | 外显子 F1 0.81，CDS F1 0.47，完整转录本 F1 0.48，BUSCO 98.5%。消融显示去掉 PlantCAD2 后 CDS F1 下降约 30%，去掉 CRF 只下降约 5%。动物模式是实验性的，在鸡上“struggled to reconstruct complete transcripts due to the extreme length of animal introns” |
| PlantGeneAnn | bioRxiv preprint，2026-06（v2） | 基于 PlantBiMoE 的 Mamba-MoE 编码器，加 U-Net 解码器、Transformer bridge 和半马尔可夫解码；切 40 kb 片段；195M 参数 | 每条链 15 状态，只输出 CDS 结构，不做 UTR 和 AS | 40 个被子植物训练，20 个与训练不重叠的物种测试（含一个苔藓和一个石松） | 外显子、内含子、基因座 F1 分别为 0.856、0.880、0.707，比 ANNEVO 的基因座级高 3.3 个百分点，比 Tiberius 高 13.6 个百分点。用 LoRA 在 P. patens 上微调，基因座 F1 从 0.581 升到 0.736 |
| GENATATORs | ICLR 2025 workshop；bioRxiv preprint，2026-06 | 微调 Caduceus-PS/PH、GENA-LM+RMT、Evo2-1B | 5 类分割（含 UTR 和 lncRNA），再加启发式 CDS 后处理 | 人类加 39 种哺乳动物训练，在 T2T 人类 chr20 上测试 | 冻结嵌入“do not capture the features necessary for precise gene segmentation”。以 4,096 bp 为基线加长上下文带来约 1.6–2 倍提升；额外加入 39 种哺乳动物的多物种训练带来约 1.2–1.5 倍；RC 测试时增强约 1.5 倍 |
| OrionGeno | bioRxiv preprint，2026-04（v1/v2） | BiMamba 加 U-Net，Qwen 分类单元编码器，HMM 解码；窗口 50 kb–1 Mb；约 212M 参数，8 个谱系检查点 | 外显子、内含子、UTR、重复序列，每个基因座只给最长转录本 | 1,200 多个物种训练，36 个排除在训练之外的基因组测试 | 相对最强对手，基因级 F1 相对提升 32.0%。我们只拿到相对值，绝对值在补充表 9 |
| Vipsania | bioRxiv preprint，2026-08 | LRU/GLU 残差流，中间层嵌入可微 HMM；只用掩码核苷酸目标，**完全无监督** | CDS 基因模型 | 1,559 个基因组、910 Gbp，17 个支系模型 | 除脊椎动物外，各支系平均基因座 F1 都高于有监督深度方法。比 GeneMark 平均高 22 个百分点。监督方法与训练集的蛋白一致性每下降 10 个百分点，F1 就掉 3–5 个百分点 |
| Carbon-A（HuggingFace Bio） | 博客 2026-10-08；技术报告为 bioRxiv preprint | 6-mer 分词，1.2B 双向编码器，98,304 bp 窗口，双链分类头，基因语法 Viterbi 解码，再加置信度网络 | 单 isoform 的 CDS，不预测 UTR | RefSeq 训练；42 个基准基因组（28 个来自训练快照，14 个是时间留出） | 置信度阈值 0.10 时基因级 P/R/F1 为 0.792/0.691/0.736。置信度 AUROC 0.876。人类 chr1 上 16k token 为 0.805，8k token 为 0.792 |
| GENERanno | bioRxiv preprint，2025-06 | 500M 编码器，单碱基分词，8,192 nt 上下文 | 双链逐碱基 CDS 标签 | 只做原核；真核仍列为“future direction” | 不适用于真核 |

**谁能跑哪些类群。** 动物方面有 Tiberius（哺乳类、脊椎、昆虫）、ANNEVO、Helixer、NTv3（mammals、insects）、GENATATORs（哺乳类）、Carbon-A、OrionGeno。植物方面有 GeneCAD 和 PlantGeneAnn（被子植物）、Helixer、Tiberius、NTv3、OrionGeno。真菌和原生生物方面，Tiberius 有真菌、绿藻、硅藻模型，Vipsania 覆盖 17 个支系（含 Alveolata、Rhodophyta 等），Carbon-A 用一个模型覆盖全部。

**独立基准。** 目前没有一个被广泛接受、由第三方维护的基准。最接近的是以下几个：
- Tiberius 多支系文章：33 个物种，Tiberius 自己没有训练过其中任何一个，但 Helixer 训练过其中 17 个。
- PlantGeneAnn：20 个植物物种。
- Vipsania：17 个支系，并做了系统发育泄漏分析。
- MoSelecta：一个基因模型选择或组合工具，在 118 个物种上比较了五种深度预测器。固定组合“ANNEVO + Tiberius + OrionGeno”平均提升 1.8 个综合 F1 点，在 118 个物种中的 107 个上有提升。

几乎每篇论文都是在自己的基准上胜出，这说明结果对测试物种的选择和训练集泄漏都很敏感。

**已知失败模式（有证据的部分）：**
- **基因级而非外显子级。** Tiberius 和 BRAKER3 在外显子级基本持平，但在非哺乳类脊椎动物上，基因级落后约 19 个百分点。
- **单 isoform。** 文中所有深度方法每个基因座只输出一个转录本，BRAKER3 因此有“系统性优势”（Tiberius 2026 文章原话）。Carbon-A 也把多 isoform 列为“clearest next step”。
- **长内含子 / 长基因。** GeneCAD 的动物模式在 8,192 bp 窗口下拼不出完整转录本。NTv3 v2 把“减少长基因碎片化”作为卖点。GENATATORs 指出 Tiberius 的 CNN 感受野“up to 10Kb”，但很多人类基因长于 30 kb，有的跨度超过 1 Mb。
- **重复序列 / TE。** Helixer issue #223 报告，在大型禾本科基因组上预测出 8–10 万个基因，维护者承认对复杂基因组“prone to over-annotation”。GeneCAD 统计了玉米中 CDS 与 TE 的重叠比例：Tiberius 3.67%，Helixer 0.70%，GeneCAD 0.44%，ANNEVO 0.35%。
- **跨谱系迁移。** Vipsania 报告，Helixer 和 ANNEVO 在非节肢无脊椎动物上的平均基因级 F1 只有 15.1% 和 20.7%。
- **非标准遗传密码。** Vipsania issue #6 涉及 Paramecium（翻译表 6）。在不清理的情况下，预测出的蛋白平均只有 70 aa，而参考注释是 424 aa。
- **UTR。** 只有 Helixer、GeneCAD、OrionGeno、GENATATORs 预测 UTR。OrionGeno 也承认 UTR“remain more difficult”。

### B. LLM 和序列模型思想：逐项批判

**1. 长上下文（有证据，但不是全部答案）。**
- 各模型的上下文：Evo 2 的 7B/40B 版本为 1M token（Nature，2026）；NTv3 为 1 Mb；OrionGeno 训练窗口为 50 kb–1 Mb；Carbon-A 为 98 kb；PlantGeneAnn 切 40 kb 片段；PlantCAD2 预训练窗口为 8,192 bp；GENERanno 为 8,192 nt。
- 支持“上下文导致碎片化”的证据：GENATATORs 中把上下文从 4 kb 增至 32 kb 是最大的单项增益；GeneCAD 动物模式在 8 kb 窗口下失败。
- 反证：Carbon-A 在人类 chr1 上把 token 从 8k 增到 16k，基因级 F1 只从 0.792 升到 0.805。Tiberius 的 CNN 感受野小，但通过 LSTM 和 HMM 跨窗口传递状态，仍然是基因级最强的方法之一。
- 我们的判断：结构化解码器能精确解码长区域（你们已经做到了），所以长基因被拆碎主要不是骨干网络上下文不够，而是两个原因。一是 **intergenic 与 intron 在局部难以区分**：单个长内含子中段没有任何局部信号。二是 **CRF 时长分布被错误建模**：几何分布的状态时长会惩罚长内含子。这可以用一个廉价诊断来检验（见项目 ③）。
- 上下文扩展技巧（RoPE 缩放、分块或滑动注意力、SSM 混合、memory token、分块递归如 RMT）都已经被用过：GENA-LM 加 RMT 已在 GENATATORs 中测试；NTv3 和 OrionGeno 用 U-Net 下采样；Vipsania 用 LRU。单独做任何一种都不新。

**2. 残差与深度创新（AttnRes、hyper-connections、跨层注意力）。** Kimi 团队的 Attention Residuals（arXiv 2603.15031，2026-03-16）用每层一个可学习的伪查询，对之前各层的输出做 softmax 加权。原文确认已将其集成进 Kimi Linear 架构（48B 总参数 / 3B 激活，预训练 1.4T token）；Kimi K3 技术报告（arXiv 2607.24653）也称其基于 AttnRes 构建。常被引用的“约 1.25 倍计算等效增益”只见于二手报道，我们没有在原文摘要中核实到。它解决的是**大模型深度方向的信息稀释**，而 gene annotation 的瓶颈是**基因级的组合一致性和标签噪声**。两者不对应。唯一相关的证据来自 GENATATORs：在 Caduceus 中间层加辅助损失，基因级性能“substantially improved”，在 GENA-LM+RMT 上则没有效果。所以“让浅层直接服务于边界检测”可能有用，但这只是工程细节，撑不起一篇论文。

**3. 动态分词（BLT、H-Net、MrT5、token merging）。** H-Net（Hwang、Wang、Gu，arXiv 2507.07955）在人类基因组 HG38 上，用少约 3.6 倍的数据达到了与 isotropic 模型同等的性能（摘要称近 4 倍数据效率，模型规模为 64–66M 参数）。但基因注释需要**单碱基边界和三联体计数**：GENATATORs 发现 BPE 分词的 GENA-LM 在 CDS 上不如单碱基的 Caduceus，而 GENA base 约 120M 参数，Caduceus 只有 16M，作者推测原因是 BPE 下难以计数。Carbon-A 用非重叠 6-mer 却仍然 SOTA，说明逐碱基分类头加上采样可以弥补分词的损失。我们的判断：动态分块在注释中唯一合理的用途是“**学习到的、与外显子和内含子对齐的分块**”，即让分块边界成为隐变量结构的一部分。但这与半马尔可夫 CRF 的段落结构在功能上重叠，增益很可能不显著。不推荐作为主项目。

**4. MoE。** ANNEVO 自称“MoE-based”，PlantGeneAnn 用的也是 Mamba-MoE。但证据显示 MoE 不是准确度的来源：
- Tiberius 原文称模型约有 8 million 可训练参数，在独立基准上的基因级比约 15M 参数的 ANNEVO 高 10–22 个百分点；在训练数据相同的真菌比较中也胜出。
- PlantGeneAnn 的消融里，贡献来自多物种训练、半马尔可夫解码和 GFM 初始化，没有单独消融 MoE。

结论：“just add MoE”不值得做。按谱系路由的专家在功能上等价于“谱系条件化”（OrionGeno 用 taxonomy encoder，Helixer 和 Tiberius 用分支系模型），已经被覆盖了。

**5. 训练策略。**
- *测试时训练 / 对新基因组无监督自适应*：Vipsania 已经完整实现了“在目标基因组上无监督微调”，碰撞风险极高。
- *自训练*：GeneMark 的自训练是经典方法。在 gLM 加 CRF 上，可以用 CRF 后验做伪标签，但必须胜过 Vipsania 才有意义。
- *基因级目标*：Tiberius 证明了目标函数的重要性，只用交叉熵会让基因级下降 8.8 个百分点。在 CRF 上做 **minimum-Bayes-risk 或基因级奖励（REINFORCE / 策略梯度）微调**，直接优化“精确基因匹配”，目前没看到有人系统做过。这是可取的子方向。
- *蒸馏*：MoSelecta 表明组合多个预测器能稳定提升约 2 个综合 F1 点，所以“从集成蒸馏出单模型”是一个现实但增量性的方向。
- *LoRA 少样本适配*：PlantGeneAnn 已经做了。

**6. 结构化输出层。** 现有的 HMM 或 CRF 层：Helixer 用 HMM 后处理；Tiberius、ANNEVO、OrionGeno、Vipsania 用可微 HMM；GeneCAD 用染色体级 CRF；PlantGeneAnn 用半马尔可夫；Carbon-A 用 Viterbi 加置信度网络。基因级置信度校准也已被 Carbon-A 做出来（AUROC 0.876）。还空着的是：**输出 isoform 集合的结构化层**，以及**跨基因组耦合的结构化层**。

### C. 序列之外的生物信号

**双链 / RC。** 几种已有做法：
- Caduceus-PS 在架构上强制 RC 等变；但 GENATATORs 发现它加测试时 RC 平均后仍有约 1.5 倍提升，原因是两种朝向的分块不同，平均起来相当于集成。
- Vipsania 的 HMM 层同时处理正反链。
- Carbon-A 和 GENERanno 用双链输出头。
- PlantGeneAnn 每条链 15 状态。

所以“显式双链建模”基本已被覆盖。唯一可能的新点是**两条链共享一个联合 CRF 状态空间**，以禁止或显式建模反义重叠基因，但它影响的基因比例小，不足以作为主项目。

**比较 / 系统发育信息。** 已有方法：
- Tiberius de novo 模式：ClaMSA 在 Zoonomia 的 64 种比对上算出逐位点编码概率，作为输入通道。人类基因级 F1 从 ab initio 的 62% 升到 65.5%（同一论文中两种设定下的数字）。
- AUGUSTUS-CGP：基于全基因组比对的比较基因预测。
- OrionGeno：只用分类单元嵌入作为条件，没有使用同源序列本身。
- ANNEVO：自称建模“joint evolutionary relationships”，但从可得材料看，指的是多物种训练加 MoE。

**目前没有看到哪个 gLM 注释器在推理时把多个相关的、未注释的基因组一起送进模型，并联合解码同源基因座。** 这正是 Tiberius 与 BRAKER3 之间基因级差距最大的地方（非哺乳类脊椎动物约 19 个百分点）可能被缩小的途径。BRAKER3 的优势恰恰来自蛋白同源和转录组证据。

### D. 代码仓库与可用性

| 仓库 | 维护状态（快照） | 能否作基线 | 暴露未解问题的 issue |
|---|---|---|---|
| github.com/Gaius-Augustus/Tiberius | 145 stars，19 个 issue，MIT，最新 release v2.0.9（2026-10），持续更新到 2026-11 | 是，首选基线，有 7 个支系模型 | 只有单 isoform、不预测 UTR |
| github.com/Gaius-Augustus/Vipsania | 2026 年活跃 | 是，“无监督 / 自适应”类必须对比的基线 | #6：非标准密码子导致 CDS 截断 |
| github.com/usadellab/Helixer | 活跃 | 是 | #223：大型植物基因组过度注释；#172：GPU 与 CPU 预测坐标不一致 |
| github.com/xjtu-omics/ANNEVO | README 为 v2.3.3，release v2.3.2（2026-06），13 forks，仅限非商业使用 | 是 | stars 和 issue 数未取得 |
| github.com/plantcad/genecad | pre-publication，HF 上有 plant 和 animal（EXPERIMENTAL）头 | 是，且与你们的架构最接近 | stars 未取得 |
| github.com/BGIResearch/OrionGeno | 26 stars，4 个 issue，主分支提交到 2026-07-10，仅限非商业使用 | 是，需 GPU | — |
| github.com/qzzhang0131/PlantGeneAnn | 2026，HF 上有权重 | 是，植物领域 | — |
| huggingface.co/HuggingFaceBio/Carbon-A-1.2B | 2026-10 发布 | 是，但各方对解码器是否完整开源说法不一：第三方 Colab 称“not released”，官方模型卡给出了 pipeline | — |
| github.com/instadeepai/nucleotide-transformer | 有 ntv3-annotate 命令（mammals、plants、insects） | 是 | — |
| github.com/arcinstitute/evo2 | Nature 2026 | 可作骨干 | — |
| github.com/MoonshotAI/Attention-Residuals；github.com/goombalab/hnet | 方法仓库 | 只能作为模块 | — |

### E. 跨领域借鉴（结构映射；这一节没有逐项检索验证具体数值，只给方法层面的判断）

- **长音频 ASR 与说话人分割**：分块推理加边界拼接，对应基因组窗口重叠拼接；CTC 或 RNN-T 的对齐，对应 CRF 的段落对齐。需要改的是：基因的“段”有严格的语法约束（相位、起止密码子），远比语音的音素约束硬。可借鉴的是**流式状态传递**，也就是跨窗口携带 CRF 前向状态，而不是只平均重叠区的 logits。
- **长文档 NER / 版面分析**：嵌套和多标签实体，对应多 isoform 共享外显子。需要改的是：isoform 是“路径集合”而不是 span 集合。
- **视频时间动作分割（TAS）**：这个领域长期研究“over-segmentation”，与基因被拆碎的问题同构。常见做法是平滑损失、多阶段细化、动作时长先验。对应到我们这里：把 CRF 的几何时长换成**显式时长分布（半马尔可夫）**，并加一个“段数惩罚”。需要改的是：内含子时长是重尾分布，跨度达数个数量级。
- **蛋白结构域划分 / 结构预测**：AlphaFold 式的 MSA 加 pair 表示，对应“多基因组同源基因座的 axial attention”。这是项目 ① 的直接来源。
- **时间序列分割**：基于变点检测的 HSMM 可作为长内含子的显式时长模型。
- **音乐转写**：onset、offset、frame 多头预测，对应 donor、acceptor、exon 多头预测，再由结构层组合。Tiberius 和 PlantGeneAnn 的多状态标签已经部分体现了这一点。

## Recommendations（按优先级）

### ① 首选：多基因组联合解码的“比较 gLM”注释器
- **核心假设**：推理时把目标基因组和 2–8 个相关的、无需注释的基因组的同源窗口一起输入（axial attention 或 cross-attention，借鉴 MSA Transformer 和 AlphaFold），并在 CRF 中加入跨物种一致性势函数，例如外显子边界在比对中的对应关系。这样做能显著提高基因级 F1，尤其是在多外显子长基因和非哺乳类脊椎动物上。
- **为什么还没人做**：最接近的工作是 Tiberius de novo，但它只把 ClaMSA 的逐位点编码概率作为一条输入通道，而且只评测了人类（62% → 65.5%）。AUGUSTUS-CGP 是 HMM 而非 gLM。OrionGeno 只用分类单元嵌入。ANNEVO 的“进化关系”指的是多物种训练。
- **最小实验**：在 Tiberius 的脊椎动物测试物种上，用 minimap2 或 miniprot 等工具找同源窗口（2–4 个近缘物种），对比“同一模型、单基因组输入”和“多基因组输入”。
- **可证伪阈值**：在 Tiberius 基准的非哺乳类脊椎动物上，基因级 F1 提升 ≥5 个百分点，并且在按系统发育距离分层后增益仍然成立。如果 <2 个百分点，就判定假设失败。
- **最强基线**：Tiberius（ab initio 和 ClaMSA de novo 两种模式）、BRAKER3（RNA-seq 加蛋白证据）、TOGA 式投影，以及 MoSelecta 的集成结果。
- **真值**：RefSeq 或 Ensembl，并优先选用有长读长 Iso-Seq 支持的基因座。
- **碰撞风险**：中等。Greifswald 的 Stanke 和 Hoff 组同时掌握 Tiberius、ClaMSA 和 AUGUSTUS-CGP，是最可能做这件事的团队；Hiller 组（TOGA）也有可能，他们已在容器化 OrionGeno。

### ② 显式多 isoform 结构化解码（以长读长为真值）
- **核心假设**：一个输出“转录本集合”的结构化层，例如 k-best 或多样化 Viterbi 加集合选择，或者把剪接图作为隐变量，配合以 Iso-Seq 构建的真值，可以在不降低基因级精度的前提下提高转录本级 F1。
- **为什么还没做**：文中所有深度方法都只输出单 isoform。Tiberius 2026 文章和 Carbon-A 博客都把多 isoform 列为下一步。GENATATORs 的实验中，直接用多 isoform 训练反而“slightly reduced accuracy”，说明朴素做法不行，需要新的结构化层。
- **最小实验**：选人类、小鼠、拟南芥，用有长读长支持的转录本作真值，以“所有 isoform 精确匹配”的转录本级 F1 作为指标。
- **阈值**：转录本级 F1 比同一模型的单 isoform 版本提升 ≥5 个百分点，同时基因级精度下降 ≤1 个百分点。
- **基线**：AUGUSTUS 的 alternative transcripts 模式、BRAKER3、Carbon-A 和 Tiberius 的单 isoform 输出。
- **碰撞风险**：高。HuggingFace Bio 已公开宣布在做，Greifswald 组也点名了这个方向。要做就要快，并把“结构化集合解码”作为方法学贡献，而不只是工程实现。

### ③ 控制系统发育泄漏的长基因诊断，加基因级风险训练
- **核心假设**：长基因被拆碎主要来自 CRF 的时长先验和训练目标，而不是骨干网络上下文不足。
- **最小实验**：做 2×2 设计，一个因素是骨干上下文（例如 8 kb 与 64 kb），另一个因素是解码器（几何时长与显式重尾时长的半马尔可夫）。再加一组：在 CRF 上用 MBR 或基因级奖励微调，与只用 NLL 对比。所有结果按基因长度分箱，并按测试物种与训练集的蛋白一致性分层（采用 Vipsania 的泄漏分析方法）。
- **阈值**：在最长四分位的基因上，基因级召回提升 ≥5 个百分点，并且解码器因素的效应大于上下文因素的效应。如果相反，就得到另一个同样可发表的负结论：“上下文才是关键”。
- **基线**：Tiberius、NTv3 ntv3-annotate、GeneCAD、Carbon-A。
- **碰撞风险**：中低。各家都在宣称改善了长基因，但没人做过因子分解。这个项目成本最低，适合你们的 24–48 GB GPU，也最可能形成一篇扎实的分析加方法论文。

### 不值得做的方向
- **只加 MoE**：Tiberius 用 8M 参数胜过 ANNEVO，也没有任何 MoE 消融证据。
- **只换 AttnRes、hyper-connections 或 H-Net / BLT 分词**：没有解决基因级组合一致性问题；动态分块与单碱基和三联体计数的需求冲突。
- **只做无监督或测试时自适应**：Vipsania 已完整实现并覆盖 17 个支系。
- **只做基因级置信度校准**：Carbon-A 已报告 AUROC 0.876。
- **只做 RC 增强或双链头**：GENATATORs、Carbon-A、Vipsania 已覆盖。
- **只换更大的 gLM 骨干**：GENATATORs 表明冻结嵌入不够用，必须微调；而且上下文、解码和训练目标的效应都大于骨干规模的效应。

## Caveats

- 大部分 2026 年的工作是 **preprint**：Tiberius 多支系版、OrionGeno、PlantGeneAnn、GENATATORs、Vipsania、GeneCAD、NTv3 和 Carbon-A 技术报告。经同行评审的只有 Helixer、ANNEVO、SegmentNT（均为 Nature Methods）、Tiberius 原版（Bioinformatics）和 Evo 2（Nature）。
- 各工具的数字来自**作者自建的基准**，并且普遍存在训练集泄漏。例如 Helixer 在 Tiberius 的 33 个测试物种中训练过 17 个；ANNEVO 自报在 43 个哺乳动物上基因级 F1 比 Tiberius 高 1.0%，与 Tiberius 的独立基准结论相反。两组数字不能直接比较。
- OrionGeno 只拿到了相对提升，NTv3 的基因级绝对值、Carbon-A 的分支系基因级数值都没有取得。GitHub stars 等数字是搜索快照，不是实时数据。
- 跨领域一节是方法映射，没有对各领域的具体数值逐一核验。

## 引用（md_citations）
1. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
2. nih https://pubmed.ncbi.nlm.nih.gov/41286201/
3. researchgate https://www.researchgate.net/publication/347768720_Helixer_Cross-species_gene_annotation_of_large_eukaryotic_genomes_using_deep_learning
4. researchgate https://www.researchgate.net/publication/368316991_Helixer-de_novo_Prediction_of_Primary_Eukaryotic_Gene_Models_Combining_Deep_Learning_and_a_Hidden_Markov_Model
5. github https://github.com/usadellab/Helixer
6. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
7. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.24.720536v3.full
8. nih https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11645249/
9. biorxiv https://www.biorxiv.org/content/10.1101/2024.07.21.604459v1.full
10. biorxiv https://www.biorxiv.org/content/10.1101/2024.07.21.604459v1.full
11. oup https://academic.oup.com/bioinformatics/article/40/12/btae685/7903281
12. biorxiv https://www.biorxiv.org/content/10.1101/2024.07.21.604459v1.full.pdf
13. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=
14. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=
15. researchgate +2 https://www.researchgate.net/publication/391114883_Highly_accurate_ab_initio_gene_annotation_with_ANNEVO
16. nature https://www.nature.com/nmeth/articles?searchType=journalSearch&sort=PubDate&year=2025&page=7
17. biorxiv https://www.biorxiv.org/content/10.1101/2024.03.14.584712v1.full.pdf
18. nature https://www.nature.com/articles/s41592-025-02881-2
19. biorxiv https://www.biorxiv.org/content/10.1101/2024.03.14.584712v1
20. biorxiv https://www.biorxiv.org/content/10.64898/2025.12.22.695963v2
21. biorxiv https://www.biorxiv.org/content/10.64898/2025.12.22.695963v1.full
22. biorxiv https://www.biorxiv.org/content/10.1101/2025.10.31.685877v4.full.pdf
23. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
24. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.26.720859v2
25. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.26.720859v2
26. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
27. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
28. biorxiv +2 https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
29. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
30. huggingface https://huggingface.co/liuzhongqi/Carbon-A-1.2B
31. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
32. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
33. rohitai https://rohitai.com/blog/huggingface-carbon-a-gene-annotation-database-evaluation-guide
34. rohitai https://rohitai.com/blog/huggingface-carbon-a-gene-annotation-database-evaluation-guide
35. biorxiv https://www.biorxiv.org/content/10.64898/2026.10.20.760448v1
36. biorxiv https://www.biorxiv.org/content/10.1101/2025.06.04.656517v1.full
37. biorxiv https://www.biorxiv.org/content/10.1101/2025.06.04.656517v2.full
38. biorxiv https://www.biorxiv.org/content/10.1101/2025.06.04.656517v1.full
39. biorxiv https://www.biorxiv.org/content/10.1101/2025.06.04.656517.full.pdf
40. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
41. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
42. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
43. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.24.720536v3.full
44. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
45. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
46. pypi https://pypi.org/project/moselecta/
47. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
48. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
49. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
50. biorxiv https://www.biorxiv.org/content/10.1101/2025.10.31.685877v4.full.pdf
51. biorxiv https://www.biorxiv.org/content/10.64898/2025.12.22.695963v2
52. github https://github.com/usadellab/Helixer/issues/223
53. biorxiv https://www.biorxiv.org/content/10.1101/2025.10.31.685877v4.full.pdf
54. biorxiv https://www.biorxiv.org/content/10.1101/2025.10.31.685877v4.full.pdf
55. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
56. github https://github.com/Gaius-Augustus/Vipsania/issues/6
57. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.26.720859v2
58. huggingface +2 https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
59. biorxiv https://www.biorxiv.org/content/10.1101/2025.10.31.685877v4.full.pdf
60. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.17.732686v1.full
61. biorxiv https://www.biorxiv.org/content/10.64898/2026.10.20.760448v1
62. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
63. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.17.732686v1.full
64. huggingface https://huggingface.co/liuzhongqi/Carbon-A-1.2B
65. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
66. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=
67. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
68. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
69. github https://github.com/Gaius-Augustus/Vipsania
70. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
71. biorxiv https://www.biorxiv.org/content/10.1101/2024.07.21.604459v1.full.pdf
72. researchgate https://www.researchgate.net/publication/382499993_Tiberius_End-to-End_Deep_Learning_with_an_HMM_for_Gene_Prediction
73. pypi https://pypi.org/project/moselecta/
74. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
75. biorxiv https://www.biorxiv.org/content/10.64898/2026.10.20.760448v1
76. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
77. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.17.732686v1.full
78. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
79. huggingface +2 https://huggingface.co/liuzhongqi/Carbon-A-1.2B
80. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
81. oup +3 https://academic.oup.com/bioinformatics/article/40/12/btae685/7903281
82. biorxiv https://www.biorxiv.org/content/10.1101/2021.03.09.434414.full.pdf
83. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.26.720859v2
84. xjtu https://scholar.xjtu.edu.cn/en/publications/highly-accurate-ab-initio-gene-annotation-with-annevo/
85. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=
86. github https://github.com/Gaius-Augustus
87. github https://github.com/Gaius-Augustus/Tiberius/releases
88. github https://github.com/Gaius-Augustus/Vipsania/issues/6
89. github https://github.com/usadellab/Helixer/issues/223
90. github https://github.com/usadellab/Helixer/issues/172
91. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=
92. github https://github.com/xjtu-omics/ANNEVO
93. github https://github.com/xjtu-omics/ANNEVO/releases
94. github https://github.com/plantcad/genecad
95. github https://github.com/BGIResearch/OrionGeno
96. github https://github.com/hillerlab/containers/pull/64
97. github https://github.com/hillerlab/containers/pull/64
98. github https://github.com/hillerlab/containers/pull/64
99. github https://github.com/orgs/BGIResearch/repositories
100. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2.full
101. cryptobriefing https://cryptobriefing.com/hugging-face-carbon-dna-ai-model/
102. github https://github.com/amiralito/CarbonA_colab
103. huggingface https://huggingface.co/liuzhongqi/Carbon-A-1.2B
104. github https://github.com/instadeepai/nucleotide-transformer
105. github https://github.com/arcinstitute/evo2
106. oup https://academic.oup.com/bioinformatics/article/40/12/btae685/7903281
107. biorxiv https://www.biorxiv.org/content/10.1101/2024.07.21.604459v1.full
108. github https://github.com/hillerlab/containers/pull/64
109. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
110. biorxiv https://www.biorxiv.org/content/10.64898/2026.06.17.732686v1.full
111. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
112. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.24.720536v3.full
113. biorxiv https://www.biorxiv.org/content/10.64898/2026.08.26.747235v1.full.pdf
114. huggingface https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation
115. nih +4 https://pubmed.ncbi.nlm.nih.gov/41286201/
116. nih https://pmc.ncbi.nlm.nih.gov/articles/PMC13142403/
117. biorxiv https://www.biorxiv.org/content/10.64898/2026.04.24.720536v3.full
118. nature https://nature.com/articles/s41592-026-03036-7?amp=&amp=