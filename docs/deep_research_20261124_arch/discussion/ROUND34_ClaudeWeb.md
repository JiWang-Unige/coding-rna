# Claude 网页端第 3+4 轮回复（会话 API 原文）

I'll check a few facts that bear on the diagnosis before answering: whether PlantCAD2 has positional encodings (that decides whether the window can be extended at inference), plus the maintenance status of the key repositories.
结论：**先跑 Gate A，并收窄成"长内含子 oracle"。论文转向机制性主张，不再争 SOTA。**

先承认一点：你们的数据推翻了我前两轮的判断。第一轮我说"精确解码能跨长区域，所以拆碎主要不是上下文问题"。第二轮我根据 Tiberius 的拆分率只有 3.7% 把长基因降了级。 但 Tiberius 是长上下文模型，而你们是 ±4 kb。长基因召回 24/3/0%（Carbon-A 为 59/54/46%），时长混合是 null，加训练物种也是 null。这三条放在一起，最简单的解释就是编码器感受野。

## 1. 先跑哪个 gate，用什么阈值

**顺序：A → C → B（B 视条件而定）。** 理由有三：

- C 修不了长基因。内含子中段的发射分数偏向 intergenic 时，正确的长基因几乎不可能出现在 K-best 里。C 只能处理占 23% 的单接头偏移。
- B 改变了问题本身，会把你们拉进 GALBA 的赛道。
- A 只需推理，几小时就能出结果，而且直接对准你们和别人最大的结构差异：8 kb 对 ≥40 kb（Carbon-A 98 kb，PlantGeneAnn 40 kb，OrionGeno 50 kb–1 Mb）。

| 步骤 | 做法 | 成本 | GO | NO-GO |
|---|---|---|---|---|
| **A0 免费检查** | ① 按**最长内含子**重新分箱，在外显子数分层内看召回，不按 CDS 跨度分箱。② 统计训练集里跨度超过 24,576 bp、却在某个训练区域内被完整标注的基因占多少。③ 核对 grammar 的 "exons-used" 上限是否小于面板参考基因的最大外显子数。④ 用同样分箱跑 Carbon-A | CPU 几小时 | ① 召回在最长内含子约 4 kb（半窗口）附近断崖下跌，就是感受野的特征。② 比例接近 0，说明模型从没见过完整的长基因（见第 4 节 N1）。③ 只要有基因超过上限就是硬性拆分，必须先修 | 召回随外显子数平缓下降，与内含子长度无关：说明是局部误差累积，不是上下文问题 |
| **A3 拼接伪影** | 统计预测基因边界和拆分断点落在拼接点 ±500 bp 内的富集倍数；再用 stride 2,048 做多偏移平均，只在推理时 | GPU 几小时 | 富集 ≥2 倍：先修拼接，修完重测所有指标 | <1.3 倍：排除 |
| **A2 长内含子 oracle** | 对每个长于 4 kb 的参考内含子，把距两端剪接位点超过 2 kb 的位置限制为"同一基因的内含子"，即禁止 intergenic 和基因起止状态。剪接位点和外显子仍由模型自己决定。这正是一个完美长程 head 能提供的信息 | GPU 几小时 | 长基因召回（≥10 kb）提高 **≥25 pts**，面板中位 F1 提高 **≥2.5**，≥8/10 个物种改善：建长程 head | 长基因召回提高 **<10 pts**：长基因失败是局部原因，不建 head，转 B。介于两者之间只做冻结特征的廉价 head（≤1 周） |
| **A1 全跨度 oracle** | 在整个参考 CDS 跨度内禁止 intergenic | 同上 | A1 比 A2 多 ≥3 pts：起止边界本身也是瓶颈，N2（locus proposal）值得做 | A1 ≈ A2：N2 没有额外价值 |
| **C 覆盖率** | 用 FFBS 每个区域采 64 个样本，或取 K-best=32，计算 oracle@K | 1–3 天 | 在 <10 kb 基因上 oracle@64 比 top-1 高 ≥8 pts，且 ≥40% 的单接头偏移能在列表里找到：做基因级 MRT | 差 <4 pts：放弃 |
| **B 同源上界** | 把 2–3 个近缘物种（排除目标物种和同属）的蛋白组用 miniprot 比对，经 miniprothint 打分，作为 CRF 的 hint log-potential 加入，DEV 上只调一个权重，不重训 | 2–3 天 | 面板中位 F1 提高 ≥5，长基因召回提高 ≥20，并在同一面板上对比 GALBA | <2 pts：彻底放弃比较基因组方向 |

**阈值背后的逻辑：**
- 学出来的 head 通常只能兑现 oracle 增益的一部分，所以 oracle 增益至少要是"可发表最小增益"的 2 倍。可发表最小增益我取约 1.5 F1，且要大于 2 倍种子标准差。
- T2 目前是单种子，A0 期间就应该补跑 2 个种子来估噪声。
- 预期也要说清楚：长基因只占召回差距的一半（3.3/6.5）。即使完美修复，T2 大约也只能到 Tiberius 的水平（约 59），到不了 ANNEVO 或 Carbon-A。剩下那一半（单接头偏移、漏单外显子）由骨干表征决定。
- 关于 8 kb：PlantCAD2 README 明确说最大输入长度是硬上限。 Mamba2 本身没有位置编码，这个限制可能只是代码或配置层面的。值得花 1 小时试 16 kb 推理，报错或性能崩溃就立刻放弃。

## 2. 仓库

本轮 WebFetch 被限流，下面标"未复核"的状态来自之前的检索快照。

| 用途 | 仓库 | 状态 | 用法 |
|---|---|---|---|
| 误差分类 | gpertea/gffcompare | 活跃（未复核） | 用 class code 和 .tmap/.refmap 文件。split/fusion 需要自己写一个基于 CDS 重叠的 locus 图脚本，约 200 行 |
| 误差分类 | EI-CoreBioinformatics/mikado（compare） | 维护较少（未复核） | 有 Fusion、Fragment 等类别。 拆分要把预测当参考反向再跑一次 |
| GFF 统计 | NBISweden/AGAT | 活跃（未复核） | 按长度、外显子数分层统计 |
| **必加基线** | plantcad/genecad | 预发表 | **和你们最接近的系统**：PlantCAD2 加 CRF。它的动物模式正是因为长内含子失败，可以独立佐证感受野主张。审稿人第一个问题会是"T2 和 GeneCAD 有什么区别" |
| 长窗口基线 | BGIResearch/OrionGeno、qzzhang0131/PlantGeneAnn | 2026 年活跃（非商用） | 有植物模型，基准里应该补上 |
| 长程 head 模板 | instadeepai/nucleotide-transformer | 活跃 | SegmentNT/NTv3 的 U-Net head 代码，ntv3-annotate 也可以当基线 |
| 长程 head 组件 | state-spaces/mamba；kuleshov-group/caduceus | 前者活跃 | 在 6-bp token 上叠 BiMamba2 或 RC 等变 block 当 head |
| 长程 head 模板 | lucidrains/enformer-pytorch、calico/borzoi | 活跃（未复核） | "分箱 → 长程层 → 上采样 + skip"的范式 |
| 跨窗记忆 | AIRI-Institute/GENA_LM（RMT） | 未复核 | GENATATORs 用过，可作对照臂 |
| 结构化风险 | harvardnlp/pytorch-struct | **不活跃**，开放 issue 都是几年前的，包括 SemiMarkov 训练不稳定 | 支持 SemiMarkov-CRF 以及 K-Max、Sampled、Entropy semiring。 只作参考实现，你们 19k 状态的 CRF 不要依赖它 |
| 结构化风险 | yzhangcs/parser（SuPar） | 较活跃（未复核） | KMaxSemiring 和精确 FFBS 的 SampledSemiring 写法 可以直接搬到自己的 CRF |
| 同源 hint | lh3/miniprot；Gaius-Augustus/GALBA（含 miniprothint） | 活跃 | GALBA 用 miniprot 比对蛋白、用 miniprothint 给比对打分，再训练 AUGUSTUS 并带 hint 预测。 **GALBA 是你们面板上（无 RNA-seq）最公平的非 ML 证据基线** |
| 同源 hint | gatech-genemark/ProtHint；Gaius-Augustus/BRAKER | 活跃 | BRAKER3 需要 RNA-seq，植物面板未必有 |

## 3. 跨领域：对应"8 kb 窗口 + 长基因拆分"的三个方法

**1. 视频时间动作分割：LTContext（ICCV 2023）**
- **它做了什么：** 交替使用窗口注意力（局部）和稀疏的长程注意力（全视频）。 结论是要达到最佳性能，必须建模整段视频的上下文。 补充材料还显示，对全局上下文降采样会掉性能。
- **怎么对应：** 8 kb 的 gLM 特征相当于窗口注意力；在 6-bp token 上跨 ±128 kb 做稀疏注意力或 BiMamba2，相当于长程注意力。
- **要改的地方：**
  - 输出仍交给精确 CRF，head 只修正发射分数；
  - 必须保留单碱基分辨率的 skip 路径，对应上面"降采样掉性能"的结论；
  - 两条链分别跑，或者用 RC 等变。
- **还能借的：** 把 TAS 的 segmental edit score 拿来当专门衡量拆分的指标。
- **不借的：** MS-TCN 的平滑损失。CRF 已经涵盖了它，你们的时长 null 也说明平滑先验没用。

**2. 长音频 ASR 的跨块状态传递（Emformer 记忆库、Whisper 用前文作条件）**
- **怎么对应：** 两遍解码。第一遍跑精确 CRF，得到 P(基因内)、P(内含子) 等后验；把 ±100 kb 内的后验池化后，作为第二遍 head 的输入。这相当于把"当前有一个基因开着"这个状态跨窗口传下去。
- **要改的地方：**
  - ASR 是因果的，基因组必须双向；
  - 传后验而不是隐状态，便宜也好解释；
  - 第二遍必须用留出折上的第一遍输出来训练（stacking），否则它只会学着相信第一遍。你们自训练全线失败，就是这种自我确认偏差的前车之鉴。
- **实现：** torchaudio 已进入维护期，相关 API 在 2.9 移除了，自己写就行，代码量很小。

**3. 时序动作提议 / 边界回归（BMN、ASRF 一类）→ locus proposal 加精确解码**
- **怎么对应：** 一个粗粒度 head 在约 100 bp 分辨率、1 Mb 范围内预测基因座的起止，再以软势能的形式惩罚 CRF 在提议区间内进入 intergenic。
- **天然的上限：** A1 全跨度 oracle 就是这个方法能达到的上限，先跑 A1 就知道值不值得做。
- **要改的地方：** 提议必须是软约束，权重可学；只惩罚基因边界状态，不硬禁止，以保留嵌套在内含子里的基因。

**不推荐：蛋白结构域分割（Chainsaw、Merizo）。** 它们依赖结构接触图，对纯序列的基因注释映射很弱。能借的只有"成对打分"的思路，见第 4 节 N3。

## 4. 方向状态

**对你们已经死掉的方向：**
- **内含子时长 / semi-Markov 时长建模**：已测，null。
- **自训练、TTT、蛋白种子适配**：7 个臂全部负结果，而且 Vipsania `--finetune` 已经占了这个位置。
- **在 ≤8 kb 骨干之间换骨干**；**在植物内加训练物种**：至少在上下文修好之前没用。
- **partial label 作为卖点**：真实版本更新里比 zero-shot 低 2.0。合理的解释是，真实更新不是随机缺失，大量基因模型被改写了，模拟场景高估了它的价值。
- **校准作为卖点**。
- **MoE、AttnRes、动态分词**：在你们的数据里找不到它们对应的瓶颈。
- **用当前 8 kb 设计做动物**：GeneCAD 的动物模式已经演示过会失败。

**暂停：** 多 isoform。主转录本在长基因上都还没做对。

**还活着的：**
- 长程 head（看 A2）；
- 基因级 MRT（看 C）；
- 同源 hint 模式（看 B，但那是另一个产品）；
- 后验置信度过滤，作为组件保留；
- partial label 降级为技术手段：用来在长区域训练时处理被截断或不完整的标注。

**作者想要 LLM 启发的架构，诚实的回答是：** 只有"分层 / 跨块记忆的长上下文"（hierarchical、RMT、block-recurrent）能在你们的数据里对上瓶颈。其余都对不上。

**新增方向：**
- **N1 感受野匹配的训练（最重要）。** CRF 训练区域只有 24,576 bp，超过这个跨度的基因在训练里从来没被完整标注过。Arabidopsis 的长基因又很少。这可以同时解释两个 null：加物种没用，是因为区域长度本身就截断了基因长度。
  - 做法：长程 head 加 ≥98 kb 的 CRF 训练区域，两侧 flank 边缘化，长基因区域加权。
  - 显存：98 kb × 19,078 状态的前向在 fp32 下约 7.5 GB，前后向合计约 15 GB；48 GB 卡可行，24 GB 需要分块 checkpoint。
  - 这一项比单独加 head 更关键：只加 head 而不延长训练区域，会受同一个上限约束。
- **N2 locus proposal 势能。** 见第 3 节第 3 条；A1 比 A2 多 ≥3 pts 才做。
- **N3（推测性）供体–受体成对势能。** 借依存句法分析的 biaffine 打分，用两端的局部特征给一个长内含子打分，不靠 30 kb 无信息的中段。它和你们测过的时长先验不同，是内容打分而不是长度打分。但工程量大，信号来源也不确定，排在最后。

## 5. 继续、转向还是停止

**转向（收窄），不停止。** 把"新注释器超越 SOTA"换成"机制 + 一个廉价修复"。

**核心主张（一句话）：**
> 在使用精确基因语法 CRF 的短窗口 gLM 注释器中，长基因被拆碎是编码器感受野造成的，不是解码器造成的：精确解码跨不过超过窗口的内含子；补上长程上下文（先 oracle，再用轻量 head 加长区域训练）能收回大部分长基因差距，而时长建模、增加训练物种和目标基因组自适应都不能。

已有的大部分 null 结果在这个主张里都变成了证据。主张限定在植物。

**10–12 周计划：**
- **第 1 周：** A0、A3、A2、A1、C；T2 补 2 个种子。
- **第 2–5 周：** N1 加冻结特征的长程 head。
- **第 6–8 周：** 补齐基准（GeneCAD 必加，再加 PlantGeneAnn、GALBA，可能的话加 OrionGeno 的植物模型），做物种级配对检验和 bootstrap CI。
- **第 9–12 周：** 写作。

**两处公平性必须修正：**
- 现在是未过滤的 T2 55.05 对过滤后的 Carbon-A 67.65，口径不一致。要同时报"T2 + 冻结阈值"对 Carbon-A 过滤版，以及两边都不过滤的结果。
- AUROC 0.768 对 0.751，两个模型各自在自己的预测集上打分，不可直接比较。改报 AURC，或在相同覆盖率下的 selective-F1 曲线。

**止损点：**
- 第 1 周 A2 显示长基因召回提高 <10 pts：改写成纯分析论文（"短窗口 gLM 注释器在哪里失败"），附 B 的同源上界。
- 第 5 周 head 实际增益 <1.5 F1：发表"oracle 上限 + 廉价 head 不够"的分析。仍然能发，适合 Bioinformatics 或 NAR Genomics & Bioinformatics 这一档，但会弱一些。

无论哪种结局，这都不是 Nature Methods 的稿子。