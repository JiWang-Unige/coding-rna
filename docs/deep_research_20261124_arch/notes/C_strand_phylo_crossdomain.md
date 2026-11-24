# C 线：双链建模 / 比较基因组信息 / 跨领域借鉴 / 动物基准

调研日期 2026-11-24。只用公开网页与文献（WebSearch / WebFetch）。标记约定：【预印本】= 未经同行评审；【未核实】= 未从原文核到。
说明：WebFetch 由小模型摘要网页，凡表格数字均来自这类摘要，关键数字入论文前需回原文复核。arXiv API 本次不可用（空返回），仓库信息用 GitHub REST API（`gh` 未安装，改用 curl）。

---

## 1. 双链 / 反向互补（RC）建模

### 1.1 各工具如何处理两条链

| 工具 | 处理方式 | 证据 | 备注 |
|---|---|---|---|
| Tiberius | 一次只预测一条链：反向链是把输入取反向互补后再送入同一模型；输入与其 RC 各自切成约 500 kb 的 tile 独立处理，tile 边界落在基因内部时再用约 1 Mb 窗口做第二遍。HMM 15 个隐状态。论文称对链上重叠/嵌套基因「原则上可能」（补充图 S5），并把「每位点一个标签、不能表示可变剪接」列为限制 | [Tiberius, Bioinformatics 2024 (PMC11645249)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11645249/)（WebFetch 摘要） | 两条链是「分开跑」，没有联合解码；反链重叠基因的处理由两次独立预测自然实现，但没有跨链一致性约束 |
| Helixer | 每个碱基 4 类（Intergenic/UTR/CDS/Intron）+ 相位；论文只说统计时「每条链分别计数」，未描述重叠/反义基因 | [Helixer 2021 (PMC8016489)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8016489/)；[Helixer 预印本 2023](https://www.biorxiv.org/content/10.1101/2023.02.06.527280) 正文未能读出 | 具体是 RC 增强还是分别预测，【未核实】。建议直接读 Helixer 代码确认 |
| ANNEVO | MoE gLM，Viterbi 解码，滑窗逐核苷酸分类；检索到的来源没有提到链处理 | [Nature Methods 2026 (s41592-026-03036-7)](https://www.nature.com/nature-index/article/10.1038/s41592-026-03036-7)；[Research Square 预印本](https://sciety.org/articles/activity/10.21203/rs.3.rs-6402260/v1)；[Springer 社区帖](https://communities.springernature.com/posts/closing-the-annotation-gap-with-annevo) | 链处理【未核实】 |
| Carbon-A-1.2B | 6-mer 非重叠 token，16,384 token（98,304 bp）窗口，窗口重叠 6,144 bp 取平均；两个链特异分类头，输出正/反链分别的概率，模型卡明确说这样「保留反链重叠的编码区」；pipeline 再解码基因并给置信度 | [HF 模型卡 HuggingFaceBio/Carbon-A-1.2B](https://huggingface.co/HuggingFaceBio/Carbon-A-1.2B)（WebFetch 摘要）；[ToolUniverse 页](https://zitniklab.hms.harvard.edu/ToolUniverse/tools/remote/carbon_a.html) | 这是目前找到的唯一明确「双输出头、天然支持对向重叠」的设计。只预测 CDS，不含 UTR/内含子分类；训练数据 2,055 个 RefSeq 组装。基准只有酵母（nuc F1 0.998 / exon F1 0.943 / gene F1 0.953），酵母基因几乎无内含子，参考价值有限，且模型卡无 Helixer/Tiberius 对比 |
| geneML（真菌） | 默认两条链都预测，默认允许对链重叠基因；按分数过滤重叠候选 | [PyPI geneml](https://pypi.org/project/geneml/) | 真菌、小工具，参考价值有限 |

### 1.2 RC 等变架构
- Caduceus（Schiff 等，ICML 2024）：MambaDNA = BiMamba + RC 等变，同一组参数处理序列及其 RC，输出翻转后合并，论文给了「RC 与模块可交换」的定理。结果主要是变异效应预测，超过 10 倍大的非双向/非等变模型。[arXiv 2403.03234](https://arxiv.org/abs/2403.03234)；仓库 kuleshov-group/caduceus（255 stars，Apache-2.0，最近推送 2026-03-18，GitHub API 核实）。
- 检索未发现「Caduceus/RC 等变骨架 + 逐碱基链特异标注头」的基因结构工作；TrinityDNA 带了一个原核 CDS 标注基准并以 Caduceus 作对比（见 [AAAI 论文](https://ojs.aaai.org/index.php/AAAI/article/download/39980/43941)），但属原核。
- 关键概念差异：RC 等变保证「f(RC(x)) = RC-flip(f(x))」，对基因注释来说意味着 +链 CDS 概率与 −链 CDS 概率由同一函数产生，网络容量不再浪费在学两遍；但它**不**提供两条链上的「联合输出」约束。标注头可以是 4 类 × 2 链（等变的输出通道配对：+链第 k 类 ↔ −链第 k 类的翻转），这个设计未见公开实现，【未核实】是否已有人做。

### 1.3 联合双链解码是不是空白？
- 判断：**部分空白**。
  - 有：Carbon-A 输出两条链的独立概率（可表达重叠）；经典 dsHMM 论文指出已有模型无法处理两条链上同时发生的重叠过程（[dsHMM 2016，检索摘要](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7377372/) 附近文献，原文【未核实】）。
  - 没有：同时带有「结构化解码（HMM/CRF 保证 start-CDS-stop 合法）」与「跨链联合约束」的深度模型。Tiberius、Helixer 的 HMM 都是单链的；GeneDecoder（Marin, Pultz, Boomsma 2025【预印本】）用 CRF 在学习嵌入上做精确结构化解码，但检索未看到其对重叠基因的处理，【未核实】。[arXiv 2505.03377](https://arxiv.org/abs/2505.03377)
- 对植物的实际意义：植物里完全反义重叠的蛋白编码基因很少，主要是 CDS 在对链上的 UTR/内含子内嵌套、反义 lncRNA、相邻基因 3' 端对向重叠。这类现象的占比在我们的数据集上应先量化（用已有 GFF 统计对链重叠基因对数），再决定值不值得做联合解码。这一步成本低，建议先做。

---

## 2. 比较 / 系统发育信息

### 2.1 现有方法版图

| 方法 | 做法 | 证据 |
|---|---|---|
| Tiberius + ClaMSA | ClaMSA 由 64 物种 Zoonomia 比对给出每位点编码概率（密码子起始 4 个值）作为额外输入；训练以小鼠为参考，人类上测。de novo 模式 gene F1 65.5%、exon F1 92.6%，对比 ab initio（人类 gene F1 62%）。仅哺乳类（`mammalia_clamsa_v2`），需软屏蔽基因组 | [Tiberius 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11645249/)；[Tiberius README / model_cfg](https://github.com/Gaius-Augustus/Tiberius)；[ClaMSA 预印本 2021](https://www.biorxiv.org/content/10.1101/2021.03.09.434414.full.pdf)（端到端学习进化模型，脊椎动物与果蝇比对上比 PhyloCSF 同敏感度下假阳性少很多） |
| AUGUSTUS-CGP | 多基因组联合预测，输入：多基因组 FASTA + 比对 + Newick 树；偏好各基因组一致的结构，对外显子增减按物种树计价；运行时间对基因组数线性；在 12 个果蝇上测试，在近缘物种群、尤其有多物种 RNA-seq 时最合适 | [König 等 2016, Bioinformatics](https://www.pubmed.gov/27466621/)；[PeerJ 预印本](https://peerj.com/preprints/1296)；[CGP 教程](https://bioinf.uni-greifswald.de/augustus/binaries/tutorial-cgp/)。相对单基因组的具体增益未取到【未核实】 |
| TOGA | 参考注释 + 全基因组比对，用链状共线比对和内含子/基因间比对量把直系同源与旁系/加工假基因分开；应用于 488 个胎盘哺乳类、501 个鸟类；内含子与基因间特征最重要，共线性最不重要 | [Kirilenko 等, Science 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10193443) |
| GeMoMa | 内含子位置保守 + 可选 RNA-seq；多个参考物种用 Annotation Filter 合并；在植物/动物/真菌基准上优于 BRAKER1、MAKER2、CodingQuarry（作者自报） | [Keilwagen 等 2018, BMC Bioinformatics](https://pmc.ncbi.nlm.nih.gov/articles/PMC5975413/) |
| CESAR / phylo-HMM / PhyloCSF | 逐外显子的比对感知 HMM，位置特异保守信号 | 本次未检索原文，【未核实】 |
| GPN-MSA（Benegas 等，Nat Biotechnol 2025） | MSA Transformer 思路，100 脊椎动物 MSA；做变异效应预测；官方文档称已被 GPN-Star 取代 | [bioRxiv 2023](https://www.biorxiv.org/content/10.1101/2023.10.10.561776.full.pdf)；[文档](https://gpn.readthedocs.io/en/latest/models/gpn-msa/) |
| PhyloGPN | CNN 输出 F81 速率矩阵参数，只在训练损失里用比对，推理时单序列即可 | [arXiv 2503.03773](https://arxiv.org/abs/2503.03773)（RECOMB 2025） |
| GPN-Star | 比对 + 物种树，系统发育感知的 cross-attention 按进化距离加权来源物种；人类 hg38 多时间尺度检查点，另有小鼠、鸡、果蝇、线虫、拟南芥的较小模型；推理需要比对 | [bioRxiv 2025【预印本】](https://www.biorxiv.org/content/10.1101/2025.09.21.677619.full.pdf)；[文档](https://gpn.readthedocs.io/en/latest/models/gpn-star/)；仓库 songlab-cal/gpn 388 stars，MIT，最近推送 2026-11-13（API 核实） |
| Evo 2 | 跨域自回归 gLM（8.8 万亿 token OpenGenome2）；内部表示中发现外显子-内含子边界特征；有社区 exon 分类器笔记本，但无已验证的完整基因注释 | [Evo 2 论文](https://pubmed.ncbi.nlm.nih.gov/41781614/)；[设计文档（非结果）](https://pleiadian53.github.io/agentic-spliceai/foundation_models/evo2/junction_support_labels) |
| 蛋白同源引导深度模型 | 未找到「ESM 嵌入 + 同源引导 + 真核基因预测」的整合工作；最近的是 NetStart 2.0（ESM-2 + 局部序列预测翻译起始位点，BMC Bioinformatics 2025）、ProtiGeno（原核短基因） | 检索结果，【未核实】是否存在漏网之作 |

### 2.2 谁最可能已经在做
- Gaius-Augustus 组（Tiberius/ClaMSA/BRAKER/GALBA）：已有 ClaMSA 输入，且 Tiberius 2.0（2026-04）已发布 Angiosperms、Insecta、Vertebrata、Fungi、Diatoms、Chlorophyta 模型；README 与预印本均未提及把 ClaMSA 推广到非哺乳类（预印本摘要「Phylogeny: 未提及」，WebFetch 摘要）。最有可能的下一步就是 ClaMSA 之外的多物种输入。[Tiberius 多 clade 预印本 2026【预印本】](https://doi.org/10.64898/2026.04.24.720536)
- Song 实验室（GPN 系列）：已有拟南芥、果蝇、线虫 GPN-Star 检查点，但目标是变异效应，不是基因结构。
- Hiller 组（TOGA）：基于比对的投射注释，非深度模型。
- 同源蛋白 + 深度模型：GALBA/BRAKER 路线仍是传统管线，没发现深度模型直接吃蛋白比对。

### 2.3 对 gLM 注释器「现实且新」的方向（供排序，非定论）
1. **推理时无需比对的「蒸馏」型**：学 PhyloGPN 思路，只在训练时用比对（预测每位点保守性/速率作为辅助任务），推理单序列。优点：不引入对比对质量与 TE 屏蔽的依赖；风险：增益可能小。植物有可用的全基因组比对资源（如 Brassicaceae / 单双子叶），可行性需查，【未核实】。
2. **外显子级保守性作辅助监督头**：用 phyloP/保守性轨道做辅助回归目标，成本低，可直接接入现有 4 类分割头。无前人在基因注释 gLM 上的明确报道，【未核实】。
3. **推理时可选的 ClaMSA 式输入**：Tiberius 已验证（人类 gene F1 约 +3.5 个点，62 → 65.5，两数来源口径不同，需复核）。想要新颖性，需做植物版并证明跨物种；Gaius-Augustus 组做起来最快，竞争风险高。
4. **蛋白同源提示作为检索增强**：把近缘物种同源蛋白的 ESM 嵌入或 miniprot 比对作为额外输入通道。无已知工作，但工程重，且与 BRAKER/GALBA 重叠定位（已是「证据驱动」类）。
- 判断：1 和 2 与「单序列、ab initio」定位一致，且与 Tiberius ClaMSA 路线不撞；3 竞争最激烈。

---

## 3. 跨领域借鉴（重点：过分割 over-segmentation）

背景：我们的注释器把长基因切成多段。以下按「对应物 / 要改什么 / 证据」整理。

### 3.1 视频时序动作分割（最对口）
- 对应：帧 = 碱基，动作段 = 基因/外显子，过分割 = 一个长事件被切成多段。
- MS-TCN（Abu Farha & Gall, CVPR 2019）：多阶段膨胀时间卷积，每阶段细化上一阶段预测；用「分类损失 + 平滑损失（T-MSE）」专门惩罚过分割。[arXiv 1903.01945](https://arxiv.org/abs/1903.01945)；MS-TCN++ 把第一阶段与细化阶段解耦，细化阶段参数可共享。[arXiv 2006.09220](https://arxiv.org/abs/2006.09220)
  - 对应到我们：对相邻位置的类别 log 概率差做截断惩罚，等价于 Tiberius/Helixer 在 HMM 前的「概率平滑」。需要改的是 T-MSE 作用于 4 类（CDS/内含子/UTR/基因间）的概率，而不是基因内部相位。
- ASRF（Ishikawa 等, WACV 2021）：共享长程特征提取器 + 动作分类分支 + 边界回归分支，用预测的边界去精修帧级类别假设，并加平滑损失；在 GTEA、50Salads、Breakfast 上，segmental edit 最多提升 13.7%，segmental F1 最多提升 16.1%（「最多」，非平均）。[arXiv 2007.06866](https://arxiv.org/abs/2007.06866)
  - 对应：基因起止（TSS/TTS/起始密码子/终止密码子）与内含子边界作为单独的「边界头」；用边界头对分割头的类别做精修，只允许在边界峰处切换类别。要改的：基因边界极稀疏，边界回归要用高斯标签平滑/焦点损失；且我们已有 HMM 可当精修器，需比较两者。
- ASFormer（[arXiv 2110.08568](https://arxiv.org/abs/2110.08568)）、LTContext（[arXiv 2308.11358](https://arxiv.org/abs/2308.11358)，论文题为「需要多长的时间上下文」，Breakfast F1@{10,25,50} 77.6/72.6/60.1，Edit 77.0；50Salads 89.4/87.7/82.0，Edit 83.2，自报）、DiffAct（扩散，迭代细化，作者称显著降低过分割，Breakfast Edit 78.4 来自第三方表格，原文未核）：长上下文 + 迭代细化的趋势。
  - 对应：我们窗口有限，长基因（几十 kb）跨越窗口；LTContext 的结论（长程全局注意力补充局部卷积）对应「窗口内局部 + 稀疏全局」架构。
- ActionFormer（Zhang 等, ECCV 2022）：无锚点，对每个时刻分类并回归到动作起止的距离，THUMOS14 mAP@0.5 71.0%，高出此前最好 14.1 个点。[arXiv 2202.07925](https://arxiv.org/abs/2202.07925)
  - 对应：「每个位置预测到所属基因起点/终点的距离」，天然把长基因当作整体对象，是一个避开逐点分类过分割的备选表述。要改的：基因长度跨 3 个数量级，距离需用对数尺度；多尺度金字塔须覆盖 >100 kb。
- 评价指标启示：视频社区同时报 frame accuracy、segmental Edit 和 F1@IoU，因为 accuracy 看不出过分割。我们应加上「每基因片段数」「长基因被拆段率」之类的 Edit 型指标（项目内已有类似分析的话需对齐）。

### 3.2 长语音识别（ASR）与语音分割
- 对应：长音频 = 长基因组序列；窗口 = 分块；CTC/transducer 的单调对齐 = 单调、不回溯的基因结构语法。
- Chiu 等 ASRU 2019：比较端到端模型在长音频上的表现，RNN-T 在真实长语音上远好于注意力模型；给注意力模型加单调性并把长音频解码成较短的重叠片段后，注意力模型可与 RNN-T 相当。[arXiv 1911.02242](https://arxiv.org/abs/1911.02242)（只读到摘要级信息，数字【未核实】）
  - 对应：我们的全局注意力窗口模型在训练长度之外会失效；可用「单调结构化解码（HMM/transducer 式）」+ 重叠窗口。
- WhisperX（Bain 等, Interspeech 2023）：先 VAD 预分段，再把 VAD 段切合成约 30 s 的块，让块边界落在静音处；无 VAD 的批处理因边界效应使转写和词级切分变差。[arXiv 2303.00747](https://arxiv.org/abs/2303.00747)
  - 对应：把窗口边界放在「基因间区」而不是基因内部。做法：先用一个低成本的基因间区检测器，或用重叠窗口 + 对每个基因选「离边界最远」的预测（Tiberius 的二次遍历即此思想，tile 边界落在基因内部时用 1 Mb 窗口重跑）。
- 会议转写的分段失败模式分析（缺失内容类占与理想分段差距的一半以上）：[arXiv 2509.10143](https://arxiv.org/abs/2509.10143)（检索摘要，【未核实】细节）。

### 3.3 音乐转录
- Onsets and Frames（Hawthorne 等, ISMIR 2018）：分别预测音符起点与帧激活，推理时帧预测被限制为「起点检测器同意才能开始新音符」；MAPS 上 note F1（含 offset）相对提升超过 100%（Google 页：50.22 vs 23.14）。[arXiv 1710.11153](https://arxiv.org/abs/1710.11153)
  - 对应：与 ASRF 同构：「起点头」门控「帧头」。基因的起始密码子/TSS 是「起点」。要改：音符独立，基因内部有内含子/UTR 等层次结构，门控要按层次进行（先基因起点，再外显子起点）。
  - 注意：原文关于 offset 的具体证据没有取到。

### 3.4 蛋白结构域分割
- Chainsaw（Wells 等, Bioinformatics 2024）：2D 全卷积网络预测每对残基「是否同一结构域」，而不是预测边界或类别；CATH 基准上与注释一致的结构域占 78%，次优方法 72%；Merizo 因训练集没有单结构域蛋白而容易把单结构域蛋白过度切分。[PMC11256964](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11256964/)
  - 对应：「过切分」问题与「训练集中缺少长/单段样本」直接相关；成对「同一基因」概率（碱基对 × 碱基对，窗口内稀疏化）可以直接约束「一个长基因不应被切开」，类似实例分割的 affinity。要改的：基因长度远超蛋白（10⁴–10⁵ 位 vs 10²–10³ 残基），需局部带状（banded）成对或对外显子/内含子块级别做成对。也提示检查我们训练样本里「整条长基因落入窗口」的占比。

### 3.5 长文档 NER / 版面分析、时间序列分割
- 长文档 NER 的滑窗跨块实体切断问题：会议转写分析里提到跨块实体（如数字）被切成两个实体而提高 WER（[arXiv 2506.22858](https://arxiv.org/abs/2506.22858)，检索摘要）；通用解法是重叠 + 合并，与基因窗口同构，但没有取到能直接移植的新方法。
- 时间序列分割（变点检测、半马尔可夫/段级模型）：本次未做检索，【未核实】。经典对应是半马尔可夫 CRF/GHMM（段长分布建模），可直接缓解过分割，因为段长先验会惩罚过短的片段；但对「长基因被切开」问题，需要的是惩罚「相邻同类片段」而非「过短片段」，必须自行验证。

### 3.6 小结表

| 领域 | 解决过分割的核心手段 | 映射到注释器 | 必须改的地方 |
|---|---|---|---|
| 动作分割 | T-MSE 平滑损失；边界头精修；多阶段/扩散迭代细化 | 平滑损失 + 起止/内含子边界头 + 二阶段细化 | 边界稀疏、尺度跨 3 个数量级 |
| 长语音 | 单调解码 + 重叠分块；块边界落在静音处 | 窗口边界落在基因间区；重叠窗口合并 | 需要独立的基因间区检测 |
| 音乐转录 | 起点头门控帧头 | 起始/终止密码子头门控 CDS 头 | 层次结构（基因 → 外显子） |
| 结构域分割 | 成对「同一实例」概率；训练集覆盖单段样本 | 带状成对基因同属关系 | 长度跨度大，需稀疏 |

最容易验证、风险最低的两个动作：加 T-MSE 式平滑损失；加边界头做 ASRF 式精修。两者都与现有 HMM 解码可叠加。

---

## 4. 动物基准

已确认的独立或半独立基准：
1. Tiberius 的哺乳类测试：人（H. sapiens）、牛（B. taurus）、白鲸（D. leucas）；训练用 32 个哺乳类基因组，不含 Hominidae。对比 AUGUSTUS、Helixer、BRAKER2/3、GALBA（平均 exon F1 / gene F1：Tiberius 89.7/55.1，Helixer 72.9/19.3，AUGUSTUS 67.3/12.4，BRAKER3 83.2/53.7，GALBA 86.2/41.8，BRAKER2 48.7/14.9）。[Tiberius 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11645249/)（WebFetch 摘要，入论文前复核）。
2. Tiberius 多 clade 预印本：33 个测试物种，覆盖 Mesangiospermae、Fungi、Vertebrata（含 Mammalia）、Insecta、Chlorophyta、Bacillariophyta；Tiberius 的 gene F1 比 Helixer 高 12–37 个点，比 ANNEVO 高 10–21 个点；BRAKER3 整体 gene F1 高约 12 个点，非哺乳类脊椎动物差距最大（约 19 个点）。声明：Helixer 的训练/验证数据包含 33 个测试物种中的 17 个，ANNEVO 包含 2 个，Tiberius 为 0（对 Tiberius 更公平，但物种清单在补充表 10–26，未取到）。[bioRxiv 2026【预印本】](https://doi.org/10.64898/2026.04.24.720536)
3. ANNEVO：566 个物种的基准（Nature Methods 2026）；物种清单未取到。
4. BRAKER3：11 个物种基准（Genome Research 2024），物种名单未取到，【未核实】；论文 PMC 版本 [PMC10312602](https://pmc.ncbi.nlm.nih.gov/articles/PMC10312602)。
5. G3PO（Scalzitti 等, BMC Genomics 2020）：147 个真核生物的 1,793 个经验证的参考基因，单外显子到 20 个以上外显子；五个 ab initio 预测器上 68% 的外显子、69% 的确认蛋白序列并非全部预测器都 100% 正确；数据在 [Zenodo 6646470](https://zenodo.org/record/6646470)。适合作基因级独立测试，但只含 1,793 个基因，不是全基因组注释。[BMC Genomics](https://pmc.ncbi.nlm.nih.gov/articles/PMC7147072)
6. Galaxy 教程把 Helixer 与 BRAKER3 比较，用 BUSCO + OMArk 做质量检查（[教程](https://training.galaxyproject.org/topics/genome-annotation/tutorials/comparison-braker-helixer-annotation/tutorial.html)），可作为无参考注释时的评估模板。

没有找到「针对动物的、第三方独立、含 Tiberius 的评估」。预印本 [Hummel 2025](https://www.biorxiv.org/content/10.64898/2025.12.19.694709.full.pdf)【预印本】在评估基于结构的 ab initio 检测，但正文未能读出，对基准内容【未核实】。

对植物训练模型测动物的实用建议：
- 最低成本：直接使用 Tiberius 论文的人/牛/白鲸，以及 Tiberius 多 clade 预印本的物种清单（补充表）。因 Helixer 训练过其中 17 个物种，对比时需分「Helixer 未见过」的子集。
- 参考注释质量差异：动物 RefSeq/Ensembl 注释含可变剪接，Tiberius 只评一个转录本/位点；评估口径必须对齐（每基因取最长 CDS 转录本）。
- 注意：Tiberius 2.0 已提供 Angiosperms 模型，因此「植物上」比较对手现在是它，且其预印本里 Mesangiospermae 与 BRAKER3 的 gene F1 差距小于 3 个点。

---

## 5. 需要回原文核实的清单
- Helixer 对两条链的处理（RC 增强？链特异头？HelixerPost 怎么合并两链）；ANNEVO 的链处理。
- Tiberius ClaMSA 人类 65.5% 与摘要 62% 的口径差异。
- AUGUSTUS-CGP 相对单基因组的增益、CESAR、PhyloCSF 的数字。
- ASRF/MS-TCN/DiffAct 的具体 Edit 数字（上文多为摘要级）。
- Tiberius 多 clade 预印本的测试物种清单（补充表 10–26）；BRAKER3 的 11 个物种。
- 时间序列分割与长文档 NER 方面本次几乎没有证据。
