Homology-Aware Gene Structure Annotation
目录
分享和导出
创建
训练期同源信息能否提升单序列从头基因结构预测的跨物种泛化能力
核心结论与前提假设

在推理阶段仅输入目标基因组单序列的设定下，于训练或预训练期引入直系同源（orthology）/旁系同源（paralogy）/基因家族（gene-family）结构，预计只能为植物单序列从头（ab initio / de novo）基因结构预测带来温和的边际增益，而无法产生数量级跃升；在被子植物中，该方向的独立空间也已受到现代多物种基因组语言模型（gLM）的显著挤压，但在精细边界建模与训练标签去噪上尚未完全饱和。针对贵团队现状，本文做出三项合理假设：编码器采用长上下文植物 gLM（如 8,192 bp 窗口的 PlantCAD2 或 Caduceus 量级架构）并以 LoRA 微调后接精确基因语法（gene-grammar）CRF 解码器；预测对象为植物核基因组蛋白编码基因的外显子-内含子结构；测试时严格禁止引入近缘基因组比对、同源蛋白或 RNA-seq 证据。   

要避免高估训练期同源信息的迁移效率，必须首先从机制上严格区分三类信息使用范式：

(a) 仅推理时使用同源信息：如 CESAR 2.0、TOGA / TOGA2、GeMoMa、miniprot 等，本质是在目标基因座进行跨物种序列投射或拼接比对，不具备独立的单序列泛化能力。   

(b) 仅训练或预训练时使用同源信息、推理时仅看单序列：如 PhyloGPN（利用 447 种哺乳动物全基因组比对训练，单序列推理）、Contact-Distil（蛋白多序列比对教师蒸馏至单序列/贫瘠比对学生），以及本文重点评估的方案。   

(c) 训练与推理均使用同源信息：如 TWINSCAN、N-SCAN、CONTRAST、AUGUSTUS-CGP、GALBA、BRAKER3 以及 Tiberius-evidence，其在推理期仍保留多序列比对（MSA）或外源蛋白/转录组 hints，收益不能直接等同于单序列跨物种泛化。   

现有基准已经勾勒出单序列植物模型与证据上限之间的真实剩磁空间：经过 64–65 个植物基因组预训练的 PlantCAD2 支撑了 GeneCAD（仅以 5 个高质量清洗物种微调，单序列推理），使其在多类被子植物上的 transcript F1 比 Helixer 和证据管线 BRAKER3 高出约 9%，经典 CDS 恢复率达到 86%；独立分支系模型 Tiberius（bioRxiv preprint）在 Mesangiospermae 等 4 个支系上与 BRAKER3 的 gene-level F1 差距已缩小至 3 个百分点以内、exon-level F1 差距在 1 个百分点以内。相比之下，单序列 Tiberius 在哺乳动物与非哺乳脊椎动物中仍落后 BRAKER3 约 19 个百分点 gene F1，即便是 BRAKER3 自身在 11 个物种上的平均起始密码子与终止密码子 F1 也分别仅有 70% 与 76%。这表明，训练期同源信息在植物中的真正切入点并非替代全基因组预训练去“背诵基因家族”，而是用系统发育替换监督锐化剪接/密码子边界（PhyloGPN 范式）、用比较基因预测教师向单序列学生蒸馏模糊边界后验（LUPI 蒸馏范式），以及借跨物种同源一致性消除公共植物注释中的 13%–25% 噪声。   

一、比较与同源基因预测器的历史教训与范式边界

在现代基准测试中（如 Scalzitti et al. 2020 评测所示），传统单基因组 ab initio 工具常漏检约 50% 以上的已注释外显子碱基，同时多预测出约 50% 以上的假阳性非外显子序列。经典比较与证据管线之所以能大幅压缩这类错误，其增益来源与单序列存活情况如下表所示：   

工具名称	发表情况与架构	同源阶段	核心机制与对比基线	关键量化收益与真值/评测层级	单序列推理时收益能否保留
TWINSCAN	

2001 期刊论文；GENSCAN 扩展

	(c)	

联合建模靶标 DNA 信号与双基因组 BLAST 保守序列模式

	

小鼠+人同源 Set 1：exon Sn 68% vs 63%、Sp 66% vs 58%，exact gene Sn 24% vs 15%、Sp 14.4% vs 10.6%（χ² = 7.15, p = 0.007）；Set 2 上 gene Sn/Sp 相对高出 62%/66%

	

否。去除推理期同源保守序列即退化为 GENSCAN 形态


N-SCAN	

TWINSCAN 演进版

	(c)	

利用多基因组比对演化保守模式，需为每个目标物种单独重训

	

曾用于蜜蜂基因组（配合另 2 种蜜蜂）；预测 1 Mbp 片段需近 2000 MB 内存

	

否。推理严格依赖 informant-alignment 片段


CONTRAST	

判别式模型（无系统发育树）

	(c)	

用判别式学习替代生成式 HMM，从多物种比对特征预测边界

	

在人类基因上比此前最佳方法多预测 65% 的精确 CDS 结构，漏检外显子减少 46%

	

否。推理需多物种比对输入，且按目标物种重训


AUGUSTUS-CGP	

2016/2019；多基因组联合 CRF/HMM

	(c)	

基于 MAF 比对与系统发育树，在多个基因组上同步解码同源外显子数与相位一致性；优于 GeneWise

	

果蝇对比中，与 D. melanogaster 一致的 D. simulans 外显子比例从单物种 81.3% 升至 89.2%（接近 FlyBase 89.4%）；漏检不一致 FN 外显子降 65%（2208→760），假阳性 FP 降 46%（5254→2804）

	

否。未对齐的基因组独特区域不参与比较解码


CESAR 2.0	

2017, Bioinformatics

	(a)	

利用全基因组比对将参考外显子边界投射至对齐基因组，兼容剪接位点漂移与内含子完全缺失

	

比前代快 77 倍、内存降 31 倍；但超长基因仍可超过 100 GB RAM

	

否。纯参考对齐投射器，无 ab initio 能力


TOGA / TOGA2	

2023 / 2026 (bioRxiv preprint)

	(a)	

整合直系同源链分类（intact/lost）与 CESAR 2.0 投射；TOGA2 融合多参考以降低参考偏倚

	

TOGA2 注释 2,162 种脊椎动物；在小鼠 GENCODE VM39 缺失区检出 4,564 个候选外显子，78.2%（3,566 个）获 RNA-seq 证实（如 MUC3A 12,390 bp 长外显子）

	

否。完全依赖参考注释与 WGA 链


GeMoMa	

2016/2019；动态规划+同源对齐

	(a)	

基于 tblastn、参考内含子位置保守性与可选 RNA-seq 预测目标基因

	

精度随参考物种距离与质量波动；单 CPU 小时可处理数百个蛋白

	

否。基因模型全部来源于参考供体投射


miniprot + GALBA	

2023 (含 bioRxiv preprint)

	(c)	

miniprot 速度超 GeneWise/Exonerate 50 倍；GALBA 用 miniprothint 筛选对齐来训练 AUGUSTUS 并提供 hints

	

D. melanogaster 自供体 gene F1 79.5%，换远缘家蝇降至 57%，5 供体合并回升至 71%（仍低于 BRAKER2 3 个百分点）；>500 Mb 脊椎动物超 BRAKER2 10–30 个百分点，但 A. thaliana（低 5%）和 P. trichocarpa（低 7 个百分点）不及 BRAKER2

	

部分内化在自训练参数中，但作者未将无 hints 版 AUGUSTUS 作为植物独立最佳方案


BRAKER3	

2024, Genome Research（2023/2024 bioRxiv preprint）

	(c)	

整合短读长 RNA-seq（HISAT2/StringTie2/GeneMarkS-T）与蛋白数据库（ProtHint/GeneMark-ETP + AUGUSTUS + TSEBRA）

	

11 物种平均内部 CDS exon F1 ~88%、剪接位点 >87%、终止密码子 76%、起始密码子 70%，持续优于 MAKER2、Funannotate、FINDER

	

否。依赖测试目标的 RNA-seq 与蛋白证据


Tiberius	

2026 (bioRxiv preprint)；另有 (c) 版 Tiberius-evidence

	单序列（混合版为 (c)）	

CNN + biLSTM + 可微 HMM 层，分 6 个支系训练；GPU 比 BRAKER3 快约 80 倍

	

33 物种无泄露评测中 gene F1 超 Helixer 12–37 个百分点、超 ANNEVO 10–21 个百分点；在 Mesangiospermae 等 4 支系中与 BRAKER3 gene F1 差 <3 个百分点、exon F1 差 ≤1 个百分点，但脊椎动物落后 ~19 个百分点

	

单序列版无需外源输入；混合版需 RNA-seq + miniprot 补齐复杂基因组缺口


Helixer / ANNEVO / SegmentNT	

2024–2026 期刊论文

	单序列	

Helixer 与 ANNEVO 为 CNN+biLSTM+HMM；SegmentNT 重训 Nucleotide Transformer 预测 14 类单碱基元素

	

ANNEVO 显存开销低于 Helixer 并在其自评鸟/鱼/虫中占优；但在第三方无物种泄露测试中均显著落后 Tiberius 与 GeneCAD

	

是（纯单序列），但长内含子及未见支系泛化有限


GeneCAD	

2025/2026 (bioRxiv preprint, PMC12637538)

	(b)（多物种预训练 + 清洗微调）	

PlantCAD2（64/65 植物，8,192 bp）+ 8 层 ModernBERT + 三任务流门控 MLP + 染色体级 Viterbi CRF + ReelProtein 过滤

	

仅用 5 个 MMLR 清洗植物微调，在 5 个未见被子植物及玉米上比 Helixer 与 BRAKER3 提升约 9% transcript F1，经典 CDS 恢复率 86%；移除 PlantCAD2 或 CRF 导致 CDS F1 跌幅最大

	

是。推理仅需目标 DNA 单序列

  

这组对照为单序列建模提供了三条清醒的认识。第一，目前公开文献中尚未出现真正的“深度学习版 AUGUSTUS-CGP”（即直接以多物种 MAF 比对为输入、端到端联合解码多物种基因结构的深度模型）；最新深度注释器要么完全单序列（Tiberius、GeneCAD、Helixer、ANNEVO、SegmentNT），要么在推理期耦合常规 RNA-seq 与 miniprot 证据（Tiberius-evidence）。第二，推理期比较信息的最大贡献集中在结构歧义位点而非一般编码区内部——TWINSCAN 纠正小鼠短小 5' 起始外显子依赖于人类保守比对信号，AUGUSTUS-CGP 将漏检外显子削减 65% 依赖于同源物种间的外显子数与内含子相位一致性约束，而 BRAKER3 的弱项同样不在内部 CDS（~88% F1），而在起始与终止密码子（70% 与 76% F1）。第三，单序列长程模型在植物中虽已追平甚至局部超越证据管线，但在极端内含子跨度面前依然存在物理天花板：Tiberius 在脊椎动物中 gene F1 落后 BRAKER3 约 19 个百分点，GeneCAD 换用 Caduceus 迁移到动物后虽能定位单个外显子，仍受制于超长内含子而难以组装完整转录本。这意味着，训练期同源结构不可能凭空弥补推理期感受野之外的长程配对缺失。   

二、面向单序列模型的同源感知训练方法

在推理期只输入单条 DNA 序列的约束下，文献探索或提出的同源感知训练路径主要分为三类：跨物种对比/一致性正则化、同源群采样重加权与演化距离课程、以及特权信息学习（LUPI）/教师-学生蒸馏。必须如实指出，在已查阅的公开文献中，尚无工作在真核生物 DNA 单序列基因结构预测任务上实证检验过前两类路径；目前已获得严格定量验证的仅有面向蛋白质任务与 DNA 变异效应预测（VEP）的 LUPI 蒸馏路径。

在 LUPI 与教师-学生蒸馏 方向，蛋白质结构预测已明确证实，教师端读取 MSA 所获取的共演化知识可以被压缩进仅看单序列（或极低同源）的学生模型中。最直接的证据来自 Contact-Distil（AAAI-22）：教师网络接收基于 UniRef90 检索的富集 MSA 并经 MSA Transformer 提取共演化特征，而学生网络仅接收极度下采样乃至 MSA count = 1（即单序列）的输入，辅以单序列蛋白语言模型 ESM-1b 提供伪共演化表征；在低同源蛋白基准 CAMEO-L 上，学生模型不仅把知识保留到了单序列/贫瘠 MSA 推理阶段，还反超 AlphaFold2 13.3%、反超 MSA Transformer 9.5%。此外，MTDP（arXiv:2405.11735v1 preprint）通过多教师蒸馏将 ESM2-33 与 ProtT5-XL-UniRef50 压缩到更轻量的单序列学生网络中，在多项任务上达到甚至超过单个教师；DistilProtBert 将 ProtBert 蒸馏为轻量单序列模型；另有 GNN 结合 Gene Ontology（GO）特权教师向纯序列/结构学生蒸馏的蛋白功能框架。在 DNA 序列任务上，PhyloGPN（arXiv:2503.03773v1 preprint）实现了类似的 LUPI 范式：训练时使用 447 种哺乳动物相对于人类参考基因组 GRCh38 的全基因组比对列构造进化替换似然目标，而测试时仅输入单条 481 bp 序列，结果在 ClinVar 致病变异预测上追平了推理时必须输入完整 MSA 的 GPN-MSA。不过，从蛋白接触图或单碱基 VEP 迁移到 DNA 基因结构存在本质障碍：蛋白残基在同源体间几乎是一一对应的几何节点，而同源基因在 DNA 层面频繁经历内含子长度剧变、内含子完全丢失及外显子分裂/融合（这正是 CESAR 2.0 专门处理的核心难点），因此蒸馏必须锚定在蛋白投影后的等价编码位点与剪接相位上，而非整段 DNA 的生硬对齐。   

至于 同源位置对比/一致性正则化 与 基因家族平衡采样/演化距离课程，在基因结构预测中尚属未验证假设，且存在明确的理论陷阱。如果将对比损失直接加在编码器隐状态上，强迫不同物种的直系同源外显子表征重合，极易抹除单基因组 ab initio 预测器（如 AUGUSTUS）所依赖的物种特异性信号——例如各物种特有的三联体密码子偏好、GC 等成分分布以及外显子/内含子局部组成对比度。因此，若尝试一致性正则化，约束应施加在跨物种语义不变的输出边际分布（如经密码子投影对齐后的外显子相位及共享剪接供受体概率）而非底层隐空间。在采样与课程设计上，虽然 GALBA 在果蝇中展示了外源供体蛋白效用随演化距离增加从 79.5% 单调跌落至 57%、合并 5 个供体恢复至 71% 的规律，但在纯单序列深度模型中，GeneCAD 的消融实验却显示仅用 2 个精选物种（O. sativa 与 A. thaliana）微调就已保留了 5 物种模型的绝大部分 CDS 精度。这反过来暗示，在单序列微调阶段，训练标签本身的纯度可能远比复杂的家族采样课程更重要。   

三、基于同源群或演化对齐的预训练现状

在 DNA 与蛋白质语言模型中，“对齐/演化感知预训练”已经历了数轮演进，但按基因直系同源群（orthogroup）进行 DNA 预训练仍是空白。在 DNA 侧，GPN-MSA 属于典型的 (c) 类模型，它在 100 物种脊椎动物 WGA 上训练并仅掩码人类靶标位点，在 VEP 任务上大幅领先单序列多物种模型 Nucleotide Transformer (2.5B) 与 HyenaDNA；但 GPN-MSA 推理期必须提供同规格 MSA，且如果比对中包含过近的灵长类基因组，模型就会学会直接“复制”近缘碱基而非学习真实选择约束，迫使作者剔除大多数灵长类。PhyloGPN / PhyloGPN-X 属于 (b) 类模型，基于反向互补等变（RCE）的 CARP/ByteNet 扩张卷积网络，在 447 种哺乳动物 WGA 上优化 F81 演化替换似然，将有效感受野通过嵌入池化扩展至 6,001 bp，在单序列推理下于 BEND 七项迁移基准中的五项取得 SOTA；但无论是 GPN-MSA 还是 PhyloGPN，目前公开文献中均未见其被用于真核生物外显子-内含子 CRF 基因结构注释。真正直接用于植物基因注释且取得突破的是 PlantCAD2（Cell Genomics 2026）：它虽在 64–65 个被子植物全基因组上仅使用单序列掩码预训练而未使用显式 MSA，但已能在零样本下高置信度恢复起始密码子、终止密码子与剪接供受体信号，且在 GeneCAD 消融中移除 PlantCAD2 嵌入会导致 CDS F1 出现最显著的下滑。   

在蛋白质语言模型侧，MSA Transformer 通过在蛋白 MSA 上随机掩码行列学习共演化特征，ESM-1b、ESM2 与 ProtT5 则在无显式对齐的海量蛋白序列上隐式捕获家族约束。然而在已查阅的文献中，蛋白语言模型所携带的家族知识尚未以端到端微调的方式有效迁移到 DNA 级外显子-内含子边界预测中：传统流水线依赖物理比对器 miniprot 将蛋白硬映射到基因组，而 GeneCAD 尽管整合了蛋白语言模型 ReelProtein，但也仅在 CRF 完成全局解码后用其筛除不合理的虚假开放阅读框（post-processing ORF plausibility screen），并未让蛋白表征参与剪接位点定位。尽管已有关于密码子语言嵌入（codon language embeddings）的探索，将其与 DNA 基因语法解码联合训练的实证仍属空缺。   

由此可以确认，“专门基于直系同源群（orthogroups）而非全基因组或参考锚定 WGA 预训练 DNA gLM”确实是一个尚未被系统验证的真实空白。对植物而言，频繁的全基因组复制（WGD）、多倍体化（如 GeneCAD 测试集中的异源四倍体烟草 N. tabacum）与海量转座子扩增使全基因组共线性高度破碎，构建覆盖全基因组的连续 MAF/WGA 远比哺乳动物困难；以同源群为单位聚合外显子-内含子及侧翼序列在理论上更能抵抗基因组重排。但必须正视其结构性缺陷：若完全放弃全基因组背景而只在包含编码基因的 orthogroup 片段上预训练，模型将丧失对广袤基因间区、长串联重复序列和嵌套转座子的负样本建模能力，在全染色体扫描时极易产生海量假阳性基因。因此，orthogroup 预训练绝不应替代全基因组 gLM，最多只能作为类似 PlantCAD2 的长上下文模型的持续预训练（continual pre-training）或 LoRA 增量阶段。   

四、评测卫生：基因家族与同源信息泄露评估

目前几乎所有公开的深度基因注释器评测都只做到了“物种留出（species-held-out）”甚至仍存在严重物种泄露，尚无研究系统实施“基因家族/直系同源群留出（orthogroup-held-out）”评测。在物种划分上，Tiberius（2026 bioRxiv preprint）的 33 物种跨界评测最能揭示此前基线的泄露隐患：Tiberius 自身严格确保 33 个测试物种均 0 出现于训练与验证集，而审计显示同期评测的 Helixer 训练/验证集中竟包含了其中 17/33 个测试物种，ANNEVO 包含了 2/33 个。GeneCAD 在微调与评估阶段同样做了严格的演化支系隔离：微调仅选用 5 个被子植物（A. thaliana、G. max、H. vulgare、O. sativa、P. trichocarpa），独立测试集选用分歧数千万至逾 1 亿年的 5 个未见物种（J. regia、C. arabica、P. vulgaris、N. sylvestris、N. tabacum）以及显式排除出微调集的玉米（Z. mays，因 Helixer 与 Tiberius 均在玉米上训练过）；Tiberius-evidence 在蛋白提示测试中甚至排除了靶标物种所在的整个目（order）。不过，即便 GeneCAD 的微调物种与测试物种无重叠，其底层 PlantCAD2 预训练使用了 64–65 个植物基因组，公开文本未逐一说明该 5 个测试物种是否完全被排除于无监督预训练语料之外。   

必须明确指出，已查阅的公开文献中缺乏针对基因组注释器或蛋白语言模型在“随机基因划分 vs. 严格基因家族/同源群留出”之间的直接对比落差数据。我们只能从相邻实验中观察到同源依赖的量级线索：例如 GALBA 在果蝇上从自物种蛋白（79.5% gene F1）退化到远缘家蝇（57.0%）时损失 22.5 个百分点；物种级泄露审计中，0 泄露的 Tiberius 仍反超含 17/33 物种泄露的 Helixer 12–37 个百分点 gene F1；蛋白接触图预测在 MSA count ≤ 1 的低同源区间表现急剧恶化。但对于单序列 gLM+CRF 而言，即使物种完全未见，植物中高度保守的持家基因与单拷贝直系同源基因（如 BUSCO 基因集）在跨物种间仍具有高度相似的局部 DNA 序列。如果评测只报告全基因组平均 F1，模型完全可能靠背诵保守家族的序列片段拿高分，而无法证明学到了可迁移的基因结构语法。   

要验证一种同源感知训练方法提升的是结构泛化而非家族记忆，贵团队应在评测中执行以下四步标准协议：

构建“物种留出 × 同源群留出（Species-Held-Out × Orthogroup-Held-Out）”二维划分：先划分完全未见的测试物种，再基于全训练+测试物种的蛋白聚类（如 OrthoFinder 或 OrthoDB），在训练物种中彻底剔除占总同源群 20%–30% 的特定 orthogroup 的一切监督训练样本（且有条件时从持续预训练语料中一并屏蔽）。

按四类基因桶（buckets）分层汇报精度：分别统计（a）训练集存在近缘直系同源拷贝的保守基因、（b）完全留出的直系同源群（检验跨家族结构迁移能力，剥离同源记忆）、（c）高拷贝旁系同源与串联重复基因家族（检验多倍体植物中的基因融合与分裂错误）、（d）物种或支系特有的孤儿基因（检验同源策略是否损害无同源参考基因的召回）。

仅在正交实验支撑的高可信子集上评估精确率与召回率：借鉴 GALBA（仅评估结构完整且全部内含子有 RNA-seq 支撑的转录本）与 GeneCAD（选用含 RNA-seq、Iso-Seq 与肽段蛋白组支撑的参考注释，且坚决不在测试集上运行模型自身的 MMLR 过滤以免评估偏倚），防止参考注释本身的遗漏（类似 TOGA2 在小鼠模型中补全的 4,564 个真实外显子）扭曲假阳性率。   

增加精细结构错误分解指标：除整体 exon/CDS/transcript F1 外，必须单独追踪起始密码子、终止密码子、供受体剪接位点（BRAKER3 式拆解）、单个外显子漏检及错误合并/拆分位点比率。   

五、跨领域结构类比与向基因结构预测的迁移约束

在“训练期利用成组相关但存在差异的实例、推理期仅接收单个实例”的问题形态上，机器学习其他分支存在四类高度对应的范式。其中只有第一类（LUPI 蒸馏）在已查阅文献中拥有生物序列任务的实证指标（Contact-Distil 与 MTDP），其余三类均为结构类比与迁移约束推演，其各自领域文献的原始数字未纳入本次对比。   

跨领域范式	要素映射（来源领域 → 植物基因结构预测）	有效性机理与已查证证据	迁移到 DNA 基因结构必须修改的关键假设
1. 多模态/特权教师向单模态学生蒸馏（LUPI / Knowledge Distillation）	多模态/特权教师 → 读取多物种 MSA 或外源蛋白对齐的比较预测器；单模态学生 → 仅看单条 DNA 序列的 gLM + LoRA + CRF	

教师利用互补模态消解歧义，并以软概率传授给学生；蛋白任务中 Contact-Distil 用富集 MSA 教师蒸馏低同源/单序列学生，在 CAMEO-L 反超 AlphaFold2 13.3%；MTDP 验证了多蛋白大模型向轻量学生无损迁移

	同源基因间存在可变剪接、外显子丢失与物种特异基因，不能直接要求整条转录本结构一一对应；必须将蒸馏限定在同源投影对齐的局部碱基边际概率（剪接点、编码相位、起止信号）上，无同源覆盖区域自动退回真实单序列标签
2. 平行语料跨语言迁移（Cross-lingual Transfer）	双语平行句对 → 直系同源基因 DNA 序列对；词性/句法结构 → 编码阅读框相位（phase 0/1/2）与剪接边界拓扑	共享编码器通过对偶语境剥离表层词汇形态差异，学会跨语言共通的深层句法约束（本文未引用 NLP 具体数值）	

自然语言词汇序列基本呈局部线性单调对应，但植物直系同源基因的内含子长度可相差数个数量级且会发生内含子完全删除（CESAR 2.0 核心场景）；跨物种对齐只能建立在蛋白/密码子映射的编码外显子节点与边界上，禁止强行对齐整个内含子跨度


3. 多视图一致性正则化（Multi-view Consistency Regularisation）	同一图像的不同增强视图 → 同一同源基因在不同物种中的直系同源拷贝；视图预测一致 → 对齐编码位点与保守剪接位点的状态后验一致	迫使模型对不改变核心语义的“表层扰动”（同义替换、序列漂移）保持边界判断稳定（本文未引用视觉基准数值）	

生物演化允许真实的“功能丧失”与“结构漂移”：TOGA 专门区分 intact 与 lost/假基因，CESAR 2.0 专门建模剪接位点漂移；若不做同源状态过滤而强迫一致性，会把假基因化拷贝的非编码信号反向污染健康基因


4. 说话人无关语音训练 / 分组域泛化（Domain Generalization）	不同说话人声道音色（需剔除的域噪声）→ 物种特异密码子偏好、转座子背景与局部 GC 含量；通用音素边界 → 通用剪接信号与编码三联体节律	抑制网络过拟合训练集中少数“说话人”（模式植物），提升未见域的零样本迁移（本文未引用语音基准数值）	物种特异信号在 ab initio 基因预测中并非纯噪声——密码子使用偏好、外显子与内含子的局部 GC 落差正是区分编码与非编码的核心线索；采用完全域对抗（domain-adversarial）剥离物种上下文反而会破坏单序列预测器的局部校准能力
  
六、开源代码库、可用数据集与已知工程瓶颈

已核实的开源实现及核心资源整理如下表。需要特别说明的是，针对 OrthoFinder、OrthoDB、PLAZA、Ensembl Compara 及植物多基因组全基因组比对数据仓库的具体版本维护频率与 GitHub Open Issues 列表，未出现在本次已查阅的公开材料中（仅确认 OrthoDB 与 BUSCO 被 Tiberius-evidence 和 GeneCAD 流程调用，以及 Phytozome、Ensembl、RefSeq 作为植物参考注释源存在显著噪声），故下文不对这些外部数据库的仓库动态作无依据臆测。   

代码库 / 资源	核实链接与许可/技术栈	维护状态（依已核实文献）	已暴露的工程限制与数据质量陷阱
Tiberius (bricks2rnarble, hidten)	

https://github.com/Gaius-Augustus/Tiberius；MIT 许可；TensorFlow (>2.13) / PyTorch + Nextflow

	

2026 年极其活跃：已重构为 bricks2rnarble 与 hidten 两模块，含 Mesangiospermae 等 6 支系模型

	

GPU 比 BRAKER3 快约 80 倍、人类全基因组 2 小时内完成；但绿藻 E. debaryana gene F1 仅 39.3%，且脊椎动物仍比 BRAKER3 低约 19 个百分点


PlantCAD / PlantCAD2	

https://github.com/plantcad/plantcad

	

2026 年活跃，随 Cell Genomics 论文发布，含 LoRA 微调脚本与被子植物预训练权重

	

GeneCAD（PMC12637538）以 PlantCAD2 为底座但未采用 LoRA（改用 8 层 ModernBERT+CRF），直接复现需关注特征维度与长染色体滑窗拼接逻辑


TOGA / TOGA2 / CESAR2.0	

https://github.com/hillerlab/TOGA、TOGA2、CESAR2.0、make_lastz_chains；Python (MIT) / C / Nextflow

	

2026 年极其活跃（TOGA2 近几日仍有提交，配套 2,162 种脊椎动物资源）

	

CESAR 2.0 对极长基因需 >100 GB 内存且遇到未掩码框内终止密码子会中断；体系围绕脊椎动物构建，向高频重排的植物 WGA 迁移成本较高


BRAKER3 / GALBA / miniprot	

BRAKER3 与 GALBA 提供 GitHub 与 Docker/Singularity；miniprot 为 Li lab 开源 C 工具（注：文献 原文 URL 拼写笔误为 miniport）

	

成熟稳定、广泛使用

	

GALBA 在小基因组及植物（A. thaliana、P. trichocarpa）上逊于 BRAKER2；BRAKER3 运行耗时远高于 GPU 深度模型


Twinscan (N-SCAN)	

https://github.com/BrentLab/Twinscan

	

历史遗留工具套件，含旧版双子叶植物参数

	

N-SCAN 对每 1 Mbp 片段需近 2000 MB RAM，基本不适配现代长染色体批量推理


MTDP	

https://github.com/KennthShang/MTDP

	

公开多教师蛋白蒸馏实现（2024 arXiv preprint）

	

面向蛋白序列全句或残基级嵌入，无法直接照搬到 DNA 基因结构语法输出


植物公共参考注释（Phytozome / Ensembl / RefSeq）	

公共基因组数据库

	持续更新，但质量参差不齐	

关键隐患：GeneCAD 用 PlantCAD2 零样本 MMLR 筛选后发现大量假基因、TE 片段与未剪接产物——A. thaliana 仅保留 87%（42,323/48,456）、T. aestivum 保留 82%（109,184/132,624）、Z. mays 仅保留 75%（54,383/72,539）；另有测试表明用 64 个未精细清洗的 NCBI 鳞翅目注释微调 Helixer 会使 BUSCO 碎片化比默认模型更严重

  
七、项目优先级排序与不值得投入的方向

结合贵团队 植物方向 + gLM 编码器 + LoRA 微调 + 精确基因语法 CRF 解码器 的技术底座，对标当前最佳单序列基线 GeneCAD 与 Tiberius，以下按预期投入产出比对 3 个具体项目进行排序。需要明确，下述最小实验中的 Go / No-Go 阈值属于供决策的可证伪实验判定准绳，预期提升幅度亦是基于领域已知瓶颈（如 BRAKER3 起止密码子 70%/76% F1 及植物单序列模型与证据上限仅余 <3 个百分点 gene F1 落差）所作的合理上限预判，而非已有实验测得值。   

排序	项目核心策略	最接近的已发表工作	主要修复的错误类型	撞车风险
第 1	比较教师-单序列学生 LUPI 蒸馏	

Contact-Distil、GeneCAD

	起始/终止密码子偏移、短首外显子漏检、串联基因融合/裂解	中高（PlantCAD/Tiberius 团队）
第 2	植物 orthogroup 锚定 MSA 的 PhyloGPN 式持续预训练	

PhyloGPN、PlantCAD2

	剪接位点（GT-AG/GC-AG）微漂移、外显子内部假剪接信号	高（PhyloGPN/PlantCAD2 团队）
第 3	跨物种同源结构一致性引导的训练标签清洗与加权	

GeneCAD (MMLR)、TOGA2

	漏标保守外显子、TE 片段假阳性、人为拆分基因	中低（数据中心化工程改进）
  
排序第 1：面向困难基因边界的比较教师-单序列学生 LUPI 蒸馏

该项目假设，在训练集上利用拥有跨物种同源信息的教师模型（例如在对齐区运行的 AUGUSTUS-CGP，或由多供体蛋白/RNA 驱动的 BRAKER3/Tiberius-evidence 生成的局部边界后验），通过逐碱基边际概率与 CRF 发射/转移分布蒸馏给仅接收单条 DNA 序列的 gLM + LoRA + CRF 学生，能够把比较预测器最擅长的“模糊结构歧义消解能力”稳定固化进单序列权重中。之所以尚未被实现，是因为蛋白侧的 Contact-Distil 仅处理单链二维残基接触图，而植物 DNA 侧最接近的 GeneCAD 只利用 PlantCAD2 零样本分数硬筛选了训练样本，并未从外部比较对齐教师那里向学生迁移软性边界分布。   

建议的最小实验以 GeneCAD 所用的 5 个 MMLR 清洗被子植物为训练集，同时设置两个严格对照：非 ML 基线为跨物种 ab initio 模式的 AUGUSTUS（并以带全套外源证据的 BRAKER3 充当参考上界），强 ML 基线为在同一批清洗数据上使用标准硬标签微调的同一 PlantCAD2 + LoRA + CRF 模型。在第四节所述的“物种留出 × 同源群留出”双向测试集上（真值采用兼具 RNA-seq/Iso-Seq 全内含子支撑与肽段验证的注释，覆盖类似 J. regia、C. arabica、P. vulgaris、N. sylvestris、N. tabacum 及留出的 Z. mays），建议设定可证伪 Go 阈值：相对于强 ML 基线，整体 transcript/gene F1 需提升 至少 2.0 个百分点，或在起始密码子、终止密码子及短首尾外显子等薄弱子项上提升 至少 3.0 个百分点，且该增益必须在 彻底留出的未见同源群桶 内依然成立；若整体增益低于 1.0 个百分点或在未见同源群中消失，则判定 No-Go。鉴于 PlantCAD2 + CRF 在被子植物上已超越 BRAKER3 且 BRAKER3 的主要剩余误差集中在起始（70% F1）与终止密码子（76% F1），该方案的现实预期收益在于 1.5–4.0 个百分点 的精细边界与完整转录本提升，重点解决短首外显子漏检（TWINSCAN 经典优势区）与相邻基因误融合/误拆分。撞车风险主要来自 PlantCAD2/GeneCAD 作者组（Zhai, Gokaslan, Kuleshov, Buckler 等） 与 Tiberius/BRAKER3 作者组（Gabriel, Brůna, Stanke, Hoff 等）。   

排序第 2：基于植物直系同源群锚定 MSA 的 PhyloGPN 风格 LoRA 持续预训练

该假设针对植物基因组高度重排导致全基因组 WGA 碎片化的痛点：不采用常规掩码 MLM，也不构建覆盖全基因组的脆弱 WGA，而是从植物训练物种中抽取包含内含子与侧翼区域的局部直系同源群（orthogroup）MSA（刻意剔除极近缘姐妹种以防出现 GPN-MSA 中“直接抄近缘答案”的退化），对已预训练好的 PlantCAD2 施加轻量级 LoRA 持续预训练，优化 PhyloGPN 式的系统发育核苷酸替换似然损失（F81 模型），同时混入一定比例的原生全基因组 MLM 样本以维持基因间区背景分布，随后再接 CRF 进行下游基因结构微调。最接近的工作是哺乳动物 WGA 上的 PhyloGPN（arXiv:2503.03773v1 preprint） 与无对齐植物预训练模型 PlantCAD2，两者尚未在植物同源群替换目标与长基因 CRF 解码上交汇。   

最小实验可仅对 5–10 个训练被子植物的数千个单拷贝/低拷贝 orthogroup MSA 开展 LoRA 持续预训练，以原生 MLM 版 PlantCAD2 + LoRA + CRF 为强 ML 基线、以 AUGUSTUS ab initio 为非 ML 基线，并在同一二维留出测试集（严禁任何测试物种及测试同源群进入持续预训练 MSA 池）上检验。可证伪 Go 阈值需同时满足两项：零样本剪接供受体识别精度显著超越原生 PlantCAD2，且下游 CRF 在未见物种 × 未见同源群测试集上的 exon/CDS F1 提升 至少 1.5 个百分点（或 transcript F1 提升 至少 2.0 个百分点）；若下游结构指标提升不足 1.0 个百分点，则说明 64–65 个植物基因组的原生掩码预训练已经充分捕获了局部剪接与编码选择压力，应果断 No-Go。成功时预期带来 1.0–3.0 个百分点 的外显子边界净提升，专治单碱基/数碱基剪接漂移（包括非典型 GC-AG）与外显子内部假剪接位点诱发的移码。该方向与 PhyloGPN 作者组（Albors, Ioannidis, Song 等） 及 PlantCAD2 团队存在较高撞车风险。   

排序第 3：跨物种同源结构一致性引导的训练标签清洗与样本重加权

该方案作为工程优先级最高的低成本前置步骤：鉴于公共植物 GFF3 注释在 GeneCAD 的 MMLR 筛选中被剔除了 13%–25% 的低质量转录本，而直接微调未严格过滤的公开注释会令 Helixer 的 BUSCO 完整性不升反降，假设在 MMLR 单序列筛选的基础上叠加类似 TOGA2 多参考交叉验证的“跨物种直系同源外显子/内含子结构一致性”打分，对孤立无支持且与多个直系同源拷贝冲突的异常注释降权或剔除（同时保留高 RNA-seq 证据的新生基因样本以免偏倚），能够直接净化 CRF 的转移概率矩阵。最接近的工作是 GeneCAD 的单序列 MMLR 筛选 与 TOGA2 的多参考互补机制。   

最小实验完全锁定模型架构不变，仅在完全相同超参数下对比（a）原始公共 GFF3、（b）复现 MMLR 清洗集、（c）MMLR + 同源结构一致性加权集三组训练数据，在二维留出真值集上对照 AUGUSTUS 与（b）强基线评估。Go 阈值设为在（b）之上再实现 至少 1.5 个百分点 transcript F1 提升且不损伤“物种特有孤儿基因桶”的召回率，未达标则沿用纯 MMLR 清洗即可。预计相对 MMLR 基线可再挤压 1.0–2.5 个百分点 的增益，重点消除训练集漏标保守外显子与 TE 碎片混入导致的假阳性，撞车风险中低，适合 1–2 周内快速验证并固化为项目 1 与项目 2 的公共底座。

明确不值得投入的四个方向

在 gLM 编码器隐状态空间对直系同源外显子直接施加对比对齐损失（Contrastive Representation Alignment）：强制跨物种同源位置表征一致会压平物种特异的密码子偏倚与 GC 组成对比度，而这些正是单序列 CRF 判别外显子与内含子的核心统计依据，容易产生“同源聚类更漂亮但边界切分更模糊”的负迁移。

脱离完整染色体上下文、仅以切碎的直系同源群基因片段进行端到端注释微调：全基因组注释的主要假阳性来自海量基因间区与转座子嵌套区（如 TWINSCAN 与 GeneCAD 重点清除的对象）；在不含广域非编码负样本的同源群窗口上训练 CRF，会破坏模型对真假基因密度的先验校准。   

盲目收集海量未清洗的公共植物基因组进行规模化监督微调：GeneCAD 仅凭 5 个（乃至 2 个）高度清洗的物种即胜出常规大模型，而鳞翅目 Helixer 微调案例则证明堆砌未严格去噪的 NCBI 注释反而引发 BUSCO 退化，扩大脏数据规模属于典型的负收益陷阱。   

企图依靠训练期同源分组解决超长内含子或超大膨胀基因组的跨外显子组装难题：无论是 Tiberius 在脊椎动物上仍落后 BRAKER3 约 19 个百分点 gene F1，还是 GeneCAD 在动物长内含子上的完整转录本重建受阻，都证明长程上下文物理跨度与外源剪接证据无法仅靠训练期同源先验替代；若未来遇到超长内含子物种，更务实的路线是扩展长上下文窗口或在推理期轻量融合少量外源证据。   

报告中使用的来源
epub.ub.uni-greifswald.de
BRAKER3: Fully automated genome annotation using RNA-seq and
在新窗口中打开
biorxiv.org
在新窗口中打开
biorxiv.org
Accurate ab initio gene prediction in eukaryotes with Tiberius in
在新窗口中打开
pmc.ncbi.nlm.nih.gov
GeneCAD: Plant Genome Annotation with a DNA Foundation Model
在新窗口中打开
pubmed.ncbi.nlm.nih.gov
CESAR 2.0 substantially improves speed and accuracy of ... - PubMed
在新窗口中打开
biorxiv.org
Accurate, comprehensive gene annotation and ortholog ... - bioRxiv
在新窗口中打开
academic.oup.com
An overview of computational methods for gene prediction in
在新窗口中打开
researchgate.net
(PDF) Protein-to-genome alignment with miniprot - ResearchGate
在新窗口中打开
arxiv.org
A Phylogenetic Approach to Genomic Language Modeling - arXiv
在新窗口中打开
arxiv.org
arXiv:2503.03773v1 [q-bio.GN] 4 Mar 2025
在新窗口中打开
mypage.cuhk.edu.cn
Boosting Low Homologous Protein Contact Map Prediction by Self
在新窗口中打开
cs.cmu.edu
Integrating Genomic Homology into Gene Structure Prediction
在新窗口中打开
pmc.ncbi.nlm.nih.gov
Galba: genome annotation with miniprot and AUGUSTUS - PMC
在新窗口中打开
researchgate.net
(PDF) Multi-Genome Annotation with AUGUSTUS - ResearchGate
在新窗口中打开
researchgate.net
Annotating Eukaryotic Genomes by Combining Deep Learning with
在新窗口中打开
github.com
Twinscan is a suite of software for gene-structure prediction ... - GitHub
在新窗口中打开
pubmed.ncbi.nlm.nih.gov
Using N-SCAN or TWINSCAN to predict gene structures in genomic
在新窗口中打开
researchgate.net
Comparative Genome Annotation Abstract 1 Introduction
在新窗口中打开
escholarship.org
ASSEMBLY, ALIGNMENT, ANNOTATION. - eScholarship.org
在新窗口中打开
researchgate.net
(PDF) CONTRAST: A discriminative, phylogeny-free approach to
在新窗口中打开
epub.ub.uni-greifswald.de
Improvement of Eukaryotic Genome Annotation Methods with
在新窗口中打开
researchgate.net
(PDF) s of GCB 2015 - ResearchGate
在新窗口中打开
github.com
GitHub - hillerlab/TOGA: TOGA (Tool to infer Orthologs from Genome
在新窗口中打开
researchgate.net
Integrating gene annotation with orthology inference at scale
在新窗口中打开
pubmed.ncbi.nlm.nih.gov
Accurate, comprehensive gene annotation and ortholog ... - PubMed
在新窗口中打开
genome.ucsc.edu
TOGA vs. hg38 Track Settings - UCSC Genome Browser
在新窗口中打开
bioinformatics.uni-muenster.de
GeMoMa prediction - Institute of Bioinformatics WWU Münster
在新窗口中打开
biorxiv.org
GALBA: Genome Annotation with Miniprot and AUGUSTUS - bioRxiv
在新窗口中打开
researchgate.net
(PDF) Galba: genome annotation with miniprot and AUGUSTUS
在新窗口中打开
pubmed.ncbi.nlm.nih.gov
BRAKER3: Fully automated genome annotation using RNA-seq and
在新窗口中打开
biorxiv.org
Accurate ab initio gene prediction in eukaryotes with Tiberius in
在新窗口中打开
academic.oup.com
ORIGINAL UNEDITED MANUSCRIPT - Oxford Academic
在新窗口中打开
arxiv.org
Recent advances in deep learning and language models for ... - arXiv
在新窗口中打开
academic.oup.com
overview of self-supervised deep learning applications to molecular
在新窗口中打开
hal.science
When AI meets structural genome annotation Lessons from Helixer
在新窗口中打开
biorxiv.org
GeneCAD: Plant Genome Annotation with a DNA Foundation Model
在新窗口中打开
arxiv.org
Accurate and efficient protein embedding using multi-teacher ... - arXiv
在新窗口中打开
arxiv.org
A Comprehensive Review of Transformer-based language models
在新窗口中打开
openreview.net
Multimodal Distillation of Protein Sequence, Structure, and Function
在新窗口中打开
researchgate.net
(PDF) Predicting Genes in Single Genomes with AUGUSTUS
在新窗口中打开
pmc.ncbi.nlm.nih.gov
GPN-MSA: an alignment-based DNA language model for genome
在新窗口中打开
github.com
PlantCAD: cross-species modeling of plant genomes - GitHub
在新窗口中打开
ars.usda.gov
Plant, Soil and Nutrition Research - Publication : USDA ARS
在新窗口中打开
github.com
hillerlab - GitHub
在新窗口中打开
已浏览但未使用的来源
bioinf.uni-greifswald.de
Accuracy of AUGUSTUS - Bioinformatics Web Server
在新窗口中打开
pmc.ncbi.nlm.nih.gov
Gene prediction: compare and CONTRAST - PMC
在新窗口中打开
bio.tools
Twinscan - bio.tools
在新窗口中打开
sci-hub.box
Using TWINSCAN to Predict Gene Structures in Genomic ... - Sci-Hub
在新窗口中打开
api.unil.ch
Genomic variant benchmark - Unil
在新窗口中打开
publications.mpi-cbg.de
Increased alignment sensitivity improves the usage of genome
在新窗口中打开
arxiv.org
Navigating Eukaryotic Genome Annotation Pipelines: A Route Map
在新窗口中打开
biorxiv.org
2026.04.26.720859.source.xml - bioRxiv
在新窗口中打开
pubmed.ncbi.nlm.nih.gov
Accurate ab initio gene prediction in eukaryotes with Tiberius in
在新窗口中打开
huggingface.co
Carbon-A: Finding genes in known and unknown genomes
在新窗口中打开
semanticscholar.org
[PDF] Highly accurate ab initio gene annotation with ANNEVO
在新窗口中打开
hellocati.inrae.fr
L'IA DeepLearning pour la prediction des structures de gènes | Hello
在新窗口中打开
mdpi.com
Evaluating Sequence Foundation Models for Insect Olfactory Gene
在新窗口中打开
journals.plos.org
Zero-shot segmentation using embeddings from a protein language
在新窗口中打开
researchgate.net
SegmentNT localizes genomic elements at nucleotide resolution a
在新窗口中打开
curis.ku.dk
The DNA dialect a comprehensive guide to pretrained genomic
在新窗口中打开
publications.mpi-cbg.de
CESAR 2.0 substantially improves speed and accuracy of
在新窗口中打开
bombarelylab.com
Development and benchmarking of tools for genome annotation
在新窗口中打开
frontiersin.org
Benchmark study for evaluating the quality of reference genomes
在新窗口中打开
mdpi.com
Standardizing Benchmarks for Plant Genomic Prediction - MDPI
在新窗口中打开
bioinf.uni-greifswald.de
Gene Prediction with AUGUSTUS - Universität Greifswald
在新窗口中打开
biorxiv.org
PlantCAD2: A Long-Context DNA Language Model for Cross
在新窗口中打开
pmc.ncbi.nlm.nih.gov
PlantCAD2: A Long-Context DNA Language Model for Cross ... - PMC
在新窗口中打开
researchgate.net
PlantCAD2: A Long-Context DNA Language Model for Cross
在新窗口中打开
sunflowergenome.org
Gene Annotation - Sunflower Genome Database
在新窗口中打开
pmc.ncbi.nlm.nih.gov
A protocol for single-sequence protein-RNA complex structure
在新窗口中打开
hammer.purdue.edu
DEEP LEARNING APPROACHES FOR BIOMOLECULAR
在新窗口中打开
显示思考过程
cs.cmu.edu
Integrating Genomic Homology into Gene Structure Prediction
bioinf.uni-greifswald.de
Accuracy of AUGUSTUS - Bioinformatics Web Server
researchgate.net
(PDF) Predicting Genes in Single Genomes with AUGUSTUS
github.com
Twinscan is a suite of software for gene-structure prediction ... - GitHub
pmc.ncbi.nlm.nih.gov
Gene prediction: compare and CONTRAST - PMC
pubmed.ncbi.nlm.nih.gov
Using N-SCAN or TWINSCAN to predict gene structures in genomic
bio.tools
Twinscan - bio.tools
sci-hub.box
Using TWINSCAN to Predict Gene Structures in Genomic ... - Sci-Hub
api.unil.ch
Genomic variant benchmark - Unil
publications.mpi-cbg.de
Increased alignment sensitivity improves the usage of genome
pmc.ncbi.nlm.nih.gov
Galba: genome annotation with miniprot and AUGUSTUS - PMC
researchgate.net
(PDF) Galba: genome annotation with miniprot and AUGUSTUS
epub.ub.uni-greifswald.de
BRAKER3: Fully automated genome annotation using RNA-seq and
pubmed.ncbi.nlm.nih.gov
BRAKER3: Fully automated genome annotation using RNA-seq and
mdpi.com
Standardizing Benchmarks for Plant Genomic Prediction - MDPI
arxiv.org
Navigating Eukaryotic Genome Annotation Pipelines: A Route Map
biorxiv.org
GALBA: Genome Annotation with Miniprot and AUGUSTUS - bioRxiv
biorxiv.org
2026.04.26.720859.source.xml - bioRxiv
经典比较基因组预测器的准确度提升
我检索了TWINSCAN、AUGUSTUS、GALBA和BRAKER3等传统比较及同源基因预测系统的基准表现。初步结果显示，在多个数据集（如鼠与人类序列对、拟南芥及大型脊椎动物）中，利用双基因组或多证据同源信息能在外显子和基因层面显著提升预测灵敏度与精确度，但这些工具高度依赖推理时的输入证据。
近期深度学习基因预测模型与数据空白
我发现了一篇提到Tiberius、ANNEVO和Helixer的近期预印本文献，但由于之前的检索词条中包含过多限定关键词，导致关于同源感知训练、对齐意识基因组语言模型（gLM）以及跨物种对比学习的查询返回较少或无结果。
调整检索策略以获取全面文献
接下来我将重构检索策略，把宽泛的长词组拆分为更精简的（2至4个关键词）针对性查询，以系统性地覆盖同源感知单序列训练、对齐意识DNA与蛋白质语言模型，以及同源泄露评估基准。
researchgate.net
(PDF) Multi-Genome Annotation with AUGUSTUS - ResearchGate
researchgate.net
Comparative Genome Annotation Abstract 1 Introduction
researchgate.net
(PDF) s of GCB 2015 - ResearchGate
escholarship.org
ASSEMBLY, ALIGNMENT, ANNOTATION. - eScholarship.org
epub.ub.uni-greifswald.de
Improvement of Eukaryotic Genome Annotation Methods with
academic.oup.com
ORIGINAL UNEDITED MANUSCRIPT - Oxford Academic
hal.science
When AI meets structural genome annotation Lessons from Helixer
researchgate.net
Annotating Eukaryotic Genomes by Combining Deep Learning with
pubmed.ncbi.nlm.nih.gov
Accurate ab initio gene prediction in eukaryotes with Tiberius in
huggingface.co
Carbon-A: Finding genes in known and unknown genomes
semanticscholar.org
[PDF] Highly accurate ab initio gene annotation with ANNEVO
biorxiv.org
Accurate ab initio gene prediction in eukaryotes with Tiberius in
hellocati.inrae.fr
L'IA DeepLearning pour la prediction des structures de gènes | Hello
pmc.ncbi.nlm.nih.gov
GeneCAD: Plant Genome Annotation with a DNA Foundation Model
arxiv.org
Recent advances in deep learning and language models for ... - arXiv
biorxiv.org
GeneCAD: Plant Genome Annotation with a DNA Foundation Model
mdpi.com
Evaluating Sequence Foundation Models for Insect Olfactory Gene
journals.plos.org
Zero-shot segmentation using embeddings from a protein language
researchgate.net
SegmentNT localizes genomic elements at nucleotide resolution a
academic.oup.com
overview of self-supervised deep learning applications to molecular
curis.ku.dk
The DNA dialect a comprehensive guide to pretrained genomic
pubmed.ncbi.nlm.nih.gov
CESAR 2.0 substantially improves speed and accuracy of ... - PubMed
genome.ucsc.edu
TOGA vs. hg38 Track Settings - UCSC Genome Browser
github.com
hillerlab - GitHub
github.com
GitHub - hillerlab/TOGA: TOGA (Tool to infer Orthologs from Genome
biorxiv.org
Accurate, comprehensive gene annotation and ortholog ... - bioRxiv
publications.mpi-cbg.de
CESAR 2.0 substantially improves speed and accuracy of
bombarelylab.com
Development and benchmarking of tools for genome annotation
pubmed.ncbi.nlm.nih.gov
Accurate, comprehensive gene annotation and ortholog ... - PubMed
frontiersin.org
Benchmark study for evaluating the quality of reference genomes
researchgate.net
Integrating gene annotation with orthology inference at scale
pmc.ncbi.nlm.nih.gov
Galba: genome annotation with miniprot and AUGUSTUS - PMC
academic.oup.com
An overview of computational methods for gene prediction in
researchgate.net
(PDF) Protein-to-genome alignment with miniprot - ResearchGate
bioinformatics.uni-muenster.de
GeMoMa prediction - Institute of Bioinformatics WWU Münster
mdpi.com
Standardizing Benchmarks for Plant Genomic Prediction - MDPI
bioinf.uni-greifswald.de
Gene Prediction with AUGUSTUS - Universität Greifswald
researchgate.net
(PDF) CONTRAST: A discriminative, phylogeny-free approach to
arxiv.org
A Comprehensive Review of Transformer-based language models
biorxiv.org
GeneCAD: Plant Genome Annotation with a DNA Foundation Model ...
biorxiv.org
Accurate ab initio gene prediction in eukaryotes with Tiberius in ...
基因结构预测工具的架构与基线对比
我正在梳理传统及最新的深度学习基因组注释工具（如 GeneCAD、Tiberius、TOGA2 等）的核心架构与评测基准。目前观察到 GeneCAD 通过结合 PlantCAD2、ModernBERT 编码器与染色体级 CRF 解码器，在无需外部转录组证据的情况下，取得了超越 Helixer 与 Tiberius 的转录本及外显子准确率。然而，这些模型在实际评估中对于训练/测试物种划分的严格程度（例如部分工具存在物种重合，而部分保持了物种严格隔离）直接影响了泛化能力的真实体现。
同源信息的训练时利用与推理期限制
当前亟待确认的关键问题是：仅在训练或预训练阶段引入进化同源或比对信息，而在推理阶段严格退化为单序列输入时，模型究竟能保留多少精度增益？此外，跨物种对比基因组学模型（如基于多物种全基因组比对训练的语言模型、多序列比对教师到单序列学生的知识蒸馏框架）在基因结构预测及外显子边界识别上的具体定量收益，以及基因家族/直系同源群防泄漏数据集划分在随机划分与按家族隔离划分下的性能落差，仍存在信息缺口。
接下来的检索策略
为了补充剩余的定量证据并精准定位可行的实验方案，我将重点围绕四个核心方向开展文献与数据调研：对齐与进化感知的 DNA 语言模型（如 GPN-MSA、PhyloGPN 等）在基因注释和剪接位点任务中的实际表现；基于多序列比对或同源群的教师-学生知识蒸馏（LUPI）在单序列预测中能否稳定保留性能增益；经典比较基因预测器在 ENCODE/EGASP 基准上的精确敏感度与特异度数据；以及基因与蛋白质领域中按家族隔离评估与随机划分之间的定量性能下降幅度。
arxiv.org
A Phylogenetic Approach to Genomic Language Modeling - arXiv
pmc.ncbi.nlm.nih.gov
GPN-MSA: an alignment-based DNA language model for genome
github.com
PlantCAD: cross-species modeling of plant genomes - GitHub
pmc.ncbi.nlm.nih.gov
GeneCAD: Plant Genome Annotation with a DNA Foundation Model
ars.usda.gov
Plant, Soil and Nutrition Research - Publication : USDA ARS
arxiv.org
arXiv:2503.03773v1 [q-bio.GN] 4 Mar 2025
biorxiv.org
PlantCAD2: A Long-Context DNA Language Model for Cross
pmc.ncbi.nlm.nih.gov
PlantCAD2: A Long-Context DNA Language Model for Cross ... - PMC
researchgate.net
PlantCAD2: A Long-Context DNA Language Model for Cross
sunflowergenome.org
Gene Annotation - Sunflower Genome Database
pmc.ncbi.nlm.nih.gov
A protocol for single-sequence protein-RNA complex structure
arxiv.org
Accurate and efficient protein embedding using multi-teacher ... - arXiv
mypage.cuhk.edu.cn
Boosting Low Homologous Protein Contact Map Prediction by Self
hammer.purdue.edu
DEEP LEARNING APPROACHES FOR BIOMOLECULAR
openreview.net
Multimodal Distillation of Protein Sequence, Structure, and Function
arxiv.org
A Comprehensive Review of Transformer-based language models
完成信息汇总并准备生成最终研究报告
我已全面梳理了比较基因组预测器、同源感知单序列模型训练、系统发育基因组语言模型（如 PhyloGPN 和 PlantCAD2/GeneCAD）以及教师-学生蒸馏策略等核心领域的关键文献与基准数据。接下来我将整合所有研究洞察，正式生成关于如何利用同源关系提升植物从头基因结构预测泛化能力的最终报告。
初步研究收集了大量信息。我正在整理和组织这些信息，以确保整个项目流程顺畅，并涵盖您要求的所有关键点。
就是这样！我要把所有东西都整合起来。记下我最后的想法，润色一切，确保给你我最好的作品。