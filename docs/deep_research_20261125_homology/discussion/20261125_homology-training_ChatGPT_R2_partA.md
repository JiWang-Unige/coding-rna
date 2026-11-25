# ChatGPT 第 2 轮回复（逐字页面文本；回复在 §3.2 决策表处中断）

Round 2：T2 项目的交叉审查与研究路线重排
0. 核心结论

在看到 T2 的真实架构、Gate A、Gate C，以及已经失败的多物种训练和 target adaptation 实验后，我会显著下调 training-time homology 的研究优先级，将 gene-level candidate scoring 和 decision optimisation 提升到首位。

目前的问题已经不是如何让模型生成更多合法基因结构，而是如何让模型在多个合法结构中选择正确的一个，以及如何恢复现有候选空间中缺失的完整基因。

方向

	

Round 2 判断

	

优先级




Protein-LM K-best reranking

	

立即验证，最便宜的 family knowledge transfer 实验

	

S




Gene-level risk training / reranking

	

Gate C 已提供直接支持

	

S




Posterior-guided gene merging

	

与 K-best reranking 互补

	

A




Stratified acceptance threshold

	

低成本，应该纳入所有后续实验的 baseline

	

A




Homology-guided partial-label cleaning

	

有独立机制，但必须先证明训练标签存在系统性错误

	

B




Comparative teacher distillation on labelled species

	

条件性保留，先验证 teacher 的增量信息

	

B/C




Ortholog prediction consistency

	

不建议作为独立研究方向

	

D




Orthogroup-based continued pre-training

	

当前阶段停止投入

	

D




Unlabelled target-genome distillation / adaptation

	

已有较强反证，不再重复

	

D

最重要的认识是：

Inference-time homology 有效、training-time homology 有效、protein-LM reranking 有效，是三个不同的科学命题。 Gate B 可以检验第一个，但不能直接证实或证伪后两个。

Gate C 则已经给出了比一般文献类比更贴近 T2 的实验证据：正确结构在相当一部分错误案例中已经存在于模型自身的 posterior distribution 中。此时，优先改进决策规则，比重新塑造整个 encoder representation 更有依据。

以下分析将你提供的 T2 实验结果视为内部证据，不视为已经独立复现的公开结果。文中的新实验阈值均为建议预注册的 engineering decision thresholds，不是文献报告的效果量。

1. 对 Gemini Round 1 的逐项交叉审查
1.1 研究方向排名

Gemini 的建议

	

我的判断

	

针对 T2 的理由




#1 Comparative teacher → student LUPI

	

部分同意，大幅降级

	

原理成立，但 target adaptation 的负结果直接削弱了 unlabelled distillation 的实验依据




#2 PhyloGPN-style continued pre-training

	

不同意当前排名

	

投入大、反馈周期长，而且优化的是 nucleotide evolutionary constraint，不是 exact CDS-chain accuracy




#3 Homology-guided label cleaning

	

同意，提升相对排名

	

T2 的 partial-label CRF 提供了特别适合这一方向的技术基础




不做 ortholog hidden-state contrastive learning

	

同意结论，修正理由

	

不一定必然破坏 species-specific signal，但缺乏证据表明收益超过风险




不做 chopped orthogroup-only training

	

同意

	

丢失 intergenic negatives，可能加剧 T2 已经存在的低 precision 问题




不盲目扩大物种训练集

	

强烈同意

	

T2 已经有直接反证




不指望 homology 解决超长 intron

	

部分同意

	

Gate A 已足以否决当前 long-range head 方案，但不能否定蛋白证据辅助的 gene merging




Protein-LM candidate reranking 未进入前三

	

重要遗漏

	

这是目前最符合 T2 错误分布、计算预算和 single-sequence inference 要求的方案

1.2 文献事实核查

Gemini 的说法

	

核查结果




Tiberius 2026 audit：Helixer 17/33、ANNEVO 2/33、Tiberius 0/33

	

正确。 而且目前已经有正式期刊版本，不应继续仅标记为 preprint。这里统计的是 test species 与 supervised training/validation species 的重叠，并非 gene-family leakage。
nature.com




GeneCAD 使用五个 curated species，transcript F1 提升约 9%

	

基本正确。GeneCAD preprint 报告在五个 held-out angiosperms 上，相对 Helixer 和 BRAKER3 平均提高 8–10%。但不能把整个增益归因于 MMLR，也不能直接映射到 T2 的 exact CDS-chain benchmark。
biorxiv.org
+1




Contact-Distil 比 AlphaFold2 高 13.3%

	

数字有来源，但适用范围被省略了：这是 CAMEO-L、低 homolog 数量条件下的 protein contact-map prediction 结果，并非完整 protein structure accuracy，也不是严格无 MSA student 的总体结果。
aaai-2022.virtualchair.net




PhyloGPN 可以在训练阶段使用 alignment，推理不需要 alignment

	

正确。该工作已发表于 RECOMB 2025，arXiv 版本也可获取。
dblp.org
+1




ANNEVO 学习了 joint evolutionary relationships

	

论文确实如此描述，但其 MoE 架构不等同于显式 orthogroup-supervised training。ANNEVO 已发表于 Nature Methods。
nature.com




不存在已发表的 deep-learning AUGUSTUS-CGP

	

本次检索未发现严格符合定义的实现，但不能证明不存在。CONTRAST 已经使用 discriminative classifiers 和 CRF 结合 multiple alignment，不过不是现代 deep-learning encoder。
pmc.ncbi.nlm.nih.gov




所有 deep annotator 都没有 orthogroup-held-out evaluation

	

表述过强。本次核查的主要 annotator 文献未提供足够证据确认严格的 orthogroup-disjoint benchmark，但不能推广为整个领域不存在此类工作。




Helixer Lepidoptera fine-tuning 降低 BUSCO

	

本轮未独立核实该特定实验，不将其作为主要决策证据。你们自己的 2→10 species 实验已经提供了更直接的依据。

1.3 三个尤其值得修正的文献解读

第一，Contact-Distil 不是对 T2 的直接成功先例。

其 teacher 使用 rich MSA，student 使用 poor MSA，并引入 ESM-1b 的单序列表示。论文支持的是在 homolog 信息不足时，通过知识蒸馏提高 contact prediction 的可能性，而不是证明任意一个依赖 comparative evidence 的 teacher 都能把全部收益传给单序列 student。
cdn.aaai.org

第二，PlantCAD2 已经吸收了大量 evolutionary information。

正式发表的 PlantCAD2: A DNA foundation model for interpreting genomes across flowering plants 报告，它预训练于 65 个 angiosperm genomes，并使用 taxonomic sampling、gene-centered genomic windows 和 repeat down-weighting；同时已经在 evolutionary conservation、splice junction prediction 等任务上验证了单序列表示的能力。
pmc.ncbi.nlm.nih.gov

这意味着 T2 不是一个尚未学习任何 evolutionary constraint 的基础模型。Orthogroup continued pre-training 必须证明它增加的是 PlantCAD2 尚未编码的、对 gene structure 有用的信息，而不是再次学习 coding conservation。

第三，GeneCAD 与 T2 的比较必须锁定版本和 evaluation protocol。

GeneCAD 的公开 README 已描述 sequence-aware constraints、ORF repair、gene-fragment merging 和 ReelProtein refinement。你们对 commit f641abd 的代码解读比单独依赖论文摘要更有价值。不过我没有独立执行该 commit，因此不能确认你们列出的所有实现细节。
GitHub

另外，GeneCAD preprint 描述了针对各物种使用 validation split 选择 protein filtering threshold 的过程。你们的评测必须确认实际运行版本使用的是 pretrained default threshold，还是 target-specific calibration；后者不能与 T2 完全 zero-shot 的结果直接等价比较。
pmc.ncbi.nlm.nih.gov

1.4 Round 1 漏掉的关键问题

本轮最需要补上的不是更多 homology 文献，而是以下四个研究原则：

Candidate generation 与 candidate selection 的分离。 Gate C 表明 T2 的相当一部分错误属于 selection failure。

Protein-LM 可以作为已经完成的跨序列 evolutionary knowledge transfer，不需要你们自己重新预训练 DNA LM。

Inference-time comparative advantage 与 distillable advantage 之间存在信息论差距。

Exact gene grammar、partial labels 和 constrained posterior 为 T2 提供了比普通 per-base classifier 更适合的 intervention points。

我目前无法逐段读取此前 Deep Research 生成的完整 Round 1 报告，因此这里是对当前可见论证的修正，而不是声称完成了对原报告全文的逐条审计。

2. Training-time homology 对 T2 是否仍有合理机制？
2.1 Moderator 的反证有多强？

两项失败实验都是重要反证，但它们否定的是不同机制。

已有实验

	

强烈削弱的假设

	

尚未排除的假设




2→10 species，DEV F1 −0.96

	

更多跨物种 labelled genes 自然带来更好的泛化

	

数据质量控制、针对性 hard-negative learning、family-balanced training




Target self-training 失败

	

利用未标注 target genome 进行普通 pseudo-labelling 能提高准确率

	

Source-domain supervised distillation、训练标签纠错




Protein-seeded adaptation −5.8 / −7.7

	

将 protein evidence 转化为 target training supervision 是有效的

	

不更新参数、仅用 protein score 选择现有候选




Gate A NO-GO

	

单纯增加 long-range context 能解决大量长基因错误

	

局部编码信号修正、主动生成 merged candidates




Gate C GO

	

—

	

Gene-level reranking、exact-chain decision optimisation 获得直接支持

Moderator 关于 consistency loss 冗余性的判断基本成立，但“只有在 unlabelled genomes 上才会增加信息”这一点不完全成立。

在 labelled genes 上，homology consistency 仍可能改变 gradient weighting、posterior smoothness 或模型的 inductive bias。不过，对于已经经过大规模预训练的 PlantCAD2，这种额外 regularisation 是否具有正收益，需要比普通小模型更强的证据。

2.2 为什么优秀的 comparative teacher 不一定能被蒸馏？

令：

𝑋
X：T2 实际可见的 target sequence；

𝐻
H：homologs、alignment 或 protein hints；

𝑌
Y：正确 gene structure。

Teacher 学习：

𝑞
(
𝑌
∣
𝑋
,
𝐻
)
q(Y∣X,H)

Student 学习：

𝑝
𝜃
(
𝑌
∣
𝑋
)
p
θ
	​

(Y∣X)

在理想的 teacher 和足够灵活的 student 条件下，最小化期望 forward KL divergence 得到：

𝑝
∗
(
𝑌
∣
𝑋
)
=
𝐸
𝐻
∣
𝑋
[
𝑞
(
𝑌
∣
𝑋
,
𝐻
)
]
p
∗
(Y∣X)=E
H∣X
	​

[q(Y∣X,H)]

这不是让 student 获得任意一个特定 target homolog 所携带的信息，而是让它学习给定 
𝑋
X 后对这些信息的条件期望。

在 log-loss 意义下，两类最优预测器之间的信息差可表示为：

𝐻
(
𝑌
∣
𝑋
)
−
𝐻
(
𝑌
∣
𝑋
,
𝐻
)
=
𝐼
(
𝑌
;
𝐻
∣
𝑋
)
H(Y∣X)−H(Y∣X,H)=I(Y;H∣X)

因此，Gate B 如果显示巨大收益，可能有两种截然不同的解释：

T2 尚未学好可以从 sequence 本身推断的 conserved signals，存在 distillation opportunity。

Homolog 提供了 T2 当前可见 sequence 中没有充分表达的信息，这部分 comparative gain 无法被现有 student 完整重建。

对 T2 而言，还有额外限制：encoder contextual representation 受到窗口和 pooling 的影响。即使完整 genome sequence 理论上蕴含某些规律，也不代表当前 T2 可学习的 representation 足以提取它们。

Gate B 测到的是 comparative evidence 的实际价值，不是可蒸馏收益的大小。

2.3 逐个筛选 surviving variants
Variant A：Soft-posterior distillation on labelled training species only
条件性保留

这是与已失败 target adaptation 差异最大的 distillation variant。

训练仍然使用 Arabidopsis 和 rice 的真实 labels。Teacher 的作用不是覆盖 hard labels，而是提供：

真实 splice junction 附近哪些 alternative junctions 最具有竞争性；

某个局部 exon 是否存在结构歧义；

competing exon chains 之间的相对分数；

哪些 annotation boundary 可能存在低置信度。

建议目标函数为：

𝐿
=
𝐿
C
R
F
,
N
L
L
+
𝜆
∑
𝑗
∈
𝐵
𝑤
𝑗
𝐷
K
L
(
𝑞
𝑗
∥
𝑝
𝑗
)
L=L
CRF,NLL
	​

+λ
j∈B
∑
	​

w
j
	​

D
KL
	​

(q
j
	​

∥p
j
	​

)

其中 
𝐵
B 是有明确 comparative evidence 的局部 boundary 或候选事件，而非整个 genome 的所有位置。

但我不建议直接蒸馏 teacher 的 raw emission/transition distributions。AUGUSTUS-CGP、BRAKER3 与 T2 的 state space、概率语义和 transition parameterisation 并不等价。更合理的是蒸馏 T2 自己的 grammar 可以表达的事件：

CDS interval；

donor/acceptor selection；

intron phase；

competing exact gene structures。

最便宜的 teacher 甚至不是 AUGUSTUS-CGP，而是：

冻结的 T2 + miniprot/miniprothint comparative potentials。

Teacher 和 student 使用完全相同的合法路径空间，避免 mapping 不同 HMM/CRF state space 的工程成本。

必要对照组包括 ordinary supervised NLL、boundary-weighted NLL、无 homology 的 self-distillation，以及 homology teacher distillation。仅超过 normal NLL 不足以证明 homology 有价值。

我认为该方向仍然科学上成立，但不值得在 Gate B 与 diagnostic results 出来之前启动。

Variant B：Ortholog consistency as an invariance regulariser
停止独立投入

典型 consistency loss 可以写成：

𝐿
c
o
n
s
=
𝐷
J
S
(
𝑝
𝜃
(
𝑦
𝑖
∣
𝑥
𝑖
)
,
𝑝
𝜃
(
𝑦
𝑗
∣
𝑥
𝑗
)
)
L
cons
	​

=D
JS
	​

(p
θ
	​

(y
i
	​

∣x
i
	​

),p
θ
	​

(y
j
	​

∣x
j
	​

))

其中 
𝑖
,
𝑗
i,j 是 aligned orthologous positions。

问题不只是可能擦除 codon usage 或 GC signal，而是：

情况

	

Consistency loss 的行为




两个 ortholog 的真实 boundary 一致

	

与 supervised labels 高度冗余




发生 intron gain/loss

	

可能惩罚真实进化差异




alternative isoforms 不同

	

可能强迫错误的结构一致性




Alignment 有误

	

直接传播错误监督




两者本来都预测错误

	

可能强化共同错误

唯一值得保留的小变体是 label-gated boundary consistency：只在真实 label 支持相同 evolutionary event、alignment 高置信时，对 boundary margin 做约束。

但这已经非常接近 boundary hard-example reweighting。先做后者，不能证明独立增益就不应继续做 consistency。

Variant C：Homology-guided label cleaning / partial-label training
保留

这是我认为最适合 T2 的真正 training-time homology 方案。

原因在于你们已经实现：

𝐿
p
a
r
t
i
a
l
=
−
log
⁡
∑
𝑦
∈
𝐶
𝑒
𝑆
𝜃
(
𝑥
,
𝑦
)
∑
𝑦
∈
𝑌
(
𝑥
)
𝑒
𝑆
𝜃
(
𝑥
,
𝑦
)
L
partial
	​

=−log
∑
y∈Y(x)
	​

e
S
θ
	​

(x,y)
∑
y∈C
	​

e
S
θ
	​

(x,y)
	​


其中 
𝐶
C 表示与已知标签兼容的路径集合。

这与删除整个低质量 gene 有本质区别。可以只解除对可疑局部结构的错误监督，保留其他确定区域。

示意：训练标签疑似发生 splice-site annotation error
确定 CDS
Non-CDS
Marginalised positions

这里 homology 的作用是 negative supervision removal，而不是给 student 提供新的硬 pseudo-labels。

这解释了为什么它没有被之前两项失败实验直接否定。

但是 Arabidopsis 和 rice 本身已属于高质量 reference，进一步 cleaning 的收益可能不大。因此，这一方法最有价值的实验未必是在当前两个物种上重训，而是重新审查此前失败的 10-species training dataset：

2→10 species 是否失败在新增物种本身，还是失败在新增 annotation noise？

如果在加入 homology-guided partial labels 后，10-species training 首次明显胜过 2-species training，而且胜过同等 masking ratio 的 non-homology cleaning，才形成令人信服的新结论。

Variant D：Protein-LM reranking
立即验证

这是 Moderator 提出的最佳 bridge。

Protein-LM 预训练使用了大量具有 evolutionary relationships 的 protein sequences。推理时不需要针对 target 查询 homolog，而只对 T2 从 target DNA 翻译出的 candidate proteins 评分。

Meier 等人的 Language models enable zero-shot prediction of the effects of mutations on protein function 已展示 protein LM 的 masked marginal 等评分方法可以用于 variant-effect prediction；但这不是 gene structure reranking 已经有效的证据。
biorxiv.org
+1

这里需要区分：

Protein-LM pre-training 中隐式学习 evolutionary information：符合 paradigm (b)。

T2 推理阶段调用已经冻结的 protein-LM：仍然是 target-sequence-only pipeline。

如果评分时还调用 BLAST、MSA 或 homolog retrieval：转变为 paradigm (c) 或 inference-time homology。

Protein-LM reranking 的特别优势是绕开了 T2 encoder representation 的限制。

不更新 PlantCAD2，不进行 target adaptation，不检索外部 homolog。图中候选与结构仅为示意。

重要的是，不要只测试 ReelProtein。

Protein scorer

	

更可能解决的错误

	

局限

	

推荐




ReelProtein / ProtT5 mean embedding + XGBoost

	

伪基因、异常蛋白、false positives

	

对少量 residue 改变可能不敏感

	

第一轮测试




ESM-2 masked marginal

	

单 junction shift、局部 residue 改变

	

Full PLL 较昂贵；存在 length bias

	

首选局部边界评分




Protein-LM local junction score

	

In-frame splice shift、短 exon

	

不能完全评价全局 protein architecture

	

优先




Autoregressive protein sequence likelihood

	

Missed exon、较大结构变化

	

长度归一化和模型 calibration

	

第二阶段




ESMFold / structure confidence

	

大结构缺陷

	

计算成本高，confidence 也不等于结构正确

	

暂不做

ReelProtein 公开模型基于 maize 的 LOCO gene models。Leave-One-Chromosome-Out 并不等于 Leave-One-Family-Out，因此不能直接把它看作严格的 family-disjoint protein validity model。
plantcad/reelprotein at main

另一个重要限制：如果两个 candidate CDS chains 翻译后产生完全相同的 protein sequence，那么任何只读 protein sequence 的 scorer 都无法区分它们。这应当作为最先计算的 observability diagnostic。

Variant E：Orthogroup-anchored continued pre-training
当前 NO-GO

PhyloGPN 是一个真正支持 training-only comparative learning 的成功先例。它通过 multispecies alignment 和 nucleotide substitution likelihood 学习 evolutionary constraint，在 variant-effect prediction 和其他 transfer tasks 上取得了结果。
pmc.ncbi.nlm.nih.gov

但它并未直接证明：

对已经具有广泛植物 evolutionary representation 的 PlantCAD2 做小规模 phylogenetic LoRA continued pre-training，可以提高 exact CDS-chain F1。

对 T2 来说，该方向存在四个主要缺点：objective mismatch、alignment dataset construction cost、catastrophic forgetting 风险，以及无法确认收益是否来自 phylogenetic information 而不是新的 training sequences。

即使 Gate B 大幅 GO，我也不会立刻恢复这一方向。只有廉价的 labelled distillation 或 label cleaning 已经证明有明显 evolutionary transfer benefit，而收益仍受到 representation 限制时，才值得重新考虑。

3. Gate B 结果如何改变后续决策？
3.1 首先澄清 Gate B 的判定逻辑

你们冻结的正式 GO 条件是：

Δ
𝐹
1
m
e
d
i
a
n
≥
5
∧
Δ
𝑅
≥
10
𝑘
𝑏
≥
20
ΔF1
median
	​

≥5∧ΔR
≥10kb
	​

≥20

因此，median F1 提升达到 +5，但长基因 recall 未达到 +20，按照原协议不能称为正式 GO。

这属于可能具有局部价值的 discordant outcome，而不是修改阈值后宣布成功。建议保持原 Gate B protocol 不变。

3.2 决策表

| 研究方向 | Gate B 正式 GO：F1 ≥+5 且长基因 recall ≥+20 | Intermediate：F1 +2 至 +5，或高 F1 但长基因条件失败 | NO-GO：F1