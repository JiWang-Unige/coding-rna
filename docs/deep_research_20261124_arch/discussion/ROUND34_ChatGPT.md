# ChatGPT 第 3+4 轮回复（页面抽取，含提示原文）

Round 3+4：基于 T2 真实结果的项目重新决策
一、总体判断：应当 Pivot，而不是继续原路线

看到实际结果后，我会明显调整上一轮的建议。

T2 当前不缺少复杂的结构化解码器，而是很可能缺少足够支持结构化解码的长距离信息。 19,078-state CRF、partition function training、partial-label marginalization 和全区域 exact decoding，已经使你们在 decoder 方面投入了相当多的复杂度。继续增加 grammar complexity 的优先级应该大幅下降。

但这里仍然需要区分事实与假说：现有结果支持 representation bottleneck 的判断，却还不能证明这个瓶颈具体来自 context length，而不是 pooling、训练数据、局部 splice-site discrimination 或训练目标。

1. 当前结果意味着什么？
独立植物 panel：Exact CDS-chain F1 中位数

Carbon-A (filtered)

67.65

ANNEVO

63.08

Tiberius

59.25

Vipsania-finetune

57.41

T2

55.05

Helixer

42.10

数据来源：本轮提供的实验结果，未独立复算。
Long-gene recall：T2 的主要结构性弱点
T2
Carbon-A

10–20 kb

24%

59%

20–50 kb

3%

54%

≥50 kb

0%

46%

基于 CDS span 分层，而非最长 intron 长度分层。

已有结果

	

我的判断




T2 比 Carbon-A 低 12.60 pp median F1

	

普通 ab initio accuracy 不能作为当前论文的主要卖点




20–50 kb 基因 recall 仅 3%

	

存在严重的长度相关退化，而非普通的几个百分点性能差距




长基因解释约一半 recall gap

	

长距离问题值得优先研究，但解决它也不会自动达到 SOTA




Mixture intron durations 无收益

	

普通 duration prior 不是当前优先方向




2→10 个训练物种无收益

	

简单扩大 supervised species 数量缺少继续投入的依据




七种 adaptation 均低于 zero-shot

	

暂停 self-training 和 protein-seeded adaptation




真实 partial-label 更新低于 zero-shot

	

原始论文卖点尚未转化成有说服力的实际应用收益




Posterior AUROC 优于 Carbon-A

	

有价值的辅助结果，但不足以独立支撑方法论文

尤其需要注意：split 和 single-junction shift 都占 Carbon-A-correct/T2-missed subset 的 23%。即使完全解决 splitting，仍有大量独立的局部结构错误。

我不建议继续以全面超过 Carbon-A 为项目目标，而应寻找一个可归因、可重复、能跨 backbone 验证的具体贡献。

二、三个 Gate 的重新排序与具体实验

优先级

	

Gate

	

主要目的

	

建议投入




P0

	

A：Error decomposition

	

定位 context、emissions、grammar 的贡献

	

3–5 天




P1

	

C：K-best oracle

	

判断正确答案是否已存在于候选空间

	

2–4 天




P2

	

B：Comparative information

	

判断外部生物学信息能否补足模型

	

3–5 天

上述时间是建议的实验预算，而非实际测得的运行时间。A 和 C 应共享同一批诊断区域、emissions 和错误分析代码。

Gate A：优先执行，但修改上一轮的实验设计

由于你们已经尝试过 mixture intron-length states，并且没有取得收益，我撤回上一轮直接推进 SemiCRF 的建议。

现在首先需要区分五个潜在瓶颈：

Encoder context 不足；

Window stitching 造成信息不连续；

6-bp mean pooling 丢失局部边界信息；

Grammar 或训练区域造成结构限制；

Emissions 虽然局部准确，却无法区分长 intron 与 intergenic。

A0. 先排除工程性上限

这一部分不需要训练，甚至不需要重新运行 backbone。

检查项

	

具体检查




Grammar expressibility

	

所有 reference CDS chains 是否都能被 19,078-state grammar 表示，尤其是高 exon-count genes




Training truncation

	

长基因是否经常跨越训练区域，导致完整基因结构未受到充分监督




Decoder truncation

	

推理区域边界是否切断长基因，是否允许跨区域传递完整 DP state




Pooling

	

单 junction shift 是否集中于特定的 modulo-6 位置




Stitching

	

错误边界是否富集于 6,144-bp stitching seam 附近

其中 pooling 值得特别关注：如果 CRF 在 nucleotide resolution 上解码，也不意味着输入特征仍具有充分的 nucleotide resolution。需要检查六个碱基的位置及 phase 信息是否能够被输出头有效恢复。

另外，你们的 8,192-bp window、6,144-bp stride 意味着 stitching seam 附近的碱基可能只有约 1 kb 的一侧 context，而另一侧有约 7 kb。并非所有位置都获得均衡的 ±4 kb context。

这可能解释部分 junction shift 和 false boundary。

A1. Inference-time context intervention

固定 T2 checkpoint、grammar 和 decoding parameters。

实验臂

	

改变内容




A1.0

	

当前 8,192 / 6,144 / nearest-centre




A1.1

	

Stride 减半至 3,072 bp




A1.2

	

Stride 降至 1,024 bp




A1.3

	

多个 window offsets 的 emissions ensemble




A1.4

	

Overlap 区域 centre-weighted blending




A1.5

	

4,096-bp encoder window，作为短 context negative control

A1.5 不代表新的模型训练，而是检测同一 checkpoint 缩短 context 后的敏感性，前提是模型实现允许该长度。

对于 A1.1–A1.4，应在 logit 或 feature 层融合，而不是简单合并最终 GFF。

需要强调：增加 overlap 不等于真正扩展 context。 这一实验主要定位 stitching artefacts 与 asymmetric context，不可能证明 64 kb context 的价值。

A2. Oracle injection：识别缺失信息

我建议设计以下 oracle，而非只用完整 reference gene-span 强制解码。

示意图：仅用于解释干预逻辑，不代表实际基因案例。

Oracle

	

注入信息

	

回答的问题




O1

	

禁止 reference gene 内部发生 gene termination/restart

	

错误是否来自 gene continuity？




O2

	

仅提供真实 start/stop

	

Terminal boundary 是否为瓶颈？




O3

	

仅提供真实 splice junctions

	

局部 splice recognition 是否为瓶颈？




O4

	

仅提供 intron/intergenic membership

	

模型是否不能区分这两种区域？




O5

	

O1 + O3

	

continuity 与 junction 共同修复后的上限

Oracle 不应被当作独立贡献的严格因果分解，因为不同 oracle 提供的信息可能重叠。它们给出的是条件性可恢复空间。

建议再保存两类结构的 CRF score decomposition：

Δ
𝑆
=
𝑆
(
𝑦
i
n
t
a
c
t
∣
𝑥
)
−
𝑆
(
𝑦
s
p
l
i
t
∣
𝑥
)
ΔS=S(y
intact
	​

∣x)−S(y
split
	​

∣x)

将其拆解为 emission、transition、boundary 等贡献，使用固定的、包含两个结构的相同 locus 范围。

这样可以判断正确基因究竟是被大量错误 intergenic emissions 压制，还是仅仅因为少量 terminal positions 的分数过高而发生分裂。

Gate A 的 Go / No-go

以下门槛是我针对你们当前结果制定的建议，不是文献中的既定标准。

判定

	

预注册门槛




推进 stitching 优化

	

A1 任一非 oracle 实验使 ≥10 kb recall 提升 ≥5 pp，且整体 F1 提升 ≥1 pp




推进 long-range continuity head

	

O1/O4 使 ≥10 kb recall 提升 ≥15 pp，同时恢复 ≥30% 的原始 split failures




转向 boundary representation

	

O3 的恢复幅度明显高于 O1/O4，且错误存在 modulo-6 或 seam 富集




重构 decoder

	

Grammar expressibility audit 发现实质性真值不可达，或 DP state/region 截断




放弃长距离主线

	

新的长距离 head 在后续独立测试中，≥10 kb recall 提升不足 5 pp，且整体 F1 提升不足 1 pp

实际模型的最终成功门槛应更高：≥10 kb recall +15 pp，整体 exact CDS-chain F1 +2 pp，并且 fusion error rate 增加不超过 1 pp。

Oracle 通过仅代表值得投资，并不代表实际模型一定能够学习这些信息。

Gate C：比上一轮更有价值，但不要直接做 RL

你们已经使用 partition function 训练完整 CRF，因此不能简单将项目表述为从 per-token classification 升级到 structured learning。

真正的问题变成了：

Conditional maximum likelihood 对完整路径概率的优化，是否已经足以产生正确的 gene-level ranking？

建议采用包含真实基因及周边基因的局部 loci，进行：

K=1、5、20 的结构级 K-best decoding；

对预测 gene structures 去重，而非仅对内部 CRF state paths 去重；

单独记录 intact-vs-split alternatives；

统计正确结构的 rank 与 score margin；

对 missed single-exon、junction shift、split 分开计算 oracle recall。

你们的 grammar 有 19,078 个状态，不建议一开始实现全染色体 K-best。可以在局部区域进行 constrained Viterbi，逐步生成少量多样化候选。

判定

	

门槛




强 GO

	

Top-20 oracle recall 比 Top-1 高 ≥10 pp，且 long-gene recall 高 ≥15 pp




条件 GO

	

整体 oracle recall 高 5–10 pp，且收益集中于明确的 split/shift 类型




NO-GO

	

整体 oracle recall 增益不足 5 pp，长基因增益不足 10 pp

通过后，优先实现 pairwise structured ranking loss：

𝐿
r
a
n
k
=
max
⁡
(
0
,
𝑚
−
𝑆
(
𝑦
+
)
+
𝑆
(
𝑦
−
)
)
L
rank
	​

=max(0,m−S(y
+
)+S(y
−
))

其中负例不是随机结构，而是当前模型真实产生的 split、fusion、junction-shift 等 hard negatives。

这比直接采用 GRPO、DPO 或 PPO 更适合你们已有的 exact scoring infrastructure，也更容易解释。

如果正确结构本来就不存在于高分候选中，继续投入 reranking 的意义会很有限。

Gate B：保留，但不要再做 protein-seeded adaptation

你们之前的失败并没有判死 comparative inference。

因为：

Protein-seeded adaptation：使用同源信息更新模型参数；

Protein-assisted inference：在解码时直接使用同源信息；

Comparative gLM：使用其他基因组的序列 representations。

三者不是同一个实验。

建议首先使用 miniprot 对近缘物种的 protein sequences 进行 alignment，直接转换为 CRF features 或 additive potentials。

实验臂

	

内容




B0

	

原始 T2




B1

	

Miniprot alignments 独立转换为 gene models




B2

	

T2 + protein-supported CDS potentials




B3

	

B2 + protein-supported intron continuity




B4

	

AUGUSTUS/GALBA，使用完全相同的 protein evidence




B5（可选）

	

未注释近缘基因组的 homolog-logit projection

特别是 B3：如果一个可信 protein alignment 跨越了 30 kb 内含子，这个信息可以直接支持完整基因，而不需要 T2 自己在 8 kb context 内推断远端 CDS fragments 是否属于同一个蛋白。

建议门槛：

B3 相比 T2：整体 F1 +3 pp、长基因 recall +15 pp；

B3 相比 B1/B2：至少 +2 pp overall F1；

对 lineage-specific 或无可靠同源蛋白的基因，不能出现明显性能退化。

这些结果只能证明 homology evidence 的应用价值。如果 B3 无法超越同等证据条件下的 GALBA，则不值得立即转向完整 evidence-assisted annotator 项目。

三、最重要的新发现：GeneCAD 是你们最直接的竞争者

这可能比 Carbon-A 更值得关注。

GeneCAD 使用的就是 PlantCAD2 8,192-bp backbone，在其上添加 ModernBERT head 和 chromosome-scale CRF。 它还使用 protein language model 对可能由 repeats 导致的错误 ORFs 进行筛选。
pmc.ncbi.nlm.nih.gov
+2

因此，GeneCAD 已经覆盖了你们最自然的后续改进：在短窗口 gLM representations 上添加更长距离的 task-specific encoder。

这意味着：

潜在贡献

	

创新性判断




PlantCAD2 + CRF

	

已有直接竞争




PlantCAD2 + long-range Transformer + CRF

	

GeneCAD 已覆盖




冻结短窗口 gLM + recurrent memory

	

GENA-LM、GENATATORs 有相关先例




更大 context 改善 long genes

	

单独作为结论偏弱




针对 gene continuity 的结构级远距离信息传递

	

仍值得研究




基于受控干预确定错误机制，再针对机制修复

	

最值得保留

此外，“所有竞争者的 backbone context 都 ≥40 kb”并不准确。GeneCAD 同样基于 8,192-bp PlantCAD2 backbone，区别在于下游 head 如何整合跨窗口信息。

所以，GeneCAD 必须成为下一轮实验的首要 baseline，不仅比较 F1，还应该比较相同基因上的错误类型、长度退化曲线和计算成本。

四、可直接复用的 repositories

以下是截至 2026 年 11 月 24 日通过公开页面核查的资源。维护状态采用定性判断；对于未取得准确 commit date 的仓库，我不会将网页最近抓取时间误认为最近维护时间。代码公开也不等于已经验证能够直接运行在你们的环境中。

4.1 Gate A：Long-range heads 与基因结构预测

Repository

	

可以复用什么

	

状态及建议




plantcad/genecad

	

PlantCAD2 embeddings、ModernBERT head、CRF、GFF 输出

	

新近研究项目；必须运行的直接 baseline




plantcad/genecad_plant

	

修订版植物注释 checkpoint

	

可直接用于评测




plantcad/plantcad

	

PlantCAD2、LoRA、embedding extraction

	

有近期论文及公开模型支持




state-spaces/mamba

	

Mamba2、线性复杂度长序列 head

	

活跃生态；首选实现依赖




huggingface/transformers

	

ModernBERT、Mamba 等通用实现

	

活跃维护；适合 architecture controls




AIRI-Institute/GENA_LM

	

Recurrent Memory Transformer

	

公开研究实现；适合跨窗口 memory 参考




GENATATOR-GENA-RMT-UNET

	

RMT + U-Net gene segmentation

	

新近 checkpoint；需要统一 CDS-chain 输出才能公平比较




Gaius-Augustus/Tiberius

	

Differentiable HMM、长序列 inference

	

活跃研究项目；必须保留

来源：GeneCAD 官方仓库和模型卡、PlantCAD 官方仓库、GENA-LM 论文及 GENATATORs 模型卡。
GitHub
+7

Tiberius 尤其值得参考的一点是：其架构允许短序列训练后在更长序列上推理，而不必重新训练一个长 context foundation model。
pmc.ncbi.nlm.nih.gov

4.2 Gate C：Structured inference 与 risk training

Repository

	

可以复用什么

	

状态及建议




harvardnlp/pytorch-struct

	

Log/Max/K-Max semiring、CRF、SemiMarkovCRF

	

成熟研究库；维护活跃度未充分核实




biobenkj/flash-semicrf

	

Triton、streaming DP、K-Max、checkpoint backward

	

公开实现；可参考，成熟度需自行测试




urchade/Filtered-Semi-Markov-CRF

	

Candidate filtering、segmental structured inference

	

EMNLP 2023 研究代码，主要供算法参考




HuggingFaceBio/Carbon-A-1.2B

	

Gene decoder、gene confidence

	

有近期模型更新；重要对照

GitHub
+5

不建议直接将你们的 CRF 替换成 Torch-Struct。

标准 SemiMarkovCRF 的 dense potentials 通常涉及 sequence length、maximum segment width 和 state-pair dimensions。对于 19,078 个 grammar states，这会产生不合理的内存开销。
GitHub

你们应该保留现有 sparse grammar DP，仅借鉴 semiring、K-best 和 checkpointing 的实现思路。

4.3 Gate B：Homology 与 comparative annotation

Repository

	

可以复用什么

	

状态及建议




lh3/miniprot

	

Protein-to-genome spliced alignments

	

成熟，有版本化 releases；首选




Gaius-Augustus/GALBA

	

Miniprot + AUGUSTUS

	

成熟 pipeline；同证据 baseline




Gaius-Augustus/BRAKER

	

Protein/RNA evidence hints

	

成熟 baseline




Gaius-Augustus/BRAKER4

	

Snakemake 实现的 BRAKER

	

新版本项目，可作为补充




Gaius-Augustus/Augustus

	

Extrinsic hints、CGP joint annotation

	

长期维护的经典工具




Gaius-Augustus/clamsa

	

MSA-derived coding probabilities

	

成熟研究实现；当前维护频率未确认




ComparativeGenomicsToolkit/cactus

	

Whole-genome alignment、HAL liftover

	

活跃 releases；适用于 comparative track

GitHub
+7
4.4 Gene-level evaluation 与 error taxonomy

Repository

	

用途

	

局限




gpertea/gffcompare

	

Transcript overlap、intron-chain matching、class codes

	

默认 matching 不完全等价于 exact CDS-chain matching




AEGeAn / ParsEval

	

Locus-level gene structure comparison

	

历史成熟工具，当前维护状态未核实




GffCompare documentation

	

标准错误分类与指标定义

	

需要添加 CDS-specific taxonomy

GitHub
+3

建议你们最终自己维护一套 CDS-chain evaluator。在 gffcompare/ParsEval 的基础上，通过 reference–prediction bipartite overlap graph 区分 split、fusion、complex overlap、terminal shift、single-junction shift、exon skip、extra exon 和 missed gene。

尤其是 split/fusion，不能仅依赖单条 transcript 的 gffcompare class code，因为它们本质上是多基因之间的对应关系。

五、跨领域方法：哪些真正适合你们？
5.1 Video temporal action segmentation：最直接的跨领域对应

MS-TCN（CVPR 2019）与 ASRF（WACV 2021）

MS-TCN repository

ASRF repository

MS-TCN 通过多阶段 temporal refinement 和 smoothing loss 减少 action over-segmentation。ASRF 则将 action classification 与 action boundary regression 分开，利用边界可信度修正过度分割。两者都有正式发表的实验验证。
openaccess.thecvf.com
+3

但不能简单复制 MS-TCN 的 smoothing loss。

视频中的一个 action 通常对应一个相对连续的语义类别，而基因内部存在真实的 CDS/intron transitions。如果对 nucleotide labels 进行普遍平滑，会破坏 splice-site accuracy。

应该平滑的是 gene membership / continuity，而不是 CDS/intron 状态。

可具体实现为：

原有 CRF emissions 保持不变；

新增 gene-interior boundary head；

专门预测某个候选 gene termination/restart 是否属于 false boundary；

利用长距离 feature refinement 调整 gene entry/exit transition scores。

这比你们已经判死的 coarse-region channel 有一个重要区别：预测目标是造成结构断裂的 transition event，而不是再次进行区域级分类。

5.2 Long-form ASR：跨 chunk memory

Emformer: Efficient Memory Transformer Based Acoustic Model For Low Latency Streaming Speech Recognition（ICASSP 2021）

k2-fsa/icefall

Emformer implementation recipes

Emformer 将历史 context 压缩到 memory bank，并结合当前 chunk 和 right-context 信息完成长序列处理。
Research - AI at Meta
+1

映射到 T2：

ASR

	

T2




Acoustic frames

	

PlantCAD2 nucleotide embeddings




Audio chunks

	

8,192-bp windows




Historical memory bank

	

跨窗口 gene continuity information




Word/utterance continuity

	

完整 CDS-chain continuity




Streaming decoder

	

Full-gene grammar CRF

你们不需要实时处理，因此不必继承 ASR 的 causal constraint。可以使用双向 recurrent memory：分别从左向右、从右向左传播压缩信息，再融合到局部 embeddings。

不过，GENA-LM 和 GENATATORs 已经将 recurrent memory 用于 genomic sequence modeling 或 gene segmentation。
doi.org
+1

所以普通的 RMT 不是足够的新意。值得尝试的是 gene-structure-aware memory：只传递对 gene continuation、splice connectivity 和 terminal decisions 有用的信息。

5.3 NLP span-based NER：Candidate filtering + segmental inference

Filtered Semi-Markov CRF（EMNLP 2023 Findings）

官方代码 使用局部 scoring 过滤候选 spans，再执行结构化训练及解码。
GitHub

对你们最有价值的不是 SemiCRF 本身，而是避免在所有 nucleotide pairs 上进行昂贵的 long-range interaction：

原始模型生成高召回候选 splice boundaries 和 terminal sites；

只在候选事件之间计算长距离 compatibility；

利用 sparse structured graph 选择完整 gene models。

这样可以让相距 50 kb 的两个 CDS fragments 直接发生信息交互，而不必让每个 nucleotide 都参加 50 kb 的全局 attention。

这一思路与下文我最推荐的新架构直接相关。

六、三个真正值得新增的方向
方向 1：Event-conditioned long-range gene continuation

首选新架构 · 直接针对 split · 与现有 grammar 兼容

我认为普通 long-context head 仍然可以做，但它应该成为 baseline，而不是最终贡献。

更有意义的架构是 event-conditioned sparse long-range attention。

拟议架构：保留局部 nucleotide precision，仅为结构事件增加远距离信息交互。

具体来说，对可疑的相邻 gene fragments，学习：

𝑃
(
same gene
∣
ℎ
𝑖
,
ℎ
𝑗
,
𝑑
𝑖
𝑗
,
𝑐
𝑖
𝑗
)
P(same gene∣h
i
	​

,h
j
	​

,d
ij
	​

,c
ij
	​

)

其中：

ℎ
𝑖
,
ℎ
𝑗
h
i
	​

,h
j
	​

：候选结构事件或 CDS fragments 的 embeddings；

𝑑
𝑖
𝑗
d
ij
	​

：基因组距离；

𝑐
𝑖
𝑗
c
ij
	​

：phase、splice compatibility、局部序列等信息。

训练的 positive examples 是同一个 reference gene 内的跨距离 fragments；negative examples 是距离相似但属于不同基因的 fragments。

Hard negatives 应包括 tandem genes、同源基因簇、反向链重叠以及 repeat-induced ORFs。

它与旧的 duration prior 不同：不是因为 intron 很长或很短而决定是否连接，而是根据远端结构信息判断两个片段是否可能属于同一基因。

如何保留 exact decoding？

任意的非局部 pairwise potentials 不一定能直接放进现有线性链 CRF，否则可能破坏 Markov factorization。

第一版应将 sparse attention 的输出转换为现有位置上的、sequence-conditioned entry/exit/intron transition potentials，再执行原有 exact DP。

这能避免为了新 head 而重写整个 CRF。真正的 long-range edge potentials 则留到后续有证据支持时再研究。

方向 2：Multi-resolution boundary-preserving head

第二优先级 · 同时针对 long-gene splitting 和 junction shift

你们现在采用 6-bp mean pooling。我建议将这个问题重新定义为：

Gene continuity 与 splice-site recognition 是否应该使用不同的空间分辨率？

以 96 bp 为单位压缩时，128 kb 区域仅对应约 1,365 个 summary tokens，可以使用轻量级 Transformer 或 bidirectional Mamba2。

高分辨率 branch 专门负责 splice sites、start/stop 和 reading frame；低分辨率 branch 负责远距离结构信息。

与 H-Net/BLT 相比，这个版本更容易实现和做机制分析。先不需要 dynamic tokenization，也不需要重新预训练 backbone。

需要进行三个同计算预算对照：

模型

	

用途




Uniform 6-bp long-range head

	

常规 baseline




Uniform coarse-resolution head

	

检测压缩损失




Dual-resolution head

	

验证局部精度与远距离 context 是否可以兼得

由于 GENATATORs 已经使用 U-Net 类多尺度架构，这个方向的单独 novelty 不算强。最好将其作为方向 1 的技术支撑，而不是另立一篇论文。

方向 3：Counterfactual gene-structure training

第三优先级 · 训练目标创新 · GPU 成本低

你们已经有一个非常适合进行 structured hard-negative generation 的 CRF。

可以从真实错误出发，生成两个合法但互相竞争的结构：

Positive

	

Hard negative




一个完整长基因

	

两个虚假分裂基因




两个相邻独立基因

	

一个虚假融合基因




正确 splice junction

	

偏移 1–6 bp 的 junction




完整 exon chain

	

少一个 exon 的 chain

对每种错误显式优化结构之间的 score margin，并按错误类型进行 balanced sampling。

与常规 CRF NLL 不同，这个 loss 专门针对你们实际使用的 gene-level evaluation，而不是让所有局部错误在总 likelihood 中自然竞争。

但历史上的 CRAIG 等 discriminative gene predictors 已有 structured large-margin training。这里的新意必须来自 gLM 特定错误机制驱动的 hard-negative generation，而不能宣称首次使用 gene-level ranking loss。

如果 Gate C 不通过，这个方向也应降低优先级。

七、哪些方向已经死了，哪些仍然活着？

方向

	

状态

	

判断




普通 mixture duration modeling

	

停止

	

已有负结果，不值得继续调长短 intron 分布




从 2 个扩大到更多训练物种

	

停止

	

简单 scaling 没有收益




Protein-seeded self-training

	

停止

	

七种 adaptation 均失败




Coarse-region classification

	

停止

	

已经试过，不应换名字重复




Codon-energy terms

	

停止

	

无新增机制依据




更复杂的 full-gene grammar

	

暂停

	

当前 decoder 已足够复杂，除非 expressibility audit 发现硬限制




Generic TTT

	

暂停

	

没有独立优势，且有 Vipsania 竞争




AttnRes、MoE、BLT

	

暂停

	

尚未证明与你们的主要错误机制相关




Partial-label training

	

有条件保留

	

模拟收益明确，但真实更新任务尚未成立




Confidence calibration

	

辅助贡献

	

可保留用于可靠性与选择性预测




Long-range context head

	

继续

	

高优先级，但必须对照 GeneCAD




Event-conditioned continuity

	

重点推进

	

新架构中最匹配已有错误




Structured hard-negative learning

	

条件推进

	

取决于 Gate C




Direct homology-assisted inference

	

条件推进

	

与之前失败的 adaptation 不同




Multi-isoform prediction

	

暂停

	

当前 primary transcript accuracy 尚未解决

对于正在进行的 insect replication，我会让它完成，但不再额外扩大规模，除非它能支持明确的论文主张。

八、两到三个月内最值得写什么论文？
8.1 不建议以目前的 T2 为主体直接投稿方法学论文

现有结果的主要问题不是 benchmark 工具数量不足，也不单纯是没有动物。

根本问题在于缺少一个具有外部应用价值的核心正结果：

整体 annotation accuracy 落后于多个竞争者；

Partial-label training 在模拟条件下有效，但在真实 annotation update 中没有超过 zero-shot；

Posterior confidence 虽然具有一定优势，却不能弥补整体结构准确率不足。

其中，真实 partial-label 更新结果对原始论文故事的破坏最大。因为用户真正关心的是利用不完整注释后，能否获得比不利用这些注释更好的模型。

模拟的 fill-background baseline 被人为构造的 false-negative labels 损害，并不能自动证明 marginalization 能够有效利用真实的不完整注释。

8.2 我推荐的论文主线

暂定标题：

Bridging the Context Gap in Genomic Language Models for Eukaryotic Gene Structure Prediction

如果 event-conditioned head 成功，也可以更聚焦：

Gene-Structure-Aware Long-Range Modeling of Short-Context Genomic Language Models

唯一核心 claim 应当是：

短窗口 gLM 即使结合全区域 exact structured decoding，仍可能缺乏长距离基因结构一致性所需的信息；通过面向基因结构事件的远距离信息交互，可以在不重新预训练 backbone 的情况下，改善长基因的完整重建，同时保留局部剪接精度。

这目前只是拟议 claim，需要后续实验验证。

论文不能把「长 context 有用」作为唯一结论，因为 GeneCAD 等已经覆盖了这一点。必须证明你们的结构感知方法相较普通 long-range head 有独立的收益。

8.3 最小论文级实验矩阵

Model

	

Backbone

	

Long-range head

	

Decoder




T2

	

PlantCAD2

	

无

	

原始 CRF




L1

	

PlantCAD2

	

Dilated TCN

	

原始 CRF




L2

	

PlantCAD2

	

Bidirectional Mamba2

	

原始 CRF




L3

	

PlantCAD2

	

Coarse Transformer

	

原始 CRF




L4

	

PlantCAD2

	

Event-conditioned head

	

原始 CRF




L5

	

第二个 gLM

	

最优 head

	

原始 CRF

所有 L1–L4 使用相同的训练集、feature cache、evaluation regions 和尽可能匹配的参数量、context、训练预算。

第二个 backbone 不必达到最强绝对 F1，只需要验证 proposed mechanism 不依赖 PlantCAD2。

外部 baseline 最少补齐：

类型

	

工具




最直接竞争者

	

GeneCAD




强 ab initio

	

Carbon-A、ANNEVO、Tiberius




无监督适配

	

Vipsania




历史及轻量基准

	

AUGUSTUS、Helixer




Evidence-assisted 上限

	

BRAKER3/4 或 GALBA

将 evidence-assisted 方法单独列为另一条 evaluation track，不与 pure ab initio 混合排名。

8.4 项目推进计划
建议的十周推进计划
第 3 周和第 6 周设置停止门槛，而不是默认完成所有训练。

时间

	

继续条件




第 1 周

	

确定主要错误是否具有可恢复的结构性空间




第 3 周

	

简单 long-range head 在 DEV 上产生可重复的 positive signal




第 6 周

	

Event-conditioned head 优于等 context 的普通 head




第 8 周

	

跨 backbone 或独立谱系验证成功




第 10 周

	

完成论文核心结果与误差分析

冻结 backbone、缓存 embeddings 后训练轻量级 head，是这个时间预算能够成立的关键。实际 GPU 成本仍取决于 embedding dimensions、缓存规模以及你们现有 CRF 的训练开销。

8.5 投稿级 Go / No-go 标准

我建议采用两级门槛，而不是把 Gate 的初步收益直接视为论文成功。

指标

	

最低方法论文门槛

	

强结果




≥10 kb gene recall 增益

	

+15 pp

	

+25 pp




20–50 kb recall 增益

	

+15 pp

	

+30 pp




Overall exact CDS-chain F1

	

+2 pp

	

+4 pp




相比 matched long-context head

	

长基因 recall +5 pp

	

长基因 recall +10 pp




短基因 F1 损失

	

≤1 pp

	

无明显损失




Fusion error rate 增加

	

≤1 pp

	

无明显增加




Backbone replication

	

2 个

	

2 个以上




Training seeds

	

最终模型至少 3 个

	

多 backbone、多 seed

需要在预先指定的独立物种上验证，而不是仅在现在已经反复分析的十物种 panel 上继续寻找最优配置。该 panel 可以保留为 development/diagnostic benchmark，但不能再毫无保留地称为新的 independent test。

同时，应核实 pretraining species overlap、supervised training overlap，以及不同 baseline 对 primary transcripts、stop codon 和 CDS filtering 的处理是否一致。

九、最终排序与 Continue / Pivot / Stop 决策
01

Event-conditioned long-range gene continuity

利用稀疏长距离结构事件交互，修复短窗口模型造成的完整基因断裂。

最推荐：机制明确、已有数据支持研究必要性、可复用现有 CRF。
02

Multi-resolution boundary-preserving representations

分离 nucleotide precision 与 gene-scale context。

针对两类主要错误：splitting 与 junction shifts。
03

Error-driven structured hard-negative training

利用已有 CRF 对 intact/split、correct/shifted 等合法结构进行 discriminative training。

计算成本低，但取决于 K-best oracle coverage。

Comparative gLM 从上一轮第二名降为储备方向。不是因为它没有科学价值，而是你们的现有结果暴露出更直接的问题，而且 comparative annotation 会引入新的数据、alignment、baseline 和评价体系，容易超出两到三个月的范围。

最终建议：Pivot，给予新主线最多三周的初始判死预算。

如果 Gate A/C 显示充分的可恢复空间，而且简单 long-range head 能够明显提高长基因 recall，就继续完成结构感知架构。

如果普通 long-range head 有效，但 event-conditioned 方法没有独立增益，则很可能只能得到一个与 GeneCAD 高度重合的增量工作，不应继续堆叠架构。

如果连长距离 head 都无法产生稳定的正结果，同时真实 partial-label training 仍无法超过 zero-shot，我建议停止将 T2 作为独立新注释器的论文项目。保留现有 CRF infrastructure，用于后续具有更明确生物学或算法价值的研究。

本轮判断的限制是：我没有检查你们的实际源码、训练日志、per-gene prediction records，也没有独立复算实验数据。因此，grammar expressibility、区域截断、6-bp pooling 和 stitching artefacts 都是待检验的机制假说，而不是已经确认的代码缺陷。以上门槛也属于研究决策建议。

但从现有证据来看，我认为你们现在最有价值的资产并不是 T2 的 annotation accuracy，而是能够冻结 representation、精确控制结构化推理，并对完整基因结构进行机制性干预的实验平台。这才是值得利用的差异化基础。

ChatGPT 可能会出错。请核查重要信息。
最新一条回复




高