# ChatGPT 第 3 轮回复（逐字页面文本）

Round 3：最终技术路线、代码资源与创新性审查
0. 最终裁决

本轮检索发现了三个此前两轮没有充分考虑的重要先例。其中，第一个尤其影响论文的 novelty claim。

新发现

	

对 T2 的影响




ReRanker / Evigan（2008） 已经实现 K-best gene model generation + protein/ortholog feature reranking，甚至明确借鉴了 ASR 的 N-best rescoring

	

不能声称首次提出 gene-structure K-best reranking




AUGUSTUS 已实现 MEA decoding，支持 posterior sampling、alternative transcripts 和 maximum expected accuracy

	

C2 是必要 baseline，但本身几乎没有算法创新性




NetStart 2.0（2025）及 The promise of AlphaFold for gene structure annotation（2026） 已经研究使用 protein-level deep learning 信息选择或评价 gene structures

	

C1 的创新边界必须进一步收窄

这些发现没有否定 C1 的实验价值，但显著改变了它的发表定位。
Springer Nature Link
+3

我的最终研究优先级为：

排名

	

方向

	

定位




1

	

C1：pLM K-best reranking

	

优先验证的科学假设




2

	

C3：Posterior-guided neighbour merge

	

与 C1 互补的 candidate-generation 方法




3

	

C6：Homology-guided partial-label masking

	

独立的 training-time homology 研究假设




条件性替补

	

C5：1-bp boundary feature patch

	

Pooling probe 强阳性时可以升至第二位




必做 baseline

	

C2、C4

	

不建议单独包装为创新




必做 evaluation

	

C8

	

支撑论文可信度，可能发展为独立 benchmark contribution




暂缓

	

C7

	

Gate B 和 distillability probe 均通过后再考虑

执行顺序不等于研究排名。 C2、C4 和 C5 的诊断应该比 C1 的大规模 GPU scoring 更早完成。

以下公开资料核查以 2026 年 11 月 25 日为时间界限。T2 实验数字来自你们提供的内部结果；评分、成本和新 GO/NO-GO thresholds 均属于本轮研究设计建议。

1. Repositories：哪些代码真正值得使用

这里区分三个概念：

Baseline：可以直接运行，用于比较准确率。

Component：可以复用其中的 scoring、sampling 或 projection 模块。

Reference：只能借鉴设计，不建议引入整个依赖体系。

维护状态采用能够核实的 release、commit、文档更新或 issue 日期；未能确认最新 commit 的，不将这些日期冒充为最后一次提交时间。

1.1 Protein plausibility scoring

项目及代码入口

	

Licence

	

已核实维护状态

	

对 T2 的用途




ReelProtein / GeneCAD

	

模型 Apache-2.0

	

GeneCAD v0.6.1，2026-10-19

	

直接复用 scorer；首批实验




reelGene

	

完整原始 pipeline licence 未核实

	

Plant Journal，2025

	

Protein、mRNA、transcript boundary QC 的方法参考




ESM-1v / ESM-2

	

MIT

	

2024-08-01 archived

	

复用 masked-marginal scoring




ProtTrans

	

Pretrained models：AFL-3.0

	

可核实活动至 2025 年，最后 commit 未核实

	

ProtT5 embeddings，ReelProtein 特征提取




PSAURON

	

MIT

	

v1.1.3，2026 年

	

必须加入的低成本对照




OMArk

	

当前 package 声明 GPL-3.0-or-later

	

2026 年仍有更新及 issues

	

Comparative scoring positive control，不属于纯 sequence-only




NetStart 2.0

	

未核实

	

正式论文，2025

	

Translation-start candidate scorer，方法参考

来源：官方代码、模型卡和发布记录。
huggingface.co
+7

PSAURON：此前明显低估了这个 baseline

PSAURON 不是大型 protein language model，而是使用超过 1,000 个动植物基因组数据训练的 temporal convolutional network（TCN），直接对 CDS 或 protein sequence 进行 plausibility scoring。其正式论文发表于 NAR Genomics and Bioinformatics，2025 年，DOI：10.1093/nargab/lqae189。
pmc.ncbi.nlm.nih.gov
+1

它对 T2 特别重要，因为能够回答：

C1 的收益究竟来自大型 protein-LM 学习的 evolutionary representation，还是普通 coding-sequence classifier 已经可以提供的 protein validity information？

因此，C1 的实验不能只有 CRF vs CRF+pLM。

Arm

	

Scoring feature

	

检验内容




P0

	

CRF logP、length、exon count

	

基础 ranking




P1

	

P0 + codon usage、amino-acid composition、low complexity

	

简单 biological features




P2

	

P1 + PSAURON

	

小型 protein/CDS classifier




P3

	

P1 + ReelProtein

	

Pretrained pLM representation + supervised classifier




P4

	

P1 + ESM local masked scoring

	

Frozen pLM likelihood




P5

	

P2 + 最佳 pLM scorer

	

pLM 是否在普通 protein classifier 之外仍有独立收益

如果 P2 已经达到 P3/P4 的效果，那么工程上应该优先选择 PSAURON，科学上则不能声称证明了大型 protein-LM 的独特价值。

ReelProtein：值得直接复用，不值得重新训练

原始 reelGene 论文使用 maize 的约 180 万 transcript models，结合 conserved gene structure、ProtTrans embeddings 和 XGBoost 进行质量评估。论文还报告，在 B73 v5 中，415 个具有多篇文献支持的 classical genes 中，有 412 个通过其功能性判别标准。
onlinelibrary.wiley.com
+1

但这是 gene validity classification，不是 fine-grained splice-boundary discrimination。

建议直接使用公开 LOCO ensemble 输出的连续 score，不使用默认 0.5 threshold 将其二值化，也不调用完整 GeneCAD refinement pipeline。

已核实的相关 GitHub issues

项目

	

Issue / 状态

	

对 T2 的启示




ESM

	

#21：长于 1,024 residues 的 embedding extraction

	

长蛋白需明确 chunking 策略




ESM-2

	

#628：长序列与显存限制

	

Whole-protein scoring 成本可能远高于预期




OMArk

	

#55：默认 classification 不适用时如何调整，检索快照显示 open

	

Conservation-based QC 存在物种与家族适用性问题




OMArk

	

#44：异常低的 clade-associated protein proportion，检索快照显示 open

	

远缘物种的 database placement 可能影响 QC




GeneCAD

	

Issue 页面未能成功读取

	

不声称没有相关 open issues




PSAURON

	

可读取的 issue 页面快照较旧

	

无法确认 2026-11-25 的全部 open issues




ProtTrans

	

Issues 列表可访问，未核实与本任务直接相关的具体 open issue

	

不将普通运行问题解释为研究缺口

GitHub
+4
1.2 MBR、K-best、FFBS 与 CRF

项目

	

Licence

	

已核实维护状态

	

建议




AUGUSTUS

	

Artistic-2.0

	

当前文档仍支持 posterior sampling、MEA

	

直接运行 MEA baseline




Torch-Struct

	

MIT

	

2020 年公开，存在多年未解决 issues；最后 commit 未核实

	

参考 K-max、sampling、semiring 实现




mbrs

	

MIT

	

2024 年公开；最后 commit 未核实

	

参考 MBR candidate-selection 实现




ZurichNLP/mbr

	

未核实

	

代码可访问；最后 commit 未核实

	

NMT MBR 实现参考




Evigan / ReRanker

	

未核实

	

2008 年论文可访问；现代可运行仓库未找到

	

必须引用的历史先例

AUGUSTUS 的官方运行文档明确描述 --mea=1、posterior sampling 和 alternative transcripts。Torch-Struct 则公开支持 partition function、marginals、sampling、K-max 和多种 semirings。
GitHub
+5

Torch-Struct 中两个长期 open issues 值得关注：

#115：Low memory implementations

#117：Instable learning with SemiMarkov CRF

这些问题支持一个工程判断：不要为了实现 MBR 而替换 T2 已经可用的 sparse exact CRF。 19,078-state grammar 不适合未经改造地放进通用 dense linear-chain CRF 实现。
GitHub

实际上，既然已经有 FFBS samples，第一版 MBR 只需处理 gene-event sets，完全不需要新的 CRF library。

1.3 Gene merging、fragment repair 与 filtering

项目

	

Licence

	

已核实版本或活动

	

可移植部分




GeneCAD

	

Apache-2.0，container metadata；指定 commit 的 LICENSE 尚需 checkout 核实

	

v0.6.1，2026-10-19

	

Hybrid decoding、fragment repair、protein scoring




FINDER

	

MIT

	

正式论文，2021；最后 commit 未核实

	

Incorrectly merged/split transcript correction




TSEBRA

	

Artistic-2.0

	

Releases 可访问；最近提交日期未核实

	

Transcript selection、single-exon filtering




ANNEVO

	

ANNEVO Non-Commercial License

	

v2.3.3，2026-08

	

Confidence-based stratified filtering




Tiberius

	

本轮未重新核实

	

v2.0.0，2026；multi-clade paper 已发表

	

Error taxonomy、boundary-aware objectives

GitHub
+6

ANNEVO 的 licence 需要特别注意：官方 README 明确说明它不采用 OSI-approved open-source licence，商业使用受到限制。可以研究并独立实现其 filtering 思路，但不应默认允许直接将代码合并到你们未来公开发行的软件中。
GitHub

ANNEVO 的几个公开 issues 也与本项目有关：

Issue

	

内容

	

意义




#2

	

Gymnosperm genome 表现不佳

	

Taxonomic generalisation 仍然存在实际问题




#22

	

Insecta training species

	

训练物种透明度关系到 benchmark 可信度




#25

	

不同版本模型兼容性

	

必须固定 weights 与 code version

这些在可访问的 issue 快照中被列为 open，但快照不保证反映查询当天的最终状态。
GitHub

1.4 Orthology-based annotation QC

项目

	

Licence

	

已核实维护状态

	

对 T2 的价值




OrthoFinder

	

GPL-3.0

	

v3.2；2026 Nature Methods 新论文

	

C6、C8 的首选 orthogroup 工具




PLAZA

	

数据及代码授权未完整核实

	

PLAZA 5.0 论文；官方资源仍在线

	

植物 gene families、synteny、orthology




TOGA2

	

MIT

	

v2.0.9 changelog；2026 preprint

	

高可信 exon/orthology projection 参考




GeMoMa

	

GPL-3.0

	

官方下载页 v1.9，2022；Jstacs 生态仍有活动

	

植物 intron conservation projection 的优先 baseline




OMArk

	

GPL-3.0-or-later，当前 package

	

2026 年

	

Proteome consistency、fragmented genes




BUSCO

	

MIT

	

v6.1.0

	

Conserved gene completeness，辅助 QC




miniprot

	

MIT

	

2025 年已有 v0.18 文档

	

Ortholog protein-to-genome projection

OrthoFinderLab/OrthoFinder · GitHub
+9

有三个值得重视的未解决问题：

项目

	

公开问题

	

影响




TOGA2

	

#40：Exon-level orthology

	

Gene-level orthology 不自动保证 exon-level correspondence




TOGA2

	

#28：Long distance model?

	

远缘物种使用需独立验证




OrthoFinder

	

Issues 中存在 v3.1.3 orthogroup 文件与 gene-tree ID 不一致报告

	

C8 必须核对 orthogroup membership 和 gene ID mapping

GitHub
+1

TOGA2 在 2026 年公开研究中的主要大规模验证对象是 vertebrates，不能直接假设其全部模型和参数都适合远缘植物。你们的 D1、D1b 更适合首先使用 GeMoMa、miniprot、protein-guided codon alignment，必要时再结合已经找到的 Brassicaceae Cactus HAL。

数据资源方面，Moderator 提供的 23-way Cactus HAL 与 gene-family dataset 值得优先利用；本轮未重新核实其完整文件清单及许可。

1.5 1-bp boundary feature patch

项目

	

Licence

	

已核实维护状态

	

推荐用途




PlantCAD / PlantCAD2

	

Apache-2.0

	

Cell Genomics，2026；公开 evaluation code

	

直接提取 pre-pooling features




SegmentNT

	

具体代码和 checkpoint licence 需分别核实

	

Nature Methods，2025

	

Single-nucleotide resolution segmentation 对照




Tiberius

	

本轮未核实

	

2026 multi-clade update

	

Boundary-role modelling 参考

PlantCAD2 本身具有 single-nucleotide resolution，且论文已经展示 donor、acceptor、start/stop junction 的 zero-shot likelihood 信息。SegmentNT 则使用 DNA foundation model 加 1D U-Net，将表示转换为 nucleotide-resolution segmentation。
GitHub
+3

因此，恢复 1-bp resolution 本身不是新思想。T2 特有的研究角度在于，只在合法 splice transitions 上使用 unpooled features，能否以极低的额外计算量修复 pooling-induced errors。

不需要另找 repository 实现这一点，现有 T2 就是最合适的实现环境。

2. Collision check：C1 到底还有多少创新空间？
2.1 最重要的新发现：ReRanker / Evigan，2008

Qian Liu、Koby Crammer、Fernando Pereira 和 David Roos 发表的：

Reranking candidate gene models with cross-species comparison for improved gene prediction，BMC Bioinformatics，2008。

这篇文章与当前 C1 的构思非常接近。

其方法使用 Evigan 整合多个 gene finders 的结果，在每个 locus 生成最多 100 个候选 gene models，并结合 ortholog protein similarity、splice-site conservation 和 signal peptide 等特征重新排序。

在 reranker 改变原始预测的 1,746 个果蝇 loci 中，正确预测数量由 252 增加到 500，即 14.4% 提高至 28.6%。这是发生 reranking change 的特定子集，不是 whole-genome F1 增益。
Springer Nature Link

更值得注意的是，作者在 Methods 前的论述中已经明确将其与 speech recognition 中使用 language model 对 K-best hypotheses 重新排序的方法联系起来。
Springer Nature Link

所以以下说法不能使用：

首次将 N-best rescoring 引入 gene annotation。

首次将 protein-level features 用于 competing gene models selection。

首次将 gene model generation 与 reranking 分离。

你们真正不同的是：Evigan 使用 target-specific comparative evidence，而 T2 可以仅使用 target DNA 及从候选 CDS 翻译出的 protein，通过 pretrained protein-LM 完成 scoring。

2.2 其他直接或间接竞争者

工作

	

Protein-level information

	

是否选择 competing structures

	

与 C1 的差异




ReRanker / Evigan，2008

	

Ortholog similarity、protein motifs

	

是，K-best

	

依赖外部 homolog，不使用 pLM




APPRIS，2013

	

Conserved protein structure/function features

	

是，principal isoform selection

	

输入为已有 transcripts，使用 comparative evidence




FINDER，2021

	

RNA-seq、protein alignments

	

是，整合及修正 gene models

	

Evidence-assisted pipeline




TSEBRA，2021

	

RNA/protein hints

	

是

	

选择多个 BRAKER prediction sets




OMArk，2024

	

OMAmer hierarchical orthologous groups

	

是，best isoform selection

	

使用外部 protein-family database




PSAURON，2025

	

Learned CDS/protein plausibility

	

主要为 annotation QC

	

未核实有 ab initio K-best selection 实验




reelGene，2025

	

ProtTrans + XGBoost、mRNA grammar

	

对多个 transcripts 评分

	

已非常接近 candidate plausibility scoring




NetStart 2.0，2025

	

ESM-2 + nucleotide context

	

是，translation initiation site selection

	

只解决 start site，不是完整 CDS chain




GeneCAD，2025 preprint / 2026 code

	

ReelProtein

	

Filtering 与 fragment refinement

	

最接近的现代 end-to-end annotator




AlphaFold annotation study，2026

	

Protein structure confidence

	

是，比较 alternative gene models

	

使用结构预测及辅助信息，非 FFBS reranking




Carbon-A，2026 preprint

	

AF3、Iso-Seq 等评估证据

	

未发现公开的 pLM K-best decoder

	

Protein-level evaluation 而非本方案的候选决策

主要来源：
academic.oup.com
+9

2.3 两项必须补充引用的 2025–2026 年工作

NetStart 2.0: prediction of eukaryotic translation initiation sites using a protein language model，BMC Bioinformatics，2025。

该方法使用 ESM-2 编码 translated transcript sequences，再与 nucleotide context 结合，预测 translation initiation sites。它已经证明了将 protein-level representation 用于 nucleotide-level boundary selection 这一方法范式。
pmc.ncbi.nlm.nih.gov

The promise of AlphaFold for gene structure annotation，Nucleic Acids Research，2026，DOI：10.1093/nar/gkag369。

这篇论文比较人工修订前后的 gene models，研究 AlphaFold3 structural confidence、Foldseek 和 InterPro 等信息能否识别更准确的结构。

其主要数据包括：

物种

	

Gene-model pairs




Toxoplasma gondii

	

444




Fusarium graminearum

	

317




Aspergillus fumigatus

	

461




合计

	

1,222

研究过滤了 protein sequence identity 不低于 80% 的 pairs，集中考察相对明显的 protein sequence differences。
oup.silverchair-cdn.com

这反而给 T2 留出了一个更具体的研究缺口： Protein-level scoring 能否区分仅存在 1–2 amino-acid differences 的 competing splice structures？

这是比识别明显 truncation 或 frameshift 更困难、也更适合你们 Gate C 数据的问题。

2.4 GeneCAD 是最直接的竞争风险
现有方法与 T2-C1 的创新边界
示意图突出各方法的主要流程差异，不代表完整软件实现。

经过本轮检索，我仍未找到明确发表或预印、同时满足以下所有条件的工作：

从 single-sequence ab initio predictor 的 structured posterior 中生成大量合法的完整 CDS-chain candidates；

不检索 target-specific homolog；

使用 frozen pLM 对这些竞争性 structures 进行细粒度 reranking；

证明其优于 MBR、普通 CRF-feature ranker 及小型 protein-plausibility classifier；

在严格跨物种、跨 gene-family benchmark 上评估 exact CDS-chain recovery。

但这只能称为本次检索未发现，不能作为绝对首创证明。

C1 的 collision risk 我评为较高。GeneCAD 团队已经具备 backbone、decoder 和 protein scorer，增加 alternative paths 并进行 reranking 是很自然的下一步。

如果 C1 有效，应该强调：

从结构不确定性中提取可修复错误，并量化 protein-level prior 对 fine-grained gene-structure decisions 的独立贡献。

而不是强调简单的工具组合 PlantCAD2 + CRF + ESM。

3. Cross-domain：三个经过验证的可迁移方法
3.1 ASR：Masked Language Model Scoring

Salazar et al., 2020，ACL：

Masked Language Model Scoring

论文使用 pretrained masked language model 对 ASR 与 NMT hypotheses 重新评分。

公开结果包括：

LibriSpeech 上相对 WER 降低最高约 30%；

Low-resource machine translation 相对强 baseline 最多提高 1.7 BLEU。

aclanthology.org

ASR

	

T2




Acoustic model

	

PlantCAD2 + CRF




N-best hypotheses

	

FFBS / K-best CDS chains




External language model

	

Frozen protein-LM




Word error

	

Exact gene structure error




Language plausibility

	

Protein plausibility

不同点是 ASR 的 external LM 与 candidate 处于同一个文字模态，而 T2 的 pLM 需要经过 CDS translation。

𝑆
(
𝑦
)
=
𝑆
C
R
F
(
𝑦
)
+
𝜆
𝑆
p
r
o
t
e
i
n
(
𝑇
(
𝑦
)
)
S(y)=S
CRF
	​

(y)+λS
protein
	​

(T(y))

其中 
𝑇
(
𝑦
)
T(y) 是 CDS translation。

Translation 是 many-to-one mapping，所以 ASR 中不存在的一个信息瓶颈，在 T2 中却十分重要：多个 genomic structures 可能对应完全相同的 protein。

**可迁移的经验：**优先做 post-hoc rescoring，而不是 shallow fusion 到 CRF 的每个 transition。pLM score 是全局、非局部且跨模态的，直接融入 exact DP 会破坏原有 factorisation，工程代价远高于 reranking。

3.2 NMT：Minimum Bayes Risk decoding

Freitag et al., TACL 2022：

High Quality Rather than High Model Probability: Minimum Bayes Risk Decoding with Neural Metrics。

在 newstest2021 En→De 实验中，使用 1,000 个 unbiased samples、BLEURT v0.1 作为 utility 的 MBR，相对 beam-4 baseline，将人工 MQM error score 从 2.030 降到 1.571；但 BLEU 从 34.3 降到 29.2。论文还发现，较弱的 candidate-generating model 未必能从 MBR 获益。
aclanthology.org

这对 T2 有两个直接启示：

第一，最大 posterior probability 不等于最优任务决策。第二，MBR utility 的选择可能改善一个指标、同时伤害另一个指标。

例如：

𝑈
(
𝑦
^
,
𝑦
)
=
𝐹
1
j
u
n
c
t
i
o
n
(
𝑦
^
,
𝑦
)
U(
y
^
	​

,y)=F1
junction
	​

(
y
^
	​

,y)

不等于：

𝑈
(
𝑦
^
,
𝑦
)
=
𝐹
1
e
x
a
c
t
 
C
D
S
(
𝑦
^
,
𝑦
)
U(
y
^
	​

,y)=F1
exact CDS
	​

(
y
^
	​

,y)

在只允许每个 locus 选择一条 gene chain 的特殊情况下，如果 utility 是 exact-match indicator：

𝑈
(
𝑦
^
,
𝑦
)
=
1
[
𝑦
^
=
𝑦
]
U(
y
^
	​

,y)=1[
y
^
	​

=y]

那么 MBR 就退化为 gene-chain MAP。它不必然优于 gene-chain MAP。

它可能优于 T2 当前的 whole-window Viterbi，是因为后者优化整条 state path，而不是独立 gene-event probability。

还有一个必须修正的 implementation detail：

对 FFBS samples 计算 MBR 时，不能去重后给所有 unique candidates 相同权重。

正确做法是：

𝑦
^
=
arg
⁡
max
⁡
𝑦
∈
𝐶
1
64
∑
𝑖
=
1
64
𝑈
(
𝑦
,
𝑦
𝑖
)
y
^
	​

=arg
y∈C
max
	​

64
1
	​

i=1
∑
64
	​

U(y,y
i
	​

)

Candidate set 
𝐶
C 可以去重，但用于期望计算的 posterior samples 必须保留 frequency。否则会过度赋权给低 posterior alternatives。

如果改用真正的 deterministic K-best paths，则应使用各路径 posterior weights，并报告 truncated probability mass；不能将二者混用。

3.3 NER：Partial annotations 与 biased missing labels

Effland & Collins, TACL 2021：

Partially Supervised Named Entity Recognition via the Expected Entity Ratio Loss。

在仅有 1,000 条 biased annotations 的实验中，该工作在七个 datasets 上，平均较两种此前方法提高 12.7 和 2.3 F1 points。
aclanthology.org

另一个更直接的数学先例是：

Greenberg et al., EMNLP 2018：

Marginal Likelihood Training of BiLSTM-CRF for Biomedical Named Entity Recognition from Disjoint Label Sets。

该工作利用 CRF marginal likelihood 处理不完整监督。
aclanthology.org

Partial NER

	

T2-C6




未标注的 entity

	

缺失或错误的 exon/boundary




Unknown tags

	

UNKNOWN genomic positions




Compatible label paths

	

Compatible gene-grammar paths




Marginal likelihood

	

T2 exact partial-label partition




Biased missingness

	

Orthology/MMLR-dependent masking

最重要的区别是：C6 并不是普通的 missing-at-random labels，而是专门 mask 某些与 ortholog 不一致的位置。

这会造成 missing-not-at-random（MNAR）问题：真正发生 lineage-specific exon innovation 的基因也可能被优先标为 UNKNOWN。

因此，random masking baseline 不够。必须额外设置同 species、gene length、exon count、boundary type、MMLR 和 repeat content 匹配的 masking control。

否则，即使 C6 有增益，也无法区分收益来自 homology-based error detection，还是来自简单的 difficult-example removal。

4. 对四个分歧的最终裁决
(a) Gate B NO-GO 后是否取消 C6？

不同意取消。支持 Moderator 的判断，但增加独立的 label-quality gate。

Gate B 和 C6 的信息结构根本不同。

	

Gate B

	

C6




作用对象

	

Target prediction

	

Source training annotation




使用的信息

	

Protein alignment hints

	

Orthology disagreement




操作

	

增加 inference potential

	

移除不可靠监督




主要问题

	

Homology 是否有额外预测价值

	

Training labels 是否存在可识别噪声




错误风险

	

Incorrect alignment hints

	

错误删除真实 evolutionary divergence

Gate B NO-GO 可能来自 remote homolog 的 projection difficulty，或者当前 hint integration 较弱。这不能证明 10-species training annotations 足够准确。

但 C6 不应该无条件进入训练。

建议先盲审约 200 个 orthology-flagged boundaries 与 matched controls，并使用尽量独立的 full-length transcript、splice-junction evidence 或人工 curated annotations 判定。

C6 audit GO： orthology masking 相对 MMLR-only matched controls 的 confirmed annotation-error enrichment 至少达到 2 倍。

不满足则取消 C6，无论 Gate B 是否 GO。

(b) pLM reranking 使用哪个 threshold？

采用 Moderator 的方案，并提高 baseline 的完整性。

我选择以下双重门槛：

Endpoint

	

固定门槛




Primary scientific endpoint

	

相对 strongest non-pLM reranker，median paired F1 gain ≥1.0 pt，95% bootstrap CI lower bound >0




Engineering endpoint

	

相对 Viterbi + 同等 acceptance policy，median paired F1 gain ≥2.0 pts




Robustness guardrail

	

至少 7/10 species 增益非负

这里 strongest non-pLM reranker 应包括：

𝐵
∗
=
Best
⁡
𝐷
𝐸
𝑉
(
M
B
R
,
l
o
g
i
s
t
i
c
,
l
o
g
i
s
t
i
c
+
P
S
A
U
R
O
N
)
B
∗
=Best
DEV
	​

(MBR,logistic,logistic+PSAURON)

必须在 DEV 上选择 baseline，而不是到 TEST 上逐物种挑选表现最好的方法。

选择 +1.0 而非 +1.5 的原因：C1 的研究问题是 pLM 是否存在独立增量价值，而不是整个 reranking pipeline 能提高多少。

如果已有 MBR 提高 1.5 pts、pLM 再提高 1.1 pts，并且在独立物种上稳定成立，这完全值得继续研究。没有必要因为单个模块未达到 +1.5 而将其判死。

不过，达到 GO 阈值只意味着值得继续，不意味着已经足以支撑一篇 Q1 方法论文。

(c) Scored merge 的 fusion guardrail 用 count 还是 F1-equivalent loss？

选择 F1-equivalent loss 作为主要 guardrail，同时报告绝对 counts。

固定 count ≤25 有两个问题：

不同物种的 genome size 与 gene count 不同。

不同 fusion event 损坏的 reference gene 数量可能不同。

对于当前固定 panel，25 仍可以作为工程监控值，但不能作为跨数据集适用的主要判定标准。

具体定义：

𝐿
f
u
s
i
o
n
=
𝐹
1
(
merged output with false fusions reverted
)
−
𝐹
1
(
actual merged output
)
L
fusion
	​

=F1(merged output with false fusions reverted)−F1(actual merged output)

这里回退只用于评估诊断，不能用于真实推理。

建议采用：

指标

	

门槛




Median paired net F1 gain

	

≥1.0 pt




Fusion-induced F1 loss

	

≤0.5 pt




Accepted merge precision

	

≥80%




Absolute fusion counts

	

每物种报告，保留 baseline 8 与候选 ≤25 的工程参考

同时，必须修改目前的 merge hypothesis。

𝑃
(
no intergenic in gap
)
P(no intergenic in gap) 较高，不一定意味着存在正确的单基因连接。应当明确约束两个候选的 CDS anchors，并比较：

log
⁡
𝑍
o
n
e
 
g
e
n
e
−
log
⁡
𝑍
t
w
o
 
g
e
n
e
s
logZ
one gene
	​

−logZ
two genes
	​


注意比较的 partition functions 必须来自同一 genomic interval、相同 boundary conditions 和明确的互斥 hypotheses。

(d) D0 能否以 T2 相对 ANNEVO 的 recall gap 证明 family memory？

接受 corrected D0 作为 diagnostic；反对将结果直接命名为 family memory。

定义：

𝐺
𝑚
=
𝑅
𝑚
,
h
i
g
h
 
h
o
m
o
l
o
g
−
𝑅
𝑚
,
n
o
 
d
e
t
e
c
t
a
b
l
e
 
h
o
m
o
l
o
g
G
m
	​

=R
m,high homolog
	​

−R
m,no detectable homolog
	​

𝐷
=
𝐺
T
2
−
𝐺
A
N
N
E
V
O
D=G
T2
	​

−G
ANNEVO
	​


Moderator 提出的 +8 与 +3 pts 可以作为 operational thresholds，但解释需要改变。

D0 结果

	

合理解释

	

不允许的推论




D ≥8 pts，CI 支持明显正差异

	

T2 对 training-family similarity 存在更强的 accuracy dependence

	

已证明 family memorisation




D 在 3–8 pts

	

可能存在 architecture-或 training-specific dependence

	

已识别明确机制




D 的绝对值 ≤3 pts，且 equivalence CI 足够窄

	

未发现有实际意义的差异

	

已证明没有 family knowledge transfer




D 显著为负

	

ANNEVO 可能更依赖 conserved structures，或有其他混淆因素

	

T2 已彻底消除 family bias

只 matching CDS length 和 exon count 仍不够。至少还要控制 species、genomic span、GC、repeat content、intron length 和 reference quality。

另外，ANNEVO 与 T2 的 training corpora 并不相同。基于 Arabidopsis/rice 定义的 seen-family，不能直接解释为 ANNEVO 自己的 seen-family。

真正的 causal family exposure 实验属于 C8：在保持 supervised training budget、species composition 和 gene complexity 相近的条件下，随机指定 orthogroups 进入 family-seen 或 family-held-out split，再测试同一 predictor。

D0 是廉价 diagnostic；C8 才是更接近 family memorisation 的验证。

5. C1–C8 最终评分

所有评分均为本轮决策分析，不是 empirical performance。

Novelty：5 = 创新程度最高。

Falsifiability：5 = 最容易设计决定性实验。

Data：5 = 所需数据基本已有。

Cost：5 = 最便宜。

Collision：5 = 与现有工作直接重叠风险最低。

5.1 综合评分表

Candidate

	

Novelty

	

Falsifiability

	

Data

	

Cost

	

Collision

	

Total /25




C1 pLM reranking

	

3

	

5

	

5

	

4

	

2

	

19




C2 MBR / FFBS

	

1

	

5

	

5

	

5

	

1

	

17




C3 Scored merge

	

3

	

5

	

5

	

4

	

2

	

19




C4 Stratified acceptance

	

1

	

5

	

5

	

5

	

1

	

17




C5 1-bp boundary patch

	

2

	

5

	

5

	

4

	

3

	

19




C6 Homology masking

	

4

	

4

	

4

	

3

	

4

	

19




C7 Labelled distillation

	

3

	

3

	

4

	

3

	

3

	

16




C8 Crossed evaluation

	

4

	

4

	

4

	

3

	

4

	

19

候选方向的五维评分
每项满分 5 分。分数越高越有利；总分不是最终排序的唯一依据。

C2、C4 的综合得分不低，但主要来自低成本、数据完备及易证伪，而不是研究新颖性。C8 则具有不同的产出形式：即使没有构建更准确的 predictor，也有可能产生有价值的 benchmark。

我没有单纯按 Total 排名，因为对你们而言，直接的 Gate evidence 和成为独立研究贡献的潜力比简单加权总分更重要。

5.2 最终 Top 1：C1 — Protein-aware structured posterior reranking

核心问题： 已预训练的 protein sequence knowledge 能否修复 DNA-only gene predictor 的合法结构选择错误？

建议模型：

𝑆
(
𝑦
)
=
𝛼
log
⁡
𝑃
C
R
F
(
𝑦
∣
𝑥
)
+
𝛽
𝑇
𝑓
s
i
m
p
l
e
(
𝑦
)
+
𝛾
𝑠
p
L
M
(
𝑇
(
𝑦
)
)
S(y)=αlogP
CRF
	​

(y∣x)+β
T
f
simple
	​

(y)+γs
pLM
	​

(T(y))

实验中必须加入以下区别：

Candidate error

	

最合适 scorer




1–2 amino-acid substitutions

	

ESM masked marginal




Short insertion/deletion

	

Aligned local pseudo-log-likelihood




Missed exon

	

Local + global protein score




Truncation

	

ReelProtein、PSAURON




Identical protein

	

pLM 不具备直接区分能力

特别提醒，ESM 官方 variant-scoring script 主要面向 amino-acid substitution。不同长度候选不能简单地将两个 masked-marginal scores 相减，当作 calibrated indel likelihood。

建议对 indel candidates 使用 alignment-anchored windows、双向局部 PLL、单独长度项，并与 length-only controls 比较。

决策项

	

建议




Hard GO

	

相对 DEV 选定的 strongest non-pLM ranker，median paired F1 ≥+1.0，95% CI lower bound >0




Engineering guardrail

	

相对 Viterbi ≥+2.0，至少 7/10 species 非负




NO-GO

	

不满足上述预注册标准，则不扩大 pLM 投入




初始成本

	

约 2–8 GPU-hours，先做分层 loci




Whole-genome 成本

	

必须实际 profiling，不能由局部实验直接外推




Collision risk

	

高，尤其 GeneCAD、reelGene、NetStart 团队

5.3 最终 Top 2：C3 — Posterior-guided merge proposals

核心问题： Gene splitting 能否通过主动生成并比较结构 hypotheses 来修复，而无需扩展 encoder context？

建议使用以下四臂：

Arm

	

方法




M0

	

Fixed gap-distance threshold




M1

	

Gap distance + local emission margin




M2

	

CRF constrained partition-ratio scoring




M3

	

M2 + frozen protein plausibility veto

关键是 M2/M3 不仅需要判断是否 merge，还必须重新生成 merged CDS chain。

决策项

	

建议




Hard GO

	

Median paired F1 ≥+1.0 over strongest simple merger




Fusion guardrail

	

Fusion-induced F1 loss ≤0.5 pt，accepted merge precision ≥80%




NO-GO

	

不满足上述标准，停止扩大 merger 搜索空间




初始成本

	

CPU/cached DP 为主，约 1–3 人日




Collision risk

	

中高，GeneCAD hybrid decoder 已很接近

Gate A1 的 +3.72 不应该视为可实现的收益预测。它是依赖 reference span 的 oracle intervention，而且该 intervention 同时产生了额外 fusion errors。

因此实际 M2/M3 的收益只能由独立实验确定。

5.4 最终 Top 3：C6 — Homology-guided uncertainty masking

核心问题： 2→10 supervised species scaling 的失败是否由新增 annotation noise 抵消了 phylogenetic diversity？

Arm

	

Training supervision




L0

	

原始 2-species labels




L1

	

原始 10-species labels




L2

	

Matched random partial masking




L3

	

MMLR-only masking




L4

	

Orthology-only masking




L5

	

MMLR + orthology masking

所有 10-species arms 必须匹配 training steps、sampling policy、masking ratio 和 initial checkpoint。尤其不要同时改变 species weights 和 masking policy。

决策项

	

建议




前置 GO

	

Orthology flag 的真实 annotation-error enrichment ≥2× matched MMLR control




Hard GO

	

相对原始 2-species T2，median paired F1 ≥+1.5，且相对最佳 non-orthology masking arm ≥+0.75




Guardrail

	

No-detectable-homolog gene recall 下降不超过 1 pt




NO-GO

	

未通过 label audit，或训练结果未达到上述标准




成本

	

主要为 orthology preprocessing 和多臂重训；GPU 成本取决于现有单次训练吞吐




Collision risk

	

中低，区别在 orthology-guided uncertainty + exact marginalisation

C6 仍然是我认为最有机会形成独立 training-time homology scientific claim 的方向。

不过，如果 C5 pooling probe 出现强阳性，应该优先把 GPU 资源投入 C5，而非立刻完成 C6 的全部 training arms。

6. 其余五个方向如何处理？

Candidate

	

最小实验

	

建议门槛

	

最终定位




C2

	

FFBS frequency、gene-event posterior、junction MBR

	

≥+1.0 F1 over Viterbi

	

必做 baseline




C4

	

Global threshold vs short/single-exon thresholds

	

≥+0.75 F1 over global threshold

	

必做工程优化




C5

	

Frozen pre-/post-pooling matched splice probe

	

Pairwise accuracy ≥+5 pts over pooled+DNA control

	

强阳性后做 boundary patch




C7

	

Labelled teacher probe，随后小型 distillation

	

Teacher ≥+3 F1，probe 优于简单 uncertainty features ≥0.05 AUROC

	

条件性保留




C8

	

Species × family crossed split

	

在控制难度后发现 ≥5 pts 可重复的 family-exposure effect

	

Benchmark contribution

其中 C8 的门槛用于判断是否值得扩大成独立 benchmark 项目，不意味着没有显著 family effect 就没有发表价值。设计严谨且具有足够统计效能的 negative result 也可能很重要。

C2 最容易实现，但不能仅用 junction-F1 medoid。至少比较：

Sampled full-chain MAP；

Exact gene-event posterior；

Junction-level MBR；

Gene-event expected utility。

注意对 genome-scale prediction 进行 global compatibility resolution，避免将多个互斥 candidates 同时输出。

7. 最廉价 diagnostics 的执行顺序
7.1 第一批：不等待 Gate B
1

Protein observability audit

CPU · 直接使用 Gate C candidates

识别完全相同 protein、局部差异、indel、truncation，计算 pLM 的可区分范围。

2

MBR / exact gene-event posterior

CPU · 与第 1 项并行

测试当前收益有多少可以通过正确的 decision rule 获得，无需任何新模型。

3

Pooling probe

Cached features 或少量 GPU · 独立于前两项

检验 6-bp pooling 是否实际造成 local splice discrimination failure。

4

Stratified threshold

CPU · 与 MBR 共同确定强 baseline

避免把单纯删除 false-positive genes 的效果归因于 protein-LM。

5

PSAURON / ReelProtein / ESM probe

少量 GPU · 依赖第 1 项的数据整理

比较 true candidate 与实际竞争者，随后测试相对 MBR 的增量收益。

7.2 Observability audit：需要比 identical-protein fraction 更精确

假设某个 locus 有：

True chain 
𝑦
∗
y
∗
；

Baseline chain 
𝑦
0
y
0
	​

；

Candidate list 
𝐶
C；

Protein equivalence class：

𝐸
(
𝑦
)
=
{
𝑧
∈
𝐶
:
𝑇
(
𝑧
)
=
𝑇
(
𝑦
)
}
E(y)={z∈C:T(z)=T(y)}

应同时计算四个比例：

Diagnostic

	

含义




Truth–Viterbi protein identity

	

pLM 无法直接区分正确结构与当前输出的比例




Truth protein uniqueness

	

正确结构是否具有唯一 protein sequence




Within-protein-class rank

	

即使 protein class 选对了，DNA scorer 能否选对 exact chain




Protein-class oracle recovery

	

假设完美选中正确 protein class，保留当前 DNA tie-break 后可以恢复多少结构

第四项最有价值，因为它直接估计 protein-only signal 在你们实际 scoring architecture 中的乐观上界。

第一项不能直接作为严格的最终增益上界：即使 truth 与 Viterbi 翻译相同，pLM 仍可能先排除其他 protein classes，后续 MBR 或 DNA tie-breaking 仍可能改变决定。

7.3 Pooling probe：防止设计出一个虚假的阳性结果

Moderator 已确认 T2 raw-DNA convolution 仍能看到 token 内部位置，因此不能把 pooled representation 等同于完全没有 single-base resolution。

建议使用真正合法且有竞争性的 splice motifs，不要生成随机 ±1/2 nt 位置再让模型区分 GT/AG 与非法 motifs。

示意序列中的两个 GT 为同一 pooled token 内的 competing donor motifs。

必须比较三种 arms：

Arm

	

Feature




B0

	

Pooled embedding + raw-DNA convolution




B1

	

B0 + token-offset embedding 或相同维度的 pooled projection




B2

	

B0 + unpooled 1-bp PlantCAD2 feature

确保参数规模、训练数据、motif 类型和 boundary difficulty 匹配。

若 B2 相对 B1 的真实 competing-junction pairwise accuracy 提高至少 5 pts，才允许开发正式 patch。

Patch 可以直接修改 splice transition potential：

𝜙
s
p
l
i
c
e
(
𝑡
)
=
𝜙
o
l
d
(
𝑡
)
+
𝑤
⊤
ℎ
𝑡
1
𝑏
𝑝
ϕ
splice
	​

(t)=ϕ
old
	​

(t)+w
⊤
h
t
1bp
	​


对于合法 donor/acceptor transitions 增加 local feature score，不需要改变 state count、DP topology 或 encoder window size。

后续正式 patch 的 GO 建议为 whole-genome exact CDS-chain F1 至少提高 1.0 pt，并证明效果集中在 pooling probe 预测的错误类别。

7.4 D0、D1、D1b 与 teacher probe

Diagnostic

	

顺序

	

依赖关系

	

决策价值




D0 corrected

	

第二批，可并行

	

Protein search + predictions

	

描述 family-associated difficulty




D1

	

第二批

	

1:1 orthologs、codon alignment

	

测量 intron-position/phase conservation




D1b

	

D1 后

	

Gate C competing candidates

	

检验 orthology 能否选择正确结构




Source label-noise audit

	

可与 D1 并行

	

10-species annotations、独立 evidence

	

决定 C6




Teacher distillability

	

最后

	

Gate B 至少 middle + source teacher positive

	

决定 C7

D1b 比 D1 更有价值。

如果 90% 的 introns 高度 conserved，但这些 conserved genes 恰好都是 T2 已正确预测的，那么对 T2 remaining errors 的帮助可能接近零。

所以 D1b 应主要报告：

𝑃
(
𝐻
 supports truth
∣
T2 wrong, truth in candidate list
)
P(H supports truth∣T2 wrong, truth in candidate list)

同时测量当前正确结构被 ortholog projection 错误反对的概率。

建议 D1b GO：在可比较的 competing structures 中，orthology score 的 pairwise accuracy ≥65%，且相对 CRF-feature baseline 的独立增益明显为正。还应将无法投影的 genes 纳入 coverage denominator，避免只报告最容易的 1:1 orthologs。

Teacher distillability probe 也需要比前一轮更严格。仅预测 teacher 是否能纠正错误，不代表 student 能预测应该如何纠正错误。

应区分：

能否预测哪里需要 teacher help；

能否在多个 competing structures 中复现 teacher 的 correction direction。

只有第二项成功，才真正支持 C7。

8. 哪一个结果最可能改变整个计划？

我的选择不是 D0、Gate B，也不是 identical-protein fraction，而是：

在固定候选空间和最强 DNA-only baseline 下，protein plausibility 是否具有独立、可迁移的 ranking signal？

可以将 Gate C 的错误进一步分解：

Gate C：从候选覆盖到可实现收益

Viterbi 已正确

56.4%

List@64 coverage 的表面增量

11.9 pts

List@64 未覆盖

31.7%

基于内部 Gate C 的两个汇总值绘制。这里假设 candidate list 包含 Viterbi path；若原始 FFBS list 未强制纳入 Viterbi，应重新计算真实集合分解。
pLM 局部净收益敏感性分析
用 Gate C 的 +11.8 pts 作为假定 recovery pool，观察 protein observability、实际 rescue rate 与 regression risk 的影响。
可被 protein score 区分的 recoverable cases

70%

上述 cases 的实际修复比例

40%

原本正确的 cases 被破坏的比例

2.0%

局部 exact-chain accuracy 净增益
+2.18 pts
情景局部 accuracy
58.58%
简化的条件情景计算，不是 whole-genome F1 预测，也未纳入 MBR 已经修复的错误、false-positive loci 或 merge proposals。

这个计算说明为什么 regression cases 必须纳入实验。即使某个 scorer 在 recoverable subset 上效果不错，只要它破坏少量原本正确的 predictions，最终净收益就会大幅减少。

不同诊断结果将这样改变路线：

关键结果

	

后续决策




pLM 显著超过 PSAURON/MBR

	

C1 成为主要研究方向




PSAURON 与 pLM 表现相同

	

工程保留简单 scorer，放弃 pLM-specific novelty claim




MBR 已经恢复绝大多数可恢复错误

	

pLM 降级，重点做 candidate generation




Protein-identical classes 占主导且 class oracle ceiling 很低

	

C1 提前终止，C5 上调




Pooling probe 强阳性

	

C5 升至第二，甚至第一优先级




C1/C5 均失败

	

C3 + C6 成为剩余主要路线




C6 label audit 阴性

	

不再为 training-time homology 强行重训

9. 对 Round 2 数字和文献结论的最终修正

说法

	

最终核查




Contact-Distil +13.3%

	

接受 Moderator 修正：low-MSA contact-map prediction，而非完整结构准确率或纯单序列 student




Tiberius multi-clade 正式发表

	

正确，Scientific Reports 2026，DOI




PlantCAD2 正式发表

	

正确，Cell Genomics 2026，DOI




ANNEVO 正式发表

	

正确，Nature Methods 2026，DOI




PhyloGPN 为 RECOMB 2025

	

接受，不能当成只有未审阅 preprint




GeneCAD 平均提升约 9% transcript F1

	

论文确实报告 8–10% 的平均改善，但不能直接认定为 +9 absolute percentage points，或归因于 MMLR




PSAURON 是 protein-LM

	

不准确。 它是 learned protein/CDS plausibility classifier，应成为 pLM 的非大型-LM 对照




ReelProtein LOCO 保证 family holdout

	

不成立。 Chromosome holdout 不等于 family holdout




MBR gene decoding 是新的方法

	

不成立。 AUGUSTUS 已有 MEA




K-best gene model reranking 是新想法

	

不成立。 Evigan/ReRanker 2008 已经实现




Protein-level learning 用于 nucleotide-level boundary prediction 尚未出现

	

不成立。 NetStart 2.0 已有直接先例




Protein-level plausibility 与 alternative gene models 的比较尚未研究

	

不成立。 2026 AlphaFold annotation study 已经涉及




Gate C +11.8 是全基因组 F1 oracle ceiling

	

不成立。 是指定局部实验的 candidate coverage gain




Gate A1 +3.72 是所有 merge 方法的严格上界

	

不成立，只是特定 oracle intervention 的结果




D0 能直接证明 family memory

	

不成立，最多支持有控制的 association

相关公开证据：
nature.com
+9

还有一个极小的数字一致性问题：68.3−56.4 按已展示数字相减是 11.9，而不是 11.8。这可能只是未经四舍五入的数据或 paired estimator 与汇总值不同造成的，不应自行更改你们正式结果，但建议在最终 manuscript 中交代统计口径。

10. Final convergence：建议冻结的执行协议
Stage 0：建立真正的 baseline

先完成 C2、C4，以及尚未完成的 GeneCAD 同 panel benchmark。任何后续模块都不允许只与原始 T2 55.05 比较，而忽略 frozen-threshold T2 56.12 或更强的 MBR baseline。

Stage 1：局部诊断，不进行 backbone retraining

Protein observability、pooling probe、PSAURON/ReelProtein/ESM scoring，使用已有 Gate C 数据和 source-labelled validation。

这里最需要避免的是只在 truth-in-list、Viterbi-wrong 的 loci 上报告性能。正式结果必须涵盖 TP、FP、不可恢复错误以及本来正确但被改坏的 predictions。

Stage 2：完整 candidate-decision pipeline
C5 在通过 pooling gate 后才修改 boundary potentials。C6 是独立的 source-training intervention，不是本推理流程的必要组成部分。
Stage 3：Training-time homology 只保留两条受限路线

C6 不受 Gate B 控制，但受独立 annotation-noise audit 控制。

C7 必须同时满足 Gate B 至少 middle、labelled source teacher 有实质增益、correction-direction distillability probe 阳性，才允许投入训练。

Ortholog consistency、orthogroup continued pre-training、unlabelled target distillation 维持 NO-GO。

Stage 4：C8 作为最终发表验证

现有十个植物物种已经参与多轮技术选择，应当视为 locked regression panel，而非完全未接触的最终测试集。

最终 benchmark 应包含：

	

Family seen in supervised training

	

Family held out




Species seen

	

Within-species generalisation

	

Family generalisation




Species held out

	

Cross-species transfer

	

Cross-species + cross-family transfer

还应 separately audit PlantCAD2 和 protein-LM 的 pretraining exposure。否则最多可以声称 supervised family-disjoint generalisation，不能声称完全不存在 foundation-model sequence exposure。

这可能是整个研究最有价值的评价贡献之一，特别是在不同 annotators 对 training species 和 family exposure 的披露标准尚不统一的情况下。

11. 最终判断：是否足以形成 Q1 方法论文？

最终实验结果

	

研究价值判断




C2+C4 提高 1–2 F1

	

有用的工程优化，独立方法 novelty 不足




C1 超过 Viterbi，但不超过 PSAURON/MBR

	

Protein-informed pipeline 有工程价值，pLM 创新不足




C1 明显超过最强 controls，并修复 fine-grained splice errors

	

有独立研究价值




C1+C3 跨物种稳定改善 exact-chain F1，且解释 selection/generation failures

	

较完整的方法论文主线




C5 证实 pooling bottleneck 并稳定修复

	

有意义的 architecture diagnostic 与修正模块




C6 将 10-species scaling 的失败反转，且超过 matched masking controls

	

独立 training-time homology 科学结果




C8 发现现有 annotators 的显著 family-exposure dependence，并提供可复用 benchmark

	

有潜力形成独立 evaluation paper




所有方法收益均低于 1 F1

	

不建议将多个弱改进拼装成方法创新

我不会再把 C1 描述为一个全新的 annotation paradigm。2008 年的 ReRanker、AUGUSTUS MEA、2025 年的 reelGene/NetStart，以及 2026 年的 AlphaFold gene-structure assessment 已经覆盖了相当多的概念基础。

但如果你们可以证明以下三个命题，论文仍然具有清晰的科学贡献：

现代 ab initio gene predictor 的部分残余错误并非缺少正确候选，而是结构决策错误。

Frozen protein-LM 在不检索 target-specific homolog 的情况下，能够提供超越 CRF posterior、普通 coding classifier 和简单 biological features 的细粒度结构信息。

Candidate generation 与 candidate selection 的分离，在跨物种、跨家族条件下可以稳定提高 exact gene-structure annotation。

这比单纯提出一个 homology-aware PlantCAD2 更值得研究，也比简单借用 GeneCAD 的 protein filtering 更具有可证伪性。

**本轮限制：**部分 repository 的最后 commit、完整 licences 和实时 open-issue 状态未能核实，表中已注明；没有执行这些外部工具，也没有独立复现 T2 或读取新的 Gate B 结果。Novelty 判断基于本轮检索到的公开工作，不构成对未发表研究的排除。所有 GO/NO-GO 阈值及预算均为建议冻结的决策标准。

最终建议：优先完成 C2+C4 baseline、protein observability audit 和 C5 pooling probe；随后用 PSAURON、ReelProtein 和 ESM 完成 C1 的决定性实验。C3 并行开发，C6 独立进行 label-noise audit。除此之外，暂时不再开展任何大规模 homology-aware training。