# ChatGPT 第 2 轮回复（页面抽取，含提示原文）

Round 2 (cross-review). Below are the core points of the two OTHER independent reports on the same question you just answered. Please: 1. For each point, say agree / disagree with reasons. 2. Point out factual errors in them (with sources). 3. Admit what your own report missed. 4. Give your updated top-3 ranking. 5. List the 3 open questions that would most change the direction, and the cheapest experiment that answers each. Answer in Simplified Chinese (keep English terms). Be direct; no clarifying questions. Do not redo a full research report.  [Report Y] Ranking: (1) "TTT-SemiCRF": cross-layer (AttnRes-style) feature fusion + end-to-end semi-Markov CRF with explicit exon/intron duration distributions + unsupervised test-time LoRA fine-tuning on the target genome (masked-nucleotide + boundary-posterior self-consistency); hypothesis: first-order transitions imply geometric durations that cannot fit long introns, top-layer-only features lose boundary information, and fixed training cannot adapt to target codon/GC bias; threshold: >=5 pp gene F1 over Vipsania (--finetune) and Carbon-A on non-arthropod invertebrates, >=3 pp over first-order CRF ablation. (2) Double-strand coupled CRF + whole-gene K-best structured minimum-risk / preference training + posterior calibration (AUROC >=0.91, beating Carbon-A's 0.876). (3) Boundary-preserving dynamic-compression adapter + K-best isoform / UTR / lncRNA joint decoding. Not worth: MoE, pretraining a new 1-Mb backbone, per-base classification without grammar, chasing 1-2 pp on RefSeq CDS leaderboards, static distillation.  [Report Z] Verdict: "LoRA gLM + full-gene-grammar CRF" is no longer a new architecture (GeneCAD, PlantGeneAnn, Carbon-A, NTv3, OrionGeno). Only long context and RC test-time augmentation have direct evidence (GENATATORs: 4 kb -> longer context ~1.6-2x; RC TTA ~1.5x), but Carbon-A 8k->16k tokens only raised human chr1 gene F1 0.792->0.805. Argues long-gene splitting is mainly intergenic-vs-intron local ambiguity and geometric duration mis-modelling, not backbone context. Ranking: (1) Multi-genome joint decoding "comparative gLM": feed homologous windows from 2-8 related unannotated genomes at inference (axial/cross attention) + cross-species consistency potentials in the CRF; >=5 pp gene F1 on non-mammal vertebrates. (2) Explicit multi-isoform structured decoding with long-read truth (>=5 pp transcript F1, <=1 pp gene-level loss). (3) Phylogeny-leakage-controlled long-gene diagnosis: 2x2 of backbone context (8 vs 64 kb) x decoder (geometric vs heavy-tailed semi-Markov), plus MBR/gene-level reward fine-tuning; >=5 pp recall on the longest-quartile genes. Not worth: just MoE (Tiberius ~8M params beats ANNEVO ~15M), AttnRes/H-Net/BLT, test-time adaptation alone (Vipsania did it), gene-level confidence alone (Carbon-A AUROC 0.876), RC heads alone, bigger backbone alone. Also cites MoSelecta (combining ANNEVO+Tiberius+OrionGeno, +1.8 F1 on 107/118 species).
…
显示更多
思考了 20s
ChatGPT 说：
Round 2：交叉评审与研究方向重新排序
一、总体判断

两份报告中，我更认同 Report Z 对研究问题的定位，但更认同 Report Y 对低成本技术切入点的选择。 不过，两份报告均存在将合理的机制假说当作已经得到验证的结论的问题。

我会修正三个核心判断：

Long-gene splitting 的成因尚未得到充分验证。 Backbone context、局部 intron/intergenic 区分能力、duration prior、训练目标和解码机制都可能造成这一问题，不能直接认定其中某一个是主要瓶颈。

Comparative gLM 是潜在价值最高的扩展方向之一，但 multi-genome joint decoding 本身不是新思想。 AUGUSTUS-CGP 早已实现基于多个未注释基因组的联合基因预测。

Test-time adaptation 和 gene-level confidence 已经有直接竞争者。 Vipsania 和 Carbon-A 分别压缩了这两个方向的创新空间，不能再将其单独作为论文的核心贡献。

我倾向于先寻找能够被实验独立验证的机制性创新，而不是将 AttnRes、SemiCRF、TTT 等多个模块组合起来，再以最终 F1 提升作为唯一论据。

二、逐条评审 Report Y

提议

	

判断

	

理由




Y1：Semi-Markov CRF

	

同意，优先验证

	

有明确的生物学动机，且可以复用现有模型的 emissions，实验成本低。但已有非常接近的传统方法。




Y1：AttnRes-style 跨层融合

	

部分同意

	

浅层可能保留 splice-site 等局部特征，但尚无证据表明现有模型的主要错误来自深层特征丢失。先测试 scalar layer mixing，不需要直接实现 AttnRes。




Y1：Test-time LoRA

	

部分同意

	

有助于适应物种特异性序列分布，但 Vipsania 已经实现无监督目标基因组适配。MLM loss 下降也不代表注释准确率提高。




Y1：将三者整合为 TTT-SemiCRF

	

反对

	

三个模块针对不同问题，同时实施会增加实验成本，削弱因果归因。




Y2：Double-strand coupled CRF

	

部分同意

	

对反义重叠基因可能有价值，但不能简单施加正负链互斥约束。应先测量此类错误占全部错误的比例。




Y2：Whole-gene minimum-risk training

	

同意

	

训练目标与 exact gene F1 不一致是值得验证的问题。优先采用可微结构损失或候选路径 reranking，不必使用 RL。




Y2：Posterior calibration

	

部分同意

	

有实用价值，但单独作为创新已经偏弱，而且 AUROC 不是 calibration 指标。




Y3：Boundary-preserving dynamic compression

	

暂时反对

	

在证明 context 确实是瓶颈之前，没有必要引入动态压缩架构。




Y3：K-best isoform decoding

	

同意，但需重构

	

K-best 路径不等于真实 alternative isoforms，尤其是在 canonical transcript supervision 下。




Y3：联合 UTR、lncRNA 和 CDS

	

反对当前打包方式

	

这些任务的可识别性、训练标签及评价体系不同，不应与动态压缩捆绑。




不做 MoE、大模型预训练、无 grammar 分类

	

基本同意

	

对现有研究基础而言，边际收益及创新性均不明确。




不做静态 distillation

	

部分同意

	

普通 distillation 不值得单独立项，但针对弱标签、跨谱系迁移的 distillation 仍可能有价值。

Y 中最重要的事实与理论问题

1. Semi-Markov CRF 用于解决长内含子问题，并不是新思想。

这是我认为两份报告都严重低估的先例。

2003–2004 年的 AUGUSTUS 已使用 generalized HMM 对 intron length distribution 进行专门建模。
doi.org
+1

2007 年的 Global Discriminative Learning for Higher-Accuracy Computational Gene Prediction 提出了 CRAIG：基于 Semi-Markov CRF 的 ab initio gene predictor，并明确报告了 gene-level accuracy 和 long-intron genes 上的改善。其训练还采用了 large-margin discriminative learning。
journals.plos.org

这意味着 Y1 的 duration modeling 和 Y2 的 structured discriminative training 都有直接的历史先例。

真正可以主张的新意是：

在现代 gLM 的高质量 nucleotide emissions 下，系统识别传统 Markov duration assumptions 的残余影响，并设计 sequence-conditioned、lineage-adaptive 的 segment potentials。

而不是首次将 Semi-Markov CRF 用于基因注释。

2. First-order CRF 并不意味着最终预测的内含子长度必然服从几何分布。

对于固定 self-transition probability 的单状态 HMM：

𝑃
(
𝐿
=
ℓ
)
=
𝑝
ℓ
−
1
(
1
−
𝑝
)
P(L=ℓ)=p
ℓ−1
(1−p)

Tiberius 原文也明确说明其 transition parameters 对 exon 和 intron 长度采用几何分布建模。
pmc.ncbi.nlm.nih.gov

但对于使用 gLM emissions 的条件模型：

𝑃
(
𝑦
∣
𝑥
)
∝
exp
⁡
(
∑
𝑖
𝑒
𝑖
(
𝑦
𝑖
,
𝑥
)
+
∑
𝑖
𝐴
𝑦
𝑖
−
1
,
𝑦
𝑖
)
P(y∣x)∝exp(
i
∑
	​

e
i
	​

(y
i
	​

,x)+
i
∑
	​

A
y
i−1
	​

,y
i
	​

	​

)

长度偏好还取决于整个区段的 sequence-conditioned emissions，以及 grammar 的状态结构。

所以，固定 transition 的线性 duration penalty 确实可能存在局限，但不能由此推出模型的实际 intron length distribution 是几何分布，更不能推出它必然造成 long-gene splitting。

3. Vipsania 已经覆盖了 TTT 的核心应用场景。

Vipsania: Unsupervised Deep Gene Finding（2026，preprint）使用 masked language modeling 与内部 HMM，在没有参考注释的情况下训练，并支持目标基因组无监督 fine-tuning。官方工具甚至推荐使用 --finetune。
Sciety
+2

因此 Y 必须证明 boundary-posterior self-consistency 相比普通无监督 fine-tuning 的独立贡献，而不是只证明 TTT 有效。

4. AUROC ≥ 0.91 不是有效的 calibration 成功门槛。

Carbon-A 的 AUROC 0.876 确实存在，但其衡量的是预测基因是否与 reference CDS 完全匹配的区分能力。
biorxiv.org

Calibration 应额外使用 Brier score、NLL、reliability diagram 和 risk–coverage curve。一个 AUROC 很高的模型仍然可能严重 overconfident。

三、逐条评审 Report Z

提议

	

判断

	

理由




gLM + grammar CRF 已不构成架构创新

	

同意

	

GeneCAD 和 NTv3 已足以支持这一判断。




Long context 和 RC TTA 是已有直接证据的方向

	

部分同意

	

有实证支持，但不能断言只有这两个方向有证据。




Long-gene splitting 主要是 duration/local ambiguity

	

不同意其确定性

	

这是需要通过 controlled experiment 验证的假说。




Z1：Comparative gLM

	

同意，高潜力

	

引入单个基因组以外的真实信息，而非仅改变模型结构。




Z2：Explicit multi-isoform decoding

	

同意

	

重要且未充分解决，但竞争风险高，DNA-only 的可识别性存在上限。




Z3：Context × duration 的 2×2 实验

	

强烈同意

	

最有价值的低成本决策实验，应该提前进行。




Z3：MBR / gene-level reward

	

同意

	

应首先与简单 structured reranking 比较。




不做 MoE

	

同意结论，不同意论据

	

参数量与性能的跨模型比较不能隔离 MoE 的贡献。




不做 AttnRes/H-Net/BLT

	

基本同意

	

不作为独立项目，但不排除瓶颈明确后的针对性应用。




不做 TTT、confidence、RC heads alone

	

同意

	

已有竞争者或明确的先例，独立创新性较弱。




不做 bigger backbone alone

	

同意

	

成本高、机制解释弱，且已有资源更充足的团队。

Z 中需要纠正的事实与推论

1. Carbon-A 的 context 实验数字正确，但外推过度。

Carbon-A 2026 年 preprint 的 Table S8 确实报告了以下结果：
biorxiv.org
+1

Carbon-A：Human chromosome 1 context ablation

49,152 bp

79.2%

98,304 bp

80.5%

Gene F1 增益
+1.3 pp
运行时间
1,613 → 2,027 s
来源：Carbon-A: Unified Genome Annotation across Eukaryotic Diversity，2026 preprint，Table S8。采用 non-overlapping 6-mer tokenizer。

但这一实验不能证明：

从 8 kb 扩展到 64 kb 同样没有明显作用；

最长内含子或最长基因上的增益也只有 1.3 pp；

在其他谱系上 context 不重要；

context 不重要，因此 duration modeling 一定重要。

事实上，它测试的是已经较长的窗口继续扩大，而非短窗口到长窗口的转变。

2. Comparative joint decoding 早已有直接先例。

官方 AUGUSTUS-CGP tutorial 明确支持只使用多个原始基因组及其 alignment，在所有基因组中同时进行 de novo gene finding。
bioinf.uni-greifswald.de
+1

此外，还有：

Tiberius + ClaMSA：使用多物种 alignment 导出的 coding probabilities 辅助预测。
pmc.ncbi.nlm.nih.gov

GPN-MSA：利用 multispecies alignment 的 DNA language model。
nature.com

PhyloGPN：在训练目标中显式建模系统发育关系，推理阶段不需要 MSA。
arxiv.org

因此，Z1 的创新不能是「首次利用多个未注释基因组联合预测基因」，而应该是：

利用 gLM representations 识别哪些 gene structures 应跨物种共享，哪些应允许发生 lineage-specific divergence。

如果只是将同源区域 logits 平均，再提高一致性，这个故事不够强。

3. Multi-isoform decoding 同样不是全新领域，而且 Carbon-A 已明确宣布正在推进。

AUGUSTUS: ab initio prediction of alternative transcripts 在 2006 年就通过 posterior sampling 预测 alternative transcripts。
doi.org

更重要的是，Carbon-A 使用所有 annotated isoforms 的 CDS union 作为训练目标，并在 2026 年 preprint 中明确指出：

当前 decoder 仅输出 single consensus path；

后续将探索 multiple compatible paths；

后续将处理 strand-aware overlapping genes。
biorxiv.org

这与 Y2、Y3 和 Z2 都直接重叠。因此，这几个方向的 collision risk 比两份报告描述的更高。

4. Z 对现有架构的归类略显粗糙。

GeneCAD（preprint）确实使用 PlantCAD2 + ModernBERT + chromosome-scale CRF；NTv3 官方实现则使用逐碱基状态预测和 Viterbi decoding。两者足以说明 gLM + structured decoding 已非新思想，但不能把所有这些工具都等同于 LoRA + end-to-end CRF。
pmc.ncbi.nlm.nih.gov
+1

Tiberius 的约 8M trainable parameters 有原文支持，但我没有充分核实 Z 所述 ANNEVO 的约 15M 参数口径。即使数字正确，也无法据此判断 MoE 的独立贡献。
academic.oup.com

尚未成功核实的数字

Report Z 的主张

	

核查结果




GENATATORs context 增益 1.6–2×

	

已找到 2026 年 preprint，但无法核实该倍数对应的准确指标




GENATATORs RC TTA 增益约 1.5×

	

RC TTA 的实现已确认，具体倍数未核实




MoSelecta 在 107/118 个物种提升、F1 +1.8

	

未找到足够可靠的公开来源确认

GENATATORs 的确采用正向与 RC 预测平均，但需要区分 gene segmentation、boundary detection 与 whole-gene exact F1，不能直接将其结果互换。
biorxiv.org

MoSelecta 的结果目前不应作为研究决策的已验证证据。

四、我自己的第一轮研究需要补足什么

当前对话中只有第一轮 Deep Research 的提交记录，没有返回的完整报告正文。因此，我无法诚实地逐项确认第一轮报告遗漏了哪些内容。但经过本轮核查，我认为至少以下内容必须被纳入或强化。

需要补足的内容

	

对研究决策的影响




CRAIG 2007

	

大幅降低普通 SemiCRF 和 structured loss 的创新性




AUGUSTUS-CGP

	

降低 multi-genome joint decoding 的原始创新性




AUGUSTUS alternative transcript sampling

	

降低普通 K-best isoform prediction 的创新性




Carbon-A 公开的 future work

	

显著提高 multi-isoform 和 overlapping-gene 方向的撞车风险




Vipsania unsupervised fine-tuning

	

降低普通 TTT 的创新性




CRF duration prior 与 conditional posterior 的区别

	

防止错误解释 long-gene splitting 的机制




AUROC 与 calibration 的区别

	

修正 confidence 项目的评价体系




Oracle candidate coverage

	

在训练复杂模型之前，判断正确路径是否已经存在于候选集中

其中 CRAIG 是本轮最值得重视的历史文献。它直接连接了现代 gLM annotation、长内含子、Semi-Markov CRF 和 structured discriminative training。

五、更新后的 Top 3

以下实验阈值均为我建议的预注册决策门槛，并非已有论文报告的结果。

01

Context–Duration Decoupled Gene Annotation

长基因错误的机制分解与 sequence-conditioned duration modeling。

实验优先级：最高 · 成本：低至中 · 撞车风险：中

02

Evolution-aware Comparative gLM

基于同源基因组的自适应证据融合，同时保留谱系特异性结构变化。

潜在论文上限：最高 · 成本：中至高 · 撞车风险：高

03

Set-valued Gene Structure Prediction

多转录本结构预测、whole-gene structured learning 与可信候选集合。

生物学价值：高 · 成本：中至高 · 撞车风险：很高

Top 1：Context–Duration Decoupled Gene Annotation

核心不是开发普通 SemiCRF，而是回答：为什么高质量的 nucleotide-level predictions 仍然无法形成正确的完整基因？

若确定 duration 是重要因素，再开发具有以下特性的 decoder：

Sequence-conditioned duration potentials；

Lineage-adaptive intron/intergenic priors；

Gene-level discriminative objective；

保留长距离精确解码能力。

项目

	

设计




最近先例

	

CRAIG、AUGUSTUS、Tiberius




最强对照

	

自身原版 CRF、Tiberius、Carbon-A、Vipsania




真值

	

高质量 RefSeq/GENCODE 及独立转录本证据




Go 门槛

	

最长四分位基因 exact recall +5 pp，整体 exact gene F1 +3 pp




Guardrail

	

Gene fusion rate 增加不超过 1 pp




撞车团队

	

Greifswald/Tiberius、HuggingFace Bio

如果简单的 duration penalty 修改就能取得主要收益，则不必实现完整 Semi-Markov CRF。对于长基因组，未经优化的 segmental dynamic programming 可能显著增加解码成本。

Top 2：Evolution-aware Comparative gLM

我认为这是三个项目中潜在科学贡献最大的方向，但不应该直接开始训练 axial attention。

先将同源区域的 gLM logits 通过 genome alignment 投影到目标基因组，验证比较信息的边际价值，然后研究如何区分：

保守的 exon/intron structure；

真实 exon gain/loss；

Lineage-specific splice-site shifts；

Paralog 和 alignment error；

缺失的 orthologous evidence。

项目

	

设计




最近先例

	

AUGUSTUS-CGP、Tiberius + ClaMSA、GPN-MSA




最强对照

	

AUGUSTUS-CGP、简单 conservation features、homolog-logit averaging




额外参考

	

TOGA、BRAKER3/4 evidence-assisted track




Go 门槛

	

相比最强 single-genome baseline 提升 5 pp exact gene F1；相比简单 comparative fusion 再提升 2 pp




Guardrail

	

不显著降低 lineage-specific genes 的召回率




撞车团队

	

Greifswald、Song Lab、BGI/OrionGeno、PlantCAD

注意：该项目应称为 comparative sequence-only annotation，而不是与 single-genome ab initio 混为一谈。它在推理时获得了额外的序列信息。

Top 3：Set-valued Gene Structure Prediction

不建议直接做传统意义上的 isoform 枚举。更好的研究问题是：

模型能否区分具有充分序列支持的转录本结构，与仅满足 gene grammar 但缺少充分支持的候选结构？

应采用 all-isoform supervision、splice graph、candidate-level scoring 和集合级损失，而不是直接将 canonical transcript CRF 的前 K 条路径当作真实 isoforms。

项目

	

设计




最近先例

	

AUGUSTUS posterior sampling、Carbon-A CDS union




最强对照

	

AUGUSTUS alternatives、Carbon-A、普通 K-best CRF




真值

	

GENCODE、LRGASP、独立 Iso-Seq/ONT long-read evidence




Go 门槛

	

Exact transcript F1 +5 pp，canonical gene F1 下降不超过 1 pp




额外评价

	

固定候选数量下的 isoform recall、precision、risk–coverage




撞车团队

	

HuggingFace Bio、AIRI/GENATATOR、Greifswald

这是一个高风险项目。DNA sequence 可以提供 splice potential，却不能唯一确定不同组织、发育时期和生理条件下实际表达的 isoform 集合。因此必须明确预测的是潜在结构，还是特定实验条件下观察到的转录本。

六、最能改变研究方向的三个开放问题

我建议暂时不要训练任何新的大型架构，先完成以下三个 Gate。

Gate A：Long-gene splitting 究竟发生在哪一层？

最便宜的实验：复用现有模型，冻结 backbone，进行 duration/context 干预。

原始 CRF

Duration-aware CRF

短 context

A0

原始基准

A1

Duration 贡献

长 context

A2

Context 贡献

A3

交互作用
要求固定 backbone checkpoint、evaluation set、decoder range，并使用模型原生支持的 context 长度。

在此之前，可以先做更便宜的 oracle intervention：分别提供真实 splice boundaries、真实 gene-span 信息，以及两者共同提供，观察错误能被消除多少。Oracle 仅用于诊断，不用于最终模型。

结果

	

决策




A1 明显有效

	

推进 duration-aware decoder




A2 明显有效

	

推进 long-context architecture




A3 才明显有效

	

研究 context × duration interaction




全部无效

	

转向 emissions、训练目标或 comparative evidence

必须同时测量 split、fusion、最长内含子分层的 recall 和 exact CDS F1，防止将减少 splitting 误认为整体改善。

Gate B：未注释同源基因组能否提供超出现有 gLM 的有效信息？

最便宜的实验：不训练任何新神经网络。

使用已有 whole-genome alignment，选择近缘基因组，对每个物种分别运行现有模型，将 homologous nucleotide logits 投影回目标基因组。

比较以下条件：

实验臂

	

作用




B0：目标基因组自身 logits

	

基准




B1：同源 logits 加权平均

	

最简单 comparative fusion




B2：Conservation/ClaMSA features

	

传统比较基因组学基准




B3：随机打乱 homologous logits

	

Negative control




B4：仅高可信 alignment 区域融合

	

比较信息质量诊断

建议初始 Go 门槛为 B1 或 B4 在独立物种上达到 +3 pp exact gene F1，且没有明显损害 lineage-specific genes。

如果最简单的 comparative fusion 都有效，再考虑学习跨物种 attention 和 consistency potentials。如果收益完全可以被 ClaMSA 等传统 features 解释，就没有必要开发复杂 comparative gLM。

Gate C：正确的完整基因结构是否已经存在于现有模型的候选空间？

最便宜的实验：K-best oracle reranking，无需重新训练 backbone。

Candidate coverage 诊断示意
以下为可调整的假设数据，不是已有实验结果。

Top 1 exact recall

65%

Top 5 oracle recall

76%

Top 20 oracle recall

85%

Top 20 相对 Top 1 的潜在 reranking 空间
+20 pp

候选生成存在较大可利用空间，值得测试 reranking 和 structured learning。

在真实 gene model 层级生成 K-best candidates，评估：

Top-1 exact recall；

Top-K oracle recall；

Correct gene structure 的 rank；

Alternative isoform coverage；

Gene split/fusion 类型错误。

需要在局部候选基因区域内进行诊断，而不是简单取整条染色体的 K-best 全局路径，否则大量候选可能仅在无关基因上有所区别。

如果正确结构经常已经存在于候选集中，MBR、structured preference learning 和 set-valued prediction 值得做；如果不在，则这些训练目标无法通过单纯 reranking 解决问题。

七、最终决策

方向

	

当前决定




Long-gene error decomposition

	

立即开展




Semi-Markov / duration modeling

	

根据 Gate A 决定




Comparative gLM

	

立即进行免训练 feasibility test




Whole-gene structured learning

	

根据 Gate C 决定




Multi-isoform prediction

	

保留，但警惕 Carbon-A 直接竞争




TTT

	

降为辅助模块




AttnRes / layer fusion

	

降为低成本 ablation




Dynamic tokenization

	

暂停




Double-strand coupled CRF

	

除非 overlap error audit 显示足够价值，否则暂停




MoE / 新 backbone 预训练

	

不立项

我最推荐的不是直接选择 Y1 或 Z1，而是先并行完成 Gate A、B、C。

三个实验分别回答三个本质不同的问题：

模型已有的信息是否被 decoder 错误利用？

模型是否缺少来自其他基因组的生物学信息？

模型是否已经找到了正确答案，却无法将其排在第一位？

这比预先决定采用 AttnRes、SemiCRF、TTT 或 cross-attention 更有科学价值。实验结果可以直接决定后续论文应当围绕 structured inference、comparative genomics，还是 structured learning 展开，而不必同时押注多个未经验证的架构假说。

ChatGPT 可能会出错。请核查重要信息。
最新一条回复




高