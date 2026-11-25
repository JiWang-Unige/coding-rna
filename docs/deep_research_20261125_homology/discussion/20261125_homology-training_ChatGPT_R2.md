# T2 Round 2 Cross-Review：training-time homology、K-best protein-LM reranking 与可移植架构的独立核查

## Executive summary

**结论发生了明显重排。** 基于公开文献与代码核查，再结合你给出的 **内部证据**——2→10 species supervised scaling 为 −0.96 F1、protein-seeded/self-training adaptation 全部负收益、Gate A 否定“主要是长程上下文不足”、而 Gate C 显示 64 个 CRF samples 中正确 exact CDS chain coverage 从 56.4% 升到 68.3%——我不再把“comparative teacher → single-sequence student”放在第一优先级。对 T2 来说，当前最可信的瓶颈是 **candidate selection + 局部 boundary decision + gene splitting**，而不是“模型从来没见过足够多 homolog families”。公开证据也支持 PlantCAD2 已经通过 65 个 angiosperm genomes 的 pretraining 学到大量跨物种 conservation signal，包括 splice donor/acceptor 与 core/non-core discrimination，因此任何额外 homology training 都必须证明它提供的是 **PlantCAD2 尚未编码的增量信息**。PlantCAD2 是 Mamba2、RC-equivariant、8,192-bp single-nucleotide model；论文明确报告其在未进入 pretraining 的 tomato 上仍能泛化 junction/conservation signal。citeturn472561view0turn472561view1turn472561view3

我的更新排名是：**第一，T2 K-best + protein-LM/local protein plausibility reranking；第二，gene-level decision/risk optimisation + scored split-merge rescue；第三，homology-guided label uncertainty/partial-label cleaning。** Soft comparative-teacher distillation 只条件保留；ortholog hidden-state consistency 和 orthogroup/PhyloGPN-style continued pretraining 目前都应停止。Protein-LM 路线特别重要，因为它正好实现 moderator 指出的 paradigm (b)：evolutionary/family information 已在 protein-LM pretraining 时吸收，T2 inference 时只需要 target DNA 导出的 candidate proteins，不需要 target-species homolog retrieval。ProtT5/ProtTrans 已证明单序列 protein embeddings 能在无需显式 MSA 的任务上携带 evolutionary/biophysical signal；ESM-1v 也证明 zero-shot sequence likelihood 能反映 protein variation 的 functional constraint，但**尚没有公开证据证明它必然能 rerank plant gene structures**，所以这仍是待验证假设。citeturn917523search1turn917523search3

Gemini Round 1 的两处事实需要收窄。其一，Contact-Distil 的“+13.3% over AlphaFold2”确有出处，但这是 **CAMEO-L、MSA count <10 的 protein contact-map prediction**，不是完整 structure prediction，也不是“single-sequence student 击败 AF2 13.3%”；teacher/student 都与 MSA representation 有关，另有 ESM-1b 辅助。citeturn666723search0turn666723search7 其二，Tiberius 的 2026 cross-clade audit 的确报告 33 个 test species 中 Helixer 有 17 个出现在 train/validation、ANNEVO 有 2 个、Tiberius 0 个，但这只是 **species-level overlap audit**，不能当作 orthogroup/family leakage audit。该工作现在已有正式 *Scientific Reports* 版本，不再只是 preprint。citeturn666723search6

以下所有 T2 数字均标为 **内部证据**；所有建议阈值、预计收益和成本均标为 **假设/预注册阈值**，不是文献结果。

## 对 Gemini Round 1 的逐点交叉审查

### 排名与主张

| Gemini Round 1 | 本轮判断 | 主要理由 |
|---|---|---|
| **#1 comparative teacher → single-sequence student LUPI** | **降为条件性第 4–5 位** | Contact-Distil 证明“privileged comparative information 可以部分蒸馏”这一范式存在，但任务与输入结构差异很大；T2 已有 target protein-evidence adaptation 负结果，说明 naive pseudo-supervision 很危险。Contact-Distil student 仍接收 low-depth MSA，并不是纯 DNA single-sequence student。citeturn666723search0turn666723search7 |
| **#2 PhyloGPN-style continued pretraining** | **停止当前投入** | PhyloGPN 是真正的 training-only alignment paradigm：alignment 进入 F81 phylogenetic likelihood，推理只看 DNA；但公开模型是 mammalian/Zoonomia setting，maintained package 当前只支持 PhyloGPN inference，不提供 maintained training recipe。更关键的是 T2 backbone PlantCAD2 已经在 65 angiosperms 上学过 conservation。citeturn972980search0turn972980search5turn615544view4 |
| **#3 homology-guided label cleaning** | **保留，并相对上调** | 这与失败的 target pseudo-label adaptation 不同：它不是“添加可能错误的新标签”，而是删除/弱化已有 annotation 中不可信的监督；T2 的 exact partial-label marginalisation 特别适合这种 intervention。GeneCAD 也公开采用 MMLR 对训练物种和 transcripts 做质量筛选，但它不是 orthology-aware cleaning。citeturn448221search1 |
| “ortholog hidden-state contrastive alignment 不值得做” | **同意结论，但不完全同意原理由** | 没有证据证明它一定“erase species-specific codon/GC signals”；真正的问题是 label 已经提供同一结构时信息高度冗余，而 intron gain/loss、isoform divergence 和 alignment error 会让 invariance objective 产生错误约束。**未找到 gene annotation 中该策略的直接成功证据。** |
| “chopped orthogroup fragments 不值得做” | **同意** | T2 低 precision，切掉 gene neighbourhood/intergenic negatives 会改变任务分布；PlantCAD2 本身也通过 gene-centred sampling 与 repeat down-weighting控制 pretraining distribution，而不是只看 coding fragments。citeturn472561view0 |
| “更多 species 不一定更好” | **强烈同意** | 公开文献只能说明 multispecies pretraining/finetuning在某些任务有效；对 T2，**内部证据**已经直接显示 2→10 supervised species = −0.96 DEV F1。PlantCAD2 自身的 65-genome pretraining也意味着“再见一些 homolog families”并非从零开始。citeturn472561view0turn472561view2 |
| “training-time homology 不解决 long introns” | **基本同意** | **内部 Gate A** 已比文献类比更有决定性：long-intron oracle 对 ≥10 kb recall 仅 +7.5 pt，因此 pure context expansion NO-GO。但 gene splitting 可以通过显式 merge candidate 解决，这是另一机制。 |
| 没把 protein-LM K-best reranking 列入前三 | **Round 1 最大遗漏** | Gate C 直接证明 candidate set 中存在正确结构；ReelProtein/ProtT5 和 ESM 类模型提供便宜、single-sequence-compatible 的 orthogonal score。GeneCAD 已经用 ProtTrans+XGBoost 作 protein plausibility filtering，因此实现风险低，但 T2 的创新点应是 **candidate reranking 而非 post-hoc filtering**。citeturn448221search1turn766636search8turn766636search9 |

### 事实核查

**Contact-Distil。** AAAI-22 官方页面报告，在 CAMEO-L 的 low-homology setting、MSA count <10 时，其 contact-map prediction 相对 AlphaFold2 和 MSA Transformer 分别约提高 13.3% 和 9.5%。论文架构是 high-quality MSA teacher、low-quality MSA student，再由 ESM-1b 提供 sequence-derived auxiliary knowledge；因此把它概括为“无 homolog 的 student 击败 AF2 13.3%”是不准确的。DOI/会议出处：AAAI-22，*Contact-Distil: Boosting Low Homologous Protein Contact Map Prediction by Self-Supervised Distillation*. citeturn666723search0turn666723search7

**GeneCAD。** 当前公开论文仍是 **bioRxiv preprint**，DOI `10.1101/2025.10.31.685877`；公开摘要报告在五个 held-out angiosperms 上 transcript-level F1 相比 Helixer/BRAKER3 平均约高 8–10%，但这并不能直接转换成你们的 exact CDS-chain F1。论文明确描述：8,192-bp windows、PlantCAD2 embeddings、8-layer ModernBERT、17 BILOU classes、chromosome-wide constrained CRF、post-prediction fragment reconnection、ReelProtein protein screen；训练时五个 reference species 经过 MMLR 筛选，transcript MMLR >0.5。citeturn448221search1 当前 repo 已明显演进；v0.6.1 于 2026-10-19 归档到 Zenodo，用户指定的 commit `f641abd` 是一个 2026 年的 GH200/multi-platform installation merge commit，而非“GeneCAD 算法定义 commit”；如果做方法比较，应该固定 **完整 tree at f641abd**，而不是只引用该 commit 的 diff。citeturn666723search3turn582624view0

**ReelProtein/reelGene。** 原始 *Plant Journal* 工作使用 ProtTrans embeddings + XGBoost，并在 maize gene models 上使用 LOCO（leave-one-chromosome-out）策略；它还人工生成 intron-retention/exon-exclusion negatives。公开 protein model card 明确说明 GeneCAD 使用的 LOCO models 来源于该 maize framework。LOCO 是 chromosome holdout，不是 family holdout，因此不能把它解释成已解决 gene-family leakage。citeturn766636search8turn766636search9

**PlantCAD2。** 2026 *Cell Genomics* 正式论文，DOI `10.1016/j.xgen.2026.101329`。论文明确：65 angiosperm genomes、one representative per genus、Mamba2、RC equivariance、8,192-bp context、88M/311M/694M 三个规模；pretraining data 页面与代码均公开。其 zero-shot junction benchmark 包括 splice donor/acceptor，并在未进入 pretraining 的 tomato 上保持跨物种能力。citeturn666723search5turn472561view0turn472561view1turn472561view3

**Tiberius。** 原始论文为 *Bioinformatics* 2024，DOI `10.1093/bioinformatics/btae685`；模型是 CNN + biLSTM + differentiable 15-state HMM，训练 tile 长度 9,999 bp，HMM 强制 canonical motifs/reading-frame constraints，最终仍过滤跨 exon in-frame stop 的模型。citeturn766636search5turn615544view3 2026 multi-clade *Scientific Reports* 正式文章报告 33 species benchmark，Tiberius 在其比较协议下对 Helixer/ANNEVO 的 gene-level F1 分别高 12–37 和 10–22 percentage points/clade；同一论文明确报告 species overlap audit：Helixer 17/33，ANNEVO 2/33，Tiberius 0/33。这个结果与用户自己的 10-plant panel 不冲突，因为 dataset、truth definition 和 metric 不同。citeturn666723search6

**ANNEVO。** 正式发表于 *Nature Methods* 2026，DOI `10.1038/s41592-026-03036-7`。论文明确采用 MoE genomic language model，并声称直接建模 distal dependencies 与 joint evolutionary relationships；当前官方 GitHub 为 v2.3.3，2026-08 起 training code 已公开，且采用 non-commercial license。citeturn766636search0turn766636search1turn766636search2 我未从可访问 primary source 独立确认用户表中的“短 CDS/单 exon threshold = 0.75、普通 gene = 0.5”这一具体阈值，因此该数字应暂时标记为 **内部 code-reading claim，待本地 checkout v2.3.3 后核实**，不能作为公开事实引用。

**PhyloGPN。** 已正式收入 RECOMB 2025 proceedings，DOI `10.1007/978-3-031-90252-9_7`，同时有 arXiv:2503.03773。其核心是从 target DNA window 预测 F81 substitution process parameters，以 multispecies phylogenetic alignment likelihood 训练；推理不需要 alignment。当前 GPN repo 明确写明 PhyloGPN “uses alignment during training, but does not require it for inference or fine-tuning”，但 maintained package 目前只支持其 inference，training recipe 不再维护。citeturn972980search1turn972980search2turn972980search5turn615544view4

**Round 1 还漏掉一个重要发展：GPN-Star。** 当前 Song Lab repo 已把 GPN-MSA 标为 deprecated，2026 的 GPN-Star 成为其最新 alignment-based model；不过 GPN-Star **训练和推理都需要 alignment**，因此对 T2 的 paradigm (b) 不适用，只能作为“显式 comparative information 仍有上限价值”的旁证。citeturn615544view4

## Training-time homology 在 T2 中还剩下什么机制

### Moderator 的两条反证如何解释

**内部证据 (i)：2→10 species supervised training −0.96 F1** 是对“多看同 family 的 labelled examples 自然改善 unseen-species generalization”的强反证。由于 PlantCAD2 pretraining 已覆盖 65 个 angiosperm genomes，而且论文显示其已经学到 evolutionary conservation 和 splice-site signal，简单扩大 supervised species coverage 的 marginal information 很可能很低。citeturn472561view0turn472561view3

**内部证据 (ii)：target self-training/protein-seeded adaptation −1.5 到 −7.7 pt** 是对“在 target genome 上把 imperfect homology evidence 变成参数更新”这一策略的强反证，但**不是**对所有 LUPI 的逻辑否定。Source-labelled distillation、label-noise removal 和 frozen candidate reranking 与 target pseudo-label adaptation 的统计结构不同：前两者仍受 ground truth anchors 约束，后者完全不更新 T2 参数。

因此，我会这样裁决：

| 方向 | 结论 | plausible mechanism | 关键风险 | 预计收益，**假设** |
|---|---|---|---|---|
| Soft-posterior distillation，仅 A.thaliana/rice labelled loci | **条件保留** | Teacher 用 homology 改变 ambiguity distribution，而 hard truth 继续 anchor；学习“同一个正确结构周围哪些 decoy 最危险” | Teacher gain 可能主要来自不可从 \(X\) 重建的 target-specific \(H\)；state-space mismatch | median F1 **+0–1.5**；>2 才算强结果 |
| Ortholog-consistency invariance | **停止** | 理论上 regularise homologous boundaries | 与 hard labels 冗余；intron gain/loss、isoform divergence、alignment error 可制造错误梯度 | 期望接近 0；负收益风险高 |
| Homology-guided label cleaning / partial labels | **保留** | 不增加 pseudo-label，而是把可疑 annotation 区域标 unknown，使 CRF marginalise | A.th/rice annotations 已很干净，signal 可能太少 | 当前 2-species：**0–1**；若用于曾失败的 10-species corpus：**+0.5–2** |
| Protein-LM rerank K-best | **强烈保留，最高优先级** | pLM 提供与 DNA-CRF 正交的 coding plausibility/family prior；不更新 backbone | in-frame 3/6-nt shift 对 protein score 可能差异小；长度 bias；pretraining family leakage | **+1–4 median F1** 是合理 engineering prior；Gate C oracle ceiling 更高 |
| Orthogroup/PhyloGPN-style continued pretraining | **停止** | 把 alignment-derived selection pressure压进 sequence-only encoder | objective mismatch、计算、catastrophic forgetting、PlantCAD2 已有 conservation knowledge | **0–1.5**，且验证成本最高 |

以上收益范围均为**假设，不是文献数字**。

### Soft-posterior distillation 如何才值得做

不要直接蒸馏 AUGUSTUS-CGP/BRAKER 的 internal HMM emissions/transitions。公开 Tiberius 和 GeneCAD 都说明不同系统对 hidden states、transition constraints、postprocessing 的定义差异很大；概率值并不具有跨 state-space 的可交换语义。citeturn766636search5turn448221search1

更干净的 teacher 是：

\[
q_T(y\mid x,h)
\propto
\exp\{S_{T2}(x,y)+\lambda H(y;h)\},
\]

其中 \(H\) 就是 Gate B 已实现的 miniprot/miniprothint hint potentials。Student 仍为

\[
p_\theta(y\mid x)
\propto \exp S_\theta(x,y).
\]

只在 A.th/rice labelled loci 上训练：

\[
\mathcal L =
\mathcal L_{\mathrm{CRF-NLL}}(y^\*,x)
+
\beta\,D_{\mathrm{KL}}
\left(q_T(E\mid x,h)\,\Vert\,p_\theta(E\mid x)\right),
\]

其中 \(E\) 应是 **T2-native events**：donor、acceptor、exon interval、phase、gene-boundary event，而不是 teacher-specific hidden states。

必须有两个 baseline：

1. **same-temperature self-distillation without homology**；
2. **boundary-weighted supervised NLL**，使用完全相同的 extra compute。

只有 homology teacher 显著超过两者，才能说有 comparative information transfer。

### Ortholog consistency 为什么应该 kill

典型损失

\[
L_{\text{cons}}=
D_{\rm JS}\big(p(E_i|x_i),P_{i\to j}^{-1}p(E_j|x_j)\big)
\]

在两个 ortholog 的 annotation 已知时，绝大部分正确 boundary 已被 supervised NLL 指定；真正产生额外梯度的恰恰多发生在“两个 species 不一致”的地方，而这些位置同时也是 evolutionary gain/loss、annotation error 和 alignment uncertainty 最集中的地方。

我没有找到公开的 eukaryotic ab initio gene predictor 证明“ortholog hidden-state consistency + single-sequence inference”在 family-held-out benchmark 上稳定增益。**未找到公开证据** 不等于不存在，但结合 T2 的 2→10 negative result，优先级应降为停止。

### Homology-guided partial labels 是真正还站得住的 training-only idea

GeneCAD 已经说明“annotation quality control 能影响 gene predictor”：其训练前用 PlantCAD2 masked-motif likelihood ratio（MMLR）筛 species/transcripts，并只保留 MMLR >0.5 的 transcripts；这属于 sequence-based label curation，不是 orthology-based curation。citeturn448221search1

T2 比 GeneCAD 多一个很有价值的机制：**unknown positions 可被 exact marginalisation，而不是必须删除整条 transcript。**

若 ortholog consensus 显示某一 splice junction 可疑，不要把 ortholog structure 强塞成标签；应该把该局部 label constraint 放宽：

\[
\mathcal L_{\rm partial}
=
-\log
\frac{\sum_{y\in \mathcal C(x)}e^{S_\theta(x,y)}}
{\sum_{y\in \mathcal Y(x)}e^{S_\theta(x,y)}}.
\]

最有价值的验证不是先清 A.th/rice，而是回到曾经失败的 10-species corpus：如果 **homology-guided partial masking 能把 −0.96 反转为正收益，而随机同量 masking、MMLR-only masking不能**，那才是很强的 mechanism evidence。

### Protein-LM reranking 是最清楚的 family-knowledge bridge

ReelGene/ReelProtein 已经提供一个现成 precedent：ProtTrans embeddings + XGBoost 被用于区分 plausibly functional 与 suspicious maize gene models，并加入模拟 intron retention/exon exclusion negatives。citeturn766636search8 GeneCAD 又把该 pretrained scorer 用作 predicted CDS post-filter，但其论文是对单个 predicted gene 做 screening，而不是在一个 CRF posterior candidate set 内选 exact chain。citeturn448221search1

因此 T2 的新角度很明确：

\[
S(y)=
\log p_{\rm CRF}(y|x)
+\alpha\,s_{\rm pLM}({\rm translate}(y))
+\gamma f_{\rm length}(y).
\]

优先测试三种 scorer：

| scorer | 首轮建议 | 理由 |
|---|---|---|
| ReelProtein/ProtT5-XGBoost | **必须做** | 几乎零开发成本；与 GeneCAD 可直接比较 |
| ESM-1v / ESM-2 masked-marginal score | **必须做** | 单 residue/local substitutions 比 mean-pooled embedding 更敏感；ESM 官方已有 zero-shot variant scoring代码。citeturn917523search0turn917523search2 |
| local splice-junction protein score | **优先于 full-sequence PLL** | 对单-junction shift，只重算改变的 peptide neighbourhood，可避免长 protein length bias |

关键 caveat：如果两个 candidate CDS 翻译成同一 amino-acid sequence，则纯 protein scorer **信息论上无法区分**。这个比例应该在跑任何大模型前先统计。

## Gate B：保持协议冻结后的决策表

Gate B 的 frozen criterion 是 **内部预注册协议**：正式 GO 需要同时满足 panel median F1 ≥ +5 且 ≥10 kb-gene recall ≥ +20；NO-GO 定义为 median < +2。不能因为结果落在边界就事后改阈值。

| 方向 | Gate B 正式 GO | Intermediate：+2 到 +5，或只满足其中一个 GO 条件 | Gate B NO-GO：<+2 |
|---|---|---|---|
| Protein-LM K-best reranking | **继续，且不依赖 Gate B** | **继续** | **继续** |
| CRF gene-level risk/MBR reranking | **继续** | **继续** | **继续** |
| Scored split-merge rescue | **继续**；homology可作 optional evidence，但主模型仍 sequence-only | **继续 sequence-only 版本** | **继续 sequence-only 版本** |
| Soft teacher distillation on A.th/rice | **允许一个小型实验**；优先使用 T2+Gate-B hints teacher | **只有 D1/Dteacher 显示 teacher 在 source truth 上明显改善才做** | **停止** |
| Homology-guided partial-label cleaning | **保留** | **保留，但只针对疑似 label noise** | **仍可保留小型诊断**，因为它测试的是 training-label quality 而非 inference evidence |
| Ortholog consistency | **仍不恢复** | **停止** | **停止** |
| Orthogroup/PhyloGPN continued pretraining | **仍暂停**；先看廉价 distillation 是否可转移 | **停止** | **停止** |
| Inference-time homology path | Gate B 主方向，GALBA 同 proteins 作非 ML comparator | 作为辅助/upper-bound 研究，谨慎投入 | **按协议停止 comparative/evidence-assisted 主方向** |

为什么 protein-LM 不随 Gate B 一起死：Gate B 的 \(H\) 是 **target-specific retrieved homolog evidence**；protein-LM 的 family/evolutionary prior 是 **pretraining 时已压入 weights 的统计规律**。二者的条件信息结构不同。ProtTrans 与 ESM 的 published use cases都说明 sequence-only inference 能从 pretraining 中携带 evolutionary information。citeturn917523search1turn917523search3

为什么 Gate B GO 也不能自动复活 PhyloGPN：大 Gate B gain 只证明 \(I(Y;H|X)\) 大；其中相当部分可能正是 **不能从 \(X\) 单独重建** 的 target-specific evidence。PhyloGPN 只能把跨训练 population 的统计 constraint 压进 weights，不能在 test 时知道“这条 target gene 的 homolog 恰好保留了哪个 exon”。

## 最便宜、最决定性的 diagnostics

### D0：training-family detectability vs T2 recall

Moderator 的 D0 值得做，但它是 **association test，不是 memory test**。

**实现。** 把 panel reference proteins 对 A.thaliana+rice training proteome 做 MMseqs2 `easy-search`。MMseqs2 官方支持 sequence search，并输出 identity、coverage、E-value；建议固定 `--alignment-mode 3` 获取显式 sequence identity。citeturn917523search5turn917523search7 将 genes 分成：

- no detectable homolog；
- weak：E≤1e−5 且 coverage≥0.5；
- medium：identity 25–40%；
- strong：identity≥40%，coverage≥0.7。

不要把这些 cutoff 当生物学真理；它们是**预注册 operational bins**。

**统计。** 主要 endpoint 是 exact CDS-chain recall。用 species-stratified logistic regression：

\[
correct \sim homolog\_strength+
\log gene\_length+
exon\_count+
CDS\_length+
GC+
single\_exon+
species.
\]

同时做 1:1 propensity matching，避免 conserved genes 本身“更简单”。

**预注册判定。**

- **GO-family-signal：** adjusted strong-vs-none recall difference ≥ **8 percentage points**，95% bootstrap CI 下界 >3，且随 similarity 单调上升；
- **NO-GO：** adjusted difference ≤3 pt 且 95% CI 上界 <5。

**混淆。** homolog detectability 与 gene age、constraint、expression、exon number 强相关；所以即使 GO，也只能说“family familiarity/sequence conservation correlates with T2 success”，不能证明 PlantCAD2 在 memorise family。

成本：CPU，数小时；MMseqs2/DIAMOND 均可。DIAMOND 2021 官方论文 DOI `10.1038/s41592-021-01101-x`。citeturn917523search6

### D1：ortholog intron/exon structure conservation upper bound

这个 diagnostic 比 D0 更直接，因为它测的是：**如果你真的知道 training-species ortholog structure，它对 target exact chain 到底有多大信息量。**

使用 OrthoFinder 当前版本确定 A.th/rice ↔ panel 的 strict 1:1 orthologs；OrthoFinder 2026 更新版进一步改进 phylogenetic orthogroup inference，官方 repo 为 `OrthoFinder/OrthoFinder`。citeturn643655search1turn643655search4

**实现。**

1. 取 1:1 ortholog protein pairs；
2. protein MSA；
3. 将 training ortholog 的 intron insertion positions 映射到 amino-acid alignment coordinate；
4. 同时记录 intron phase 0/1/2；
5. 映射回 target reference CDS；
6. 分别计算：
   - intron presence conservation；
   - exact phase conservation；
   - exon count conservation；
   - entire CDS-chain “可由 source ortholog 唯一投影”的比例。

不要只看 exact whole chain；一个 terminal boundary 差异会把整基因判错。

**预注册判定。**

- 若 event-level intron+phase conservation ≥ **85%**，且 exact projected CDS-chain ≥ **60%**：homology 具有足够强的 structural prior，distillation/cleaning 有科学意义；
- 若 event conservation < **70%** 或 exact-chain projection < **30%**：强 consistency loss NO-GO；
- 中间区域只支持 soft/uncertainty use，不支持 hard projection。

这些阈值是**工程阈值/假设**。

### D2：protein-LM 能否在 Gate C candidate set 中识别 truth

这是我认为**最值得先跑**的 diagnostic。

**样本。** 所有 Gate C local genes 中“top-1 错但 truth 出现在 sample@64”的 cases。内部 Gate C 已说明这是一个显著子集。

**第一步先做零 GPU observability test：**

- 翻译 Viterbi candidate 与 truth candidate；
- 统计：
  - identical protein；
  - only 1–2 aa altered；
  - ≥3 aa altered；
  - indel/truncation；
  - missing/extra exon。

若 >40% recoverable cases 翻译成 identical protein，则纯 pLM reranking 的理论 ceiling 已明显受限。

**第二步 scorer。**

1. ReelProtein，直接使用公开 model bundle；citeturn766636search9
2. ESM-1v masked marginal，官方 repo已有 variant prediction实现；citeturn917523search0turn917523search2
3. 可选 ProtT5 embedding cosine/XGBoost，但不要把 mean pooling当主 scorer。ProtTrans DOI `10.1109/TPAMI.2021.3095381`。citeturn917523search3

**主要统计。**

- pairwise \(P(s(truth)>s(Viterbi))\)；
- AUROC；
- truth rank@64；
- 用 A.th/rice held-out loci调一个 **单一固定** \(\alpha\)，panel 完全冻结；
- 比较 `CRF logP` vs `CRF logP + α pLM`。

**GO：**

- 在 Gate-C-recoverable error subset，truth-vs-Viterbi AUROC ≥ **0.70**；
- 且固定权重后 panel-median exact CDS-chain F1 ≥ **+1.5** over CRF-posterior-only reranker；
- 至少 7/10 species 不下降 >0.5。

**NO-GO：** AUROC <0.60 或 median gain <0.5。

这一阈值比“总 F1 +5”低，因为这是极低成本 post-hoc module，而且 Gate C oracle ceiling本来只覆盖 selection failures。

### D3：comparative-teacher distillability diagnostic

在训练任何 student 前，先回答：**Gate-B teacher 在 A.th/rice truth 上提供的 gain 是不是 sequence-observable。**

构造：

- \(q_0\)：frozen T2 posterior；
- \(q_H\)：frozen T2 + miniprothint hint posterior；
- truth events \(E^\*\)。

计算每个 donor/acceptor/exon：

\[
\Delta_H =
\log q_H(E^\*)-\log q_0(E^\*).
\]

然后用 **只读 target DNA 的 frozen PlantCAD2/T2 representation** 训练一个极小 linear probe 去预测 \(\Delta_H>0\)。

**GO-distillation：** teacher 在 source species exact-chain F1 至少 +3，且 linear probe AUROC ≥0.70；说明 homology 修正具有从 sequence features 可预测的系统规律。

**NO-GO-distillation：** teacher 本身 <+1，或 probe AUROC ≤0.60。此时不要花时间蒸馏。

### D4：MBR/event-posterior 是否已经优于 Viterbi

Gate C 已经表明 MAP path 不等于 risk-optimal decision。无需任何外部模型，先测：

\[
\hat y_{\rm MBR}
=
\arg\max_y
\mathbb E_{Y\sim p(Y|X)}
U(y,Y)
\]

其中 \(U\) 不要用 token accuracy，而用近似 exact-chain utility、junction F1 或 weighted event loss。

最便宜做法是对 64 FFBS samples 计算 pairwise candidate utility，然后选 sample medoid / minimum Bayes risk candidate。

**GO：** fixed MBR rule 对 panel median exact CDS-chain F1 ≥ **+1.0** over Viterbi，并且 single-junction-shift error 减少 ≥15%。

若达到 +2，它应直接进入 top-3 开发，不需要任何 homology story。

### D5：6-bp mean pooling 是否压掉 splice-site discrimination

这是与当前 error distribution高度相关、但 Round 1 完全漏掉的 architecture diagnostic。

PlantCAD2 原模型是 **single-nucleotide resolution**，并且公开 zero-shot benchmark 显示其能准确恢复 splice donor/acceptor motifs；T2 把 base embeddings mean-pool 成 6-bp tokens，这是 T2 自己加入的信息压缩。citeturn472561view1turn472561view3

**实验。**

- 从 panel truth donor/acceptor 采 10k–50k sites；
- 生成 ±1/±2/±3/±6 nt decoys；
- 比较：
  1. pre-pooling PlantCAD2 representation；
  2. pooled 6-bp representation；
  3. current T2 CRF emission margin。
- 训练相同容量的 frozen linear probe，只在 A.th/rice train，panel test。

**GO-pooling-problem：**

- pre-pool splice decoy AUROC/AUPRC 比 post-pool高 ≥ **0.05 absolute**；
- 或 correct-vs-1/2nt-shift logit margin 被 pooling 降低 ≥25%。

若成立，最小 architecture patch 不是 dynamic tokenisation，而是 **仅在 candidate splice boundaries 注入 1-bp PlantCAD2 skip feature**。这与已 NO-GO 的 dynamic tokenisation review 不相同，因为它不是全模型 retokenise。

## GeneCAD、ANNEVO、Tiberius：哪些组件应移植

### 核查后的优先级

| 来源/组件 | 公开实现状态 | T2 应否 port | 主要错误类型 | 最小实验 | 预注册 threshold |
|---|---|---|---|---|---|
| **GeneCAD ReelProtein** | repo pipeline 和 HF model bundle均公开；GeneCAD作为 final protein screen。citeturn448221search0turn766636search9 | **YES，但改成 K-best score，不照搬 filter** | FP genes；missed exon / junction shift 的部分 candidates | D2 | median +1.5 over CRF-only reranker |
| **GeneCAD fragment reconnection** | 论文公开：相邻 same-strand predictions，拼 CDS 后要求单一合法 ORF。citeturn448221search1 | **YES，但必须 scored** | gene split | 对 split candidates 构造“no intergenic gap” alternative，再用 posterior/protein score比较 | median +1.5；fusion FP 增量 <0.5 F1-equivalent |
| GeneCAD ORF repair | repo公开。citeturn448221search0 | **NO** | non-ORF outputs | 无 | T2 grammar 已保证合法 ORF，机制重复 |
| GeneCAD MMLR training curation | preprint公开，MMLR>0.5。citeturn448221search1 | **只作为 label-cleaning baseline** | noisy training annotation | 对 10-species failed corpus做 MMLR masking vs homology masking | homology masking必须额外 +0.75 over MMLR-only |
| GeneCAD chromosome-wide CRF | 公开，但其 transition scheme与 T2 grammar不同。citeturn448221search1 | **NO** | global coherence | 无 | T2 structured layer更强 |
| **ANNEVO confidence filtering** | repo/论文确认有 postprediction pipeline；具体 0.5/0.75 阈值本轮未能从 primary accessible text确认 | **YES，复制思想，不复制数字** | false-positive short/single-exon genes | 用 T2 gene posterior，仅 A.th/rice tune 2-bin threshold | precision +2 pt 且 recall −<1 pt；median F1 +0.75 |
| ANNEVO long windows / distal context | Nature Methods 论文明确强调 distal dependency。citeturn766636search0 | **NO** | long genes | 无 | Gate A 已内部 NO-GO |
| ANNEVO MoE | 官方论文/代码存在。citeturn766636search0turn766636search1 | **NO** | representation heterogeneity | 无 | 已由内部 architecture review NO-GO |
| **Tiberius differentiable HMM** | 官方论文与 repo公开。citeturn766636search5turn615544view3 | **NO** | grammar consistency | 无 | T2 exact CRF state space更强 |
| Tiberius longer inference tiles | Tiberius允许 train short、infer longer；multi-clade models公开。citeturn766636search5turn615544view3 | **NO** | long genes | 无 | Gate A NO-GO |
| Tiberius structured/end-to-end loss idea | 原论文确认 HMM differentiable、end-to-end fine-tune。citeturn766636search5 | **YES，抽象成 gene-level risk/MBR objective** | junction shifts / wrong candidate choice | Gate C candidates 上 risk objective | median +1.5 over NLL-only |
| Tiberius softmasking | repo说明 distant species有时小幅帮助，但masking mismatch 会伤 accuracy。citeturn615544view3 | **低优先级** | repeat FP | 若 ANNEVO-style filtering仍有大量 repeat FP再测 | +0.5 F1 且跨species一致 |

### Gene split：最值得 port 的不是 GeneCAD merge rule，而是 T2-native scored merge

GeneCAD 的公开规则主要解决 window fragmentation：相邻 same-strand gene models 在 CDS 拼接后若形成合法 ORF可 merge。citeturn448221search1 这对 T2 不够，因为你的 exact grammar 已使很多 merge“合法”，所以 ORF feasibility 不是有效 discriminator。

更合适的是为每个相邻 pair \(g_1,g_2\) 主动生成：

- \(H_0\)：两个 genes，中间 intergenic；
- \(H_1\)：一个 gene，禁止 gap 中 intergenic。

然后计算

\[
\Delta=
\log P(H_1|x)-\log P(H_0|x)
+\alpha\Delta_{\rm pLM}.
\]

这正好把内部 Gate A1 的 “full-span oracle +3.72 median F1” 转成可测试 approximation。并且由于内部 Gate C 已表明 split error 很少出现在 FFBS list，merge proposal 与 K-best reranking **互补而非重复**。

### False-positive genes：ANNEVO-style stratified acceptance threshold 应先做

无需复制 ANNEVO 的 architecture。当前 T2 precision 为 **内部证据 53.4**，而 gene-level CRF posterior 已经存在。最简单 baseline 是：

- multi-exon / CDS≥300 bp：threshold \(t_1\)；
- single-exon 或 CDS<300 bp：threshold \(t_2>t_1\)。

threshold 只能在 A.th/rice validation 固定；panel 不允许 per-species tune。GeneCAD 的 preprint实际上对 ReelProtein threshold 做了 species validation selection，因此其 published filtering protocol不应直接当作 T2 zero-shot benchmark 的 fair calibration方案。citeturn448221search1

如果 stratified threshold 已经 +1–2 F1，那么后续任何 protein scorer 都必须超过这个 baseline，而不是只超过 raw T2。

### Single-junction shift：protein score 和 1-bp boundary feature 是最合理组合

内部 error audit 显示 single splice-junction shift = 23% 的 Carbon-A-correct/T2-wrong cases；Gate C 又显示 59% 这类错误在 list@64 中可修复。这里最合理的组合不是更长 context，而是：

1. CRF posterior candidate；
2. 1-bp splice-sensitive feature；
3. pLM score of translated alternative；
4. gene-level MBR/risk decision。

PlantCAD2 的论文已显示 base-resolution model本身具有 splice motif/conservation sensitivity，因此 D5 若阳性，问题很可能位于 T2 pooling/head，而不是 backbone缺少 evolutionary knowledge。citeturn472561view3

## 更新后的 Top 3、开放问题与短期行动

### Top 1：K-best + protein-LM/local peptide reranking

**核心假设。** T2 已生成正确结构，但 CRF sequence score无法区分若干局部合法 alternatives；protein LM 提供 orthogonal family/functional prior。

**最近竞争者。** GeneCAD/ReelProtein 是最接近的公开工作，但其当前公开用途是 filtering predicted gene models，而不是对 exact-grammar CRF 的 posterior candidate list做 reranking。citeturn448221search1turn766636search9 ESM/ProtTrans 团队提供通用 sequence-only pLM，但没有发现其直接用于 ab initio gene-structure K-best selection 的公开结果。citeturn917523search1turn917523search3

**MVE。**

1. 只取 Gate-C recoverable errors；
2. first compute protein-identical ceiling；
3. ReelProtein + ESM-1v local masked marginal；
4. A.th/rice tune single \(\alpha\)；
5. frozen 10-panel evaluation。

**最强简单 baseline。** `argmax log P_CRf(y)` 与一个仅使用 CRF posterior/length/exon-count 的 logistic ranker。

**hard GO。** panel median exact CDS-chain F1 **≥+1.5 absolute** over strongest simple reranker，≥7/10 species non-negative，single-junction-shift exact recovery +10 pt。

**NO-GO。** <+0.5 median，或 ≥3 species 下降 >1 pt。

**成本假设。** ReelProtein：约 **2–6 GPU-hours + 0.5–1人日**；ESM local scoring：约 **5–20 GPU-hours + 1–2人日**，取决于 candidate 数与 model size。

**collision risk：中高。** PlantCAD/GeneCAD team已经拥有 ReelProtein integration；但 “exact CRF K-best candidate reranking with pLM” 仍与其公开 pipeline有明显区别。

### Top 2：T2-native decision optimisation：MBR/risk + scored split merge

这不是 homology 方法，但它得到当前最强 **内部机制证据** 支持。

**核心假设。** 主要 residual errors 分成两类：候选存在但 MAP 选错；candidate set根本缺失 unsplit gene。Gate C 支持第一类，Gate A1 split oracle 支持第二类。

**MVE A：MBR。**

64 FFBS samples中选 minimum Bayes risk candidate；utility为 junction/exon exact event composite。

**MVE B：merge proposal。**

对 adjacent same-strand genes构造 forced no-intergenic candidate，重新 exact decode；score = CRF posterior + optional pLM。

**baseline。** Viterbi + frozen posterior threshold；以及 simple “merge if gap<L” rule作为非 ML baseline。

**hard GO。**

- MBR alone：median **+1.0**；
- merge alone：median **+1.5**，fusion-induced exact errors不得增加 >0.5 pt；
- combined：median **≥+2.5** over frozen-threshold T2。

**成本假设。** **0–8 GPU-hours，2–4人日**；主要是代码而非训练。

**collision risk：中。** GeneCAD有 fragment merge，Tiberius有 structured HMM，但 T2 exact grammar + posterior candidate risk optimisation 的组合差异明显。GeneCAD repo目前仍将 fragment repair/refinement列为独立 pipeline阶段。citeturn448221search0

### Top 3：homology-guided uncertainty masking，而不是 homology pseudo-labeling

**核心假设。** 多 species training失败的关键不是“family diversity无用”，而是新增 annotation noise 抵消了 diversity；homology consensus 最适合识别“不要相信这个 label”的位置。

**MVE。**

取曾失败的 10-species corpus：

- Arm A：原 10-species labels；
- Arm B：random masking，与 C 相同 positions 数；
- Arm C：MMLR-only quality masking；
- Arm D：orthology-disagreement masking；
- Arm E：MMLR + orthology masking。

用 T2 partial-label partition function，不制造新的 hard labels。

Orthology可用 OrthoFinder；当前官方版本与方法均公开。citeturn643655search1turn643655search4

**最强 baseline。** 原 2-species T2，而不是失败的 10-species model。

**hard GO。** Arm D/E 相对 2-species baseline median exact CDS-chain F1 **≥+1.5**，且至少比 random/MMLR-only中最佳者 **+0.75**；orphan-gene recall下降 <1 pt。

**NO-GO。** 仍≤2-species baseline，或收益只出现在 homolog-rich genes。

**成本假设。** orthology/preprocessing CPU；一次小规模 LoRA-CRF retrain，约 **20–80 GPU-hours + 3–6人日**，取决于你们现有训练吞吐。

**collision risk：中低。** GeneCAD已有 MMLR curation，但公开方法不是 orthology-disagreement + exact partial-label marginalisation；这是当前最有差异化的 training-time homology方向。citeturn448221search1

### 明确不进入 Top 3 的方向

**Soft comparative-teacher distillation** 只有在 D3 阳性且 Gate B 至少 intermediate 时才值得一个小实验。Contact-Distil 是范式 precedent，不是足够相近的任务 precedent。citeturn666723search0

**Ortholog invariance/contrastive learning** 当前停止：无直接成功 evidence，且与 hard labels高度重复。

**PhyloGPN-style continued pretraining** 当前停止：PhyloGPN 的 scientific result是真实的、正式发表的，但当前 maintained code不支持该 training workflow，且 PlantCAD2本身已高度 phylogenetically pretrained。citeturn972980search1turn972980search5turn472561view0

### 三个会真正改变方向的开放问题

**开放问题一：Gate C recoverable structures 中，有多少翻译后 protein 真正不同？**  
若 >70% 都有可观的 amino-acid difference，pLM reranking 的 ceiling 很高；若 >40% 完全 identical，Top 1 会下降，D5 splice-sensitive DNA feature/MBR 会升到第一。

**开放问题二：D1 显示 plant 1:1 ortholog 的 exact CDS-chain conservation究竟有多高？**  
若 exact projection ≥60%、intron+phase ≥85%，training-time homology重新有强生物学基础；若 exact projection <30%，则 homology应主要用于 soft uncertainty、不是结构一致性。

**开放问题三：10-species failure 是 annotation noise 还是 optimisation/domain dilution？**  
若 homology/MMLR masking能把 −0.96 反转到 +1.5 以上，training-time homology成为真正可发表方向；若所有高质量 curation仍无效，则应基本终止 supervised homology路线，把资源集中到 inference decision layer。

### 短期行动清单

1. **先跑 D2 的 zero-cost observability audit + ReelProtein/ESM reranking。** 在 Gate C recoverable errors 上先统计 identical-protein ceiling；随后固定 A.th/rice 权重测试 panel。ReelProtein model bundle 已公开，可直接作为第一 scorer。citeturn766636search9  
2. **同时跑 D4 MBR。** 不加任何外部信息，用现有 64 FFBS samples测试 MAP 是否真的是主要 decision bottleneck；这是最干净的 Gate C follow-up。  
3. **实现 scored split proposal。** 不复制 GeneCAD 的“合法 ORF即 merge”，而使用 T2 posterior \(P(\text{no-intergenic})\) + optional pLM score；与内部 A1 +3.72 oracle ceiling直接对应。GeneCAD公开 fragment reconnection可作为工程参考。citeturn448221search1  
4. **跑 D0+D1，但把 D0只解释为 correlation，把 D1作为真正 evolutionary-structure diagnostic。** OrthoFinder用于 strict orthology；MMseqs2用于 family detectability。citeturn643655search1turn917523search5  
5. **等 Gate B 冻结结果后再决定是否做任何 distillation training。** 若 Gate B NO-GO，停止 comparative teacher/orthogroup pretraining；若 GO，也只先做同 state-space 的 `T2+hint posterior → T2` source-labelled distillation，而不是直接蒸馏 AUGUSTUS-CGP/BRAKER internal states。

综合当前证据，**“training-time homology 是 T2 下一步主线”这一命题已经不成立；“evolutionary/family knowledge 还能否通过 candidate scoring 改善 single-sequence gene structure selection”仍然非常成立，而且现在有 Gate C 直接支撑。** 这两者应明确分开。