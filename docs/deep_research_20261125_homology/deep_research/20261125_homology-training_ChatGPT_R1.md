# 用 orthology / paralogy / gene-family structure 训练“真正 de novo”的基因结构预测器：证据、空白与项目优先级

## 结论与证据边界

**结论是“值得做，而且目前看并未饱和”，但最有希望的不是把 ortholog 当作额外输入，而是把同源关系变成训练期约束或 privileged information。** 截至 2026 年 11 月，我检索到的文献已经分别证明了三件事：第一，比较基因预测几十年来反复证明 homologous genomes / proteins 含有大量能修正 exon boundary、遗漏 exon 和 gene model 的结构信息；第二，`PhyloGPN` 已经证明可以**只在预训练时使用多物种 alignment + phylogeny、推理时只看单条 DNA**；第三，`Orthrus` 已经直接用 orthologous transcripts / splice isoforms 做 contrastive pretraining，而蛋白领域的 `trRosettaX-Single` 又证明了“MSA-rich teacher → single-sequence student”这种知识蒸馏路线可以成立。citeturn892266search0turn892266search1turn436155search7turn436155search0turn896140search0

但需要把这个判断收紧到你真正关心的问题：**本次检索没有找到已经发表、并且明确做到“orthogroup-aware training / consistency / distillation → 完整 eukaryotic exon–intron gene model → inference 时仅 target genome sequence”的工作。** `PhyloGPN` 最接近训练期 phylogeny，但其 BEND “Gene Finding” 是逐位点 segmentation/probing，不是 exact transcript/gene grammar；`Orthrus` 最接近 ortholog-group contrastive learning，但对象是 mature RNA；`GeneCAD` **[预印本]** 最接近你的 gLM + structured CRF 架构，但没有显式 orthogroup grouping；`ANNEVO` 明确建模多物种 evolutionary relationships，但公开论文/训练说明中我没有找到“按 orthogroup 配对并施加一致性损失”的证据。这个“没找到”是**检索结果的缺口，不是证明无人做过**。citeturn436155search7turn436155search0turn366026search0turn366026search1turn649670search2

下文统一区分三种范式：**A = homology 只在 inference/prediction 时作为输入；B = homology 只用于 training/pretraining，而 inference 是 single-sequence；C = training 和 inference 都依赖 homology/evidence。** 对你们的目标，只有 **B** 是直接命中；A/C 主要用于证明“可提取的信息量”和提供 teacher / upper bound。

我采用三个假设。第一，“gene structure”主要指 protein-coding locus 的 CDS exon/intron、splice sites、start/stop 和完整 gene/transcript exact match；UTR 与 alternative isoforms 是次级目标。第二，“sequence-only inference”意味着部署时不允许查 MSA、orthogroup、protein DB、RNA-seq 或参考注释。第三，“generalise to new species”应至少包含 **species holdout**，更严格地还要包含 **orthogroup/family holdout**；两者不能混为一谈。

## 比较基因预测真正告诉了我们什么

经典 comparative gene prediction 给出的信息非常一致：**evolutionary conservation 最能修正的不是“这个地方像不像 coding”这一件事，而是 exon 边界、完整 exon 选择以及跨多个 exon 的 gene structure coherence。** 但这些结果绝大多数属于 A/C——它们需要 informant genome、protein、WGA 或其他 evidence 在预测时仍然存在，因此**不能直接声称这些收益会留在一个 test-time sequence-only 模型里**。

| 方法 | homology 使用方式 | 主要结果与 truth/evaluation | 对“single-sequence inference 后收益是否保留”的含义 |
|---|---|---|---|
| **TWINSCAN** | A；target human + aligned mouse conservation | 在 14,060 个 RefSeq transcripts、12,516 个非重叠 loci 上，exact coding-gene sensitivity 从 GENSCAN 的 **8.91%** 到 mouse-assembly TWINSCAN 的 **14.31%**；specificity **2.62%→6.99%**；exact exon Sn **68.48%→71.21%**，Sp **24.45%→40.61%**。citeturn892266search7turn892266search4 | **未证明保留。** mouse alignment 是 prediction feature。 |
| **N-SCAN** | A；target + informant alignment | 在后来 CONTRAST 的同类 human benchmark 中，N-SCAN(mouse) exact gene Sn/Sp 为 **35.6/25.1%**，exon Sn/Sp **84.2/64.6%**。citeturn892266search8turn892266search0 | 未证明；prediction 时仍需 informant。 |
| **CONTRAST** | A；discriminative multi-informant prediction | human exact coding structure：N-SCAN(mouse) → CONTRAST(11 informants) 的 gene Sn **35.6→58.6%**、Sp **25.1→35.5%**；exact exon Sn **84.2→92.8%**、Sp **64.6→72.5%**。作者概括为 gene sensitivity **+65% relative**、exon error rate **−46% relative**。citeturn892266search8turn892266search0 | 这是非常强的“homology 有结构信息”证据，但不是 B。 |
| **AUGUSTUS-CGP** | A/C；multi-genome alignment，可同时利用跨物种 evidence | D. melanogaster de novo exact exon Sn 为 **76.37%**；若把与真 exon 至少 80% overlap 计为正确则为 **89.94%**，说明大量错误是 near-miss boundary errors。比较版本在论文 benchmark 上高于 standard AUGUSTUS；一张论文表中 gene Sn/Sp 为 **63.10/64.86%** vs **56.48/60.01%**。citeturn892266search1turn892266search2 | 没有 clean “去掉 MSA 后还剩多少”的 ablation。 |
| **CESAR / CESAR 2.0** | A；reference exon/gene + WGA projection | CESAR 能识别 **326/360 = 91%** 的真实 shifted splice sites；跨测试条件 splice realignment accuracy 至少约 **89%**，并把比较注释中的 splice-site mutation artifacts 从约 **1.7–2% 降至 0.17–0.19%**。CESAR 2.0 把 correctly annotated exon precision 从 **95.9% 提高到 96.3%**。citeturn768580search0turn768580search43turn768580search1 | 很强地说明“最可蒸馏的信号”包括 splice shift / frame-aware boundary，但 inference 依赖 reference+WGA。 |
| **TOGA / TOGA2** | A；reference annotation + whole-genome alignment | TOGA 将 exon projection、orthology 与 gene-loss classification 结合；TOGA2 **[预印本, 2026]** 改为 exon-wise pipeline，报告 memory 降 **513×**、runtime 降 **6.1×**，目标仍是从已注释 reference 向 query genomes 做 comparative annotation。citeturn436155search3turn436155search4turn436155search8turn436155search9 | 不能直接部署为 sequence-only；非常适合作为 privileged teacher。 |
| **GeMoMa** | A；reference gene models + intron-position conservation | 核心信息不是单纯 protein similarity，而是**保守 intron positions / phases**；官方工具仍要求 reference annotation / protein/CDS，并可融合 RNA-seq。citeturn892266search3turn892266search5turn892266search6 | 对你们最重要的启发是：family 中可迁移的是“结构关系”，不只是 sequence similarity。 |
| **miniprot** | A；protein-to-genome alignment | 作为高速 spliced protein aligner，它给 GALBA 等 pipeline 提供 homolog evidence，而不是 sequence-only gene predictor。其核心价值是廉价产生高质量 homolog-derived hints。 | 不保留；它本身就是 test-time homolog lookup。 |
| **GALBA** | C；miniprot alignments 用于训练 AUGUSTUS，同时最终 prediction 继续用 hints | 大型 vertebrate genomes 上，论文报告 GALBA 相对 BRAKER2 的 gene-level F1 可提高 **10–30 percentage points**；效果随 donor–target distance 增大而下降。citeturn768580search2turn768580search4turn768580search5 | **不能归因于“training 后保留”。** 训练和最终 decoding 都吃 protein hints。 |
| **BRAKER2 / BRAKER3** | C；target-specific model training + protein/RNA evidence during prediction | BRAKER3 在 11 个 genome benchmark 中，相比 BRAKER1/2 的平均 transcript-level F1 约高 **20 percentage points**；它显式联合 RNA-seq、protein DB 与 target-specific statistical models。citeturn768580search3turn768580search7turn768580search24 | 这是 evidence-assisted upper comparator，不应当作公平 sequence-only baseline。 |

一个很有用的误差层面观察来自 AUGUSTUS-CGP：exact exon Sn **76.37%**，但允许 ≥80% overlap 后是 **89.94%**；论文据此估计，大约 **57% 的 exact false-negative exons 实际上非常接近正确边界**。citeturn892266search1 这与 CESAR 的 shifted-splice-site结果一起说明，你们若做 homology-aware loss，最值得优先约束的可能不是全段 representation，而是 **donor/acceptor choice、phase、start/stop 和 homologous exon presence**。

另一方面，最近 sequence-only 深度模型已经把基线抬得很高。2026 年 multi-clade `Tiberius` 在 33 个 species benchmark 上，相对 Helixer 的 gene-level F1 高 **12–37 pp**，相对 ANNEVO 高 **10–22 pp**；但作者也明确指出 Helixer 的 33 个 test species 中有 **17 个**出现在其 train/validation，ANNEVO 有 **2 个**，Tiberius 为 **0 个**。这说明现代 benchmark 的首要问题已经不只是 architecture，而是 split hygiene。citeturn649670search0turn649670search1 `ANNEVO` 在其自己的 12 个 model-species benchmark 中报告 gene-level F1 比 BRAKER3 高 **4 absolute points**、比 Helixer 高 **11 points**，但这些数字和 Tiberius 的跨物种 benchmark 不能直接横比，因为 split 和版本不同。citeturn649670search2

`GeneCAD` **[预印本]** 与你们最相似：PlantCAD2 embeddings + transformer + chromosome-scale CRF，并且 inference 只需要 DNA；其 v4 preprint 报告 5 个 held-out angiosperms 上 transcript F1 相比 Helixer/BRAKER3 平均约高 **9%**。但它的 conservation 来源主要是 foundation-model pretraining 和 sequence curation，而不是显式 orthogroup-pair training；因此它反而强化了一个项目机会：**在几乎相同的 structured-decoder setting 下，加 orthogroup-aware objective 是否还有独立增益？** citeturn366026search0turn366026search1

## 训练期 homology：contrastive、consistency 与 LUPI

最直接的正面先例是 `Orthrus`。它在 2026 年发表于 *Nature Methods*，以 mature RNA 为输入，用 biologically informed contrastive objective，把 10 个 model organisms 的 splice isoforms 以及 400+ mammalian species 的 orthologous transcripts 作为 positive pairs；模型下游仍然可以单条 transcript 输入。论文显示，这种目标产生了按 evolutionary / functional similarity 聚类的 latent representation，并且在多个 mRNA-property tasks 中提高 data efficiency。citeturn436155search0turn436155search1 官方 release 还给出 **887 million unique positive pairs** 这一训练规模。citeturn436155search11turn436155search14

但 `Orthrus` 并不是 gene-structure annotator。它看到的是 mature transcript，而你们需要恢复 genomic introns、splice boundaries 和 intergenic context。换言之，Orthrus 证明了**“orthology 作为 augmentation/positive relation 可训练”**，却没有证明“把 ortholog embedding 拉近”对 exact exon–intron structure 总是有利。特别是 paralogs、alternative exons 和 lineage-specific exon gains/losses 恰恰是不应该被强制 invariant 的部分。citeturn436155search0

DNA 侧也有更早的相关思想。Washburn 等人的 `Evolutionarily informed deep learning methods for predicting relative transcript abundance from DNA sequence` 使用 ortholog-aware 的训练设计来控制 shared evolutionary history；其任务是 expression prediction，不是 gene structure，但它说明**按 homolog groups 建模样本依赖性，而不是把每个 gene 当 IID 样本**，在 genomic prediction 里是有先例的。citeturn290755search33

真正与你们目标高度同构的是 `PhyloGPN`：它在 pretraining loss 中使用 whole-genome alignment 和 phylogenetic tree，但网络输入本身是一条长度为 481 bp 的 DNA；因此 inference 不再需要 alignment。citeturn436155search7 在 BEND Gene Finding 上，`PhyloGPN-X` 的 MCC 为 **0.68**，与 Nucleotide Transformer 的 **0.68** 相当，高于 Caduceus 的 **0.54** 和基本 PhyloGPN 的 **0.50**；同一 benchmark 的 expert AUGUSTUS 为 **0.80**。citeturn436155search7 这是一条很重要的负面约束：**phylogeny-aware pretraining 可以把 comparative information 压进 single-sequence representation，但并不会自动把 gene finding 推到最强水平。**

对于你提出的 aligned-position consistency，我没有检索到一个已发表的 full-gene predictor 明确使用“aligned orthologous splice/exon positions 的 CRF marginals 应一致”这样的 loss。最合理的实现不是对整段 sequence representation 做 equality，而是只在**可建立可靠 correspondence 的结构事件**上做 soft consistency：homologous exon presence、donor/acceptor marginal、coding phase、start/stop；对于 intron interiors、UTR 长度、lineage-specific exon 和 duplication-specific remodeling 应 mask 掉。这个判断是方法推论，不是已发表结果。

LUPI / teacher–student 的蛋白结构领域给出了更强的类比。`trRosettaX-Single` 让 MSA-rich teacher 向 single-sequence student 蒸馏结构信息；student inference 不需要 MSA。citeturn896140search0turn896140search30 `DSM-Distil` 和 `Contact-Distil` 也都让高质量 MSA teacher 教低-homology student；在非常稀疏 MSA 情景，后者论文报告过相对 AlphaFold2 / MSA Transformer 的显著提升，不过这些 student 仍可使用低质量 MSA，因此不是纯粹 sequence-only。citeturn896140search3turn896140search1

因此，对基因结构最值得试的 LUPI 形式是：

> **teacher**：target sequence + WGA / ortholog exon alignment / TOGA-CESAR-type evidence → structured posterior；  
> **student**：target genomic sequence only → 同一个 exact gene grammar CRF；  
> **distillation target**：不是 hard pseudo-GFF，而是 exon-boundary marginals、phase marginals、segment score、gene-start/end uncertainty。

这比“直接拿 homolog-derived annotation 当 hard label”更合理，因为 teacher 最有价值的恰恰是它对 ambiguous local splice choices 的相对置信度。

## Homology-group pretraining：已经做到哪里，真正的空白在哪里

`GPN-MSA` 和 `PhyloGPN` 必须明确区分。`GPN-MSA` 用多物种 alignment 作为模型输入，因此**训练和推理都要求 aligned genomes**；当前 GPN 文档也明确把它列为 requiring aligned genomes at train and inference，并已转向后续模型。citeturn879279view0turn879279view2 它属于 C，而不是你需要的 B。

`PhyloGPN` 恰好把 comparative signal 搬到了训练 loss 中：alignment 和 phylogenetic tree 用于构造 evolutionary likelihood，模型在 deployment 时对单条 DNA 工作。citeturn436155search7 这是目前最关键的证明：**“evolutionary privileged information → sequence-only inference”在 DNA LM 上已经成立。** 但其 gene-finding evaluation 仍是 position-level task，并没有展示 exact transcript/gene reconstruction，也没有 orthogroup episode、gene-family-balanced sampling 或 exon-grammar consistency。citeturn436155search7

`Caduceus` 则不应被称为 homology-aware model：它的核心创新是 long-context、reverse-complement equivariance 等 sequence modeling properties，而不是把 explicit MSA/orthology 当作训练监督。因此它适合作为 architecture baseline，而不是你们构想的先例。citeturn879279view1

蛋白领域把“family structure”利用得更彻底。`MSA Transformer` 直接在大量 protein MSAs 上训练和推理，说明 family-level coevolution 能显著改善 protein representation，但部署仍需要 MSA，因此属于 C。citeturn681872search3turn681872search39 `ESM` 系列主要是大规模 single-sequence LM；其 downstream structural evaluations采用了 family/superfamily/fold 等严格结构划分，重要价值更多在**评估 OOD generalization**而不是显式 orthogroup objective。citeturn681872search0 `ProtMamba` 进一步探索了把 homologous proteins 作为 alignment-free context 来训练，说明“family episode”本身确实可以成为 pretraining unit。citeturn588098search2turn588098search6

而且 protein literature 很清楚地告诉我们 family leakage 有多严重。TAPE 的 language-model benchmark 中，同一 Transformer 的 accuracy 从 random-family setting 的 **0.45** 降到 held-out families 的 **0.35**，held-out clans 进一步降到 **0.28**。citeturn681872search37turn681872search6 这不能直接换算成 gene-F1，但它说明“random gene split 看起来不错”完全可能主要是 family memorization。

截至本次检索，**没有找到把 protein-family knowledge 直接迁移成 genomic DNA exon/intron exact prediction 的公开成功案例**。`GeneCAD` **[预印本]** 使用 protein LM 做 predicted protein plausibility screen，但这是 prediction 后的筛选，不是把 protein-family latent knowledge蒸馏进 DNA encoder。citeturn366026search0turn366026search1

因此，“pretrain on orthogroups rather than whole genomes”并非完全空白——在 proteins 和 mature RNA 上已经存在，phylogeny-aware DNA pretraining 也存在——但**“以 eukaryotic genomic orthogroup loci（包括 introns + flanks）作为 episode，学习 conserved gene grammar，再 sequence-only fine-tune 到 exact gene structures”仍是我没有找到直接先例的组合。**

这里也有一个根本风险：orthogroup-based genomic pretraining 依赖已有 annotation 才能定义 loci 和 CDS correspondences，因此它比 whole-genome self-supervision 更容易产生 annotation circularity；在 plants 中，WGD、tandem duplication、subfunctionalization 和多对多 orthology 会进一步把“family essential structure”这个假设变弱。因而**orthogroup 不应该等价于“结构必须相同”**，而应当提供 probabilistic correspondences 和 group-balanced sampling。

## Evaluation hygiene：species holdout 远远不够

这个项目最容易得到假阳性的地方不是模型，而是 split。

`SegmentNT` 是我检索到的现代 genomic foundation-model annotator 中少数明确处理 supervised homology leakage 的例子：其 human segmentation setup 用 chr20/21 test、chr22 validation、其他 chromosomes train，并通过 Ensembl BioMart **删除 test chunks 中包含 train/validation homologous genes 的样本**。citeturn436155search6turn436155search15 这是一个很重要的标准，因为“按 chromosome split”本身并不能阻止 paralog / homolog leakage。

相比之下，Tiberius、Helixer、ANNEVO 的主要 cross-species论证大多是 **species/clade holdout**。2026 Tiberius benchmark 的优势是它明确审计了 test-species overlap：33 个 test species 中 Tiberius 的 train/validation overlap 为 **0**，ANNEVO 为 **2**，Helixer 为 **17**。citeturn649670search0 但即便 Tiberius test species 完全没见过，也仍可能有大量 test genes 的 orthologs/paralogs 在 training species 中出现，所以这仍**不是 family holdout**。

此外必须再单独区分 **supervised leakage** 与 **foundation-model pretraining exposure**。假设你把所有 test orthogroups 从 supervised fine-tuning 中删掉，但 encoder 的公共预训练 corpus 已经包含 test species genome 或其近缘 genome，那么你只能声称“supervised family-unseen”，不能声称“整个模型从未见过该 family/species”。对于公开 gLM，很多情况下 pretraining exposure 甚至无法完整审计；这种情况应标为 **pretraining exposure unknown**，而不是默认 clean。

我建议把正式 benchmark 做成一个二维 crossed split，而不是一个 test set：

| strata | test species | test orthogroup 是否在 supervised train 出现 | 解释 |
|---|---:|---:|---|
| **Seen-family / unseen-species** | unseen | 是 | 测“跨物种迁移 family knowledge” |
| **Unseen-family / unseen-species** | unseen | 否 | **核心 generalization test** |
| **Lineage-specific / singleton** | unseen | 否 | 测方法是否因依赖 homology 反而伤害 novel genes |
| **Duplicated / many-to-many family** | unseen | family 可 seen，但 copy relationship 新 | 测 paralog/WGD robustness |

orthogroup split 应用 `OrthoFinder` 或 Ensembl Compara 建立，并做一个独立 family definition sensitivity analysis；不要用一个 family caller 的结果既定义训练 pair、又把它当作绝对真相。`OrthoFinder` 2026 v3 已显著扩展 scalability，并继续输出 rooted orthogroup gene trees 和 duplication events，因此非常适合做 split machinery。citeturn751367search0turn751367search1

指标必须以 **exact gene/transcript F1** 为主，而不是 nucleotide MCC。至少同时报告 exact CDS-exon F1、donor/acceptor exact accuracy，以及错误 taxonomy：1–3 nt splice shift、missed internal exon、false exon、wrong start/stop、gene split、gene fusion。AUGUSTUS-CGP 的 exact-vs-overlap差异已经说明，per-base 指标可以掩盖非常关键的 boundary failure。citeturn892266search1

aggregation 也要 family-aware：每个 species 等权、每个 orthogroup 等权，不能让大 gene families 通过数千个 paralogs 支配 loss 和 metric。训练时同理，建议对 family contribution cap 或 inverse-family-size sampling。最终统计最好以 **orthogroup 为 bootstrap unit**，而不是把 exon/genes 当 IID。

## 可复用代码、数据与现实工程阻塞

| 资源 | 当前可用性与价值 | 当前风险/阻塞 |
|---|---|---|
| **OrthoFinder v3** | 2026 年 *Nature Methods*；当前 GitHub repo 已到 v3 系列，支持 orthogroups、gene trees、duplication analysis 和 `--assign`，非常适合构造 family-balanced batches / holdouts。citeturn751367search0turn751367search1 | v3.1 起部分输出路径/文件名变化，例如 `N0.tsv` workflow 需要更新；要 pin version。citeturn751367search1 |
| **Ensembl Compara / Ensembl Plants** | release 116 / Ensembl Genomes 63 在 2026-06 发布；可获得 orthology、paralogy 和 Cactus/HAL alignments。citeturn751367search3 | **真实的 plant blocker**：两个大型 plant protein clusters 因 production constraints 有 incomplete/missing homology；其中一个 Panther subfamily 涉及 just over **200,000 genes**，历史上还因 **261 million ancient paralogies** 无法实际处理而省略部分关系。citeturn751367search4 |
| **PLAZA 5.0** | **134** 个 high-quality plant genomes，**5,882,730 genes**，其中 **5,274,684 protein-coding genes** 有预计算 families / phylogenetic trees；非常适合植物 orthogroup seed。citeturn751367search5 | 相比 2026 Ensembl/OrthoFinder 更新较旧；family definition 应与第二来源交叉验证。 |
| **23-way Brassicaceae Progressive Cactus alignment** | 2026-08 发布；**21 Brassicaceae + 2 outgroups**，HAL 包含 **23 extant + 22 ancestral nodes**。这是一个几乎为你的训练想法量身定制的 plant phylogeny/WGA dataset。citeturn751367search6 | companion de novo annotations 不应同时充当训练信号和独立 truth；来源 annotation 版本也跨多个数据库。 |
| **Brassicaceae gene-family companion set** | 2026-11 发布，包含相同 23 species 的 protein sequences、OrthoFinder output 和 homology screening，可直接和上面的 HAL 对齐。citeturn751367search7 | 很新；适合构造实验，不适合未经独立验证就称为 gold truth。 |
| **Orthrus** | code、pretraining、linear probing / fine-tuning 都公开，MIT license；还有 Hugging Face checkpoints。citeturn436155search0turn436155search11 | mature RNA domain，与 genomic intron structure 不同；可借 objective/data-loader，不应直接拿 checkpoint。 |
| **PhyloGPN / GPN** | 最重要的是 evolutionary loss formulation。citeturn436155search7 | 当前 GPN ecosystem 的部分 historical training/data-building code 已不如 inference path 完整；复现实验应准备自己重写 loss/data pipeline，而不是假定开箱即可训练。citeturn879279view2turn305291search9 |
| **ANNEVO** | 当前 repo 为 v2.3.3；2026-08 已 open-source training code。citeturn366026search4turn366026search5 | 许可证仅对 academic/government/nonprofit 免费；2026-06 曾修复错误上传的 Actinopteri model，说明 benchmark 必须 pin checkpoint/version。citeturn366026search4turn366026search7 |
| **GeneCAD** **[预印本]** | repo 活跃；structured CRF + gLM 路线与你们高度相近。到 2026 年 Zenodo 已出现 v0.6 系列历史版本。citeturn366026search2turn366026search3 | v0.1.0 曾有导致 low BUSCO 的重大问题，官方要求 ≥v0.2.0；因此引用论文结果时不能混用不同代码版本。citeturn366026search2 |
| **CESAR2 / BRAKER / GALBA** | 可作为 comparative teacher / evidence upper bound，而不是最终 student。CESAR2 repo 公开。citeturn768580search30 | teacher 的 reference annotations 与 evaluation truth 必须隔离，避免 circular pseudo-labeling。 |

对于 plant-focused 最小原型，**Brassicaceae 23-way HAL + OrthoFinder/PLAZA family mapping** 是目前非常实用的组合：WGA 提供 position correspondence，orthogroups 提供 sampling unit，species tree 提供 evolutionary distance。citeturn751367search5turn751367search6turn751367search7 但正式结果不能只在 Brassicaceae 做，因为它太容易演变成“close-family transfer”；至少还要加 grasses 和一个较远 eudicot clade。

## 跨领域中最值得借的四个模式

| 领域 | “group of related-but-different instances” 对应 | 已验证的核心现象 | 对 gene structure 必须改什么 |
|---|---|---|---|
| **Multilingual NMT / zero-shot translation** | translations ≈ orthologs；language ≈ species；shared semantics ≈ conserved gene grammar | Johnson et al. 的 multilingual NMT 表明，一个共享模型可利用 parallel-language supervision，并在某些未直接训练的 language-pair 上 zero-shot transfer。citeturn162391search0turn162391search48 | ortholog correspondence不是逐 token 完美翻译；必须允许 exon gain/loss、indels、duplications，而不是要求一一对应。 |
| **Mean Teacher / consistency regularization** | 同一图片不同 perturbation ≈ homolog loci 经进化扰动后的多个 views | Mean Teacher 证明，把 teacher/student 对不同 perturbations 的预测拉近，可以明显改善半监督泛化；其 CIFAR-10 4,000-label setting 报告 error **10.55%→6.28%**。citeturn162391search1turn162391search49 | 只对 evolutionary-conserved structural events 做 consistency；真实 biological divergence 必须 mask。 |
| **Cross-modal privileged-information distillation** | rich modality teacher ≈ MSA/WGA/homolog teacher；RGB-only student ≈ target-DNA-only student | cross-modal distillation 已多次证明，训练时可利用 depth/motion 等 privileged modality，而部署只保留 RGB stream。citeturn162391search27turn162391search12 | teacher signal 最好蒸馏 posterior / uncertainty，而不是 hard copy annotation。 |
| **Multi-view / co-training** | sequence view ≈ local DNA；evolutionary view ≈ homolog/MSA/phylogeny | co-training 的基本思想是不同 views 在训练时相互提供约束或 pseudo-label，而预测可以依靠目标 view。citeturn162391search30 | “views conditional independence” 在 genomics 中不成立；因此只能把它当优化直觉，不能照搬理论保证。 |

其中真正最像你们项目的不是普通 contrastive learning，而是**cross-modal distillation**：homology/WGA 是训练阶段的昂贵“第二模态”，最终 genomic sequence 是唯一部署模态。蛋白领域的 `trRosettaX-Single` 又提供了同领域的额外佐证。citeturn896140search0

## 项目排名与 go/no-go 设计

### 首选：Orthogroup-consistency fine-tuning

**核心假设。** 同一 orthogroup 中可以辨认出一组“结构事件”——homologous CDS exons、splice phase、donor/acceptor choice、start/stop neighborhoods——这些事件比原始 nucleotide sequence 更稳定；在普通 supervised CRF loss 外加入 **family-balanced, alignment-masked structural consistency loss**，能让 encoder/CRF 学到跨 species 更稳定的 decision boundary，而 inference 不需要任何 homolog。

这是我认为**风险/成本/新颖性比最好**的项目。最近工作中，`Orthrus` 已把 orthologs 用作 contrastive positives，`PhyloGPN` 已把 phylogeny 变成 training-only objective，Washburn 等已用 ortholog-aware training 处理 DNA prediction；但我没有找到把它们合并到 exact genomic gene-structure CRF 的论文。citeturn436155search0turn436155search7turn290755search33

最小实验不需要重新 pretrain 大模型。冻结或 LoRA-fine-tune 你们现有 encoder，保持现有 exact grammar CRF。对训练 loci 建 OrthoFinder groups；用 protein/codon alignment 把 CDS exon correspondences 投影回 genome，而**不要对 intron sequence 做强 alignment consistency**。loss 可以写成：

\[
L=L_{\text{sup-CRF}}
+\lambda_b L_{\text{boundary-cons}}
+\lambda_p L_{\text{phase-cons}}
+\lambda_z L_{\text{latent-contrast}}
\]

其中 `boundary-cons` 只比较被 alignment 支持为 homologous 的 donor/acceptor CRF marginals；lineage-specific exons、ambiguous many-to-many mappings 和低 alignment confidence positions 全部 mask。

**最强简单 ML baseline**必须是“同一个 encoder、同一个 LoRA budget、同一个 family-balanced sampler、同一个 CRF，但 \(\lambda=0\)”；否则收益可能只是更好的 sampling。**非 ML baseline**建议 AUGUSTUS ab initio，不给 target homolog/RNA hints；GeMoMa/GALBA/BRAKER3 另列为 evidence-assisted comparator，不能混入公平排名。

**Go/no-go 阈值——这是设计选择，不是文献数字：**至少在 3 个 orthogroup split repeats 上，held-out species 的 macro exact-gene F1 相对最强 sequence-only ML baseline **+2.0 percentage points**，并且 **unseen-orthogroup stratum 至少 +1.0 pp**；exact exon precision 不下降超过 **0.5 pp**。如果提升只出现在 “seen family / unseen species”，而 unseen-family 没提升，就判定主要是在利用 family memorization，而不是学 universal gene grammar。

**预期收益——假设，不是已发表结果：**我会先验押 **+2–5 pp exact-gene F1**，主要来自 missed internal exons 和 1–3 nt splice-site shifts；gene split/fusion 会有较小但可能可测的改善。这个预期来自 comparative methods 对 exon/boundary 的强收益，以及 AUGUSTUS-CGP/CESAR 的 near-boundary error pattern，而不是已有 homology-aware student 的 published number。citeturn892266search1turn768580search0

**碰撞风险：中等。** 最可能邻近的是 GPN/PhyloGPN 团队、Bo Wang/Orthrus 团队、Stanke/Hoff/Tiberius-AUGUSTUS 生态，以及 ANNEVO / PlantCAD-GeneCAD 团队；但当前公开工作各自只覆盖其中一部分。citeturn436155search0turn436155search7turn649670search0turn649670search2turn366026search1

### 次选：Comparative teacher → sequence-only CRF student

**核心假设。** 一个能访问 ortholog/WGA/reference annotation 的 teacher 会在 ambiguous splice/exon decisions 上给出比 sequence-only student 更好的 posterior；这些 posterior 的一部分其实可以从 target sequence 自身预测，因此可以通过 distillation “压缩”进 student。

这是最干净的 **LUPI** formulation。closest work 是 `trRosettaX-Single` 的 MSA-teacher→single-sequence student；gene annotation 侧最接近的 teacher 则是 CESAR/TOGA/TOGA2/AUGUSTUS-CGP。citeturn896140search0turn768580search0turn436155search9turn892266search1

teacher 不必是 end-to-end neural model。一个现实方案是把 WGA + CESAR/TOGA-type exon mapping + homolog protein alignment 组合成 soft evidence generator，再把 evidence 投影成同一 CRF state space 的 soft boundary/phase distributions。这样可以避免开发一个巨大 comparative neural network。

**Go/no-go 阈值——设计选择：**先测 teacher 相对 sequence-only baseline 是否真的存在可蒸馏 gap。若 teacher 在 exact gene F1 上只高 <3 pp，项目直接停止。若有明显 gap，则要求最终 student **保留 teacher-over-baseline gain 的至少 60–70%**，并且在 **unseen species + unseen orthogroup** 上至少高于 sequence-only baseline **1.5 pp exact-gene F1**。

**预期收益——假设：+1–4 pp exact-gene F1。** 最大收益仍应在 splice boundary、missing exon 和 partial gene；风险是 teacher 的很多信息在 target sequence 中根本不可辨识，student 无法“违反信息论”恢复它，因此 teacher–student gap 不可能全部保留。

**truth 设计尤其重要：**不能用 TOGA/CESAR projection 既做 teacher 又做 evaluation truth。test truth 应来自独立 curated reference，并优先限制到有 full-length transcript / Iso-Seq / manual curation 支持的高置信 loci；否则你只是在训练 student 模仿 comparative annotation bias。

**碰撞风险：中高。** Hiller/TOGA、Stanke/AUGUSTUS、PhyloGPN 与近期 gene-annotation foundation-model 团队都拥有做这件事所需的相邻技术。

### 第三：Orthogroup-centric genomic pretraining

**核心假设。** 把整个 genome 随机切片做 MLM/causal pretraining 时，模型主要按 genome frequency 学 signal；若把一个 training episode 定义为“同一 orthogroup 在多个 species 中的 genomic loci + flanks”，并加入 phylogeny-aware contrastive/denoising objective，则模型会更有效地分离 conserved structural signal 与 species/family-specific sequence variation。

closest work 分别是 `PhyloGPN` 的 phylogenetic DNA objective、`Orthrus` 的 ortholog transcript contrast、`MSA Transformer` / `ProtMamba` 的 protein-family context；我没有找到将三者直接扩展到**包含 introns 的 genomic orthogroup loci，并以 full gene structure 为 downstream endpoint**的已发表工作。citeturn436155search7turn436155search0turn681872search3turn588098search2

这是三项里计算与数据工程成本最高的。为了公平，最小实验必须与 whole-genome pretraining **严格匹配 token budget、species distribution 和 compute**，否则任何 gain 都可能来自“更有利的采样”。

**Go/no-go 阈值——设计选择：**同 compute 下，family-centric pretraining fine-tune 后在 unseen-family/unseen-species exact-gene F1 至少 **+1.5 pp**，且 lineage-specific/singleton genes 不下降；否则其 annotation-dependent data engineering 不值得。

**预期收益——假设：+1–3 pp exact-gene F1。** 我预期它的收益比 fine-tuning consistency 更小、更昂贵，但可能在 low-label species 更明显。最大的失败模式是 orthogroup preprocessing 把已有 annotation assumptions 写回 pretraining corpus，最终只得到更强的 family classifier。

**碰撞风险：高。** 这正位于 GPN/PhyloGPN、Orthrus、PlantCAD/GeneCAD 和新一代 evolutionary foundation-model工作的交叉点。

对三项排序，我会给 **Orthogroup-consistency fine-tuning > comparative-teacher distillation > orthogroup-centric pretraining**。原因不是第三项不新，而是第一项能用最少 compute 最快回答真正关键的科学问题：**在完全相同 sequence-only model 上，显式 family relation 是否提供独立于更多数据/更好 sampling 的 generalization gain？**

以下方向目前**不值得作为主项目**：

| 方向 | 为什么不值得 |
|---|---|
| 把 orthogroup ID / family embedding 作为正常 input | test 时新 family 没有有效 ID，而且极易变成 memorization；违反你真正关心的 deployment condition。 |
| 对所有 ortholog/paralog 表征强制完全相同 | exon turnover、sub/neofunctionalization、WGD 后 paralog remodeling 都是真实生物学；会抹掉应该保留的差异。 |
| 直接把 GPN-MSA / GPN-Star 当目标 backbone | 它们依赖 alignment at inference，不能回答 sequence-only deployment 问题。citeturn879279view2 |
| 只用 spliced transcript/protein family 做 pretraining | 会主动丢掉 intron length、splice-flanking genomic context、intergenic/repeat boundaries；可做 auxiliary task，不应做主信号。 |
| 只做 species-held-out benchmark | 不能区分 phylogenetic transfer 与 family memorization；SegmentNT 的 homolog-filtered split 已说明这个问题值得显式处理。citeturn436155search6 |
| 用 homolog-derived pseudo-label 作训练，又用同源 projection 作 truth | circular evaluation；几乎必然夸大收益。 |
| 把 BRAKER3/GALBA 的分数当公平 sequence-only baseline | 两者利用 target-time protein/RNA/homology evidence；应该作为“有外部证据时的上界/参考”，不是 deployment-matched baseline。citeturn768580search3turn768580search2 |

最终最值得验证的核心假设可以压缩成一句话：**不是“同一家族的 genes 应该长得一样”，而是“同一家族提供了带已知进化扰动的多视图样本，从中可以学习哪些 gene-grammar decisions 应保持、哪些允许变化”；如果把这种 selective invariance 编码进训练，而不是推理输入，那么理论上完全可能把一部分 comparative advantage ‘diffuse’ 进 sequence-only predictor。** 现有文献已经分别证明 comparative signal 很强、training-only phylogeny 可以工作、ortholog contrastive pretraining 可以工作、MSA-to-single-sequence distillation 可以工作；**尚缺的就是把这些证据在 exact eukaryotic gene structure annotation 上闭环，并用 orthogroup-held-out evaluation 证明它不是 family leakage。** citeturn892266search0turn436155search7turn436155search0turn896140search0