# gLM 驱动的真核基因结构注释：截至 2026-11-24 的技术版图、仍然开放的问题与可发表方向

## 结论摘要

截至 **2026 年 11 月 24 日**，单纯证明“DNA foundation model 可以做 ab initio gene annotation”已经不再具有明显新颖性。Helixer 已把深度网络与 gene grammar 后处理结合成可用的跨类群工具；Tiberius 把神经网络与可微 HMM 端到端结合，并在 2026 年扩展到多个真核类群；ANNEVO 已经把 Mixture-of-Experts（MoE）与进化分层建模引入 pan-eukaryotic annotation；GeneCAD、PlantGeneAnn、Carbon-A、GENATATOR 和 NTv3 又分别覆盖了 gLM+CRF、Mamba-MoE+semi-Markov、长上下文统一模型、Caduceus/RMT 和 1-Mb foundation-model annotation。换句话说，**“pretrained gLM + per-base classifier + grammar decoder”本身已经接近拥挤赛道**。citeturn598008search0turn497481search0turn497481search1turn508917search0turn508917search3turn508917search5turn508917search8turn598008search2

当前真正没有被解决好的，不是局部 exon/splice-site 识别，而是**把局部高质量信号稳定地组合成完整、长距离、一致的 transcript/gene structure**。2026 年 Tiberius 的跨类群评估尤其说明这一点：相对于 evidence-assisted BRAKER3，Tiberius 的 exon-level F1 平均已经相差不超过约 **1 percentage point**，但 transcript 和 gene-level F1 仍分别低约 **9** 和 **12 percentage points**；与此同时，gene splitting 明显多于融合错误。这是一个重要诊断：下一步的主要瓶颈更像是 **long-range structural credit assignment / exon-chain consistency / uncertainty**，而不是再把局部 nucleotide classifier 做大一点。citeturn497481search0

因此，我认为最有希望形成**清晰、可证伪、且不是仅靠模型规模的发表主张**的方向依次是：

1. **Hierarchical long-gene memory + exact structured decoding**：显式维护“当前开放 gene/transcript 的长程状态”，而不是只依靠 backbone 在几十 kb 到 1 Mb 内隐式记忆；重点证明它改善的是长 intron / 多 exon gene 的完整重建，而非单纯提高 base accuracy。
2. **Privileged comparative/evidence teacher → sequence-only student**：训练时用多序列比对、protein/RNA evidence 或 BRAKER3/TOGA 等强 teacher，推理时仍只需 FASTA；目标是把 comparative biology 的信息蒸馏进真正 ab initio 模型。
3. **Sequence-only multi-isoform structured prediction**：从“每 locus 一个 primary model”提升到一个校准过的 transcript set；这是生物学上最明显的当前缺口之一，但 ground truth 和评价最难，风险也最高。

反过来，**“just add MoE”不值得做；“把 context 从 100 kb 拉到 1 Mb”本身也不值得做；仅换成 RC-equivariant backbone、CRF/HMM/semi-Markov、或直接套 RLHF 也不足以构成有说服力的新工作**。这些方向中多数已经存在直接先例，或者没有证据表明它们解决当前最主要的 gene-level error。citeturn497481search1turn598008search2turn103358search0turn103358search5turn508917search0turn508917search5

一个需要贯穿全文的评价原则是：**不要把 nominal context、effective context、decoder span、training-set novelty 和 benchmark novelty 混为一谈。** 例如 NTv3 的公开 annotation 模型可以接受 **1,048,576 bp** 窗口，但这是输入长度；它不等于模型对 1 Mb 内任意两点都有效利用，也不等于 Viterbi decoder 能解决所有跨窗口 gene linkage。反过来，PlantCAD2 的预训练窗口只有 **8,192 bp**，但它可以作为 downstream gene model 的局部 representation。模型预训练阶段见过测试物种的 raw DNA，也与 annotation head 在监督训练中见过该物种的 labels 完全不同；未来 benchmark 应分别审计这两类 leakage。citeturn598008search2turn598008search3

## 2023–2026 的 gene-structure annotation 版图

### 主要方法及其真正输出

下面的“gene-level”只指**完整结构精确恢复**，而不是 nucleotide/exon overlap。不同论文的 exact-match 定义并不完全一致，因此不应把不同论文中的数字直接横向排序。

| 方法 | 公开日期 / 当前可核实版本 | 核心架构与上下文 | 输出 | 类群与训练 | 评估与已发表结果 |
|---|---|---|---|---|---|
| **Helixer** | 完整工具论文 2025-11-24；论文使用 **v0.3.0** | convolutional + bidirectional recurrent network；训练片段 **21,384 bp**；HelixerPost 为生物约束 HMM | base-wise genic class + phase → GFF3 primary gene models；一个主要模型/locus | fungi、plants、vertebrates、invertebrates，另有 mammal model | 论文以最长蛋白 isoform 为 reference，并比较 AUGUSTUS 等；其价值是把早期仅 per-base 的 Helixer 变成真正 gene caller。citeturn598008search0 |
| **Tiberius** | 原 mammalian 工作 2024；多类群版 **2026-11-24**，论文归档 **v2.0.0** | CNN/LSTM + end-to-end differentiable HMM；约 **500 kb** tile，并可对跨边界 locus 再做更长处理 | 完整 CDS gene models；单 primary path | Mammalia 后扩展到 Mesangiospermae、Fungi、Vertebrata、Insecta、Chlorophyta、Bacillariophyta | 2026 版在 **33** 个四工具共同 benchmark species 上，gene-F1 比 Helixer 高 **12–37 pp**、比 ANNEVO 高 **10–22 pp**；但 BRAKER3 overall gene-F1 仍约高 **12 pp**。17/33 benchmark species 在 Helixer train/validation 中，2/33 在 ANNEVO 中，Tiberius 为 0，因此这个 head-to-head 不能视为完全对称训练集比较。citeturn497481search0 |
| **ANNEVO** | Nature Methods，**2026-03-12** | genomic LM + Distal Information Modeling + lineage Joint Evolutionary Modeling；论文称为 **Mixture-of-Experts**，含多个 lineage sub-networks 和 controller；随后 Viterbi-like gene grammar | primary gene structure | pan-eukaryotic；论文 benchmark **566 species** | 论文在 12 model species 上称 gene-level F1 相对 BRAKER3 高 **4 pp**、相对 Helixer 高 **11 pp**；nucleotide-level mean F1 **0.92**、recall **0.922**。但 2026 Tiberius 的独立重跑显示在其 33-species benchmark 中 Tiberius 全部 exon/transcript/gene F1 更高，因此 ANNEVO 的论文优势并非跨 benchmark 稳定。citeturn497481search1turn497481search0 |
| **SegmentNT** | Nature Methods，**2025-10-29** | NT-Multispecies-v2 **500M** + 1D U-Net；6-mer；train **30 kb**，RoPE extrapolation 最佳约 **50 kb** | **14 个 multilabel per-nucleotide tracks**；不是完整 gene grammar | human + multispecies extension，覆盖 animal/plant generalization | 在 nucleotide segmentation、splice sites、UTR、regulatory tracks 上强；论文报告 50-kb 输入时 14 类平均 MCC **0.47**，100-kb 为 **0.45**。因为本身不产生严格的完整 CDS path，不能拿其 nucleotide F1 当 exact-gene F1。citeturn598008search1 |
| **GeneCAD** | bioRxiv **preprint**；当前检索到 v4，2026 年更新 | **PlantCAD2 + ModernBERT + chromosome-scale CRF**；CRF 显式控制 feature order 与 splice phase | GFF3 coherent gene models；ReelProtein 可后筛 | 主要 angiosperms；repo 另提供 **experimental vertebrate** model | 它与“gLM feature + chromosome-wide structured decoder”极接近。论文主张 sequence-only、无需 transcript/protein evidence；因此“加 CRF”本身已经不是开放创新。citeturn508917search0turn508917search1 |
| **PlantGeneAnn** | bioRxiv **preprint**, **2026-06-26** | Mamba-MoE DNA encoder + U-Net decoder + **semi-Markov model**；strand-specific | per-base states → valid gene models | 当前 preprint 的一个版本描述 9 个高质量 plant annotations；另一公开版本/项目摘要描述扩展训练到 **40 angiosperms**，20-species benchmark；应明确版本差异 | 扩展版本报告 exon/intron/locus F1 分别 **0.856/0.880/0.707**；在 *Physcomitrium patens* 上 LoRA adaptation 将 locus F1 从 **0.581** 提至 **0.736**。这直接说明 lineage adaptation 有现实收益。citeturn508917search5turn508917search6turn508917search7 |
| **Carbon-Annotator / Carbon-A** | bioRxiv **preprint**, **2026-10-20** | **1.2B** bidirectional encoder，继承 GENERator long-context design；6-mer；**98,304 bp** receptive field；forward/reverse heads | per-base CDS probability → pipeline 解码成 genes/mRNAs/CDS，并给 gene confidence | 一个 checkpoint 覆盖 mammals、other vertebrates、invertebrates、plants、fungi、protozoa | 在作者的 **42-genome** benchmark 中报告 overall nucleotide/exon/gene F1 最优；公开模型卡说明 98,304-bp window、**6,144-bp** overlap。其 temporal holdout 和 independent experimental checks 比单纯随机 species split 更值得借鉴。citeturn508917search3turn508917search4 |
| **GENATATORs** | bioRxiv **preprint**, **2026-06-17** | 两条路线：**Caduceus-PS** SSM 和 **GENA-LM + Recurrent Memory Transformer**；最终扩至 **250 kb**；39 mammalian species | exon/CDS/UTR/lncRNA segmentation，并构造 gene annotation | mammals 为主要训练域；另测 13 远缘 species、plants/fungi first-pass | 论文报告 Caduceus-PS 在其 full-gene segmentation benchmark 最佳，且完整重建 gene 的数量超过 AUGUSTUS **2×**；作者同时指出目前任何模型对其 human full-gene benchmark 都仍只能完整分割约 **30–40%** 的 gene，说明 full structure 远未饱和。citeturn508917search8 |
| **NTv3** | 2026 当前公开版本 | U-Net + **14-layer Transformer**，约 **703.4M** annotation model；single-nucleotide/soft-mask vocabulary；release window **1,048,576 bp** | **15 per-base states + Viterbi** → both-strand GFF3 gene models | 独立 mammal / plant / insect annotation checkpoints | 这是目前最直接反驳“只要上 1 Mb context 就是创新”的例子。官方 docs 明确 full FASTA→GFF3，并给出 1-Mb release context；earlier checkpoints 使用不同架构，做 benchmark 必须 pin commit/version。citeturn598008search2 |
| **Vipsania** | bioRxiv **preprint**, 2026；公开 v1.x 软件 | unsupervised / self-supervised genome-specific adaptation + differentiable HMM | GFF3/CDS/protein | pan-eukaryotic clade models，可对 target genome 无标签继续训练 | 它的重要性不是某个 headline F1，而是直接占据了“**test-genome unsupervised adaptation**”这一想法：如果新项目做 test-time training，必须明确超过 Vipsania，而不能把“在新 genome 上继续自监督”当 novelty。 |
| **OrionGeno** | bioRxiv **preprint**, 2026 | phylogeny-aware multispecies deep model，端到端预测 gene structures、UTRs/repeats 等 | full annotation | animals、plants、fungi 等广泛真核类群 | 公开 benchmark 覆盖多类群，但截至本次检索，其可比的 exact-gene benchmark 与版本定义没有 Tiberius 2026 那样统一；适合作为 broad-coverage competitor，而不宜用其作者自报总体数字直接与别篇论文拼排行榜。 |
| **GENERanno / GENERator CDS annotator** | GENERator preprint 2025；annotator preview 2026 | GENERator family 的 long-context eukaryotic LM；公开 CDS token-classification/checkpoint 与脚本 | CDS annotation；公开资料中的完整 gene-model benchmark 仍不充分 | eukaryotic pretraining | 更适合作为可实验的 foundation-model baseline，而不是当前已经被独立证明的完整 gene annotator。 |

这里有两个容易被忽略但对论文结论非常关键的事实。第一，**SegmentNT、AlphaGenome 等 sequence-to-track 模型不能与 full gene caller 等同**；前者即便在 splice-site/base classification 上非常强，也没有自动解决 exon chaining、frame consistency、start/stop pairing 和 locus separation。SegmentNT 的原始定义就是多标签 nucleotide segmentation。citeturn598008search1 第二，**工具版本正在迅速变化**：NTv3 文档明确指出 earlier `*_pre/*_post` checkpoints 已被不同架构替换；因此 2026 年论文之间对“NTv3”的比较可能实际比较的并不是今天可下载的同一模型。citeturn598008search2

### 哪些类群已经真正有竞争

动物目前最拥挤：Tiberius、ANNEVO、Carbon-A、NTv3 mammal/insect、GENATATOR、Helixer、SegmentNT multispecies 都能进入动物测试，其中 mammals 尤其密集。植物也已经迅速拥挤：Helixer、Tiberius、ANNEVO、GeneCAD、PlantGeneAnn、Carbon-A、NTv3 plants 都存在。Fungi 相对更开放，但 Helixer、Tiberius、ANNEVO 和 Carbon-A 已覆盖；2026 Tiberius 结果表明 fungi 等若干类群中 sequence-only 模型已可逼近 evidence-assisted BRAKER3 的 exact gene-level performance，因此简单“把 mammal model 迁到 fungus”也不够新。citeturn497481search0turn508917search3turn598008search0

目前最有价值的 head-to-head benchmark 是 2026-11-24 的 Tiberius multi-clade study，因为它在相同流程下重新跑了 Tiberius、Helixer、ANNEVO 和 BRAKER3，并按 exon、transcript 和 gene exactness 分开评价；但它仍是 Tiberius 团队完成的 benchmark，并非中立社区 challenge，而且竞争模型的训练集覆盖并不对称。该研究还明确指出 Tiberius training species 与 test species 不重叠，而 Helixer 有 **17/33**、ANNEVO 有 **2/33** test genomes 出现在其 training/validation collection。citeturn497481search0

因此，**目前不存在一个真正类似 CASP/CAFA 的、同时审计 supervised labels、pretraining raw sequence exposure、reference quality、time holdout 和 evidence availability 的中立 eukaryotic gene-finding benchmark**。这是对公开证据的综合判断，而不是“搜索不到所以不存在”的绝对主张。最稳妥的论文设计应至少同时报告：base/exon exactness、exact transcript、exact locus/gene、split/fusion、BUSCO、protein homology support，以及在 long-read RNA data 上的独立支持率；并把“reference annotation exact match”与“biologically supported but absent from reference”分开。

### 已经明确暴露出的 failure modes

**长 gene / 多 exon / 长 intron** 是最重要的结构错误源之一。2026 Tiberius benchmark 中，各 ab initio 模型随 gene complexity 增加均变差，Helixer 和 ANNEVO 的下降尤其明显；Tiberius 的 split-reference rate 平均 **3.7%**，ANNEVO **3.1%**，而 fusion 除个别 genome 外通常低于 **3%**。这说明“错误把一个 gene 拆成多个片段”比大规模 gene fusion 更值得针对。citeturn497481search0

但这并不证明“context 不够长”就是因果。Tiberius 已经在约 500-kb tile 上运行并为 boundary-crossing genes 做更长处理，而 NTv3 已经提供 1-Mb input；尽管如此，exact-gene 层面仍与 BRAKER3 有明显差距。更合理的假设是：**长上下文只是必要条件之一，真正困难的是跨长 intron 保持同一 transcript 的结构状态、在多个局部合理 splice-site 中做全局选择，以及在 repeat-rich genome 中校准“继续当前 gene”与“结束/新开 gene”的概率。** 这是由 benchmark error pattern 支持的推论，而不是已证明机制。citeturn497481search0turn598008search2

**短 CDS / single-exon genes** 也没有解决。Tiberius 2026 benchmark 报告所有方法对短 CDS 都明显困难；在某个 insect single-exon setting 中 Tiberius precision 约 **18%**，而 ANNEVO 约 **74%**，说明不同 inductive bias 会产生完全不同的 locus-level behavior。citeturn497481search0 这类错误很可能与 ORF-like sequence、retrocopy/pseudogene、TE-derived ORF 和 genuine single-exon genes 的区分有关，因此单纯扩 context 未必是最有效治疗。

**alternative splicing** 仍是几乎所有主流 ab initio deep gene caller 的空白。Helixer 输出 primary gene models；Tiberius 是单 Viterbi path；ANNEVO 的主输出也是单结构；NTv3 当前 annotation pipeline 也是单一 decoded path。SegmentNT 和 AlphaGenome 可以预测 splice-related tracks，但它们不是 transcript-set gene callers。citeturn598008search0turn497481search1turn598008search2turn103358search7

**UTRs 和 noncoding transcripts** 的结果也不能从 CDS benchmark 推出。GENATATOR 特别把 full exon mRNA、UTRs 和 lncRNAs 加进 benchmark 后，Tiberius 的相对排名显著下降；这说明“CDS exactness”与“完整 transcript annotation”是不同任务。citeturn508917search8 论文如果主要报告 CDS gene-F1，应明确避免声称已经解决 general structural annotation。

**repeats、TE、pseudogenes 和 lineage transfer** 是另一个未解决区。Tiberius 2026 特别指出 large/repeat-rich genomes 和特殊 gene architecture 会显著降低准确率；作者还明确声明其 benchmark 没有系统覆盖 trans-splicing、noncanonical splice sites、very short exons with long introns 等困难情形。citeturn497481search0 因而“跨物种平均 F1”容易掩盖真正具有研究价值的 failure strata。

## LLM 与 sequence-model 技术：哪些值得迁移，哪些只是热点包装

### Long context：已经不是“有没有”，而是“是否真正利用”

当前 DNA models 的 nominal context 已经远超多数传统 gene finder：

| 模型 | 可核实 context | 关键点 |
|---|---:|---|
| **PlantCAD2** | **8,192 bp** | Caduceus-like bidirectional RC-equivariant **Mamba2**；65 flowering-plant genomes。citeturn598008search3 |
| **SegmentNT** | train **30 kb**；best reported extrapolation约 **50 kb** | 以原 NT 2,048 6-mer token context 通过 positional scaling 扩展；>50 kb 性能开始下降。citeturn598008search1 |
| **Caduceus** | 设计上处理“hundreds of thousands” nucleotide range | bidirectional + RC-equivariant Mamba；重要的是线性序列处理和 symmetry，而非某一个固定最大长度。citeturn103358search5turn103358search6 |
| **HyenaDNA** | **1,000,000 nt** | single-nucleotide；Hyena implicit convolution；每层全局 context。citeturn103358search4 |
| **Evo 2** | **1,000,000 tokens** | single-nucleotide；9-trillion-bp training corpus；1-M context 在 synthetic needle retrieval 上可用。citeturn103358search0turn103358search1 |
| **NTv3** | release length **1,048,576 bp** | 703M-class U-Net/Transformer annotation backbone，15-state Viterbi gene model。citeturn598008search2 |
| **Carbon-A** | **98,304 bp** | 6-mer、1.2B、bidirectional encoder；overlapping-window pipeline。citeturn508917search3turn508917search4 |
| **GENATATOR GENA-RMT/Caduceus** | final experiment **250 kb** | 直接测试 recurrent memory 与 SSM。citeturn508917search8 |
| **AlphaGenome** | **1 Mb** | sequence-to-function，不是 gene caller；同时预测 splice sites/junctions 和 thousands of functional tracks。citeturn103358search7 |

Evo 2 的 **1M** long-context recall 是真实被测试过的，不只是配置文件数字；论文用 needle-in-a-haystack 检查了完整 1M context retrieval。citeturn103358search1 但这类 synthetic retrieval 与“跨 300-kb intron 判断两个 exon 属于同一 transcript”仍有巨大任务差异。因此，gene annotation 里最值得做的实验不是“1 Mb 模型 vs 100 kb 模型”，而是**在相同 backbone width、training data、decoder 和 compute 下，系统改变 usable context，同时按 gene span 和 maximum intron length 分层评估 exact-gene F1**。

RoPE scaling 在这里属于低成本工程手段，而不是核心论文贡献。SegmentNT 已经做过 NTK-aware positional extension，并测试到 100 kb；其结果表明从 30-kb train length 推到 50 kb 有收益，但进一步拉长开始下降。citeturn598008search1 因此，在 gene caller 中仅做 YaRN/NTK scaling 很难形成新颖主张。

更有意思的是 **chunk recurrence / memory tokens / state-space global memory**。GENATATOR 已经用 GENA-RMT 证明 recurrent-memory DNA architecture 可行，而 Caduceus/PlantCAD2/Evo 2 说明 SSM/Hyena-like layers 可以把 nominal context 做得很长。citeturn508917search8turn103358search5turn598008search3turn103358search0 仍未被充分解决的是：memory 里应该存什么？对 gene annotation，最合理的不是通用 hidden-state cache，而是**“open gene state”**：strand、current phase、last accepted donor/acceptor、exon-chain embedding、distance since last coding exon、candidate locus identity，以及 uncertainty。把这些与 exact CRF grammar 结合，比简单缓存所有 token hidden states更有可解释性，也更容易做因果消融。

### Residual/depth innovations：技术上可试，科研优先级低

2025–2026 的 LLM 研究提出了 Hyper-Connections、Attention Residuals / layer-wise attention over earlier residual states 等方法，核心目标是改善深网络中的 representation collapse、gradient routing 和 layer utilization。它们最可能帮助的是**训练更深、更大的 backbone**，而不是直接修复 gene-model fragmentation。对一个已经基于预训练 gLM、主要瓶颈在结构解码的系统，这类改动应视为二级优化，除非你能先证明 backbone depth 是限制因素。

因此，一个有说服力的实验必须包含**same-parameter、same-FLOP、same-context**的 residual ablation，并且看 exact gene F1 而不仅是 pretraining loss。如果 Attention Residuals 只让 MLM loss 更低或 base F1 高一点，而完整 gene reconstruction 没变，就没有理由把它作为主线。当前 gene-annotation 文献还没有公开证据表明这类 residual redesign 是主要瓶颈；把 Kimi/Moonshot-style Attention Residuals直接移植进 DNA model应被表述为**探索性工程假设**，而非已有生物学证据支持的方向。

### Dynamic tokenization：有真正的研究问题，但必须保留 bp-level boundaries

BLT、H-Net、MrT5 和 Token Merging 的共同思想是：**不在所有位置付相同计算量**。这在 genome 上非常诱人，因为 megabase-scale sequence 中大部分位置并不是 splice/start/stop boundary。然而 gene annotation 与语言不同：一个碱基的偏移就可能改变 frame 或 splice site，因此不可逆地把 donor/acceptor 周围 token 合并掉会直接破坏目标。

真正值得研究的变体不是“DNA 用 BPE 还是 6-mer”，而是**boundary-aware adaptive resolution**：

- repetitive/intergenic/long intron interior 可以压缩为 coarse segments；
- candidate splice sites、start/stop、short exons 和 exon boundaries 保持单碱基 resolution；
- decoder 必须能够把 coarse representation 无损映射回 exact coordinates；
- coarse/fine partition 最好由一个轻量 boundary proposal network 学习，而不是固定 k-mer。

这类设计最像语音和视频中的 coarse global encoder + high-resolution boundary head，而不是传统 NLP tokenizer。当前主要 gene annotation systems 中，SegmentNT 使用固定 6-mer backbone 再上采样，Carbon-A 使用固定 non-overlapping 6-mers，PlantCAD2/Caduceus 和 HyenaDNA 则保留 single-nucleotide resolution；尚没有上述“learned compute allocation + exact structured gene decoder”的成熟直接先例。citeturn598008search1turn508917search4turn598008search3turn103358search4 这使它具备 novelty，但风险比 long-gene memory 高，因为收益可能主要是 speed 而非 accuracy。

### MoE：已经不能作为 headline

ANNEVO 已把自己定义为 **Mixture-of-Experts genomic language model**，其 evolutionary branch 由多个 lineage sub-networks 和 controller 构成；PlantGeneAnn 也已经公开使用 **Mamba-MoE**。citeturn497481search1turn508917search6 因此“lineage-specific experts”不再是新点。

更重要的是，ANNEVO 的高准确率不能被简单归因为 MoE。它同时改变了 training corpus、distal sequence modeling、evolutionary organization、decoder 等多个组成部分；论文虽有 ablation 指向 evolutionary/MoE component 贡献显著，但这并不证明 generic sparse MoE 是 gene annotation 的核心原因。citeturn497481search1

如果真要做 conditional computation，值得测试的是**error-conditioned experts**，而不是 taxonomy-conditioned experts。例如：long-intron expert、single-exon/pseudogene discriminator、repeat-rich expert、noncanonical splice expert。它的 novelty 会来自“专家对应已知 failure modes，并用 routing ablation 证明每个 expert 减少特定错误”，而不是来自 MoE 这个名称。

### Training：test-time adaptation 有价值，但“在新 genome 上继续 MLM”已经被占位

PlantGeneAnn 的 OOD bryophyte LoRA 实验已经证明少量 target-domain tuning 可以把 locus-F1 从 **0.581** 提高到 **0.736**；这是 supervised adaptation 的强证据。citeturn508917search6 Vipsania 更进一步，主张利用 raw target genome 做 unsupervised/self-supervised adaptation。因此新项目若做 test-time training，必须有比“继续 masked-LM pretraining”更明确的机制和 benchmark。

更值得尝试的版本是 **structure-aware unsupervised adaptation**：在新 genome 上联合优化 strand consistency、RC consistency、splice motif calibration、ORF-length prior、codon usage、repeat-aware negative sampling 和 prediction entropy，而不直接把当前模型自己的 gene calls当 pseudo-truth。这样可以减少普通 self-training 的 confirmation bias。

**self-training / distillation** 仍有空间，但最强形式不是“用更强 ab initio 模型教较小模型”，而是**privileged-information distillation**：teacher 可以看到 RNA-seq、protein alignments、multi-genome alignment，student 训练和推理时只看 DNA。这直接针对当前 BRAKER3 与 sequence-only 模型之间的结构准确率差距，同时保留 ab initio deployment。Tiberius 2026 的结果已经量化了 gap：overall exact gene-F1 仍约相差 **12 pp**。citeturn497481search0

**RL / preference optimization** 目前优先级低。gene grammar 已经有严格可计算的合法性约束，ground truth 也是结构化标签，不存在类似人类语言中“偏好难以微分”的主要问题。把 exact gene match、protein plausibility 或 BUSCO 当 sparse reward 做 policy optimization，通常比直接 structured loss、minimum-risk training 或 constrained marginal likelihood 更难训练，也更难解释。如果没有非常具体的非可微 biological reward，RL 可能只是增加复杂度。

### Structured prediction：已经成为常规配置，创新必须发生在“结构表达能力”上

当前工具已经覆盖了几乎所有经典方案：Helixer 用 HMM postprocessing；Tiberius 用 differentiable HMM；GeneCAD 用 chromosome-scale CRF；PlantGeneAnn 用 semi-Markov model；NTv3 用 15-state Viterbi decoder。citeturn598008search0turn508917search0turn508917search7turn598008search2 因而“把 LM 输出接 CRF”本身几乎肯定不够新。

仍开放的是：

**第一，multi-transcript / set-valued decoding。** 当前 grammar 大多寻找一个最高分 path，而真实 locus 是一个 transcript graph。把 structured layer从 Viterbi path 变成 splice graph / k-best structured set，并且对每条 isoform 做 calibrated confidence，是实质性能力变化。

**第二，segment-level latent variables。** semi-Markov 可以显式给 exon/intron segment 打分，但仍可以扩展成“gene-level memory state”，使多个隔得很远的 exons共享同一 latent locus representation。

**第三，confidence calibration。** Carbon-A 已经开始给完整 gene model 输出 model-derived confidence，这说明 gene-level calibration 正成为可用功能。citeturn508917search4 更进一步可以预测“exact structure probability”，而不是简单平均 per-base probability；这对 downstream annotation triage 很有实际价值。

## 双链、比较基因组与更多生物信息

### Reverse complement：处理两条链与 RC-equivariance 不是一回事

Caduceus 的核心创新是**架构级 RC equivariance**：reverse-complement 输入会对应地产生 transformed output，而不是靠训练 augmentation 希望网络学会 symmetry。citeturn103358search5turn103358search6 PlantCAD2 明确继承这一结构，并用 Mamba2 替换原 Mamba block。citeturn598008search3

但是很多 gene callers 虽不 RC-equivariant，也已经能处理两条链。Carbon-A 有独立 forward/reverse strand heads，并明确保留 opposite-strand overlapping coding regions；NTv3 的 Viterbi pipeline 也输出 both-strand gene models。citeturn508917search4turn598008search2 所以“加入 reverse complement augmentation”或“改用 Caduceus”本身不会成为足够强的新颖点。

真正尚未被充分利用的是**joint two-strand decoding**：两个 strand 不只是分别预测再合并，而是在同一 chromosome interval 上联合竞争/共存。对于真正允许 antisense overlap 的区域，模型应允许双 strand gene；对于 repeat-derived ORF 或误报则可以用跨 strand evidence 互相抑制。这比 RC-equivariance更接近 gene-calling 的具体错误机制，但需要特别小心，不能错误禁止真实的 overlapping genes。

### Comparative information：这是最强但也最容易失去“pure ab initio”身份的信号

传统 comparative gene prediction 已经证明多物种信息很强。AUGUSTUS-CGP 在 multi-genome alignment 上同步 gene finding；Tiberius 的 ClaMSA 模式也利用 phylogenetic coding signal；TOGA 则从 reference annotation + whole-genome alignment 转移 orthologous gene structures，因此它根本不是 ab initio 方法。把这些工具和 sequence-only gLM 放在同一“ab initio”列会混淆任务定义。

现代 gLM 也正在进入 phylogeny-aware / MSA-aware 路线，因此“把 conservation track 拼到输入”本身不会长期保持 novelty。更现实的三个设计层次是：

1. **comparative mode**：推理时显式输入 MSA/conservation；性能最强，但已经属于 evidence-assisted/comparative annotation；
2. **privileged training**：teacher 看 MSA/protein/RNA，student 只看 sequence；部署仍然 ab initio；
3. **consistency regularization**：训练 orthologous loci 时约束预测的 exon phase、splice graph 和 protein frame在物种间保持 evolutionarily plausible，而 inference 不需要 alignment。

对小团队而言，我最推荐第二层。它避免了建立完整 comparative infrastructure，同时可以用现成 BRAKER3、TOGA、ClaMSA 或 high-quality annotation 生成 teacher signal。这里的发表点必须是：**privileged signals 在 inference 时完全删除后，sequence-only student 仍在严格 time-held-out/lineage-held-out genomes 上改善 exact structure**，而不是“有 evidence 的模型当然更准”。

## 代码生态、可复现性与跨领域可借鉴方法

### 主要代码库现状

以下状态是**截至 2026-11-24 的公开页面观察**；GitHub/Hugging Face 的 star/download 数随时变化，无法从官方页面稳定核验的数值明确标记为 unavailable，而不伪造精确值。

| 工具 / 方法 | 公开实现 | 维护与 baseline 可用性 | 需要注意的问题 |
|---|---|---|---|
| **Tiberius** | Gaius-Augustus/Tiberius | 论文明确归档 **v2.0.0**；2026 多类群版本仍在活跃开发，MIT；**很适合作为 strongest sequence-only baseline**。citeturn497481search0 | 必须 pin exact release；不同 clade model 输入 masking/model width 不完全相同。 |
| **Helixer + HelixerPost** | Usadel Lab GitHub + Zenodo | 论文代码和模型均有 Zenodo archive；论文用 **v0.3.0**；可复现性较好。citeturn598008search0 | 较慢；primary isoform only；训练物种与 benchmark species overlap 需要审计。 |
| **ANNEVO** | 官方 GitHub / released models | 2026 有公开训练/推理代码；适合作为 broad-euk competitor。citeturn497481search1 | 原论文与后续 Tiberius benchmark 对相对排名不一致，因此不能只引用作者 benchmark。 |
| **GeneCAD** | `plantcad/genecad` | 当前 README 已有 plant model 和 **experimental vertebrate**；**最接近 gLM + CRF 的直接 baseline**。citeturn508917search1 | plant 仍是成熟主线；animal model 明确 experimental。 |
| **PlantGeneAnn** | `qzzhang0131/PlantGeneAnn` | README 已提供 inference、preprocessing、fine-tuning、SMM docs；非常适合作为 plant structured-decoder baseline。citeturn508917search7 | preprint v1/v2 的训练 species/规模描述已变化，benchmark 必须 pin manuscript + model release。 |
| **Carbon-A** | Hugging Face `HuggingFaceBio/Carbon-A-1.2B` | model card 直接给 FASTA→GFF workflow，且有 gene confidence；可用作 pan-euk large-model baseline。citeturn508917search4 | **1.2B** 参数和约 98-kb windows 对 24-GB GPU 可能较重；还需避免把作者 benchmark 当独立验证。 |
| **NTv3** | InstaDeep `nucleotide-transformer` + Hugging Face weights | 官方 docs 给完整 `ntv3-annotate` FASTA→GFF3；annotation models **703,446,690** parameters；baseline 非常重要。citeturn598008search2 | main branch 已移除 earlier architecture；必须 pin revision，否则“NTv3”不可复现。 |
| **SegmentNT** | InstaDeep GitHub/Hugging Face | 适合作为 per-base foundation-model segmentation control，不应冒充 full-gene baseline。citeturn598008search1 | output task 与 exact gene caller 不同。 |
| **GENATATORs** | 公开模型/代码以 preprint 项目为主 | 特别适合测试 Caduceus vs RMT，以及 UTR/lncRNA/full segmentation。citeturn508917search8 | preprint；benchmark task 与 CDS-only tools不同。 |
| **Caduceus** | Kuleshov-group/caduceus | ICML 2024 primary implementation，可作为 RC-equivariant backbone。citeturn103358search5 | 它是 foundation model architecture，不是完整 gene annotator。 |
| **HyenaDNA** | HazyResearch/hyena-dna | NeurIPS 2023 code公开，1M-context research baseline。citeturn103358search4 | human-reference pretraining 和 gene-calling task之间差距大。 |
| **Evo 2** | Arc Institute公开 weights、training/inference code | Nature 2026 明确公开模型参数、训练代码、OpenGenome2；用于研究 long-context representation 很强。citeturn103358search0turn103358search1 | **7B/40B** 级模型并不符合几张 24–48 GB GPU 的主训练预算；适合 feature/teacher experiment，不适合主干重训。 |

仓库里的“开放 issue 数”不应被当科研证据，但 issue 类型有价值：这类工具普遍仍有 strand/phase、GFF compatibility、超长 contig、memory、model version 和 empty/partial-output 等工程问题。对论文而言，最值得把这些转化成正式 benchmark category，而不是只修某个 issue。例如把 **gene crosses chunk boundary、noncanonical splice、phase error、single-exon false positive、repeat-associated split** 建成公开 regression suite，会比报告一个 aggregate F1 更有长期价值。

### 跨领域最值得借的方法

**Long-form ASR / speech segmentation → genome annotation。** 语音模型早已面对“局部 frame prediction 很容易，但要跨很长 recording 保持同一 utterance/speaker/context”的问题。其 chunked encoders、limited look-ahead、recurrent state 和 boundary-aware decoding可以直接映射为 genomic windows、flanking context、gene memory 和 exon boundary heads。需要修改的是：gene annotation 的边界必须达到单碱基精度，且 grammar 比 ASR segment boundary 更严格，因此 recurrence 应服务于 structured decoder，而不是替代 decoder。

**Long-document NER/coreference → long-intron gene linkage。** 文档模型常把近处 token 放在 local attention 中，把 entity representation 放进 persistent/global cache。这里最自然的类比是：exon 不是“局部 token”，而是一个 entity mention；gene locus 是跨数十到数百 kb 的 coreference chain。一个“open-gene cache”可以只保存少数候选 locus representation，而不用让每个 nucleotide 对所有历史 nucleotide 做 attention。这是我认为比 generic 1-Mb Transformer 更适合 gene annotation 的 inductive bias。

**Protein domain segmentation → exon/gene segmentation。** 蛋白 domain 方法常同时做 residue-level boundary prediction和 segment-level grouping。对 gene annotation 可以对应为 nucleotide-level splice evidence + exon/intron segment representation。区别在于 gene structure还有 reading frame、strand 和 start/stop grammar，因此 segment model 必须与 codon phase state 联合。

**Video temporal action segmentation → exon/intron chain。** 视频中一个 action 往往持续很长、boundary 很少，近年方法因此使用 boundary heads + segment queries，而不是对每帧做同样昂贵的 global reasoning。genome 可类似地在候选 splice/start/stop 位点使用高分辨率计算、在长 intron interior 用低分辨率 segment representation。这是 dynamic tokenization 在 gene annotation 里的更合理来源。

**Time-series segmentation → changepoint + state duration modeling。** semi-Markov/HMM 本身就是这一思想的成熟形式，因此这里的新价值不在“再加 duration prior”，而在 learned conditional duration：例如 intron length prior 不应只是 global distribution，而应取决于 lineage、gene state、repeat context 和 exon-chain embedding。

**Music transcription → paired onset/offset events。** note transcription 的 onset/offset pairing 与 exon donor/acceptor 配对非常相似；孤立的高概率 boundary 不应自动构成合法 event。可迁移的是 event-level confidence 和 set decoding，而不是把音乐 Transformer直接搬过来。对于 multi-isoform 项目尤其有启发，因为一个 locus像 polyphonic transcription：多个合法 transcript 可以共享部分“notes/exons”。

这些跨域映射的共同结论是：**应从“对每个 nucleotide 做更强分类”转向“少量高分辨率 boundaries + long-lived segment/entity state + globally constrained assembly”。** 这恰好与目前 gene-level error 比 exon-level error 更大的实证一致。citeturn497481search0

## 排名推荐、可证伪实验与不值得投入的方向

### 首选：Hierarchical Gene Memory + Exact Decoder

**核心假设。** 长 gene fragmentation 的主要原因不是模型不知道 splice motif，而是它在长 intron 后无法稳定保持“这是同一个尚未结束的 gene/transcript”的结构状态。一个显式、低维、可跨 chunk 传播的 **gene-state memory**，与现有 bp-level gLM features 和 exact CRF grammar联合，可以在不把整个 chromosome做 full attention 的情况下提高 long-gene exact reconstruction。

最近的工作已经非常接近，但没有真正做完这一点：Tiberius 已经有长 tile + differentiable HMM；GENATATOR 已经测试 RMT **250 kb**；NTv3 已经有 **1,048,576 bp** input；GeneCAD 已有 chromosome-scale CRF。citeturn497481search0turn508917search8turn598008search2turn508917search0 因而 novelty 必须是**explicit gene-level memory 与 exact decoder 的耦合**，并证明它优于单纯扩大 context。

最小实验应在**同一个 backbone、同一个 supervised dataset、同一个 CRF grammar 和基本相同训练 FLOPs**下做四组：短 context；长 context；短 context + recurrent gene memory；长 context + recurrent gene memory。按 maximum intron length、gene genomic span、exon count 和 repeats 分层。核心 endpoint 是 exact transcript/gene，不是 nucleotide F1。

本报告建议预注册的**实验判据，不是文献事实**：在 genomic span >100 kb 的 test genes 上，memory 方案相对 matched long-context control 的 exact-gene F1 至少提高 **5 percentage points**，同时全体 gene exact-F1 至少提高 **2 points**，而 exon-F1 改变不超过 **1 point**。后一个条件很重要：如果 exon F1 也大幅上涨，就无法证明解决的是 chaining 而不是局部 classifier。

最强 baseline 应至少包括当前 Tiberius multi-clade、NTv3 对应 clade、ANNEVO、Helixer；plants 额外加 GeneCAD 和 PlantGeneAnn；同时跑 **BRAKER3 + RNA/protein evidence** 作为 non-ab-initio ceiling，而不是把它混进同一赛道。Tiberius 2026 已经显示 BRAKER3 overall exact gene-F1 平均仍高约 **12 pp**，因此这是合理的现实上限。citeturn497481search0

ground truth 不应只用 old reference GFF。建议使用发布日在模型训练 cutoff 之后的新 assembly/reference，配套 Iso-Seq/long-read RNA evidence 做 error adjudication；明确区分“exact against annotation”和“reference missing but supported”。这同时解决 supervised leakage 和 reference incompleteness 两个问题。对于 pretrained gLM，要另外披露 raw DNA 是否可能进入 foundation-model pretraining，不要把它和 annotation-label leakage 混为一谈。

**collision risk：高。** 最可能撞车的是 Gaius-Augustus/Tiberius 团队，因为他们已经在解决长-range decoding；InstaDeep 的 NTv3 已经把 context 拉到 1 Mb；AIRI 的 GENATATOR 已经试 RMT/Caduceus；Hugging Face Bio/Carbon-A 已经做 long-context pan-euk annotation。citeturn497481search0turn598008search2turn508917search8turn508917search3 但“显式 gene memory + exact grammar + causal context ablation”仍然有清楚的差异化空间。

### 次选：Comparative/Evidence Teacher Distillation into a Pure Sequence Student

**核心假设。** BRAKER3、comparative alignment 和 protein homology 所提供的最大价值，不一定必须在 inference 时重新提供；这些信号可以作为 privileged training information，使 sequence-only student 学到更加保守的 exon chaining、ORF plausibility 和 lineage-specific splice grammar。

最近工作分别占据了相邻位置：Tiberius/ClaMSA 把 comparative signal作为 inference-time input；AUGUSTUS-CGP 是经典 comparative gene finder；TOGA 使用 reference annotation和 whole-genome alignment，因此是 annotation transfer；Carbon-A/ANNEVO等则主要从大量 supervised genome annotations 学泛化。真正的区分点应是：**teacher 在训练时拥有 MSA/RNA/protein，student 在测试时严格只有 FASTA**。

最小实验可以使用完全相同 student 架构，比较四种训练：reference labels only；BRAKER3 pseudo-label only；teacher probability distillation；teacher + evidence dropout/feature distillation。测试必须是 lineage-held-out 和 time-held-out，且 test species 的 RNA/protein evidence绝不能进入 student训练。

本报告建议的**预设判据，不是文献数字**：相对 labels-only student，在至少 **3 个 phylogenetically separated held-out clades** 上 exact-gene F1 均提高至少 **3 percentage points**，并且 improvement 在去除高-conservation genes 后仍存在。否则很可能只是把 orthology memorization 打包成“distillation”。

最强 baseline 是 sequence-only Tiberius/NTv3/ANNEVO/Carbon-A，再加 inference-time BRAKER3 作为 privileged ceiling。ground truth 优先用高质量 RefSeq/Ensembl annotation 加 independent long-read transcript validation；对 mammals 可以进一步用 curated transcript sets做高可信 subset，但不可只在 human 上证明。

**collision risk：中到高。** Gaius-Augustus/ClaMSA/Tiberius 团队最接近 comparative gene prediction；GPN/GPN-MSA 一类 phylogeny-aware gLM 团队可能从 representation side 进入；TOGA 团队在 annotation transfer 端最接近；Carbon-A 等 pan-euk teams也可能很自然地采用 evidence distillation。发表时必须用 matched-compute ablation证明“privileged teacher”而不是单纯更多 labels 驱动提升。

### 第三：Calibrated Multi-Isoform Gene-Graph Decoding

**核心假设。** 当前 single-path decoder 将 gene annotation 人为压缩成“一 locus 一 transcript”；如果 gLM 已能给出高质量 splice-site/exon potentials，那么把 decoder提升为**splice graph + calibrated transcript-set prediction**，可以在不使用 RNA-seq 的情况下恢复一部分 sequence-supported alternative isoforms，并明确表达“不确定但 plausible”。

这个方向与现有工具的差异最明显。Helixer 输出 primary gene model；Tiberius、NTv3 等当前 pipeline 也是单 path；SegmentNT/AlphaGenome 能预测 splice-related signals，但没有直接输出 calibrated full transcript set。citeturn598008search0turn598008search2turn598008search1turn103358search7 因而这是“meaningfully different”，而不只是更高 F1。

问题也最难：**sequence alone 不能确定 tissue-specific isoform usage**，reference transcript catalog 又严重依赖实验深度。因此论文不能声称“恢复真实全套 isoforms”，应更窄地声称“sequence-supported transcript set generation / splice-graph completion”。

建议先在 human/mouse/少数高质量 long-read species做。decoder 可以从现有 CRF potentials构建 DAG：candidate exons为 nodes、phase-compatible introns为 edges；然后用 set decoder或 k-best constrained paths输出 transcript proposals，并进行 locus-level calibration。可以把 AlphaGenome-like splice usage predictions作为 teacher，但最终 ab initio mode只使用 sequence。

本报告建议的**预设判据**：在 withheld long-read-supported transcript set 上，相对 single-primary decoder，locus-level “at least one exact supported alternative transcript recovered” recall 至少增加 **10 percentage points**，同时每 locus 额外预测 transcript 的 precision 不低于 **70%**；并且 canonical primary-transcript exact F1 不下降超过 **1 point**。这些数值是项目筛选阈值，不是已有文献结果。

强 baseline 包括 single-path version of your own decoder、Tiberius/NTv3/Helixer primary model以及 **BRAKER3 + RNA-seq** 的 evidence-assisted isoform pipeline。ground truth 必须优先来自 long-read Iso-Seq / direct RNA-seq 支持，而不是单纯把 GENCODE 中所有 historical isoforms 当完整 truth。

**collision risk：高。** Carbon-A、Tiberius、NTv3 团队都很容易把 single-path decoder扩成多 isoform；AlphaGenome 已经直接建模 splice junction usage。citeturn508917search4turn103358search7 但如果能先构建一个严格的 long-read multi-isoform benchmark，这本身就可能形成有价值的资源贡献。

### 不建议作为主项目的方向

**只加 MoE。** ANNEVO 已经把 MoE作为核心卖点，PlantGeneAnn也使用 Mamba-MoE；除非专家与具体 failure classes 一一对应并能通过 routing ablation证明机制，否则只是复刻热点。citeturn497481search1turn508917search6

**只把 context 拉长。** HyenaDNA、Evo 2、NTv3、AlphaGenome 都已经达到约 1-Mb 量级；“我们的 annotator 看 1 Mb”在 2026 年不再是新颖性。citeturn103358search4turn103358search0turn598008search2turn103358search7 真正需要证明的是 effective context 与 exact gene recovery之间的因果关系。

**只换成 Caduceus/RC-equivariant backbone。** Caduceus 2024 已正式提出 RC-equivariant bidirectional DNA modeling，PlantCAD2 2026 已继承，GENATATOR也直接用 Caduceus-PS。citeturn103358search5turn598008search3turn508917search8 可以作为 component，但不能作为 headline。

**只增加 CRF/HMM/semi-Markov decoder。** Helixer、Tiberius、GeneCAD、PlantGeneAnn、NTv3 已经把这些结构预测范式覆盖得很完整。citeturn598008search0turn508917search0turn508917search7turn598008search2 对已有 full-gene grammar CRF 的团队而言，再换 decoder family 的边际科研价值尤其低。

**RLHF / preference optimization 作为主线。** 目前没有清晰的 human-preference signal，gene legality又可精确编码；除非引入不可微 protein-function/evolutionary reward，否则 structured likelihood / minimum-risk objective更自然。这里目前缺少 direct gene-annotation empirical evidence，应视为 speculative。

**把 Evo 2 40B 之类大模型直接 fine-tune 成 annotator。** Evo 2 的 long-context能力真实且强，但其 **40B** 主模型和大规模训练设置与几张 24–48 GB GPU 的实验经济性不匹配；而且当前证据并不表明 gene caller 的主要差距来自 parameter count。Evo 2更适合做 frozen teacher、representation probe或小规模 adaptor，而不是你们的主架构。citeturn103358search0turn103358search1

**“再做一个 pan-eukaryotic universal annotator”。** Carbon-A 已经用单个 **1.2B** checkpoint覆盖 mammals、other vertebrates、invertebrates、plants、fungi 和 protozoa；ANNEVO也定位于 broad phylogenetic annotation。citeturn508917search3turn497481search1 如果没有新的 generalization mechanism 或严格 leakage-controlled benchmark，覆盖更多 taxa本身不够。

最终判断是：**这个领域没有饱和，但“模型组件”层面已经非常拥挤；真正仍开放的是结构化错误机制。** 如果已有系统确实能对长 region 做 exact CRF decoding，那么最值得利用的优势不是再追一个更大的 gLM，而是把论文问题定义为：“为什么局部 exon evidence 已经接近 evidence-based 方法，但完整 gene 仍失败？” 2026 年的 benchmark 已经给出了足够强的实证动机。围绕 **long-lived gene state、privileged comparative distillation、multi-isoform set prediction** 建立严格、版本锁定、training-leakage-audited、exact-structure benchmark，比再堆一个流行 LLM architecture 更可能形成有持续价值的工作。citeturn497481search0turn598008search2turn508917search8