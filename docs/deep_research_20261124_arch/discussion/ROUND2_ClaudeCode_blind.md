# ROUND2 盲评（Claude Code，未读项目结果）

范围：只读了三份摘要 `_summ_chatgpt.txt`(X) / `_summ_gemini.txt`(Y) / `_summ_claude.txt`(Z)，再用公开文献核对。检索工具只能拿到摘要页，凡未能核到原文的数字都标「未核实」。

## 0. 公开事实核对结果

| 条目 | 核对 | 来源 |
|---|---|---|
| Tiberius 多 clade 预印本 (Gabriel, Brůna, Stanke, Hoff)，6 个 lineage 模型（Mesangiospermae/Fungi/Vertebrata/Insecta/Chlorophyta/Bacillariophyta），33 物种 | 属实 | sciety 10.64898/2026.04.24.720536 |
| 同文摘要：gene F1 比 Helixer 高 12-37 pp，比 ANNEVO 高 10-22 pp；对 BRAKER3 只写 "approaches" | 与 X 的"exon 级约 1 pp、transcript/gene 级低 9/12 pp"无法直接对上，X 的数字未核实 | 同上 |
| ANNEVO：Nature Methods 2026-04, 23:740，MoE 基因组语言模型，5 个 clade 专用模型，566 物种 | 属实 | Springer / Research Square |
| GeneCAD：PlantCAD2 + ModernBERT 头 + 染色体尺度 CRF，已有动物版（Caduceus） | 属实 | bioRxiv 10.1101/2025.10.31.685877 |
| OrionGeno (BGI, 2026-04)、PlantGeneAnn (2026-06)、GENATATORs (Fishman lab, 2026-06; ICLR'25 workshop 前身) | 存在 | sciety |
| GENATATORs「4 kb→更长上下文约 1.6-2x、RC-TTA 约 1.5x」 | 摘要页只写"评估了 receptive field 和数据增强"，没有数字，Z 的数字未核实 | sciety 10.64898/2026.06.17.732686 |
| Carbon-A (Hugging Face)：1.2B 参数，一次看 98,304 bp，双链分别输出 | 属实 | 二手报道（magica/digg），技术报告原文未取到 |
| Carbon-A「AUROC 0.876」(Y、Z 都引用) | 未找到，只找到 gene-level P/R/F1 = 0.792/0.691/0.736（阈值 0.1） | 二手报道 |
| Carbon-A「8k→16k tokens, human chr1 F1 0.792→0.805」(Z) | 0.792 恰好是上面的 precision，疑似指标串位；而且单位是 tokens，不是 bp | 同上 |
| Vipsania | 我没有找到任何公开来源（Y 称"--finetune"，Z 称"已做过测试时适应"） | 搜索无结果，**可能是内部或很新的名字，不能当作已发表先例** |
| MoSelecta（ANNEVO+Tiberius+OrionGeno，+1.8 F1，107/118 物种） | 搜索无结果，未核实 | -- |
| AttnRes | 真实：Kimi Team, arXiv 2603.15031，对前面各层输出做 softmax attention，Block 版约等于 1.25x 计算 | arxiv |
| NTv3：1 Mb 上下文、单碱基分辨率，有 mammal/plant/insect 三个 annotation 模型 | 属实；X 说"1 Mb 已存在"成立，但 track 模型只输出中心 37.5%，annotation 模型是否同样滑窗要查 | InstaDeep / HF |
| Tiberius「约 8M 参数、ANNEVO 约 15M」(Z) | 未核实（原版 Tiberius 是 CNN+LSTM+HMM，确实是小模型） | -- |

## 1. 逐份报告：同意 / 不同意

### Report X（ChatGPT）
- **同意**：「组件层已饱和，剩下的是结构化错误机制」。这个判断是三份里最有依据的，Tiberius 多 clade 文和 GeneCAD 都说明 backbone+decoder 的组合已有人做。「splitting > fusion」这个诊断也符合 ab initio 工具的常见失败模式。
- **同意**：不值得做的清单（只做 MoE、只加长上下文、只做 RC 等变 backbone、再换一个 CRF/HMM/semi-Markov、微调 Evo2-40B、再做一个泛真核注释器）。
- **部分不同意 #1 gene-state memory**：想法合理（Transformer-XL / Mamba 式跨 chunk 状态），但 (a) 精确解码已经在整条区域上做了，状态跨 chunk 传递的收益只出现在超过解码窗口的基因上，这类基因占比很小，「>=2 pp overall」几乎不可能；(b) 在 CRF 里，状态已经是显式的，所谓"低维 open-gene 状态"本质是把 CRF 的 forward message 当特征反馈给 backbone，需要先证明 backbone 真的缺这个信息。门槛「>100 kb 基因上 +5 pp」可证伪，这点好，但这个子集的 n 可能小到统计上站不住。
- **不同意 #2 特权教师蒸馏**：学习使用特权信息（learning using privileged information）是对的方向，但 "MSA+蛋白+BRAKER3/TOGA 教师" 的教师标签本身就带这些工具的系统误差；学生最多追平教师。想要超过教师，需要用 RNA-seq/长读长这类独立证据做评估，而不是用教师标签。门槛"3 个系统发育上分离的 held-out clade +3 pp"合理。
- **同意 #3 多 isoform + 长读长**：真实空白，但 X 把它排在第三，我认为应该更靠前（见第 3 节）。

### Report Y（Gemini）
- **同意**：不做 MoE、不预训练新的 1 Mb backbone、不追 RefSeq CDS 榜单 1-2 pp。
- **不同意 #1 TTT-SemiCRF 的"三合一"**：
  - 「AttnRes 式跨层融合」：冻结 backbone + LoRA 时，这就是 ELMo 的 scalar mix / 层加权探针，早就是 gLM probing 的标准做法；AttnRes 本身是为从头训练 LLM 设计的，在 48B 模型上换来约 1.25x 计算，迁移到 LoRA 微调没有证据。作为论文贡献太弱。
  - 「semi-Markov 显式时长」：Genscan、AUGUSTUS 显式时长、semi-CRF (Sarawagi & Cohen 2004)、CONTRAST/Conrad 都做过，不是新的。"first-order 意味着几何分布"对 HMM 成立，但特征已经看了 kb 级上下文时，时长先验的边际收益需要实验证明，Z 的 2x2 正好是检验它的办法。
  - 「测试时无监督 LoRA 微调」：理念新颖，但把三件事捆在一起，出了结果无法归因。Y 自己承认 Vipsania 做过（我查不到），若属实则新颖性被削弱。
  - 阈值「>=5 pp over Vipsania/Carbon-A on non-arthropod invertebrates」：对手选得很窄，且我无法核实 Vipsania，不可证伪。
- **部分同意 #2 双链耦合 CRF + K-best MBR/偏好训练 + 校准**：把训练目标改成基因级风险（structured minimum Bayes risk / 直接优化 gene F1 的近似）是真实的、可检验的"借 LLM 训练思想"的点。但"校准 AUROC≥0.91 对 Carbon-A 的 0.876"这个比较基线我查不到，且置信度本身不是注释精度。
- **不同意 #3**：动态压缩 adapter（H-Net/BLT 式）在碱基级边界任务上风险大，Z 也把它列入不值得做，我同意 Z。

### Report Z（Claude）
- **同意**核心诊断：「LoRA gLM + 完整基因语法 CRF」已不是新架构（GeneCAD、PlantGeneAnn、Carbon-A、NTv3、OrionGeno），论文不能把它当贡献。这是三份里最诚实的一条。
- **同意并且排第一的理由**：多基因组联合解码（comparative gLM）。比较基因组学在 TWINSCAN/N-SCAN、CONTRAST、AUGUSTUS-CGP 里早有传统，但它们是 HMM 时代；"gLM 同时读 2-8 个同源窗口，再用 CRF 加跨物种一致性势"在深度学习里仍是空白。这是三份里唯一带来**新信息来源**而不是重排已有信息的方案。风险：(a) 需要同源窗口，对象需要先比对，工程上很重（但可用 LASTZ/minimap2 滑窗，不需要完整 MSA）；(b) 与"ab initio"的定义冲突，需要诚实命名为 "single-genome-free comparative ab initio"，且基线要换成 Augustus-CGP/ProgressiveCactus+TOGA 这类，不能只对 Tiberius；(c) 与 X 的特权教师有重叠。
- **不同意**：「长基因被切分主要是 intergenic-vs-intron 局部歧义与几何时长误建模，而不是 backbone 上下文」，这是未证明的断言，只有一个 Carbon-A 数据点支撑，而这个数据点我核实不了（见上表，数字疑似串位，且单位是 tokens）。Z 自己设计的 2x2 才是检验方式，所以应该把这句话当假设而不是结论。
- **同意**「不值得做」清单。但「Tiberius 8M 参数打败 ANNEVO 15M，所以 MoE 无用」是个混淆：Tiberius 对 ANNEVO 的优势来自 end-to-end 的 LSTM+HMM 训练，不是参数规模，不能用来否定 MoE；结论对，论证错。
- **同意**多 isoform + 长读长，排第二合理。

## 2. 发现的事实/逻辑问题
1. Y、Z 都引用的 "Carbon-A AUROC 0.876" 未找到出处；Z 的 "0.792→0.805" 与二手报道里的 precision 0.792 重合，疑似指标混淆；"8k→16k tokens" 单位问题（98,304 bp 对应的 token 数取决于分词）。
2. Y 的 "Vipsania (--finetune)"、Z 的 "Vipsania 已做过测试时适应"：我无法在公开渠道找到该工具，若不是已发表的，两份报告都不应用它做新颖性论据或对手基线。
3. Z 的 "MoSelecta +1.8 F1 on 107/118 species"、X 的 "Tiberius 在 transcript/gene 级比 BRAKER3 低 ~9/~12 pp"：摘要页无法核实（Tiberius 摘要只说"approaches"）。X 的整个"splitting > fusion"论证建立在这个数字上，需要查全文表格。
4. Z 的 GENATATORs「4 kb→更长 ~1.6-2x、RC-TTA ~1.5x」摘要中无数字，需核全文。
5. Z「Tiberius 参数少所以 MoE 没用」是因果误用（见上）。
6. X「1 Mb 上下文已存在」对 NTv3/Evo2/AlphaGenome 成立，但 NTv3 的 track 模型只输出中心 37.5%，说明"可用上下文"和"标称上下文"不同；这反而支持"有效上下文"是一个可研究的变量。
7. Y 把 AttnRes 当作前沿创新：它是 2026-03 的 LLM 预训练技术，用于冻结 backbone 的 LoRA 场景没有证据。

## 3. 我的 Top-3（各带可证伪最小实验）

**#1 比较式 gLM 推断（Z#1 的精简版）**
- 主张：给 gLM 同时输入目标窗口和 k 个近缘基因组的同源窗口，能把 ab initio 的 gene/transcript F1 提高，且收益随亲缘距离和 k 单调变化。
- 最小实验：只用 k=1, 2, 4 的近缘物种窗口（LASTZ/minimap2 比对，不做全 MSA），在 backbone 特征层做 cross-attention，CRF 不变（先不加跨物种势）。留出 2 个 clade 作测试，亲缘距离分档。
- 证伪标准：(a) k=0 → k=4 在 held-out clade 上 gene F1 提升 <2 pp，则放弃；(b) 提升必须大于"把同源窗口的标签（来自已注释近缘种）直接投影"这个简单基线，否则只是在重做 liftover。
- 新颖性风险：和 Augustus-CGP/TOGA 的区分要讲清楚；要对着它们比，而不是只对 Tiberius。

**#2 多 isoform 结构化解码 + 长读长真值**
- 主张：单个 Viterbi 路径本质上只给出一个 isoform，用 CRF 的边缘概率/splice-graph 一次产出一组校准过的 isoform，transcript 级指标显著提高而 gene 级不掉。
- 最小实验：选 1-2 个有 PacBio Iso-Seq/ONT 真值的物种，用 top-K（K=1,3,5）路径或 splice-graph 解码，以长读长的完整转录本为标准。
- 证伪标准：K>1 的 transcript recall 提高但 precision 下降使 F1 提升 <3 pp，或 gene F1 下降 >1 pp，则放弃。注意要防止训练标签（RefSeq 单 isoform 偏置）造成的假象。

**#3 基因级风险训练（structured MBR / 直接优化 gene-exact F1）+ 上下文×解码器 2x2（Z#3 与 Y#2 合并）**
- 主张：训练目标与评估指标（整基因完全匹配）不一致是 splitting/fusion 的来源之一；换成对 K-best 的期望基因级风险可以降低这类错误，独立于换 backbone。
- 最小实验：固定 backbone，对比 (i) 逐碱基 CRF 似然 (ii) + K-best MBR 微调；同时做 backbone 上下文（8 vs 64 kb）× 解码器（几何 vs 重尾 semi-Markov）的 2x2，按基因长度分四分位报告。
- 证伪标准：splitting 错误比例（一个参考基因被拆成 ≥2 个预测）没有下降，或总体 gene F1 提升 <2 pp。这个实验的价值在于诊断，即使阴性也能写成"长基因问题来自哪里"的可发表发现。

不排进前三的：测试时适应（若 Vipsania 属实则被抢）、AttnRes 融合（先做 ELMo 式 scalar mix 看看有无增益，若无则终结）、gene-state memory（先用"超过窗口的基因占比"做 5 分钟的统计，占比<3% 就别做）。

## 4. 三个最能改变方向的开放问题及最便宜实验

1. **长基因被切分到底来自上下文、解码器还是标签噪声？**
   最便宜：不训练新模型，只对已有预测按参考基因长度分位数统计 split 事件，并检查 split 点是否落在参考注释里本身可疑的位置（低 RNA 覆盖、重复区）。再用现有 backbone 只改窗口长度做一次推理对比。若 split 集中在标签可疑处，方向 #3 要转向"标签质量"。
2. **同源窗口能给 gLM 提供多少 backbone 自身没有的信息？**
   最便宜：不改架构，把近缘种已注释的 CDS 投影到目标窗口作为一个额外特征通道（"oracle liftover"上限），看 F1 上限。上限 <3 pp 则 #1 不值得做；上限很大再去做 cross-attention。
3. **"ab initio"的对手到底是谁？** 即在新颖性声明里，gLM+CRF 相对 Tiberius 多 clade、ANNEVO、Carbon-A 的优势是不是只在"和某个 clade 对齐的训练数据"上。
   最便宜：用 Tiberius 多 clade 文的同一个 33 物种基准和同一套指标，只复现一个 clade 的对比（含 BRAKER3 的 transcript/gene 数字），先把 X 的 "9/12 pp" 数字核实，再决定"splitting"是不是真问题。

## 5. 总评
三份里 Z 的诊断最诚实、X 的"结构化错误机制"框架最清晰、Y 的方案最像"借 LLM 技术堆叠"，新颖性最弱。最有可能成立的可发表主张不是架构，而是 (i) 新信息源（比较基因组窗口）或 (ii) 新评估口径（长读长 isoform 真值、gene-exact 风险）。凡是依赖 Vipsania、Carbon-A AUROC、MoSelecta 数字的论证，先核实再用。

---
**Claude（主会话）注**：盲审称"Vipsania 查不到公开来源"不属实。本项目在 P6 面板上实际运行过 Vipsania 1.1.0（Streptophyta 模型 j9m0cdmk，报告 31 §1.1）。MoSelecta、Carbon-A AUROC 0.876 以事实核对子代理（`notes/D_factcheck_round1.md`）的结果为准。
