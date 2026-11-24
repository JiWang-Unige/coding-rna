# D 组事实核查（第 1 轮，2026-11-24）

方法与限制：只用公开来源（bioRxiv API / 全文、arXiv API、PyPI、GitHub、搜索）。多数全文通过 WebFetch 的小模型摘要读取，数字类结论已尽量交叉核对（ANNEVO 已用 PDF 原文抽取核对）。未能直接读到 Carbon-A 技术报告原文，相关项仅有二手来源。三份报告原文中的具体措辞未逐条对照，「来源报告」列暂记为"三份报告之一或多份"，需要时再补。

| # | 说法 | 来源报告 | 核对结果 | 证据链接与原文摘句（≤15 词英文） |
|---|---|---|---|---|
| 1a | Tiberius 多支系预印本，DOI 10.64898/2026.04.24.720536 | 三份报告 | 属实 | https://www.biorxiv.org/content/10.64898/2026.04.24.720536v1 （bioRxiv API 确认，2026-04-28，Gabriel…Hoff）"lineage-specific models for Mesangiospermae, Fungi, Vertebrata, Insecta, Chlorophyta and Bacillariophyta" |
| 1b | 对 BRAKER3：外显子层面差约 1 pp 以内，转录本约低 9 pp、基因约低 12 pp | 三份报告 | 属实（全文摘要，整体平均；脊椎动物基因层约低 19 pp，其余四个支系基因 F1 差 <3 pp） | 同上全文 4.x；摘要："approaches state-of-the-art accuracy in Mesangiospermae, Fungi, Bacillariophyta and Chlorophyta" |
| 1c | 基因拆分比融合更常见 | 报告之一 | 无法核实（v1 全文未讨论拆分/融合；文中只提单一 isoform 限制、"reconstruction of complete gene structures"） | 同上；"predict only a single isoform per locus" |
| 1d | 33 个测试物种，其中 17 个在 Helixer 训练集中 | 三份报告 | 属实（另：ANNEVO 2 个，Tiberius 0 个） | 同上；"33 species"，Helixer 17 / ANNEVO 2 / Tiberius 0 |
| 1e | 存在被子植物模型 | 三份报告 | 部分属实：名称是 Mesangiospermae（真双子叶+单子叶等，约等于被子植物主体），不叫 angiosperm | 同上；摘要列出 "Mesangiospermae" |
| 2a | Carbon-A 基因层 P/R/F1 = 0.792/0.691/0.736，置信度阈值 0.10 | 报告之一 | 部分属实（二手来源一致，未读到技术报告原文） | https://rohitai.com/blog/huggingface-carbon-a-gene-annotation-database-evaluation-guide ；"gene-level precision of 0.792, recall of 0.691 and F1 of 0.736" |
| 2b | 置信度 AUROC 0.876 | 报告之一 | 部分属实（二手来源；AUROC 是排序指标，不是单基因概率） | 同上搜索结果；"gene-confidence AUROC of 0.876" |
| 2c | 人 chr1：16k token 0.805 vs 8k token 0.792 | 报告之一 | 无法核实（二手文章不含 chr1 与上下文长度对比；未读到原文） | rohitai 文章无此内容 |
| 2d | 窗口 98,304 bp；1.2B 参数 | 报告之一 | 部分属实（二手来源一致） | "a 98,304-base context"（rohitai） |
| 2e | 42 个基准基因组，28 个在训练快照、14 个时间留出 | 报告之一 | 部分属实（二手来源明确说明；"42 不是 42 个未见基因组"） | "separates 28 training-snapshot genomes from 14 temporal holdouts" |
| 2f | 多 isoform 被列为下一步 | 报告之一 | 无法核实：只确认"不解析可变剪接 isoform"，未见"下一步"措辞 | "outputs do not resolve alternative isoforms"（rohitai，转述） |
| 3a | GeneCAD：冻结 PlantCAD2 + ModernBERT + 染色体级 CRF + ReelProtein 过滤 | 报告之一 | 部分属实：v1 全文有 PlantCAD2、ModernBERT、CRF、ReelProtein；v4 摘要改称 "transformer encoder"、基于 masked-motif score 的转录本过滤。"冻结"在摘要中未写明 | https://www.biorxiv.org/content/10.1101/2025.10.31.685877 ；"chromosome-wide conditional random field (CRF)" |
| 3b | 5 个留出被子植物，转录本 F1 约 0.48 | 报告之一 | 属实但版本相关：v4 平均 0.48（0.39–0.61）；v1 平均 0.44。五个物种为核桃、阿拉比卡咖啡、菜豆、两个烟草 | v4 摘要："improves transcript F1 by approximately 9%" |
| 3c | 消融：去 PlantCAD2 约 -30% CDS F1，去 CRF 约 -5% | 报告之一 | 属实（v1 与 v4 全文均如此） | 全文 ablation：removing PlantCAD2 about 30%, CRF about 5% |
| 3d | 动物模式因长内含子而吃力 | 报告之一 | 属实（v4 新增：换用 Caduceus；外显子可识别，整转录本受 8,192 bp 窗口限制） | v4 摘要："long introns of vertebrates challenge full transcript reconstruction" |
| 4 | GENATATORs（Shmelev, Fishman 等，2026）：上下文由 4,096 bp 延长得 1.6–2x；RC 测试时增强约 1.5x；冻结嵌入不足；Caduceus 中间层辅助损失有益 | 报告之一 | 属实（细节：延长到 32 Kb；1.5x 仅指 Caduceus PS；辅助头加在 Caduceus 第 8 层/共 16 层，GENA-LM 未用） | https://www.biorxiv.org/content/10.64898/2026.06.17.732686v1 ；"none of the models produced embeddings containing sufficient information" |
| 5 | NTv3 v2 "ntv3-annotate" 输出 GFF3（哺乳/植物/昆虫）；胜过 Tiberius；长基因碎片化减少；输入 1,048,576 bp | 报告之一 | 属实：v2（2026-10-29）摘要 "reduced fragmentation of long genes"；GitHub 有 `ntv3-annotate --genome … --out cow.gff3.gz`；基因 F1 对 Tiberius：哺乳 56.4 vs 52.3，植物 73.4 vs 67.0，昆虫 60.7 vs 50.6；牛 >500 kb 位点碎片化 6.0% vs 28.0%。输入"up to 1 Mb"，精确 1,048,576 未直接出现（=2^20，一致） | https://github.com/instadeepai/nucleotide-transformer ；https://www.biorxiv.org/content/10.64898/2025.12.22.695963 ；"decodes complete gene models on both strands into an output GFF3 file" |
| 6 | PlantGeneAnn v2：Mamba-MoE + semi-Markov；40 kb；locus F1 0.707；比 ANNEVO +3.3 pp；LoRA Physcomitrium 0.581→0.736 | 报告之一 | 大部分属实（必须引用 v2，2026-10-14；v1 无这些内容）。Mamba-MoE、semi-Markov、locus F1 0.707、LoRA 0.581→0.736（locus 层）均在 v2 摘要。"40 kb 分段"和"+3.3 pp vs ANNEVO"摘要中未见，需读 v2 全文 | https://www.biorxiv.org/content/10.64898/2026.06.25.733695v2 ；"LoRA fine-tuning increased the locus-level F1 … from 0.581 to 0.736" ；注意训练在 40 个被子植物上、20 物种基准 |
| 7 | MoSelecta：118 物种，ANNEVO+Tiberius+OrionGeno 组合 +1.8 F1，107/118 提升 | 报告之一 | 属实（来源是 PyPI 页面自述，非同行评审/预印本；是固定"ATO"组合；支系信息组合 +2.1、111/118 属 leave-one-out 推荐，不是自动选择） | https://pypi.org/project/moselecta/ ；"by +1.8 combined-F1 points on average" |
| 8 | Vipsania 预印本（2026-08）：无监督；在目标基因组上 finetune；17 个支系模型；非节肢无脊椎动物上 Helixer/ANNEVO 平均基因 F1 为 15.1%/20.7% | 报告之一 | 属实，两处细节：（a）17 个支系模型外另有第 18 个兜底模型；（b）页面未见 `--finetune` 这个参数名，只描述为 10 个额外 epoch 的无监督微调（A100 约 160 分钟）。代码库 Gaius-Augustus/Vipsania 存在 | https://www.biorxiv.org/content/10.64898/2026.08.26.747235 ；https://github.com/Gaius-Augustus/Vipsania ；"15.1% for Helixer and 20.7% for ANNEVO" |
| 9a | ANNEVO，Nature Methods 23:740–748 | 报告之一 | 属实（2026 年 4 月卷，DOI 10.1038/s41592-026-03036-7） | PDF 页眉 "Nature Methods \| Volume 23 \| April 2026 \| 740–748" |
| 9b | MoE 消融 | 报告之一 | 属实：去掉 MoE（参数量不变）三项指标分别下降 2.3%、7.8%、6.3%（顺序为核苷酸 F1/基因 F1/BUSCO，未逐项核对） | "the three metrics dropped by 2.3%, 7.8% and 6.3%" |
| 9c | 基因 F1 定义：蛋白覆盖 >70%，bit score ≥50 | 报告之一 | 属实，且更精确：bit score 50 且 e-value 1e-5；预测与参考同一基因组区域；最佳匹配片段须覆盖预测与参考蛋白各 >70%；参考只取最长 CDS 转录本；TP/P（参考基因总数）/PP | "must cover more than 70% of both the predicted and reference protein" |
| 10 | GeneDecoder arXiv 2505.03377（Marin, Pultz, Boomsma）：学习嵌入 + 精确潜变量 CRF 解码 | 报告之一 | 属实；arXiv 摘要确认。数据：人（Gencode）、构巢曲霉与酿酒酵母（EnsemblFungi）、拟南芥（EnsemblPlants）、秀丽线虫（WormBase），按 80% 蛋白相似度划分；另测 Augustus 人类集。预训练嵌入：文中提 GPN，表中另有 NT 嵌入（文中不一致）；主模型为 dilated CNN+BiLSTM。代码：全文及搜索均未发现仓库，GitHub 搜索无结果，判定"未找到公开代码" | https://arxiv.org/abs/2505.03377 ；"exact decoding using a latent conditional random field" |
| 11 | Kimi K3 技术报告 arXiv 2607.24653 基于 Attention Residuals | 报告之一 | 属实：arXiv ID 存在（v2，2026-07-27）。摘要："built on Kimi Delta Attention and Attention Residuals"（同时用 Stable LatentMoE，2.8T 参数） | https://arxiv.org/abs/2607.24653 |

## 需要后续处理的点
1. Carbon-A：需找到 Hugging Face 技术报告 PDF 原文，核 16k vs 8k（2c）与"下一步多 isoform"（2f）。HF 页面当前返回 401。
2. GeneCAD：引用时写明版本（v4 的 0.48 / ~9%，v1 的 0.44）。"冻结 PlantCAD2"需读 Methods 确认。
3. PlantGeneAnn v2：补读全文，确认 40 kb 与 +3.3 pp。
4. Tiberius：报告里"拆分多于融合"在 v1 全文无依据，建议删除或改述为"单 isoform 导致基因层面系统劣势"。
5. GeneDecoder：未找到代码，建议邮件或查作者主页。
