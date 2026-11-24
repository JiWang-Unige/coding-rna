# A. 2023-2026 深度学习 / DNA 语言模型真核基因结构注释器：现状笔记

日期：2026-11-24。仅用公开网络与文献。标注说明：【预印本】= bioRxiv/Research Square 未同行评审；【核实】= 我读到了原文或官方页面；【未核实】= 仅二手来源或未取到原文。GitHub 数据来自 `api.github.com`（gh CLI 未安装，用 curl，2026-11-24 查询）。

## 0. 一页总表

| 工具 | 架构 | 上下文 | 输出 | 训练 clade | 动物/植物 | 状态 |
|---|---|---|---|---|---|---|
| Helixer (Holst 等) | CNN+BiLSTM 逐碱基分类 + HelixerPost HMM | 21,384(真菌)/64,152(植物)/213,840 bp(脊椎、无脊椎)子序列 | 逐碱基概率 -> GFF3 基因模型 | 真菌、陆生植物、脊椎、无脊椎 4 个 lineage 模型 | 两者都有 | Nature Methods 2025 |
| Tiberius | CNN+LSTM+可微 HMM 层，端到端，约 8M 参数 | 训练 9,999 bp；推理 ~500 kb 瓦片，边界落在基因内再补一遍 ~1 Mb | 完整基因模型（CDS，一个位点一个转录本） | v1 哺乳动物（37 基因组）；v2 预印本加 Mesangiospermae、真菌、脊椎、昆虫、绿藻、硅藻 | 动植物（v2 起） | Bioinformatics 2024；v2【预印本】 |
| ANNEVO | CNN 塔分 bin + Transformer + 8 个子谱系专家（MoE）+ 上采样恢复；Viterbi 解码 | ~40 kb 窗口 | 逐碱基 -> 最长编码转录本基因模型 | 5 个 clade 各一个模型（真菌、胚植物、无脊椎、非哺乳脊椎、哺乳） | 两者都有 | Nature Methods 2026-04 |
| SegmentNT | NT 骨干 + 分割头 | 50 kb（NTv3 论文称其原生 30 kb） | 逐碱基 14 类元件 | 人类注释；微调版泛化到动植物 | 偏人 | Nature Methods 2025；细节【未核实】 |
| GeneCAD | 冻结 PlantCAD2 + ModernBERT 头（8 层、768 维）+ 全染色体 CRF + ReelProtein 过滤 | 8,192 bp 窗口，4,096 步长 | 逐碱基 17 类 BILU -> GFF3（含 UTR） | 5 个植物参考种 | 仅植物（动物版实验性） | 【预印本】 |
| Carbon-A (HF Bio) | 1.2B 双向编码器（源自 GENERator），6-mer 分词，每链一个 CDS 头；外加（未公开的）转移网络 + 语法 Viterbi + 置信网络 | 98,304 bp | 逐碱基 CDS 概率 -> 基因模型+置信度 | RefSeq 2,055 个 GCF 组装，6 类 | 两者都有 | 2026-10-08 发布；技术报告【预印本】 |
| GENERanno CDS 注释器 | 0.5B Llama 式双向编码器，单碱基分词 | 8,192 nt | 逐碱基 0/+1/-1 标注 | 原论文只有原核；真核 1.2b 为 preview | 真核未评估 | 【预印本】 |
| Vipsania | 25M，线性循环单元(LRU)+可微 HMM，无监督(掩码核苷酸预测) | 训练损失 20 kb；推理 200 kb 瓦片 | 基因模型 | 17 个 clade 模型，1,559 基因组 | 两者都有 | 【预印本】 |
| PlantGeneAnn | PlantBiMoE 初始化：16 层 BiMamba，SwishGLU 与稀疏 MoE 交替；U-Net 解码+4 层 Transformer；SMM 解码；195M | 40,960 bp 窗口，步长 30,720 | 逐碱基 15 状态/链 -> GFF3 | 40 个被子植物 | 仅植物 | 【预印本】 |
| GENATATOR(s) | 微调 GENA-LM(120M/360M)+RMT、Caduceus、Evo2-1B | 4 kb 基线 -> 32 kb -> 终版 250 kb | 逐核苷酸 5 类（exon/intron/CDS/UTR）+ 启发式 | 人类基因（另加 39 个哺乳动物） | 动物为主，少量测试植物/酵母 | 【预印本】 |
| OrionGeno (BGI) | BiMamba + U-Net 式卷积编解码，Qwen-7B 分类学文本嵌入融合，8 类基因头+重复头，固定参数 HMM；121M | 训练 51.2 kb 到 1 Mb；推理 640 kb 输出+两侧 40 kb flank | GFF3（含 UTR，最长编码转录本） | 1,226 RefSeq 种（386 脊椎、185 无脊椎、99 绿色植物、556 真菌） | 两者都有 | 【预印本】 |
| NTv3 (InstaDeep) | U-Net 式：卷积下采样+Transformer 核心+反卷积，单碱基；8M-650M | 最长 1 Mb（先 131 kb 后 1 Mb） | 逐碱基多标签（基因、UTR、外显子、剪接位点等）和 ~16k 功能轨 | 预训练 OpenGenome2 ~9T bp；后训练 24 物种（9 种功能轨 + 15 种动物注释） | 24 种动植物，注释偏动物 | 【预印本】，权重非商业许可 |

## 1. 各工具详情

### 1.1 Helixer
- 官方 README【核实】：子序列长度建议 21,384（真菌）、64,152（可到 106,920，植物）、213,840（脊椎与无脊椎）；基因常超 20 kb 的类群需更长子序列；HelixerPost 用 100 bp 滑窗；v0.3.8，要求 HelixerPost 0.4.0。HelixerPost 0.4.0 称 1-bp CDS 碎片减少 60-70%。https://github.com/usadellab/Helixer
- 论文：Nature Methods 2025，DOI 10.1038/s41592-025-02939-1（Zenodo 记录链接到该文）。正文我未取到（Springer 需认证跳转），其内部 F1 表【未核实】。
- 他人复算的数字：Tiberius 论文中三个哺乳动物测试种平均 Exon F1 72.9%、Gene F1 19.3%（Helixer）。https://pmc.ncbi.nlm.nih.gov/articles/PMC11645249/ ；ANNEVO README 12 模式种平均 Locus recall/precision 50.2/47.0、BUSCO 92.5。https://github.com/xjtu-omics/ANNEVO
- 仓库：usadellab/Helixer，GPL-3.0，316 星，最后 push 2026-11-23，活跃。
- 注意：ANNEVO 与 Tiberius v2 论文都提示 Helixer 预训练模型的训练集包含部分测试种（Tiberius v2：33 个测试种中 17 个在 Helixer 训练/验证中）。

### 1.2 Tiberius
- v1：Bioinformatics 2024，DOI 10.1093/bioinformatics/btae685。CNN+LSTM+可微 HMM（15 状态），输入 one-hot + 软屏蔽重复轨，约 8M 参数，一次只预测一条链。训练 9,999 bp 序列；推理 ~500 kb 瓦片，落在基因内的边界再用 ~1 Mb 瓦片补；论文称预测对的最长人类基因为 328,931 bp。【核实】https://pmc.ncbi.nlm.nih.gov/articles/PMC11645249/
- 评估：训练 37 个哺乳动物组装（BUSCO>90%），豹和大鼠做验证；测试人、牛、白鲸（Hominidae、反刍、鲸类整支排除，最近训练亲缘人约 43 Mya，牛/鲸约 64 Mya）。只评最长 CDS 转录本。ab initio 三种平均：Tiberius Exon F1 89.7% / Gene F1 55.1%；Helixer 72.9 / 19.3；AUGUSTUS 67.3 / 12.4；BRAKER3（带证据）83.2 / 53.7。人类 Gene F1 62% vs 次优 ab initio 21%。
- 局限：一个位点一个转录本；不能预测有剪接起始密码子的结构；跨内含子的框内终止密码子靠后过滤；非脊椎需重训；亲缘越远越差（最差 Populus trichocarpa、番茄）。
- v2（多 clade）【预印本】bioRxiv 10.64898/2026.04.24.720536：新增 Mesangiospermae、真菌、脊椎、昆虫、绿藻、硅藻模型；33 个测试种；gffcompare 精确匹配（CDS 外显子、转录本、基因；基因 = 至少一个转录本精确匹配；不含 UTR）；基因级 F1 比 Helixer 高 12-37 个百分点、比 ANNEVO 高 10-21 个百分点（另一处摘要写 10-22，取原文 10-21，【以原文为准】）；BRAKER3（VARUS RNA-seq + 训练种蛋白）总体仍高约 12 个点（基因级）、非哺乳脊椎差距最大约 19 点；Mesangiospermae/真菌/硅藻/绿藻 <3 点；运行时间 26 min（Tiberius）、30 min（ANNEVO）、178 min（Helixer）、2170 min（BRAKER3）。作者自述弱点是"重建完整基因结构而非 CDS 外显子边界"，一位点一转录本。https://www.biorxiv.org/content/10.64898/2026.04.24.720536v1.full
- 仓库 Gaius-Augustus/Tiberius：MIT，146 星，最后 push 2026-11-10。

### 1.3 ANNEVO（重点核实）
- 论文：Zhang 等，Nature Methods 23:740-748，2026-04，DOI 10.1038/s41592-026-03036-7（我读到了 xjtu 个人页托管的正式版 PDF）。【核实】
- **是 MoE，但不是 LLM 式稀疏 MoE**：5 个 clade 各一个独立网络（Fungi、Embryophyta、Invertebrate、Vertebrate_other、Mammalia，按 RefSeq 分类）；每个 clade 网络内部有 3 个模块：(1) 远程信息建模：5 个连续 ConvBlock 把序列压成 bin（类 Hi-C 思路），再用 Transformer encoder 计算 bin 间关系（C=64, H=8, D=768），可建模约 40 kb；(2) 联合进化建模：8 个子谱系专家网络（EvoExpert）+ 一个关系计算控制器，按序列特征加权求和（Extended Data Fig. 1 与正文）；(3) 分辨率恢复模块：多层转置卷积还原到核苷酸分辨率。之后 Viterbi 解码 + "soft connection"，上下文外扩+损失掩码处理窗口边缘。总参数量正文未给出【未核实】。目标任务：每个基因的最长编码转录本。
- **论文自己的"精度来源"消融**：去掉 MoE（保持参数量不变）三项指标分别降 2.3%、7.8%、6.3%（Extended Data Fig. 7a，Supp. Table 19）；论文称联合进化建模模块"最重要"；去掉分辨率恢复模块也下降；把远程模块换成别的结构也做了比较（本人只读到摘要句，未读到具体数）。全参数微调无收益，仅微调任务模块有小增益。
- 评估：RefSeq 为主要训练/评估源；验证种在较高分类层级随机划分，避免泄漏；未参与训练的种作测试：Fungi 288、Embryophyta 128（全部候选），三个动物 clade 各随机抽 50 种（共 566）。指标：核苷酸 F1、基因级 F1、BUSCO。**基因级 F1 不是严格精确匹配**：预测蛋白与参考蛋白须 bit score≥50、e-value≤1e-5、同一基因组区域、且覆盖双方蛋白 >70%。所以其"gene F1"比 gffcompare 精确匹配宽松，不能和 Tiberius v2 / OrionGeno 的 gene F1 直接比。
- 对 Augustus：核苷酸 F1 +8.8-25.6%、基因 F1 +13.5-45.2%、BUSCO +11.6-37.8%（各 clade 平均增益的范围）。12 个模式种上对 Helixer：+4% 核苷酸 F1、+11% 基因 F1、+6.3% BUSCO；猪上 BRAKER3(RNA-seq 5 组织+近缘蛋白)：基因完整度 +21.6 个百分点、BUSCO +20.1%。README 平均表（12 种、gffcompare）：ANNEVO Locus recall/precision 76.3/74.3，Tiberius 74.0/68.8，Helixer 50.2/47.0；BUSCO 97.8/96.3/92.5。
- **长基因**：论文称 Augustus 完整预测率从 0-10 kb 的 52.9% 跌到 >100 kb 的 25.2%，ANNEVO "长度稳健"；重建了 13 个 >400 kb 的基因（最长人类 GMDS 621 kb），DYNC2H1（370 kb、89 个编码外显子）完全正确。窗口 ~40 kb 与这些基因的关系：论文说靠"远程模块 + 窗口外扩"，README 有 `--overlap_pred` 用于长基因 lineage。窗口显然小于基因，正文未说明跨窗口怎么拼，【未核实具体机制】。
- 假阳性分析：60.6% 来自碎片化 mRNA 预测，18.3% 与非编码转录本外显子重叠（Extended Data Fig. 7e）。
- 局限：UTR、罕见剪接、ncRNA 未覆盖；无绿藻等 clade 模型（Tiberius v2 指出）。
- 仓库 xjtu-omics/ANNEVO：168 星，最后 push 2026-08-11，许可为非商业自定义（NOASSERTION）。支持 lineage：Mammalia、Insecta、Aves、Actinopteri、Magnoliopsida、Fungi（README，与论文 5 个 clade 的表述略有出入，【未核实差异原因】）。

### 1.4 SegmentNT / NTv3
- SegmentNT：Nature Methods 2025（DOI 10.1038/s41592-025-02881-2），NT 骨干+分割头，50 kb 序列、人类 14 类元件，微调版有动植物泛化【来自搜索摘要，正文未读，【未核实】】。GENATATOR 论文称其常把外显子边界延长数个核苷酸造成移码；GENERanno 论文称其落后 Augustus。
- NTv3【预印本】bioRxiv 10.64898/2025.12.22.695963：U-Net+Transformer 核心，1 Mb 单碱基；后训练 1.2T tokens（131 kb）+54B tokens（1 Mb）；单个跨物种注释头；24 个物种；在常见元件上优于 AUGUSTUS、在 30 kb 上优于 SegmentNT，1 Mb 推理进一步提升；人类 exon/intron/受体/起始密码子 MCC 约 0.7。我读到的文本中没有对 Tiberius/Helixer 的比较，也没有"长哺乳基因恢复"章节原文（搜索摘要里有此说法，【未核实】）。权重非商业许可。https://www.biorxiv.org/content/10.64898/2025.12.22.695963v1.full
- 仓库 instadeepai/nucleotide-transformer：944 星，最后 push 2026-11-02。

### 1.5 GeneCAD（PlantCAD2 + CRF）
- 【预印本】bioRxiv 10.1101/2025.10.31.685877。PlantCAD2 在 64-65 个被子植物基因组预训练，8,192 bp 上限（README：88M/311M/694M 三档）。GeneCAD 以 8,192 bp 窗口、4,096 步长平铺；全染色体线性链 CRF 做 Viterbi；后处理把拆开的位点重连，ReelProtein（玉米训练）筛 CDS。
- 训练：拟南芥、大豆、大麦、水稻、毛白杨（按 MMLR 评分、BUSCO 选）；测试：核桃、阿拉比卡咖啡、菜豆、N. sylvestris、N. tabacum（玉米另作为额外保留种，不进跨工具对比）。真值：带实验支持的公共参考注释；gffcompare 精确匹配。BRAKER3 只给 10 个 RNA-seq 库、无蛋白，作者自认低估其上限。
- 5 种平均：碱基 F1 0.76、外显子 F1 0.70、CDS F1 0.58、转录本 F1 0.44（0.42-0.49）。摘要称转录本 F1 比 Helixer/BRAKER3 平均高 8-10%，数值只在 Fig. 3a，【未核实】。消融：去 PlantCAD2 CDS F1 降约 30%，去 CRF 降约 5%。
- **失败模式**：长于 8,192 bp 窗口的内含子可被拆开，重连步骤修复多数，"仍有罕见边缘效应"；每位点一个转录本；UTR 参考不全拉低转录本分。
- 动物：论文未评估动物；README 有脊椎动物模型但标"实验性、未生产就绪"。
- README 示例：拟南芥位点级 P/R/F1 0.7571/0.7120/0.7338，BUSCO 99.1%；核桃 chr1 复现页数值与之完全相同，疑为 README 复制错误【未核实】。
- 仓库 plantcad/genecad：Apache-2.0，43 星，最后 push 2026-11-13；plantcad/plantcad：112 星，2026-11-23。

### 1.6 Carbon-A（Hugging Face Bio，2026-10-08）
- 来源：HF 博客 https://huggingface.co/blog/HuggingFaceBio/carbon-annotator-genbank-genome-annotation ；模型卡 https://huggingface.co/HuggingFaceBio/Carbon-A-1.2B ；技术报告【预印本】bioRxiv 10.64898/2026.10.20.760448。【核实，技术报告读到前 10 万字符】
- 架构：1.2B 双向编码器，源自 GENERator 骨干（把因果解码器换成编码器），6-mer 分词，16,384 token = 98,304 bp；每链一个头，每 token 预测 6 个位置的 CDS/非 CDS。
- 滑窗步长按类群：哺乳/其他脊椎 98,304 bp，无脊椎 65,536，植物 49,152，真菌 4,096，原生生物 1,024；推理管线重叠 6,144 bp（模型卡）。训练：2,055 个 RefSeq GCF 组装（2,047 分类单元）；真菌、原生生物只占未增强 RefSeq 碱基的 0.66%、0.13%。
- 输出：逐碱基 CDS 概率；管线再做"小转移网络 + 基因语法 Viterbi + 学习的置信网络"得到基因模型和置信分。这三个解码阶段**未公开**，公开仓库给的是概率轨（第三方评论称本地运行不能复现数据库）。输出为**单一共识路径，不分异构体，只 CDS（无 UTR、无 ncRNA）**。
- 评估：42 个基因组 = 28 个训练快照内的参考基因组 + 14 个 2026 年后新入 RefSeq 的"时间留出"基因组。**所以 42 个并非都是独立的**。宏平均核苷酸 F1 0.944；宣称在核苷酸、外显子、基因级优于 AUGUSTUS、Helixer、Tiberius、ANNEVO、OrionGeno、SegmentNT、NTv3，但博客与技术报告文本中没有逐工具数值表（只在 Fig. 2）；无 BRAKER 对比。猪：基因级 F1 0.718（2017 组装，已在训练）-> 0.776（2026 组装，留出）；基因置信 AUROC 0.876；基因级阈值 0.10 下 P/R/F1 = 0.792/0.691/0.736（第三方 RohitAI 转述，【二手】）；酵母单一基准 nucleotide F1 0.998、exon 0.943、gene 0.953（模型卡，酵母多半在训练集内）。上下文消融：16,384 -> 8,192 token，基因 F1 0.805 -> 0.792。Tetrahymena（非标准密码子）核苷酸 F1 0.960，最好基线 0.242。
- 按基因长度、长内含子的分析：技术报告我读到的部分没有，博客也没有【未核实，后 11 万字符未读】。
- 湿实验：Iso-Seq（猫、叙利亚仓鼠、鸡、拟南芥）完整 CDS 支持 0.619（Carbon-A 过滤后）vs RefSeq 0.623（comparator 未过滤）；作者自报。
- 数据库：CADB 48,167 组装、22,617 分类单元、5.66 亿预测编码位点（预测，不是实验确证）。
- 许可 Apache-2.0。

### 1.7 GENERanno CDS 注释器
- bioRxiv 10.1101/2025.06.04.656517【预印本】。论文评估的是**原核**：约 500M 参数 Llama 式双向编码器，8,192 nt，单碱基分词，逐碱基 0/+1/-1 标签；预训练约 715 Gbp 原核 DNA；33 个细菌 + 31 个古菌（zero-shot）。无 F1，用 bp 精度/敏感度、起止点准确率、精确匹配率。重叠基因会合并为一个区间。论文未评估真核，也不与 Augustus/Helixer 比。
- 真核：HF 上有 `GENERanno-eukaryote-1.2b-cds-annotator-preview`、`GENERanno-eukaryote-0.5b-base`（预览状态；训练细节与基准【未核实】）。
- 仓库 GenerTeam/GENERanno：MIT，320 星，最后 push 2026-06-15。注意 Carbon-A 的骨干源自 GENERator（同一团队系列的生成式模型）。

### 1.8 Vipsania【预印本】
- bioRxiv 10.64898/2026.08.26.747235。25M 参数，16 层、宽 320，LRU 替代注意力（正反链各一个），第 8 层后接 18 状态可微 HMM（含每相位两个内含子状态），BERT 式掩码预测，**训练全程不见任何注释**，"spliced loss"提升外显子边界误差权重。训练损失上下文 20 kb；推理 200 kb 不重叠瓦片，之后修复接缝。17 个 clade 模型、1,559 基因组（910 Gbp）；`--finetune` 可在目标基因组上微调（约 160 min A100）。
- 对比（自报）：除脊椎外所有 clade 的平均位点级 F1 高于有监督工具；对 ANNEVO 在无脊椎上高约 26 个点、对 Helixer 高约 31 点；对 Tiberius 只在 38/60 个种持平或更优（约 63%）；BUSCO 平均 86.22% vs Tiberius 80.35%、ANNEVO 79.84%、Helixer 75.71%。脊椎是明显例外（需要额外长度正则损失、3,000 epoch）。节点：对重复序列比例高时衰减更慢（>30% 重复时反超）；作者承认"带证据流程平均仍更强"，且"免疫过拟合"的说法超出证据（评审式评论，来自我读到的摘要）。
- README 的位点级 F1 示例（微调后）：Discoba 0.696、Fungi 0.660、Chlorophyta 0.579、Arthropoda 0.207。
- 仓库 Gaius-Augustus/Vipsania：MIT，40 星，2026-07 创建，最后 push 2026-10-21。（与 Tiberius 同一实验室 Stanke/Hoff 体系，共用 hidten、bricks2marble 库。）

### 1.9 PlantGeneAnn【预印本】
- bioRxiv 10.64898/2026.06.25.733695v2。195M，PlantBiMoE 初始化（16 层 BiMamba，SwishGLU 与稀疏 MoE 交替），U-Net 式解码 + 4 层 Transformer 桥（RoPE），SMM（半马尔可夫）解码；40,960 bp 训练窗口、步长 30,720，只对中间 80%（32,768 bp）算损失；40 个被子植物训练（~105B token），8 个验证，20 个测试种（18 被子植物 + 小立碗藓 + 卷柏），宣称无重叠。
- gffcompare，去 UTR 后评估：20 种平均 exon 0.856 / intron 0.880 / locus 0.706；locus F1 比 ANNEVO +3.3、Tiberius +13.6、Helixer +22.5 个点；BUSCO 92.9% vs ANNEVO 93.8%。未与 GeneCAD 比。
- 局限：不预测 UTR、无异构体；小立碗藓 zero-shot locus F1 0.581，LoRA 微调到 0.736；长基因/长内含子无专门分析。
- 仓库 qzzhang0131/PlantGeneAnn：MIT，16 星，2026-03 创建，2026-10-19 push。

### 1.10 GENATATOR(s)
- 工作坊版 ICLR 2025 AI4NA；扩展版【预印本】bioRxiv 10.64898/2026.06.17.732686。GENA-LM（120M，RMT 扩上下文；360M large）、Caduceus（~16M）、Evo2-1B；上下文 4 kb -> 32 kb 约 1.6-2 倍增益 -> 终版 250 kb。逐核苷酸 5 类；测试时用剪接位点过滤、反向互补平均、CDS/ORF 启发式。
- 训练：人类基因（染色体 8、20、21 留出验证）+ 多物种设置加 39 个哺乳动物；测试人 chr20(T2T) + 拟南芥、酵母 + 13 种其他动物。评估：区间精确匹配；基因 = 所有区间匹配任一异构体。
- 结果：PR-AUC 比最好的 SegmentNT 高约 10%；基因级正确切分数比 Tiberius、AlphaGenome 高 3 倍以上，但 Tiberius 在 CDS-mRNA 上仍领先；BUSCO 哺乳：Tiberius 253（247 完整），GENATATOR 252/251（完整 222/224），AlphaGenome 212。"任一评估模型只能正确切分约 30-40% 的人类基因"。论文说冻结嵌入不含基因结构信息，必须微调；SegmentNT 常把外显子边界延长数 nt；Tiberius 在酵母上召回 0 个基因，Augustus 在拟南芥 CDS 最好。
- 未与 ANNEVO 比；未读到 Helixer 数值。
- 仓库 alexeyshmelev/GENATATOR：3 星，2026-06 创建，最近 push 2026-11-10，许可未声明。

### 1.11 OrionGeno (BGI)【预印本】
- bioRxiv 10.64898/2026.04.26.720859（Lin Liu 等）。BiMamba + U-Net 卷积编解码，Qwen-7B 分类学文本 -> PCA 384 维融合（phylogeny-aware），8 类基因头 + 重复头，固定参数 Viterbi HMM；约 121M；两阶段（掩码预训练 + 监督微调）；训练块 51.2 kb 到 1 Mb。推理默认 640 kb 输出 + 两侧 40 kb flank。
- 训练 1,226 个 RefSeq 种；测试 36 个严格排除的精选 RefSeq 种（含人、拟南芥、斑马鱼）；真值 RefSeq；gffcompare 精确匹配（预测匹配任一异构体）；竞争对手 Augustus、Tiberius、Helixer、ANNEVO，另有 BRAKER3（带 RNA+蛋白）对比。
- 自报（相对增益）：外显子 F1 比 ANNEVO +12.8%（对各工具 12.8-34.8%）；基因 F1 +30.2% 到 +180%（对 Tiberius +32.0%）；BUSCO +6.6-32.0%；对 BRAKER3 BUSCO +4.4%。文中没有读到各工具的绝对基因 F1 值【未核实】。核苷酸级 F1：外显子 0.90、内含子 0.86、剪接位点 0.82、重复 0.66。
- 局限：>~20 外显子或高复杂度转录本精度下降（剪接位点密集、误差传播）；只报最长编码转录本；UTR 比 CDS 难；Hydra、Micromonas 弱（训练代表性不足）。论文称基因长度 ~3 kb 到 ~316 kb 精度"趋于平稳"（plateau），未单独量化长内含子。
- 仓库 BGIResearch/OrionGeno：非商业许可，32 星，2026-03 创建，2026-10-14 push。

### 1.12 更新的 / 周边
- geneML（真菌，bioRxiv 10.64898/2026.05.18.725946）：对比 AUGUSTUS、BRAKER3、ANNEVO、Helixer，非语言模型，仅搜索摘要【未核实】。
- 独立评估：bioRxiv 10.64898/2025.12.19.694709（Hummel，"Evaluation of a structure-based method for ab initio gene detection using deep learning"）PDF 文本未能解析，内容【未核实】。
- 综述/比较类："The DNA dialect"（Mol Syst Biol 2026）泛评基因组语言模型，非基因注释专项，未读。

## 2. 评估设计对比（对读数字最关键）

| 工具 | 测试是否独立/时间留出 | 真值 | "基因级 F1" 定义 |
|---|---|---|---|
| Tiberius v1/v2 | 类群整支排除（v1）；v2 33 测试种，Tiberius 无一在训练内；同时承认 Helixer 17 种、ANNEVO 2 种在其训练/验证内 | RefSeq/参考注释，最长 CDS | gffcompare 精确，至少一个转录本精确匹配，不含 UTR |
| ANNEVO | 高分类层级划分，566 个未参与种；12 个模式种做工具对比 | RefSeq 为主 | **宽松**：蛋白 bit≥50、双向覆盖>70%、同区域 |
| GeneCAD | 5 个未参与植物种 | 公共参考注释（有实验支持） | gffcompare 精确，转录本级 F1 0.44 |
| PlantGeneAnn | 20 个未参与种 | 参考注释去 UTR | gffcompare，locus F1 0.706 |
| OrionGeno | 36 种严格排除 | RefSeq | gffcompare 精确（匹配任一异构体） |
| Vipsania | 属级排除或 part-of-distribution；系统发育泄漏回归 | 参考注释 | exon/locus F1 |
| Carbon-A | 42 种中 28 个在训练快照内、14 个 2026 年后时间留出 | RefSeq | 技术报告含 exon/gene F1，逐工具表未取到 |
| GENATATOR | 人 chr20 留出 + 跨物种 | 人类 T2T 注释 | 区间精确，基因 = 全区间匹配任一异构体 |

提醒：各家 F1 定义（精确 vs 蛋白覆盖 70%；是否含 UTR；任一异构体 vs 最长转录本）与测试集都不同，**绝对数字不可横向比较**，只能看同一论文内部的相对排序。多数对手（ANNEVO、OrionGeno、Carbon-A）自家声称第一，目前缺少第三方独立、统一设定的复评。

## 3. 上下文长度与长基因/长内含子失败模式

- 原则：窗口远小于基因/内含子时，模型看不到整段结构，靠重叠窗口拼接或后处理合并，容易把一个长基因拆成多个片段（"fragmented mRNA"）。
- 证据：
  - Augustus 的完整预测率随基因长度下降（0-10 kb 52.9% -> >100 kb 25.2%，ANNEVO 论文）。【核实】
  - ANNEVO 自己的假阳性 60.6% 是碎片化 mRNA 预测。【核实】
  - GeneCAD：内含子超过 8,192 bp 窗口可被拆开，靠重连步骤修复。【核实】
  - Tiberius：训练 9,999 bp，但推理用 ~500 kb 瓦片，边界在基因内时再用 ~1 Mb 补；声称预测出 328,931 bp 的人类基因。LSTM 状态可沿整个 tile 传播。【核实】
  - OrionGeno：>~20 外显子、复杂转录本精度下降；3 kb-316 kb 基因精度平稳。
  - Carbon-A：98 kb 窗口，管线在重叠区合并；基因长度/内含子长度分层分析未在我读到的部分出现。
  - Helixer：官方建议脊椎/无脊椎用 213,840 bp，因为基因常 >20 kb；窗口再长仍需 HelixerPost 合并。
  - GENATATOR：4 kb->32 kb 得 1.6-2 倍增益，终版 250 kb，说明窗口长度是主要增益来源之一。
  - NTv3：长上下文（1 Mb）在增强子/启动子/lncRNA 等需要长程的元素上增益最大；对长基因的专门数据我没读到。
- 窗口长度速查：ANNEVO ~40 kb；GeneCAD 8 kb；PlantGeneAnn 41 kb（算损失 33 kb）；Carbon-A 98 kb；Helixer 21-214 kb；Vipsania 训练 20 kb、推理 200 kb；OrionGeno 训练到 1 Mb、推理 640 kb；NTv3 1 Mb；GENATATOR 250 kb；Tiberius 推理 500 kb-1 Mb。
- 含义：窗口小于基因长度时，必须依赖"重叠 + 拼接/解码/CRF/Viterbi"；因此精度由解码器和跨窗口合并质量决定，不只是骨干。窗口 >=基因长度的工具（OrionGeno、NTv3、Tiberius 大瓦片、Helixer 213 kb）原则上少见此问题，但自注意力/卷积在长距离上的有效感受野不等于窗口长度。

## 4. 共同模式与总体判断

1. 目标几乎一致：只做编码基因，一位点一转录本（最长 CDS / 共识路径），不做异构体；UTR 多不覆盖（OrionGeno、GeneCAD 有 UTR；PlantGeneAnn、ANNEVO、Tiberius、Carbon-A 无）。
2. "逐碱基分类 + 结构化解码"成主流：HMM（Helixer、Tiberius、Vipsania、OrionGeno）、CRF（GeneCAD）、SMM（PlantGeneAnn）、Viterbi（ANNEVO、Carbon-A）。纯 DNA-LM 嵌入不够，GENATATOR 与 GeneCAD 消融都证明要微调或结构化解码。
3. 动物 vs 植物：植物专用：GeneCAD、PlantGeneAnn；动物为主：Tiberius v1、GENATATOR、SegmentNT；两者兼顾：Helixer、ANNEVO、OrionGeno、Carbon-A、Vipsania、NTv3、Tiberius v2。
4. 对带证据流程（BRAKER3）：Tiberius v2 的第三方式比较显示 BRAKER3 仍高约 12 点（基因级），非哺乳脊椎差距 19 点；ANNEVO 称在猪上超过 BRAKER3。结论分歧，取决于证据配置与评估宽松度。
5. 复现性与维护：所有仓库 2026-10 到 11 月均有 push，社区活跃；ANNEVO、OrionGeno、NTv3 非商业许可；Carbon-A 解码阶段未公开。

## 5. 仓库汇总（2026-11-24，curl api.github.com）

| 仓库 | 星 | 最后 push | 许可 |
|---|---|---|---|
| usadellab/Helixer | 316 | 2026-11-23 | GPL-3.0 |
| Gaius-Augustus/Tiberius | 146 | 2026-11-10 | MIT |
| xjtu-omics/ANNEVO | 168 | 2026-08-11 | 非商业自定义 |
| plantcad/genecad | 43 | 2026-11-13 | Apache-2.0 |
| plantcad/plantcad | 112 | 2026-11-23 | Apache-2.0 |
| GenerTeam/GENERanno | 320 | 2026-06-15 | MIT |
| Gaius-Augustus/Vipsania | 40 | 2026-10-21 | MIT |
| qzzhang0131/PlantGeneAnn | 16 | 2026-10-19 | MIT |
| BGIResearch/OrionGeno | 32 | 2026-10-14 | 非商业 |
| alexeyshmelev/GENATATOR | 3 | 2026-11-10 | 未声明 |
| instadeepai/nucleotide-transformer | 944 | 2026-11-02 | NOASSERTION |
| HuggingFaceBio/Carbon-A-1.2B | HF 模型，非 GitHub | 2026-10-08 发布 | Apache-2.0 |

## 6. 未完成/需后续核实

- Helixer Nature Methods 正文数值（付费墙/认证跳转）；SegmentNT 正文；NTv3 对 Tiberius/Helixer 的比较与"长哺乳基因"章节。
- Carbon-A 技术报告后半（基因长度分层、逐工具 F1 表、发布内容清单）；OrionGeno 绝对 F1 表。
- ANNEVO 总参数量、跨窗口拼接细节、README 六个 lineage 与论文五个 clade 的对应关系。
- GENERanno 真核 preview 模型的基准。
- bioRxiv 10.64898/2025.12.19.694709（独立评估）全文。
