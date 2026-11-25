# Gemini 第 3 轮回复（逐字页面文本，取自 11:32 Research Report 面板；前面泄漏的内部思考已截去）

1. 代码库与可用数据资源核查（Repositories）

下表仅列出本次可从公开仓库/文献中核实的信息；未能核实的具体字段（如精确最近提交日期或未公开仓库的 issue 列表）均显式标注为“未核实”。

工具 / 数据集	仓库 URL	许可证（Licence）	最近活跃状态	能否直接用作基线或组件	暴露未解问题的 Open Issues / 已知缺陷
GeneCAD / ReelProtein	

https://github.com/maize-genetics/GeneCAD-dev; 容器 https://github.com/orgs/plantcad/packages/container/package/genecad; 权重 https://huggingface.co/plantcad/reelprotein（源自 https://bitbucket.org/bucklerlab/p_reelgene/src/master/reelGene_pipeline/protein_model/LOCO_models/）

	

容器为 Apache License 2.0；GeneCAD-dev 与 Bitbucket 原始库具体许可证文本未核实

	

活跃（近 3 周内有提交，含 v0.4.0+ 更新）

	

基线：可直接作为面板对照基线；组件：混合合并逻辑依赖 UTR 不能照搬，scripts/refine.py 中的 ReelProtein LOCO 模型可抽作打分器

	

v0.1.0 曾因训练数据不一致与架构限制导致低 BUSCO 分数（v0.2.0 修复）；动物模型仍标为实验性未达生产可用；大基因组中间文件约 50 MB/Mb；GeneCAD-dev 1 open issue，plantcad/genecad 3 issues


ESM (ESM-1v / ESM2)	

https://github.com/facebookresearch/esm

	

MIT License

	

已归档（2024 年 8 月 1 日归档为只读仓库，权重仍公开可用）

	

组件：可直接复用 ESM-1v / ESM2 权重及 masked-marginal PLL 脚本为候选剪接点打分

	

归档时遗留 108 open issues 与 7 PRs，上游不再维护，建议通过 Hugging Face 加载


ProtTrans (ProtT5)	

https://github.com/agemagician/ProtTrans

	未核实	

仓库文档记录 2022/11/18 更新，近期提交未核实

	

组件：可提取 ProtT5-XL-U50 嵌入（ReelProtein 底座）

	

18 open issues，2 PRs；新版 transformers 加载分词器需显式设置 legacy=True 以规避 protobuf 行为警告


PSAURON	

https://github.com/salzberg-lab/PSAURON

	

MIT License

	

较活跃（6 个月前合并 PR #10 eb9adbd）

	组件：可作快速蛋白/六框合理性辅助基线，但不适合单独作剪接微偏移判别器	

2 open issues；关键局限：显式忽略内部终止密码子，高分不保证合法 ORF；论文 Table 1 中水稻 O. sativa 是唯一蛋白组总分 < 90 的物种（植物校准偏低）


OMArk	

https://github.com/DessimozLab/OMArk

	

仓库内存在混用声明：README/LICENSE 为 LGPL-3.0，pyproject.toml 为 GPL-3.0-or-later

	

非常活跃（2 周前提交 81adc32）

	

QC 工具：不能用于单基因座 K-best 重排序；可用于评估全蛋白组完整性与污染检测

	

12 open issues；Issue #49 暴露与 omamer=2.1.1 不兼容问题；多异构体输入必须手动提供 .splice 映射文件，且限制分类学数据库范围会削弱污染检测


pytorch-crf / pytorch-struct	

https://github.com/kmkurn/pytorch-crf；pytorch-struct 精确仓库 URL 未核实

	

pytorch-crf 为 MIT License；pytorch-struct 未核实

	

两者近期提交与 issue 数均未核实（pytorch-crf PyPI 仍标 Beta / Python 3.6–3.7）

	均不建议移植：T2 已有定制 19,078 状态全语法精确 FFBS 与分区函数实现	通用线性链 CRF 库不支持 T2 的密码子/剪接基序掩码与稀疏状态转移
FINDER	

https://github.com/sagnikbanerjee15/Finder

	

代码 MIT，但强依赖禁止再分发的 GeneMark-ET

	未核实	

不可用：依赖 RNA-seq 与 BRAKER2，非单序列工具

	

GeneMark-ET 需人工从 UGA 官网申请且密钥每 1 年过期


ANNEVO	

https://github.com/xjtu-omics/ANNEVO

	

ANNEVO Non-Commercial License（非 OSI 开源，仅限非商业学术研究）

	

非常活跃（v2.3.3 提交于 3 个月前 42c920f，已开源 model_training）

	

基线：已用作面板强基线；组件：其分层蛋白长度阈值逻辑可直接复写进 T2（无需引入非商用许可代码）

	

10 open issues；Issue #32 专门讨论许可限制；人类全基因组解码峰值内存达 68 GB（64 核），此前碎片化组装体曾导致内存暴涨（v2.3.1 优化分块）；Actinopteri 权重曾误传旧版（v2.3.2 修复）


Tiberius	

https://github.com/Gaius-Augustus/Tiberius

	

MIT License

	

非常活跃（2026 年 9 月仍有新 issue）

	基线：已用作面板强基线	

19 open issues：Issue #92 报告玉米基因预测数量异常偏低；#96 暴露 v2.0.4/v2.0.5 GTF 按染色体复用 gene_id 导致下游 AGAT 误分组；#103 报告带 UTR 时外显子坐标错误；#101/#102 暴露证据管线 GPU OOM 与 hisat2-build 段错误


Helixer	

https://github.com/weberlab-hhu/Helixer / usadellab/Helixer

	

GNU GPLv3

	

较活跃（v0.3.7 提交于 4 个月前 d17bb49）

	基线：已用作面板基线	

Issues #223/#147/#216 揭示植物基因组与小 contig 过度预测及转座子（TE）处理困惑；#193/#138 暴露短外显子与 1–2 bp 微外显子错误；#172 暴露 GPU 与 CPU 推理坐标不一致


PlantCAD2	

https://github.com/plantcad/plantcad 与 plantcad2

	

CC BY 4.0

	

2026 年活跃（配合 Cell Genomics 论文）

	

已有底座；提取未池化 1-bp 剪接特征仅需在 T2 内写轻量补丁（<= 8,192 bp 上下文）

	

3 open issues；仓库警示部分 Transformers 版本会破坏权重绑定导致参数量翻倍；Botanic1 预印本报告 PlantCAD2-L 微调固有不稳定


OrthoFinder v3	

https://github.com/OrthoFinder/OrthoFinder

	

GPL-3.0

	

活跃（发布 v3.2）；open issues 细节未核实

	工具：可直接用于构建 D0/D1/交叉划分与 10 物种同源冲突掩码	

线性扩展至 1,024 物种（128 小时），比 v2 精确度提升 5%–7%


PLAZA 5.0	

https://bioinformatics.psb.ugent.be/plaza

	平台/数据条款未核实	

2022 NAR 发布（134 植物基因组）；近期更新频率未核实

	

数据参考：含 527 万蛋白编码基因预计算家族与树，但需先核对与 10 物种面板的重合度

	

相比泛基因组工具仅覆盖参考注释，仍受限于源注释质量


TOGA2 / GeMoMa	

https://github.com/hillerlab/TOGA2；http://www.jstacs.de/index.php/GeMoMa

	

TOGA2 MIT；GeMoMa GPL-3.0

	

TOGA2 非常活跃（5,959 stars，77 issues，22 PRs，9 月 10 日更新）；GeMoMa 无 GitHub 源码活跃度记录

	GeMoMa 可作 D1 蛋白-内含子保守投射参考；TOGA2 主要围绕脊椎动物 WGA 构建，直接迁植物成本高	

CESAR 2.0 对极长基因需 >100 GB 内存且遇到未掩码框内终止密码子会崩溃


Brassicaceae 23-way HAL + OrthoFinder	

https://zenodo.org/records/22137464；配套家族集 https://zenodo.org/records/22926478；https://github.com/sierras64/Genomes2Genes-Brassicaceae

	

CC-BY 4.0（关联论文与开放数据集）

	

2026 年 8–11 月新发布

	局部验证数据：适合验证十字花科同源/非同源掩码策略	

即便在十字花科内部，23 路 Cactus 平均覆盖度也仅 33%

  
2. 撞车核查（Collision Check）

经过对 PSAURON、OMArk、reelGene / ReelProtein、FINDER、Helixer、Tiberius、ANNEVO、GeneCAD 以及 2025–2026 年相关文献与预印本（包括 BRAKER4、GAQET2、Ragnarok、ABAQS、Vipsania、SQANTI-evidence）的核查：目前尚无任何已发表论文或预印本利用蛋白语言模型（pLM）或蛋白合理性打分，在 ab initio DNA 基因结构预测器的 K-best / FFBS 候选路径或竞争性剪接边界之间执行重排序与选择。   

最接近的现有工作：GeneCAD（bioRxiv 2025.10.31.685877v4 / PMC12637538，整合源自 reelGene 的 ReelProtein）。   

精准差异所在：

GeneCAD 仅使用非读取 DNA 碱基的 5 状态线性链 Viterbi 解码出单条 top-1 路径，经启发式 ORF 修复和相邻合并后，将 ReelProtein（ProtT5 均值嵌入 + LOCO XGBoost）用作后置二元过滤/片段合并筛（阈值 >= 0.5），目的是删除 TE 驱动的虚假 ORF；   

它不生成精确基因语法 CRF 下的 K-best / FFBS 合法候选路径池，也不在多条结构相近的合法 ORF（如单个外显子增删、局部 3/6 nt 剪接位点偏移）之间结合 CRF_logP 与局部 ESM-1v/ESM2 masked-marginal PLL 做联合重排序；

其余工具中，PSAURON 与 OMArk 仅用于既有蛋白组的全局 QC（且 PSAURON 忽略内部终止密码子），BRAKER4 将 ProtT5 仅用于功能 GO 注释，ANNEVO 仅按预测蛋白长度提高概率阈值。因此 C1 在方法学上不存在直接撞车。   

3. 跨领域验证范式（Cross-Domain）

ASR / NMT 中的外部语言模型 N-best 重排序与神经指标 MBR 解码

对应关系：ASR 声学模型输出 N-best 列表对应 T2 的 CRF FFBS 64 条采样路径；外部预训练 LM（BERT / Llama2-7B）通过线性插值 
score
=
(
1
−
𝜆
)
score
AM
+
𝜆
score
LM
score=(1−λ)score
AM
	​

+λscore
LM
	​

 重排 对应 C1（CRF_logP + pLM_score）；NMT 中放弃 MAP beam search、改为在采样池上最大化神经效用期望的 Minimum Bayes Risk（MBR）解码 直接对应 C2（在 64 条 FFBS 样本上最大化预期外显子/CDS F1）。   

已验证效应量：在 LibriSpeech 上，神经网络/Transformer LM N-best 重排序带来高达 5% 相对 WER 降低（早期格子/N-best 重排序达 7% 相对 WER 降低），无微调双向 BERT 重排序在全条件及短句/句首错误上显著优于单向 LM；在 NMT 中，Freitag 等（TACL 2022）用 BLEURT 作 MBR 效用函数在专业人工 MQM 评测上显著击败 beam search（p = 0.001），跨参考 BLEURT 达 0.789 vs 0.774。   

必须修改的关键假设：第一，ASR/NMT 的外部 LM 与基模型处于同一文本模态，而 T2 的 pLM 评分处于翻译后的蛋白模态——若两个不同 DNA 候选翻译出完全相同的蛋白，pLM 分辨率为零；第二，Amrhein & Sennrich（2022）在 MBR 研究中证实神经指标 COMET 对命名实体和数字微小改动存在盲区（例如把 1970 翻成 1980 仍给高分），对应到 T2 就是均值池化 ProtT5 极可能对 1–2 个氨基酸的剪接微偏移存在盲区，因此 C1 必须采用剪接点邻域局部 masked-marginal PLL 并先过“蛋白同质性可观测审计”。   

NER 中的不完全标注 / 部分标注学习（Partial CRF）

对应关系：远程监督 NER 语料中存在大量漏标或噪声实体，若把未标词元全当作负类 O 会误导模型；Jie 等（NAACL 2019）将标准 CRF 改为 Partial CRF，对未观测标签的词元执行边缘化求和，数学上与 T2 在 C6 中将 10 物种存疑基因座标为 unknown 并通过局部标签 CRF 边缘化完全一致。   

已验证效应量：在跨 6 种语言 7 个数据集的稀疏/偏倚部分标注评测中，部分标注学习相对朴素 O-负类基线提升 +12.7 F1（相对 Mayhew et al.）及 +2.3 F1（相对 Li et al.）；在缺失 90% 实体的生物医学 NER 中，基于 Partial-CRF 的框架大幅超越标准 PubMedBERT（极端缺失下高出 +38% F1）。   

必须修改的关键假设：NER 基准通常是随机丢弃正确实体（RAR），而植物 10 物种公共注释的噪声具有结构性偏倚（TE 片段、假基因、裂解基因）。若掩码范围波及大量真实的非编码/TE 基因间区，CRF 会失去负样本校准并恶化 T2 本就偏低的 53.4 精确率；因此 C6 必须仅对高基因似然但低 MMLR / 与直系同源冲突的基因座实施非对称 unknown 掩码，同时保留明确的 TE/基因间区负样本并配对等量随机掩码对照。   

时序动作分割（Temporal Action Segmentation）中的过分割（Over-segmentation）后处理合并

对应关系：逐帧密态分类器虽帧级准确率高，却常将一个连续动作切碎成多段（过分割），直接对应 T2 造成的 23% 基因裂解错误；动作分割通过边界平滑损失与片段级后处理来修复 Edit score 与 F1@50。   

已验证效应量：抑制过分割可显著拉高片段指标，例如带来 +2.37 Edit score 与更优的 F1@50，时间戳监督结合平滑损失可达到全监督 97% 精度。   

必须修改的关键假设：视频动作合并只需在相邻同标签区间跨过静音帧即可，而基因组中同链相邻基因之间的间隔必须满足合法内含子语法（不能出现框内终止密码子且必须闭合剪接相位），否则强行平滑会导致灾难性误融合——因此 C3 必须依赖 T2 CRF 精确分区函数计算间隙条件概率 
𝑃
(
no intergenic in gap
)
≥
𝑝
0
P(no intergenic in gap)≥p
0
	​

，而非启发式跨度合并。

4. 候选方案综合评分（1–5 分制）、裁决（a）–（d）与最终 Top-3

评分定义：新颖性（Novelty）、可证伪性（Falsifiability）、数据可得性（Data availability）均为 5 最高；成本（Cost）5 = 最便宜；撞车风险（Collision risk）5 = 风险最低。

候选	方案简称	新颖性	可证伪性	数据可得性	成本（5=最省）	撞车风险（5=最低）	总评与定位
C1	pLM K-best 重排序（含 C2 对照）	4	5	5	4	3	核心机制验证；唯一已确认无文献撞车的 K-best + pLM 结合点
C2	FFBS 样本纯 MBR（无外部信息）	3	5	5	5	5	零成本 CPU 基线，同时作为 C1 的必过门槛
C3	评分版相邻基因合并（+可选 pLM 否决）	4	5	5	5	4	最具确定性的工程收益（专治 C1/C2 够不到的 23% 裂解）
C4	ANNEVO 式分层接受阈值	1	5	5	5	5	独立性太低，直接并入 C3 或作为基础后处理基线
C5	1-bp 剪接边界特征补丁（条件触发）	3	5	5	3	4	若池化探针阳性，是解决 23% 单剪接偏移的最直接架构修正
C6	10 物种同源+MMLR 不确定性掩码	4	5	4	3	4	回答“训练期同源清洗能否挽救 2->10”的终极对照实验
C7	标注位点 T2+Gate-B 教师软蒸馏	3	4	4	3	3	强依赖 Gate B 结果且空间受限（拟南芥/水稻本身已高度精修）
C8	正交同源分层评测 / 交叉划分基准	4	5	5	5	4	极高论文价值，宜作为整篇工作的评估基础设施而非独立模型改进
对分歧项（a）–（d）的明确裁决

（a）若 Gate B 为 NO-GO（< +2），是否取消 C6（10 物种同源引导掩码）？

裁决：不取消，独立于 Gate B 保留 C6（但严格保留 C7 随 Gate B < +2 立即淘汰的硬规定）。

理由：Gate B 测的是“给定近缘蛋白提示能否挽救已训练好模型的测试时失误”；C6 测的是“扩增到 10 物种失败 -0.96 究竟是脏标签毒化分区函数，还是 2 物种已完全饱和”。即使推理提示无助于当前局部偏移，净化 10 物种训练集中的结构错误仍可能改善基础模型边界校准，且 5 臂设计（含等量随机掩码对照）能给出干净的科学结论。

（b）C1（pLM 重排序）的 Go / No-Go 阈值选型？

裁决：采纳主持人的双轨制——主判据为相对 
max
⁡
(
C2 MBR
,
CRF 特征逻辑重排序
)
max(C2 MBR,CRF 特征逻辑重排序) 提升 >= +1.0 面板中位数 F1 且 orthogroup bootstrap 95% CI 下界 > 0；工程准入线为相对 Viterbi top-1 提升 >= +2.0 且在 >= 7/10 物种上非负。

理由：单纯硬卡 +1.5 超过最强非 pLM 重排序器在 C2 MBR 本身吃掉 +3 至 +4 分时过于苛刻，而仅看 +2.5 超越 Viterbi 又无法区分增益究竟来自 CRF 内部概率还是 pLM；双轨制用统计学下界严格验证 pLM 增量存在，同时确保总收益足以抵消推理期挂载 ESM2/ProtT5 的显存与时间成本。

（c）C3 评分合并的误融合上限：限制绝对数量（<= 25）还是限制 F1 等价损失（< 0.5）？

裁决：采用 F1 等价损失 < 0.5 作为主门控（在拟南芥+水稻验证集卡定后冻结评测），同时记录原始融合计数作监测诊断。

理由：绝对个数 <= 25 随测试集基因总数与拼接体长度线性漂移，且把融合两个 150 bp 碎片与融合两个 3 kb 真实基因混为一谈；Gate A 的 A1 神谕（融合 8 -> 71，净增 +3.72 F1）已证明只要净收益远超误融合惩罚就是划算的，直接按 F1 损失 < 0.5 约束最贴合优化目标。

（d）D0（家族熟悉度 vs 召回率）修正方案是否接受？

裁决：接受该修正方案（按匹配的 CDS 长度与外显子数分层，对比 T2 与 ANNEVO 在高同源 vs 无同源间的召回率差；> 8 pt 为家族记忆，< 3 pt 为非记忆），但补充两点实操修正：（1）在匹配分层上尽量纳入单/多外显子及 GC 区间；（2）由于 ANNEVO 自身也在多植物上训练过、可能同样存在家族记忆，强烈建议同步对比 Tiberius（已知 44 种被子植物训练）的同一差值，并在“有同源物”子集内部额外检查蛋白一致性 >= 70% vs 30%–50% 的单调梯度。

最终 Top-3 项目排序（含唯一硬性 Go / No-Go 阈值）

第 1 名：C3（CRF 间隙后验门控合并 + 内置 C4 分层接受阈值 + 可选 pLM 嵌合体否决）

最小实验：CPU 跑通 C4 分层阈值（<300 bp / 单外显子从严）与同链 <= 20 kb 相邻基因间 CRF 约束概率 
𝑃
(
no intergenic in gap
)
≥
𝑝
0
P(no intergenic in gap)≥p
0
	​

，若引入 pLM 否决，计算合并前后 
Δ
pLM
ΔpLM；所有超参仅在拟南芥+水稻调优。

硬性 Go / No-Go 阈值：对照冻结阈值版 T2（56.12）与非 ML AUGUSTUS 基线，面板中位数精确 CDS 链 F1 净增 >= +2.0（达 >= 58.12）且误融合造成的 F1 等价损失 < 0.5 即为 Go；净增 < +1.0 则 No-Go。

第 2 名：C1（基于 Gate C 64-best 的 pLM 重排序，以 C2 MBR 与 CRF 特征逻辑重排序为基线；若池化探针强烈阳性，则优先插队执行 C5 1-bp 边界补丁）

最小实验：先在 C2（纯 CPU 预期外显子/CDS F1 MBR）上建立非 pLM 上界，再对翻译蛋白互不相同的候选用 ESM-1v/ESM2 局部剪接窗口 masked-marginal PLL 与 ReelProtein 评分联合 CRF_logP 重排序（若 D2 显示 >= 50% 偏移在 <= 6 nt 且未池化 1-bp 特征可直接挑对 >= 30% 错例，则优先把未池化 1-bp 特征注入候选剪接点重训轻量头 C5）。

硬性 Go / No-Go 阈值：对 C1，主阈值相对 
max
⁡
(
C2 MBR
,
逻辑重排序
)
max(C2 MBR,逻辑重排序) >= +1.0 且 bootstrap 95% CI 下界 > 0，工程阈值相对 Viterbi >= +2.0 且 >= 7/10 物种非负；若执行 C5，相对 6-bp T2 面板中位数 >= +1.5（或单剪接偏移下降 >= 30%）即为 Go。

第 3 名：C6（10 物种训练语料同源+MMLR 不确定性掩码，配对 C8 正交同源基准切片评测）

最小实验：保持 T2 架构与超参不变，在 10 物种上对比 5 臂（原始硬标签 / 等量随机 unknown 掩码 / 仅 MMLR 掩码 / 仅直系同源冲突掩码 / 联合掩码），并以 2 物种 T2 为基线，在 C8（seen-species/unseen-orthogroup 与 unseen-species/unseen-orthogroup）上汇报结果。

硬性 Go / No-Go 阈值：相对 2 物种 T2（56.12）总体面板中位数 >= +1.5 且显著击败“等量随机掩码”对照（>= +0.8）及 unseen-orthogroup 切片 >= +1.0 即为 Go；否则判 No-Go，永久放弃 10 物种扩增并锁死 2 物种训练集。

5. 低成本诊断实验执行顺序与前序数字/引用纠偏
诊断实验最优排序（先 CPU 漏斗，再少量 GPU 小时，全部先于任何重训练）

第一批次（全部可并行，纯 CPU，1–2 小时内完成，0 GPU 成本）：

A1. C2（64 条 FFBS 样本纯 MBR）+ CRF 特征逻辑重排序：瞬间定出不靠任何外部信息的重排序天花板。

A2. 蛋白同质性可观测审计（Observability audit）：统计 Gate C 64 条可挽回错例（尤其是 59% 的可挽回单剪接偏移）中，有多少比例的错误候选与真值候选翻译出了完全相同的氨基酸序列（如保留相位且仅涉及相同编码残基或简并移动的 3 nt NAGNAG 偏移）——这是 C1（pLM）物理上绝对无法突破的盲区上限。

A3. 池化探针几何部分（Pooling probe Step 1）：统计 23% 单剪接偏移中落入 <= 6 nt（同 token 或邻接 1 token 且均在合法 GT/AG 基序上）的比例。

A4. C3 间隙后验分布扫描 + C4 分层阈值：直接评估免费工程提分上限。

第二批次（互不依赖，并行跑，CPU + 约 2–4 GPU 小时）：

B1. 池化探针特征部分（Pooling probe Step 2，~1 GPUh）：对 Gate C 64 条候选剪接边界提取冻结的 PlantCAD2-Small 未池化 1-bp 特征，检验相对 6-bp 对数发射概率的纠偏率。

B2. C1 零样本 pLM 探针（~2 GPUh）：在 A2 确认“翻译蛋白不同”的可观测子集上，运行 ReelProtein 与 ESM2/ESM-1v 局部窗口 PLL，直接对标 A1 产出的 C2 MBR。

B3. D0-corrected 与 D1/D1b（CPU，约 2–3 小时）：独立推进，用 OrthoFinder / miniprot 评估家族记忆占比及跨植物直系同源内含子边界保守上限。

第三批次（仅在 Gate B 结果出来且 >= middle 后执行）：

C1-probe. 教师可蒸馏性探针（C7 前置）：在拟南芥/水稻 T2 出错的基因座上检查 T2 + Gate-B 提示 能否正确解出，以及该正解是否位于 6-bp 模型可表征的 FFBS 样本内。

最能一锤定音改写全盘计划的单个结果：Pooling probe（B1 + A3）。如果诊断发现超过一半的 23% 单剪接偏移距离 <= 6 nt、其中大部分甚至翻译出相近/相同蛋白，且未池化 1-bp PlantCAD2 剪接特征无需重训就能直接扭转这批偏移，那么问题根源就是 6-bp 池化破坏单碱基定位——此时应当立刻把资源从复杂的 pLM 重排序（C1）和 10 物种训练（C6）抽调出来，优先实施 C5（仅在候选剪接边界注入 1-bp 特征）。

对另一位审稿人第二轮引用或数字的纠偏与补充

修正 TAPE 引用表述：第二轮汇总的 TAPE family leakage 0.45 -> 0.35 (held-out family) -> 0.28 (held-out clan) 源自 TAPE 的表格三元组（准确率 0.45 / 0.35 / 0.28 对应困惑度 8.89 / 11.77 / 13.54）；但远程同源分类任务的三个留出层级在 TAPE 原文是 SCOP Fold / Superfamily / Family，而“held-out families and clans”指 TAPE 无监督语言模型预训练中的 Pfam 划分。   

补充 GeneCAD vs Tiberius 的 2026 最新对比数据：除 GeneCAD 原预印本宣称在被子植物 transcript F1 上超越 Helixer 和 BRAKER3 约 9% 外，2026 年 10 月更新的第三方跨工具评测（bioRxiv 2025.12.22.695963v2 preprint）显示：GeneCAD 在基因级平均 F1 上小幅领先 Tiberius（68.9% vs 67.0%），但在 CDS 外显子级 F1 上反而落后 Tiberius（86.3% vs 88.1%）。提示移植 GeneCAD 策略时不能高估其局部外显子精度。

补充 Washburn et al. 准确含义：该函数/方法经常被误引为“直系同源训练提升预测精度”，实际上 Washburn 等（2019, PNAS）在植物深度学习界最主要的方法学警示是同源基因序列相似性造成过拟合虚高，必须按基因家族切分训练/验证/测试集。

补充 PSAURON 植物校准警告：若将 PSAURON 纳入 C1 对照，必须留意其原始评测中水稻 O. sativa 是唯一蛋白组评分低于 90 的参考物种，且它忽略内部终止密码子，不能当作严格蛋白合理性上界。   