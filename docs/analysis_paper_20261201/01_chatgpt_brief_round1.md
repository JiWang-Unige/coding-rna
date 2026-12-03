# 给 ChatGPT 的第 1 轮简报（2026-12-01）：能否改写成分析类文章

（本文件原样粘贴进 ChatGPT「看论文」项目的新对话；不依赖仓库读取。）

---

我们想换一个方向，请你独立、直言地评估。可以否定我们。

## 背景

coding-rna 项目（你 11-23 评估过：DNA 语言模型 + 完整基因结构 CRF 做植物基因注释；终版 T2 = PlantCAD2 + LoRA + 语法层）作为**方法论文**目前有两个硬伤：独立面板上 T2 落后 Carbon-A 12.6 点（C1 预注册判据不成立）；C2"边缘化优于填背景"的掩码借用了完整真值。

用户读到 Ebbert et al., *Systematic contextual biases in SegmentNT potentially relevant to other nucleotide transformer models*, NAR 2026, 54:gkag704。它只用 10 个人类基因 + 1 个非基因对照，分析公开模型 SegmentNT 的外显子/内含子概率，发现：(1) 碱基在输入窗口中的位置（首/中/尾）改变原始概率分布，z-score 标准化可缓解；(2) 输入越长越好但收益递减，约 3 kb 即够；(3) 概率有 24 nt 周期振荡，推测与 6-mer 分词、RoPE、U-Net 有关；给出使用建议。用户由此想到：不一定要做一个更好的新工具，系统分析现有工具也能发表。

## 我们提出的框架（待你评判）

暂定题目：*What limits DNA language models in plant gene annotation: a controlled dissection across backbones, tools and reference annotations*。T2 不作为产品，只作为"测量平台"（同一个结构化预测头可以接到不同骨干上）。

1. **受控骨干比较**（已有）：同头、同语法、同抽样。DEV（拟南芥+水稻开发染色体）exact CDS chain F1：NT-v2 冻结 50.92 → LoRA 63.61；PlantCAD2 冻结 59.88 → LoRA 72.22；终版 T2 73.88。≥6 外显子 F1：NT-v2+LoRA 53.98 → PlantCAD2+LoRA 71.69。注意：PlantCAD2 的预训练含拟南芥，架构/数据/分词同时不同。
2. **跨公开工具的失败分层**（正在算，CPU）：面板核心 10 种（时间/来源留出，247,922 个参考），工具 Helixer 0.3.7、Tiberius 2.0.8、ANNEVO 2.3.3、Carbon-A（GENERanno 系）、Vipsania、T2。已知面板中位 F1：Helixer 42.10、T2 55.05、Vipsania ft 57.41、Tiberius 59.25、ANNEVO 63.08、Carbon-A 未过滤 65.73/过滤 67.65。
   - 已知只针对 T2 vs Carbon-A：最长内含子 ≥ 6 kb 时 T2 召回 ≤ 7%，Carbon-A 平坦约 54–58%；跨度 ≥ 10 kb 的基因占参考 8.4%，贡献约一半召回差；T2 训练基因跨度几乎都 < 16 kb（训练窗口 24,576 bp）。三个差距最大的物种主要错误是长基因被"拆分"。
   - 窗口拼接伪影：拆分断点在窗口切换点 ±500 bp 内富集仅 1.30 倍（约 79% 断点与切换点无关）。
3. **长度偏差的因果检验**（计划，仅推理）：体外缩短长内含子（保留剪接位点与分支点附近序列）后重新预测，比较召回能否救回；区分"看不到那么远"（感受野）与"没见过这么长的基因"（训练分布）。已有 T2 上的 oracle 解码（关卡 A）：给定长程约束后部分恢复（抽样命中 B 11.5% → A2 25% → A1 34.5%，Hakea），判定 NO-GO（长程头不值得建）。
4. **评测参照偏差**（部分已有）：RefSeq（Gnomon，用近缘蛋白证据）5 种与 GenBank 5 种。同源 hint 解码增益 RefSeq +3.07 vs GenBank +0.80；只看 GenBank 5 种，T2 56.6 ≈ Tiberius 53.3 ≈ Vipsania 56.4。
5. **"差一点就对"的错误**（已有，T2）：后验前 64 个 FFBS 候选使命中率 +11.8 点；约六成单剪接点偏移、近九成仅末端错误能在候选集中找回；拆分/合并/无调用几乎找不回。
6. **训练层面的观察**（已有）：把未注释区当背景会显著伤害召回（Carbon-A 骨干 +16.5/+14.2；PlantCAD2 两 seed 8/8 物种为正），但部分标注训练很不稳定（相邻停点 F1 可差 40–50 点；同步数下 2304 步两 seed 均为负）。后验在新物种上校准漂移（NT-v2、PlantCAD2 都有）。
7. **预注册阴性清单**：2→10 训练物种无增益（−0.96 [−1.52,−0.29]）；显式长/短内含子状态无效果；目标基因组自举 7 臂全部变差；同源 hint 面板 +2.47（中间区，DEV 上任何正权重都变差）；pLM 重排序 +0.003；分层接受阈值只是拿召回换精度。

## 请回答

1. 这个框架作为分析类文章，核心 claim 是什么、站得住吗？哪些条目是"只有我们能做"的，哪些很普通？
2. 与 SegmentNT 那篇相比，我们缺什么？它的发表价值在于对象是知名公开模型、偏差出乎意料、有机制假说、有可操作的建议——我们哪些条目满足、哪些不满足？
3. 关键门槛：如果公开工具（Helixer/Tiberius/ANNEVO/Carbon-A/Vipsania）**没有**长度断崖，只有 T2 有，文章还剩什么？如果有，故事怎么讲？请分两种情况给出最小可发表版本。
4. 还必须补哪些实验/分析？分成"增加新 claim 或独立证据"与"只是更稳健"两类，并估成本（我们有单张 4090 + 便宜的付费 HPC，约 2.4 元/卡时）。体外缩短内含子实验你认为设计上有什么陷阱（例如删除序列会改变上下游信号、Gnomon 参考本身是否可靠）？
5. 已有相关工作：植物基因注释基准（如 Vuruputoor et al. 2023 "Welcome to the big leaves"）、Helixer/Tiberius/ANNEVO/GeneCAD 原文中的评估、DNA LM 基准（BEND、GUE、NT benchmark 等）。我们与之相比的增量在哪？有没有我们不知道的、已经做过"DNA LM 基因注释器长度/训练窗口偏差"或"评测参照偏差"的工作？（请给可核查的出处，我们会逐条核实。）
6. 期刊档次与顺序：NAR（Computational Biology）、NAR Genomics & Bioinformatics、Genome Biology、Bioinformatics、Briefings in Bioinformatics、Genome Research、Plant Cell/Plant Physiology 的方法/资源类栏目等。和原方法论文是合并成一篇还是拆成两篇？
7. 这样写会不会浪费原方法论文（部分观测训练）这个 idea？
