第 4 轮：你第 3 轮列的"投稿前必须补"已按预注册（判据写在任何新运行之前）做完，除 NTv3 外。请据此给出最终裁决。

## 1. 确认性复现（新物种，预注册判据：6 个工具中 ≥ 5 个 sham8 − ext8 的 CI 下界 > 0）
新物种 eschscholzia_californica（RefSeq）+ themeda_triandra（GenBank，禾本科），各 150 个 S 集基因，按规则选定、未看结果。整链命中 sham_ins_8k − ext_8k（pp，合并 n = 300）：
Helixer +26.0 [21.0, 31.0]；Tiberius +32.3 [27.3, 37.3]；ANNEVO +23.3 [19.0, 28.0]；Carbon-A +21.3 [17.0, 26.0]；Vipsania ft +14.7 [11.0, 18.7]；T2 +51.7 [46.7, 56.7]。**6/6 满足，确认。** sham_ins_16k 与 WT 相差 ≤ 1.4 pp；sham16 − ext16 为 +28 至 +53 pp。窗口一致性全部 ≤ 2 pp。themeda 上效应约为 eschscholzia 的一半（如 Helixer +15.3 vs +36.7）。

## 2. 公平性控制
- **Helixer 正常长度输入**（窗口 ±45 kb，全部记录 > 64,152 bp）：窗口一致性 −1.7 pp（+ 链 +0.8、− 链 −4.3），两条链都可用。发现集 sham8 − ext8 = +27.9 [22.1, 33.8]（±20 kb 时只有 +14.2），+ 链 +24.2、− 链 +31.7。
- **Vipsania 冻结权重**（面板整基因组微调的检查点，直接预测，不再在编辑窗口上微调）：+20.8 [15.8, 25.8]；零微调 pre +20.0。效应不是微调造成的。
- **ANNEVO 16 kb**：sham_ins_16k 命中 65.0（WT 64.2），sham16 − ext16 = +55.0。但把窗口起点平移 0 / 5,120 / 10,240 / 15,360 bp，ext_16k 命中为 10.0 / 26.2 / 38.3 / 39.2（WT 不变）；极差 29.2 pp ≥ 10，**按预写读法判为窗口几何敏感**。在其余起点 sham16 − ext16 为 +26 至 +39 pp，长度效应仍在，但幅度依赖窗口位置。
- 所有工具 sham_ins_16k 都不造成失败（与 WT 差 ≤ 2.5 pp）。

## 3. RNA 支持的天然 junction
RefSeq 5 种参考中 84.5% 转录本带 Gnomon "support for all annotated introns" 标记（≥ 12 kb 内含子中 92%）。只计受支持 junction 时，7 个工具 ≥ 20 kb 档召回与全部 junction 版相差 ≤ 5.0 pp；≥ 12 kb 比 < 2 kb 的召回下降（pp）：T2 −92.7、Vipsania pre −62.2、Helixer −46.4、Vipsania ft −44.4、Tiberius −19.5、ANNEVO −16.4、Carbon-A −7.8，CI 全 < 0。局限：长内含子几乎全受支持，区分力有限；Gnomon 模型由这些 RNA-seq 构建。

## 4. GeneCAD（PlantCAD2 骨干，plant 默认模型）
发现集：S 集 WT 63.3 / ext_8k 34.6 / ext_16k 18.3 / sham_ins_8k 63.7，sham8 − ext8 = +29.2 [24.2, 35.0]；**L 集缩短也挽救**：WT 43.8 → short_2k 56.2，short_2k − sham_del = +11.7 [7.9, 15.8]，− swap = +20.4。确认集 +38.7 [33.3, 44.0]。
事后观察（非预注册）：能被"缩短"挽救的只有 T2 与 GeneCAD，二者都以 PlantCAD2 为骨干；其余 5 个工具只表现为"延长诱导失败"。

## 5. 零 GPU 分析
- 天然长基因（L 集 WT）失败中"目标 junction 对、整链错"占 33–47%（T2 0.8%）——不是多数，所以"缩短不挽救"只能部分归因于"错误在别处"；缩短的小幅挽救集中在"junction 错但一端对"的样本；19–41% 的失败是该位置根本没有同链预测基因。
- 工具间：T2 诱导失败比其余工具大 38–48 pp（Holm p = 0.015）；公开工具之间多数不可区分；剂量斜率 T2 ≫ ANNEVO > {Helixer, Tiberius, Vipsania} > Carbon-A。

## 6. 未完成
NTv3：InstaDeepAI/NTv3_annot_plants 存在（逐碱基 15 类 + 公开 HMM 解码），权重需人工审批，正在申请；推理脚本已就绪，约 150–250 Baobab credits。

## 请回答
1. 最终裁决：现在能否开始写、首投哪个期刊？NTv3 是否是投稿前必须（若审批两周内不到）？
2. 核心 claim 一句话与 4 张主图怎么排？PlantCAD2 骨干"双向可逆"这一事后观察放主图还是讨论？如何措辞才不过度？
3. ANNEVO 窗口几何敏感这一结果，正文怎么写才诚实又不喧宾夺主？
4. 还有哪些会被直接拒的缺口（如果有）；哪些留到修稿。
5. 题目是否保持 "Counterfactual intron editing reveals length-dependent vulnerabilities in plant gene annotation"？
