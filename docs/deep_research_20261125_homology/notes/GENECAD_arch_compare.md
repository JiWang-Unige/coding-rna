# GeneCAD / ANNEVO / Tiberius / T2 架构对比：哪些部件能搬到 T2（2026-11-25）

只做了只读调研，写了这份笔记。没有跑实验，没有提交作业，没有 commit。

## 出处缩写

- **GC-code**：GeneCAD 仓库 `plantcad/genecad`，commit `f641abd`（v0.6.1，与 CAU 上测速用的版本相同），只读克隆在 scratchpad。当前 main 是 `3a5bed4`（v0.7.0），本笔记引用的解码与精修文件在两版之间没有改动。行号都按 `f641abd`。
- **GC-paper**：GeneCAD 预印本 bioRxiv 10.1101/2025.10.31.685877 v2，子代理读的网页全文。Extended Data 表和 Fig. 3a/4 的柱状数值没有读到。
- **GC-HF**：Hugging Face 模型卡 `plantcad/genecad_plant`、`plantcad/reelprotein`。
- **GC-speed**：本地 `experiments/PANEL-GENECAD/README.md`、`speedtest/logs/predict_sp1_a.log`、`speedtest/logs/predict_sp1.log`、`speedtest/out/sp1/`。
- **TIB-P1**：Tiberius 论文，Bioinformatics 40(12):btae685（PMC11645249 全文）。
- **TIB-P2**：Tiberius v2 预印本 10.64898/2026.04.24.720536，只读到摘要。
- **TIB-code**：`Gaius-Augustus/Tiberius` 仓库。
- **AN-P**：ANNEVO，Nat Methods 23:740–748 (2026)。只读到预览页：摘要、图注、Extended Data 图注。
- **AN-code**：`xjtu-omics/ANNEVO` v2.3.3（42c920f），与面板上跑的版本相同。
- **我方**：`docs/review_20261016/` 下的报告编号（31、37、38、39 等），以及 `pipeline/m28/`。

---

## 1. 逐项对比表

| 项 | GeneCAD | ANNEVO | Tiberius | T2（我方） |
|---|---|---|---|---|
| **编码器** | **论文**：冻结的 PlantCAD2 Small/Large，嵌入投影到 640 维，再拼 128 维可学习碱基嵌入，共 768 维（GC-paper Methods、Fig. 1b）。<br>**公开代码 plant 预设**：底座 `emarro/pcad2-200M-cnet-baseline`，`BASE_FROZEN="no"`（底座一起微调），`architecture=all`，碱基嵌入 256 维，hidden = min(底座维度, 1536)（GC-code `train.sh:144-155`，`src/modeling.py:257-263`）。<br>**模型卡**：同一底座，"eight angiosperm genomes"，1,753 步（GC-HF）。<br>论文、代码、模型卡三者不一致。 | CNN 塔：5 个 ConvBlock，32 bp 合成 1 个 token。之后接 6 层 Transformer（8 头，d=384）、8 专家 top-2 MoE、5 级反卷积上采样（AN-code `model/ANNEVO_seq.py:251-409`）。植物版用旧的 `ANNEVO_plant.py`（正弦 PE）。 | 3 层 Conv1D（128 filter）→ pool 9 → Dense 744 → 2 层 BiLSTM（每向 372）→ 残差拼接 → 15 类（TIB-code `tiberius/models.py:138-278`）。输入为 one-hot 加 softmask 轨，共 6 通道（TIB-P1 §2.2）。 | PlantCAD2-Small（Mamba2，Caduceus 式 RC 等变），取最后一层，六碱基均值池化。LoRA 加在上 12 块的 `in_proj/out_proj`，rank 8、alpha 16，正反链共享（报告 21 §1）。头为 `M28Core('C0')`。 |
| **参数量** | 论文版头：8 层 ModernBERT、768 维，约 60–75M（按层配置手算，【估算】）。底座 88M（Small）或 694/676M（Large）。公开版底座约 200M（名字推断）。 | 约 14.6M（权重 58.6 MB，fp32 手算，【估算】）。 | 约 8M（TIB-P1 Fig. 1、§2.3.2）。 | 底座 88M，头 300,655（报告 17 表）。LoRA 参数量【未核实】，量级约 10^5–10^6。 |
| **名义输入长度** | 8,192 bp 窗口，步长 4,096（GC-code `predict.sh:1005`）。每个碱基只取它所在窗口的中间一半（`src/sequence.py:621-704`），所以每侧至少有 2,048 bp 上下文。 | 植物：30,720 bp 中心加两侧各 5,120，共 40,960 bp。动物：102,400 加两侧各 12,800，共 128,000 bp（AN-code `prediction.py:8-15`）。 | 训练时 9,999 bp。推理时 angiosperms 瓦片 200,070 bp（`model_cfg`），哺乳动物约 500 kb；边界落在基因内时用相邻瓦片拼成约 1 Mb 再预测一次（TIB-P1 §2.4.4）。 | 8,192 bp 窗口，步长 6,144，按最近窗口中心划分归属（`pc2_adapter.py:40-41`，`contig_emission_lattice.py:13-33`）。 |
| **有效上下文** | 编码器约 ±4 kb。CRF 在整条染色体上解码（`detect_intervals.py:216-252` 流式分块 Viterbi）。 | 每个输出碱基最多看到两侧各 5.12 kb（植物）。默认不重叠；开 `--overlap_pred` 时步长为半窗，重叠部分取平均（AN-code `src/predict_nucleotide.py:85-114`）。 | LSTM 状态在整个 200 kb–1 Mb 瓦片内传播。HMM 在瓦片内做 Viterbi。 | 编码器约 ±4 kb。CRF 按整个区域精确求解，没有长度上限（报告 37 C.2 读法 2）。 |
| **训练区域长度** | 8,192 bp（`train.sh:78`，`--window-size` 默认值）。训练窗口按半窗步长取样，`intergenic ratio` 0.15。 | 与推理窗口相同，40,960 bp（AN-code `model_training/README.md`）。 | 9,999 bp（TIB-P1 §2.3，`docs/config.json`）。 | 核心 24,576 bp，步长 12,288，加两侧邻窗（报告 19 §3、38 A0-2）。 |
| **逐碱基头** | 17 类：CDS、intron、5'UTR、3'UTR 各 4 个 BILU 标签，加 Outside（GC-paper Methods；`modeling.py:136-150`）。解码前用 logsumexp 合并成 5 个特征（`modeling.py:713-729`）。B/I/L/U 的边界信息在这一步丢掉了，GeneCAD 自己的分析也指出了这一点（`docs/experiments/training_vs_decoder_analysis.md` §1）。 | 15 类单头 softmax：intergenic、CDS×3 相位、intron×3、DSS×3、ASS×3、START、END（AN-code `genome_track.py:6-20`）。 | 15 类：IR、intron×3、11 个 exon/边界类（TIB-P1 §2.2）。 | 15 个角色：背景、CDS×3 相位、内含子×3、供体侧×3、受体侧×3、起始、终止（`full_grammar_boundary_messages.py` `_transitions`）。没有 UTR。 |
| **CRF/HMM 层** | 推理时用 5 状态线性链。转移矩阵固定，由训练基因组的标签转移统计得到（`modeling.py:843-866`；GC-paper Methods），训练时不参与。可选的 frame-aware 扩展状态图会读入基因组序列，强制 ATG、终止子、读框、GT/GC-AG 和最短内含子（`src/frame_crf.py:1-81`）。 | 没有 CRF。后接约 50 个状态的 HMM，发射用 softmax 的对数，下限 1e-3。转移惩罚恒为 0，因为代码调用时没传 `expect_exon/intron`（AN-code `src/HMM.py:356-390`）。 | 可微 HMM 层，15 个状态。24 个参数固定（几何长度分布），不学习（TIB-code `hmm.py:12-30`）。训练分两步：先 6 天不带 HMM，再 9 天带 HMM 端到端微调（TIB-P1 §2.3–2.4）。 | **精确全基因语法 CRF**：19,078 个状态，外显子上限 128。语法读入序列：ATG、GT/GC 供体、AG 受体、无框内终止子，读框跨内含子保持（`full_grammar_boundary_messages.py`）。训练和推理用同一个语法，配分函数 NLL 端到端训练（报告 19 §3）。 |
| **精修模型** | ReelProtein：ProtT5-XL 嵌入（均值池化），加约 10 个按染色体留一（LOCO）训练的 XGBoost，取平均分，≥ 0.5 判阳性（GC-code `src/reelprotein.py:413-449, 631-687`；GC-HF：LOCO 每个留出染色体一个 json，例子为 chr01–chr10）。论文称在玉米上训练（GC-paper）。 | 无。 | 无。 | 无。有基因级后验 log P(g)，即 C3（报告 36）。 |
| **ORF 修复** | `fix_orf.py`：外显子结构冻结，只在预测的外显子序列内移动 TIS/TTS，最多 300 nt。修不好的标 partial（GC-code `scripts/fix_orf.py:1-70`）。可选的 Kozak 起始重排默认关闭（同文件 docstring 第 6 条）。 | 不单独做；起止由 HMM 硬约束。 | 只剔除跨内含子拼接后出现框内终止子的基因（TIB-P1 §4.3）。 | 不需要：语法保证每条路径都是合法 ORF。 |
| **hybrid 解码** | 默认解码器。全基因组跑 5 状态 Viterbi，之后：<br>（1）rescue：对 partial 基因在 ±1 kb 窗内做 frame-aware 重解码；<br>（2）merge：同链、间隔 ≤ 20 kb 的相邻基因对，把间隔内的 intergenic 设为禁止后重解码（GC-code `src/hybrid_decode.py:1-26, 243-371`）。<br>见 §2。 | 无。 | 无。 | 无。 |
| **解码方式** | 5 状态 Viterbi，ORF 修复，局部 frame-aware 重解码，ReelProtein 合并或过滤。 | 候选区检测（基因区概率阈值），再分链做 Viterbi，再按基因平均概率过滤：≥ 0.5；CDS < 300 bp 或单外显子时 ≥ 0.75（AN-code `gene_decoding.py:15-52, 245-250`）。 | 并行 Viterbi，后处理一步（TIB-P1 §2.4.3）。 | 精确 Viterbi（skyline），整区域求解，τ = 1，不设阈值。面板分数是未过滤的结果。 |
| **训练数据** | **论文**：5 种（拟南芥、大豆、大麦、水稻、毛果杨）。按 MMLR > 0.5 选转录本（各物种保留约 60–90%），每基因取最高分的一个异构体；去掉内部终止子、非经典剪接、同链重叠（GC-paper Methods）。<br>**模型卡**：8 个被子植物基因组（GC-HF），名单【未核实】。 | 每基因取最长转录本（AGAT），剔除提前终止或过短内含子（AN-code `genome_track.py:99-170`）。RefSeq/Ensembl 来源。植物训练物种数【未核实】。 | v1：37 个哺乳动物，RefSeq，BUSCO > 90%，最长 CDS 转录本（TIB-P1 §2.1）。v2 angiosperms：44 种（TIB-code `model_cfg`），真值来源【未核实】。 | 拟南芥和水稻，M26 CDS 可评估主转录本，训练区域内 16,609 个可作正例的基因（报告 19 §2、38 A0-2）。 |
| **损失** | 17 类逐碱基 CE，不加权。偏置初始化为 log10 类频率。只算训练掩码内的位置（`modeling.py:427-439, 665-671`）。checkpoint 按 argmax 实体 F1 选（GeneCAD 自己的分析 §3）。 | Focal（γ=2）加 Dice（类 1–14，另有假阳性项）加 MoE 均衡损失 1e-3（AN-code `model_training/src/seq_step.py:62,119-123`）。 | CCE + 2·F1-loss（F1 只对外显子类计算）（TIB-P1 §2.3.1；TIB-code `models.py:86-136`）。 | 配分函数 CRF NLL：精细标签硬约束、ε = 0.1 粗通道、未知位置边缘化、外显子上限 128（报告 19 §3）。 |
| **推理速度** | 4090 上逐碱基预测 15.4 kbp/s（双链）。20.3 Mb 染色体全流程 31.4 min，即 93 s/Mb；外推到面板约 132 GPU h（GC-speed）。A100 上 17.7 kbp/s（README）。 | 面板 5.1 Gb 共 1.3 GPU h（报告 31 §5.3）。README：4090 上 12 种平均 12 min。 | 面板 5.3 GPU h（报告 31 §5.3）。人类基因组在 A100 上不到 2 h（TIB-P1 §3.3）。 | 面板推理约 34 h 一次（报告 31 §6.2），折合约 42 kbp/s 基因组。GPU 型号【未核实】。4090 上编码 48 kb/s（报告 38 §8.2）。 |
| **许可证** | 代码 Apache-2.0（LICENSE）。`genecad_plant`、`reelprotein` 模型卡写 apache-2.0（GC-HF）。报告 25 记的"CC BY-NC"与此不符，以模型卡为准，但需要再核对底座 `emarro/pcad2-200M-cnet-baseline` 的许可【未核实】。 | ANNEVO Non-Commercial License v1.0（LICENSE 第 1–12 行）。 | 仓库 MIT。v2 摘要据称写 Apache-2.0，【冲突未核实】。 | 我方。 |
| **面板精确 CDS 链 F1 中位数** | 【未跑】。估价约 353–413 元（GC-speed）。 | 63.08 | 59.25 | 55.05（加冻结后验阈值后合并为 56.12，报告 36） |

注：各家论文自报的 F1 口径不同，只有最后一行是同一尺子。ANNEVO 论文的 gene F1 是宽松的蛋白覆盖口径；GeneCAD 论文里的 0.44 是完整转录本（含 UTR）F1。

---

## 2. GeneCAD 流水线逐步拆解

`predict.sh` 一共 8 步，前 5 步按染色体做，后 3 步在全基因组上做。

### 步骤 1–2：抽序列，逐碱基预测

- 8,192 窗口、4,096 步长，两条链分别预测。负链先取反向互补再送入模型，结果翻转回来（`scripts/predict.py:346-451, 568-569`）。
- 每个窗口只保留中间一半的输出。
- 同时保存 17 类 token logits 和合并后的 5 特征 logits（`predict.py:389-433`）。
- 计算量最大的是这一步：Dryas 染色体 9 上 GPU 时间 1,321 s，占 70%（GC-speed）。

### 步骤 3：detect_intervals（5 状态 Viterbi）

- 输入：5 个特征的 logits 先减去 `intergenic_bias`（默认 0，`detect_intervals.py:162-171, 427-434`），再做 softmax。
- 解码：用固定的 5×5 转移概率，每条链做 Viterbi（`detect_intervals.py:121-157`）。
- 这个 5 状态链不读 DNA 序列，所以解出来的 CDS 不保证是 ORF（`frame_crf.py:1-9` 的自述）。

### 步骤 4–5：导出 GFF，按长度过滤

- 导出时最短转录本默认 3 bp。
- 过滤：UTR/CDS 特征短于 2 bp 的去掉，基因短于 30 bp 的去掉（`filter_raw_gff.py:493-499`，日志 "genes shorter than 30 bp"）。
- 没有有效转录本的基因去掉。Dryas 染色体 9 上去掉了 36 个。

### 步骤 6：合并各染色体

### 步骤 7a：fix_orf（ORF 修复）

- 外显子结构冻结，剪接点全部保留模型的判断。
- 起止密码子只能在模型标成外显子的序列里移动：UTR 可以改成 CDS，CDS 可以改成 UTR，不会吃进内含子或基因间区。
- 内含子必须是经典的。修复后的 ORF 必须完全合法。多个合法解里取总移动量最小的一个，移动上限 300 nt。
- 修不好的标 `partial=true`。hybrid 模式下这些先留着，交给 7b。
- **实测**（Dryas 染色体 9，2,164 个转录本）：
  - 原本就完整 87.3%，修复 8.1%（移动量中位 53 nt，p90 227 nt），partial 4.6%；
  - partial 的原因：ORF 超出窗口 44、非经典内含子 27、CDS 不连续 15、转录本内没有 ORF 12。

### 步骤 7b：hybrid decoder

（`src/hybrid_decode.py`，`scripts/hybrid_decode.py`）

1. **rescue**
   - 对每个 partial 基因，在它两侧各加 1 kb 的窗口里，用缓存的 5 特征 logits 做 frame-aware Viterbi。
   - frame-aware 的约束：CDS 以 ATG 开头、以终止子结尾、跨内含子保持读框、无框内终止子、内含子为 GT/GC-AG 且 ≥ 20 bp；与内含子相邻的短编码段（< 9 nt）受罚。
   - 解出的转录本满足以下全部条件才替换原基因：与原基因重叠；CDS > 33 nt；在基因组上验证是完整 ORF（`has_complete_orf`，`hybrid_decode.py:214-240`）；不与已保留的同链基因重叠（`:243-307`）。
   - 救不回来的直接丢掉。
2. **merge**
   - 同链相邻、间隔 ≤ 20 kb 的基因对，在两者外加 1 kb 的窗口里重解码，并把两基因之间的 intergenic 概率设为 0（`:192-212, 310-371`）。
   - 如果解出一个转录本同时覆盖两个基因的 CDS 中点、CDS > 33 nt、ORF 完整，就替换这一对，然后继续尝试和下一个基因合并。
   - **这里没有打分比较**：只要可行就合并。之所以不会到处乱合并，是因为 5 状态 logits 允许在间隔里走 3'UTR 再到 5'UTR，解出来自然是两个转录本（`transcripts_from_labels` 在 UTR3 后接 UTR5/CDS 处切开，`:118-160`）。所以"是否合并"实际上由模型在间隔里给 UTR 和内含子的相对分数间接决定。
3. **作者的验证**（`docs/hybrid_decode.md`）
   - 对比对象是整染色体 frame-aware 解码（去掉 partial 后）。
   - 玉米 NAM 29 条染色体：精确 CDS 召回 57.6 → 58.6，精度 59.8 → 62.5；拆分的参考基因 3,936 → 2,385（−39%），融合 1,874 → 1,979（+5.6%）。
   - 另外 11 种：召回 −0.2 到 +0.8，精度 +0.2 到 +2.0，拆分全部减少，融合在 10 种上多 1–10%。
   - 作者给的动机：整染色体 frame-aware 解码"会产生很多小 ORF 基因座，并把长基因切成几个 ORF"，hybrid 是用来补救这个问题的。
4. **实测**（Dryas 染色体 9）：rescue 85、丢弃 14；尝试 1,699 对，合并 13 对；最终 2,155 个基因。

### 步骤 8：ReelProtein 精修

（`scripts/refine.py`，`src/reelprotein.py`）

- **候选**：每个基因的 CDS 翻译成蛋白。另外沿同链按顺序把相邻基因的 CDS 串接成"合并候选"：
  - 只在相邻基因间隔 ≤ 2 bp 且接口是经典剪接位点时，才尝试 0/1/2 nt 的读框偏移；
  - 合并后必须是完整 ORF；
  - 链中任一后续片段本身已经是完整 ORF 时，不合并（`:345-357`）；
  - 3 个以上片段合并时，合并长度要 ≥ 最长片段的 1.3 倍（`:142-175`）。
- **打分**：ProtT5-XL 编码器的末层隐藏态在残基维取均值，得 1,024 维（`:413-449`）。送入约 10 个 LOCO XGBoost，取平均概率，≥ 0.5 记为阳性（`:631-687`）。
- **改 GFF**：
  - 合并候选为阳性时，用一个 `concat_*` 基因替换组内各基因，并重算 CDS 相位（`:758-815, 818-988`）。
  - 单个基因的分数**默认不用于删除**：`refine.py:104-109` 传的是 `filter_unmerged=False`，即 `keep_unmerged=True`，所有未合并基因原样保留。只有手动加 `--filter-unmerged`（v0.7.0 新加的选项）时，才删掉分数 < 0.5 的基因。
- **实测**：Dryas 染色体 9 上 2,155 个候选，最终 GFF 与 hybrid GFF 的坐标逐行相同：0 个合并，0 个删除。
  - 原因可以从代码读出：经过 fix_orf 和 hybrid 之后，几乎所有基因都已经是完整 ORF，触发了"后续片段已是完整 ORF 就不合并"这一条。
  - 所以在默认流水线里，第 8 步花了 130 s GPU（其中 ProtT5 嵌入 101 s），对输出没有任何改动。
- **论文的说法**：每个物种取验证集上使基因级 F1 最大的阈值，用来剔除低可信 CDS（GC-paper）。注意这一步用到了参考注释来选阈值，与默认代码不同。

### 论文报告的各步消融

（GC-paper Results "DNA foundation model and curated data"、Fig. 4；具体数值多在图里，未读到）

| 去掉的部件 | 报告的变化 |
|---|---|
| CRF（Viterbi，相对 argmax） | CDS F1 平均约 −5% |
| PlantCAD2 嵌入 | CDS F1 约 −30% |
| 蛋白过滤（ReelProtein） | 只有"modest gain"，召回基本不变，无数字 |
| 过滤、重连 | 精度下降，无数字 |
| 训练基因组从 5 个减到 2 个（水稻 + 拟南芥） | 只略降 |
| hybrid、frame-aware、ORF 修复 | 论文**未报告**，只有仓库 docs 的验证（见上） |
| 冻结 vs 微调、上下文长度 | **未报告** |

另外，仓库 `docs/experiments/` 记录了作者自己的解码侧修复尝试：

- 校准后的 Kozak 起始重排：两个物种上纠正 4、改错 1；小麦上纠正 0、改错 2。
- 短首 CDS 错误的 top-50 候选召回只有 40/257（15.6%）。
- 局部重解码的改错率主要来自局部重建本身（67 例），而不是新加的惩罚。

作者的结论是"保留现有解码默认值，等新底座再重训"（`training_vs_decoder_analysis.md` §6）。

---

## 3. 可搬部件清单（按对 T2 的预期净收益排序）

先列 T2 错误画像中的事实，后面的判断都基于这些：

- **< 10 kb 基因**：关卡 C 抽样中 top-1 的错误类别为 absent_no_call 489、single_exon_miss 435、complex 243、单剪接点偏移（SJS）225、exon_missed 153、exon_extra 116、endpoint_only 107、other_isoform 88、split 40、merge 28。
- **能否从 list@64 找回**（报告 39 §8.4）：endpoint 88%、SJS 59%、other_isoform 38%、单外显子漏 30%、缺外显子 29%、多外显子 25%；absent 9%、complex 9%、merge 7%、split 2.5%。
- **长基因**：跨度 ≥ 10 kb 的召回为 0–24%，贡献了与 Carbon-A 召回差的一半（报告 37 C.2）。差距基因中拆分占 23%，在 Hakea、Amborella 上占 39–44%。
- **关卡 A**：A2（长内含子 oracle）只让 ≥ 10 kb 召回 +7.5 点，NO-GO。A1（全跨度禁背景）让 ≥ 10 kb 召回 +16.3 点，面板中位 F1 +3.72（55.05 → 58.77）。A1 − A2 = 8.8 ≥ 3，按协议"基因座提议势能值得做"（报告 38 §8.2）。
- **精度**：面板未过滤时精度 53.4、召回 52.7。冻结后验阈值带来 +3.08（报告 36）。

### 部件 1：有打分的相邻基因合并（改自 GeneCAD hybrid merge；ReelProtein 的合并逻辑作对照）

① **部件**：对同链、间隔 ≤ G 的相邻 T2 预测基因对，在间隔内禁止背景，重算一次受约束的推断。

② **对症的错误**：长基因拆分（split）。
- 这正是 FFBS 重排序找不回的那一类：split 只有 2.5% 在 list@64 里。所以它和关卡 C 互补，不重叠。
- 它的上限可以直接从 A1 读出：A1 等于"对每个真拆分对都做了正确的合并决定，并且约束范围恰好是真跨度"。
- A1 下拆分从 635 降到 0，融合从 8 升到 71，≥ 10 kb 命中 5.3% → 24.7%。即合并能连上，但连上后只有约四分之一是精确正确的。

③ **搬到 T2 要改什么**：
- 不能照搬 GeneCAD 的"可行即合并"规则。T2 没有 UTR，语法里禁止背景后只能走内含子或外显子，所以每一对都可行；照搬会把所有相邻同链基因合并。
- 改用精确 CRF 自带的量：间隔连续性后验
  log P(gap 内无背景 | 窗口) = log Z_受约束 − log Z。
  两个前向就能算出，用的是 `gatea_decode.decode_masked` 的允许掩码机制（关卡 A 已实现、已测）。
- 当它 ≥ p₀ 时，用受约束的 Viterbi 结构替换这一对。
- p₀ 在执行前写定，不在面板上调。备选：p₀ = 0.5，或在 Ath/Osa 训练染色体上选。
- 可选：再要求两段 CDS 的读框能接上。语法已经保证这一点，不需要额外代码。

④ **最小实验**（不重训）：
- **抽样**：每个物种从 T2 全基因组预测中取同链、间隔 ≤ 20 kb 的相邻基因对，按参考分两层，每层每物种 min(200, N)，seed 0：
  - S 层（真拆分）：有一个参考的 CDS 跨度同时覆盖两个预测；
  - D 层（真分开）：两个预测各自精确命中不同的参考。
- **窗口**：两基因外加 ±5 kb；用 region_potentials 重新编码一次。
- **算力**：约 4,000 窗口、每个约 40 kb，共约 160 Mb；编码约 55 min，按关卡 A 实测 48 kb/s。CAU 4090 约 1–1.5 卡时，约 2.4–3.6 元。两次前向的 CPU 时间与关卡 A 同量级。
- **判据**（写死）：
  - **GO**：在固定 p₀ 下，D 层误融合率 ≤ 3%；S 层参考的精确命中率比基线高 ≥ 8 点；按报告 38 §4.4 的方法外推，面板中位 F1 ≥ +1.5（即 A1 上限 +3.72 的 40%）。
  - **NO-GO**：外推中位 F1 < +0.5，或误融合率 > 10%。
  - **中间**：只描述。
- **附带一臂**（零额外 GPU）：GeneCAD 原规则（可行即合并，等价于 p₀ = 0）。用来量化"照搬会怎样"。

⑤ **与关卡 C 的关系**：
- 互补：关卡 C 修 < 10 kb 基因的局部错误，这一项修跨基因的连接。
- 可以组合：合并后的区域里再做 FFBS，加蛋白或同源重排序，去修连上之后剩下约 75% 的不精确情况。
- 这一项和关卡 A 结论中的"基因座提议势能"是同一个方向的最便宜版本：不训练，只用后验做决策。

### 部件 2：蛋白层可信度重排序（ReelProtein：ProtT5 + XGBoost，Apache-2.0）

① **部件**：把候选 CDS 链翻译成蛋白，用 ReelProtein 打分，与 CRF 的结构后验合成一个分数做重排序。

② **对症的错误**：关卡 C 候选集中的 SJS（59% 可回收）、单外显子漏（30%）、缺外显子 / 多外显子（25–29%）、端点错误（88%）。
- 这些都是"正确结构已在候选集里、只是没排第一"的情况，与"约 23% 错误是 SJS"直接对症。
- 次要用途：给全部 T2 链做假阳性过滤，与 C3 后验合用。

③ **搬到 T2 要改什么**：
- 不用 GeneCAD 的合并逻辑。T2 的每条链都是完整 ORF，所以 GeneCAD 的合并条件永远不触发，我们在 Dryas 上实测也是 0 次。
- 只用它的打分函数 s_prot。重排序分数：
  score(c) = log p̂_CRF(c) + w · logit s_prot(c)
  其中 p̂_CRF 用 64 个样本中该结构的频率，或者精确路径分减 logZ（`res/*.json` 里的 `sample_scores`、`logZ`）。
- w 按留一物种选。
- **风险 1**：均值池化的 ProtT5 嵌入对 1–2 个氨基酸的差异可能不敏感。
  - 不改读框的剪接点偏移（3/6 nt）只差 1–2 个残基，蛋白分大概率区分不了；
  - 改读框的偏移会改变下游序列，通常会碰到终止子，而语法已经排除了这些路径。
  - 所以对 SJS 的作用要实测，不能预设。
- **风险 2**：XGBoost 学的是"功能基因 vs 错误注释"（GC-HF 只写 reelGene 目标；玉米 LOCO；标签定义【未核实】），不是"同一基因座的几个变体谁更对"。

④ **最小实验**（不重训、不重新编码）：
- **输入**：直接用关卡 C 已有的输出 `experiments/GATEC-KBEST/results/full/res/*.json`，4,000 个窗口，每个有 structs、samples、sample_scores、logZ。窗口序列 `experiments/GATEC-KBEST/data/windows.fa` 在本地。
- **步骤**：
  1. 在 Mac CPU 上把 list@64 的每个去重结构翻译成蛋白：每窗约 12.9 个结构，共约 5 万条。
  2. 在 CAU 4090 上做 ProtT5 嵌入。按 GC-speed 实测 2,155 条 101 s 推算，约 40 min，约 1.6–2.4 元。
  3. XGBoost 打分用 CPU。
- **对照臂**：只用 CRF 后验频率重排（MBR 式，零 GPU）。蛋白项的增益必须超过这个对照才算数。
- **判据**（写死）：
  - **GO**：重排后 R(1) 相对 Viterbi 的 R(1) = 56.43 提高 ≥ 2.0 点，且比 MBR 对照高 ≥ 1.0 点（bootstrap CI 下界 > 0）；H 层（原本正确的）误改 ≤ 1.0%。
  - **NO-GO**：比 MBR 对照的增益 < 0.5 点。
  - 上限：oracle@64 = 68.25，即最多 +11.8 点。
- **另一臂**：假阳性过滤。对全部 244,268 条 T2 链打分，合成"log_p 加 s_prot"后做风险–覆盖率比较。
  - 判据：在相同覆盖率下 F1 比只用 log_p 的冻结阈值（合并 +3.08）再高 ≥ 1.0 点，且 ≥ 7/10 个物种同向。
  - 算力：约 3–4 卡时，约 8–10 元；也可以先用 2 个物种试。

⑤ **与关卡 C 的关系**：
- 直接重叠：这一项就是关卡 C 判定 GO 之后的"重排序"候选打分项之一。
- 它是**不训练**的版本，可以在做"基因级风险训练"之前先做，作为对照或替代。
- 如果蛋白项无效，风险训练仍然可以做；如果蛋白项有效，风险训练要和"CRF 加蛋白重排序"比，而不只是和 top-1 比。
- 与关卡 B（同源 hint）互为替代：一个用蛋白语言模型的隐式同源，一个用显式比对。应在同一批候选上比较。

### 部件 3：分层的基因接受阈值（ANNEVO 的"短或单外显子基因用更严阈值"）

① **部件**：ANNEVO 对基因平均概率要求 ≥ 0.5；CDS < 300 bp 或单外显子时提高到 ≥ 0.75（AN-code `gene_decoding.py:245-250`）。搬到 T2：对 log P(g) 按外显子数和 CDS 长度分层设阈值。

② **对症的错误**：假阳性基因。T2 精度只有 53.4，比 Carbon-A 在 70% 覆盖率下低 6 点。
- 对单外显子漏（召回问题）无效。
- 与 C3 的单一冻结阈值是同一类操作，只是多了分层。

③ **要改什么**：只改后处理，不改模型和解码。

④ **最小实验**：
- **数据**：Mac CPU，几分钟，全部用本地已有文件：`~/c3-data/M34-NTV2-SCALEUP/panel/post_T2/*/tau1/*.json`（链与 log_p）和 `_refcache`。
- **方法**：三层（单外显子 / CDS < 300 bp 的多外显子 / 其余），每层一个阈值。按留一物种选阈值：在 9 种上选，在第 10 种上评。
- **判据**：
  - **GO**：留一物种得到的面板中位 F1 比冻结单阈值（−1.400）高 ≥ 0.5 点，且 ≥ 7/10 物种同向。之后在 testset2（协议 40）上确认一次。
  - **NO-GO**：< 0.2 点。
- 预期增益不大，但几乎免费。

⑤ **与关卡 C 的关系**：不重叠。它作用在最终的链集合上，可以叠加在部件 1 或部件 2 的输出之后。

### 部件 4：背景偏置扫描（GeneCAD 的 `intergenic_bias`）

① **部件**：解码前从背景势能里减去一个常数 b，只扫 1 个参数（`detect_intervals.py:162-171`）。

② **对症的错误**：absent_no_call（关卡 C 抽样中 489 条，最大的一类）和单外显子漏。
- 代价是假阳性和融合增加。M29 A1 的教训：头学出的整体上抬偏置，会让预测数和融合增加、精度下降（报告 11、12）。
- 而且 absent 类在 list@64 里只有 9%，说明势能在这些位置离"有基因"很远，小幅偏置很难救回来。

③ **要改什么**：T2 的势能是 gain = logit − logit[背景]，偏置等价于给所有基因角色加常数。解码器不改。

④ **最小实验**：搭在部件 1 的编码作业上，不额外占 GPU；或者在关卡 C 的窗口上重新编码，约 1 卡时，约 2.4 元。
- 扫 b ∈ {−1, −0.5, 0, +0.5, +1}，CPU 重解码。
- **判据**：在 Ath/Osa 留出染色体上选 b，面板上只评一次；中位 F1 ≥ +1.0 为 GO，< +0.3 为放弃。
- 预期小，优先级低。

⑤ **与关卡 C 的关系**：部分重叠。FFBS 采样本身就能探到"多一个基因"的结构；偏置是全局的硬调整。

### 部件 5：50% 重叠窗口（GeneCAD 步长 4,096，取窗口中间一半）

① **部件**：编码时把步长从 6,144 改成 4,096，每个碱基取离窗口边缘最远的输出。

② **对症的错误**：窗口拼接点处的拆分断点。
- 关卡 A A0-4 测得富集倍数 1.295（21.1% 对 16.3%），即约 4.8% 的拆分断点可能与拼接点有关，约 79% 的断点与拼接点无关。上限很小。

③ **要改什么**：`starts()` 和 `context_segments` 的参数。编码代价 ×1.5。

④ **最小实验**：在关卡 A 的 2,000 个窗口上重新编码，约 40 min × 1.5，约 2.4 元。
- 判据：≥ 10 kb 召回 +2 点为 GO；< +1 点为放弃。
- 优先级低。

⑤ **与关卡 C 的关系**：不重叠，只改发射分数。

### 部件 6（可选）：Kozak 起始重排（GeneCAD `fix_orf --fix-weak-starts`）

- 对症 endpoint_only（107 例）。但这一类在 list@64 中已有 88% 可回收，部件 2 的重排序就能覆盖。
- GeneCAD 自己的验证表明它在部分物种上纯有害（`docs/experiments/short_first_exon_validation_results.md`）。
- 建议只作为部件 2 重排序分数里的一个特征（PWM 对数优势比），不单独做。

---

## 4. 直接批评：不对症的部件

- **GeneCAD 的 fix_orf、rescue、frame-aware 解码**：解决的是"5 状态 Viterbi 不读序列，CDS 不是 ORF"这个 GeneCAD 自己的问题。
  - T2 的语法从训练起就读入序列，每条路径都是合法 ORF，没有 partial 可修。
  - 更值得注意的是 GeneCAD 自己的发现：整染色体 frame-aware 解码会切碎长基因、制造小 ORF 基因座，所以他们退回 5 状态再局部修补。
  - T2 是整基因组都在 frame-aware 语法下精确解码。T2 长基因被拆分的现象，有可能部分来自同一机制：一个框内终止子或剪接位点的误判，就迫使语法在基因间区断开。
  - 这一点只是假说，部件 1 的实验可以顺带检验：如果受约束后的结构大量正确，说明是语法被局部发射逼断的。
- **ReelProtein 的合并逻辑**：
  - 它只在相邻片段本身都不是完整 ORF 时才合并，而且只对间隔 ≤ 2 bp 的接口做读框偏移。
  - 对 T2 永远不会触发；在 GeneCAD 默认流水线里实际上也几乎不触发（Dryas 染色体 9 上为 0）。
  - ReelProtein 在默认流水线里默认不删除任何基因。论文里的"增益"依赖按参考选的每物种阈值，而且作者自己的描述就是"modest"。
  - 可搬的只是它的打分器（部件 2），不是流水线这一步。
- **UTR、BILU 标签**：
  - T2 的评分口径是 CDS 链，UTR 不进分数。
  - BILU 的边界信息在 GeneCAD 解码前被 logsumexp 抹掉了；T2 已经有专门的供体、受体、起始、终止角色，并且直接进入语法。
  - 没有可学的东西。
- **ANNEVO 的 MoE、focal + Dice 损失、40 kb 窗口**：
  - MoE 对应的是"多 clade 一个模型"的问题，T2 只做植物；上一轮综合报告已判为不对症。
  - focal + Dice 是逐碱基损失，T2 已经有结构化 NLL。
  - 更长的窗口对应长程问题，但关卡 A 是 NO-GO：完美长内含子 oracle 只让 ≥ 10 kb 召回 +7.5 点。
  - 这些都要重训，按现有证据回报低。
- **Tiberius 的端到端 HMM、F1-loss、500 kb 瓦片加 LSTM**：
  - 端到端 HMM 微调带来 gene F1 +2.6（TIB-P1 §3.1.1），T2 的 CRF NLL 训练本来就是端到端的结构化训练，这一项已有。
  - F1-loss（去掉后 −8.8）补的是 CCE 训练对边界的不敏感，T2 的配分函数 NLL 已经对整条路径打分，增益不可直接类比；而且要重训。
  - 长瓦片和 LSTM 同样是长程方向，受关卡 A 的 NO-GO 限制。
  - Tiberius 的 HMM 转移固定、几何长度分布，与 M41 已判无效的时长建模同一方向。
- **Tiberius 的 softmask 通道**：面板上 Tiberius 本身就是用 `--no_softmasking` 跑的（报告 31 §1.1）。T2 的底座不接受额外通道，要重新预训练或改输入层，不值得做。

---

## 5. 小结（排序）

1. **有打分的相邻基因合并**（部件 1）
   - 唯一直接对症长基因拆分的零训练方案，而拆分是 FFBS 找不回的那类错误。
   - 上限有 A1 数据：中位 F1 +3.72。
   - 关键修改：用精确 CRF 的间隔连续性后验替换 GeneCAD 的"可行即合并"；照搬 GeneCAD 规则在 T2 上会全部合并。
   - 约 3 元。
2. **蛋白层重排序**（部件 2）
   - 直接作用在关卡 C 的候选集上（上限 +11.8 点），不需要重新编码。
   - 必须与零成本的 CRF 后验 MBR 对照比。
   - 主要风险：均值池化嵌入分不清不改读框的小偏移。
   - 约 2 元；全链假阳性过滤一臂约 8–10 元。
3. **分层基因接受阈值**（部件 3）
   - 纯 CPU、几分钟、只用本地已有文件。
   - 针对精度（53.4），可以叠加在任何方案之后。

其余部件（背景偏置、50% 重叠、Kozak）上限小，或者已被部件 2 覆盖。GeneCAD 的 ORF 修复、rescue、ReelProtein 合并、UTR/BILU，以及 ANNEVO、Tiberius 的训练侧部件，对 T2 不对症。

## 6. 查不到或未核实的项

- GeneCAD
  - 论文版头部的确切参数量；
  - 论文与公开代码的底座和冻结设定差异，以及模型卡"8 个基因组"的名单；
  - 论文 Fig. 3a/4 和 Extended Data Table 2 的具体消融数值，与 Helixer、BRAKER3 的数值；
  - 底座 `emarro/pcad2-200M-cnet-baseline` 的许可证（报告 25 记作 CC BY-NC，与两个模型卡的 Apache-2.0 冲突）；
  - ReelProtein 的训练标签定义和集成个数（模型卡只给了 chr01–chr10 的例子）。
- ANNEVO
  - 植物训练物种数；
  - 论文版与 v2.3.3 代码的差异：论文图注 d = 320，代码 d = 384；
  - MoE 和 Resolution Restorer 消融的具体数值。
- Tiberius
  - v2 全文：angiosperms 训练数据的来源与过滤、是否改了架构、HMM 消融；
  - 许可证 MIT 与 Apache-2.0 的冲突；
  - 瓦片重叠的补充方法。
- T2
  - LoRA 的确切参数量；
  - 面板推理所用的 GPU 型号。
