# 相关代码仓库核对表（2026-11-24）

核对方法：GitHub 用 `curl https://api.github.com/search/repositories?q=repo:...`（按 `repo:` 限定批量查，免认证额度有限）与 `/repos/<o>/<n>`；HF 用 `huggingface.co/api/models`；PyPI 用 `pypi.org/pypi/<pkg>/json`；Zenodo 用其公开 API。日期为最近 push（UTC）。「issue」列只在核对过的仓库填写，其余标【未核实】。许可证为 GitHub 识别值，NOASSERTION 表示有许可文件但无法归类，需人工读原文。

## 1. 基因注释工具 / 基线

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| Gaius-Augustus/Tiberius | DNA 模型 + HMM 层的注释基线（与本项目同构：神经网络 + 精确解码） | 2026-11-10 / 146 / MIT | 可当基线（Tiberius 本身也有 Zenodo 记录 21413732、21679074） | 开放 19 条：#112 旧模型被取代、#103 含 UTR 时外显子坐标错、#102 evidence 流程 GPU 显存溢出、#116 缺无脊椎模型 | 已核实（API + issue 列表） |
| Gaius-Augustus/Vipsania | 无监督 ab-initio，网络内含 HMM；MLM 预训练后可在目标基因组上微调 | 2026-10-21 / 40 / MIT | 可作对照；其「HMM 在网络内」的设计可借鉴；PyPI 名 vipsania | 开放 3 条，未读 | 已核实仓库与 README；issue 内容【未核实】 |
| usadellab/Helixer（旧名 weberlab-hhu/Helixer 已跳转） | 植物/真核常用 DL 基线，CNN-LSTM + HMM 后处理 | 2026-11-23 / 316 / GPL-3.0 | 可当基线（GPL，只作外部工具调用，勿并入代码） | #223 植物在线注释过度预测、#193 短外显子占比高、#138 单碱基微外显子、#126 10 Gb 大基因组 BUSCO 低 | 已核实 |
| xjtu-omics/ANNEVO | 进化信息建模的跨物种注释 | 2026-08-11 / 168 / NOASSERTION | 可当基线；训练代码已开源（model_training/），README 称 v2.3.3 人类 BUSCO 95.7 -> 98.3 | 开放 10 条，未读 | 已核实仓库与 README；issue 【未核实】 |
| plantcad/genecad（任务书写 GeneCAD；实际仓库名小写） | PlantCAD2 上的基因结构头，与本项目最近邻 | 2026-11-13 / 43 / Apache-2.0 | 最直接的同底座基线；可读其头部设计与滑窗拼接 | 仅 1 条可见：#28 向 Chara braunii 迁移/微调的问题 | 已核实 |
| plantcad/plantcad2（HF：kuleshov-group/PlantCAD2-Small-l24-d0768 / Medium / Large） | 本项目编码器 | 2026-11-14 / 3 / Apache-2.0；HF 小模型下载 2028 | 模块（已在用）；Medium/Large 可替换 | 开放 4 条，未读 | 已核实；issue【未核实】 |
| plantcad/plantcad | PlantCAD 总仓库（PlantCaduceus 系列，HF 有 l20/l24/l28/l32） | 2026-11-23 / 112 / Apache-2.0 | 工具链参考 | 开放 5 条，未读 | 已核实；issue【未核实】 |
| BGIResearch/OrionGeno | BGI 的 DL 注释工具 | 2026-10-14 / 32 / NOASSERTION | 可作对照，许可需读原文 | 开放 4 条，未读 | 已核实仓库；用途细节【未核实】 |
| InstaDeepAI/nucleotide-transformer（任务书写 instadeep；正确组织名为 InstaDeepAI）| NTv3 / 长上下文基因组模型；HF 有 InstaDeepAI/NTv3_650M_pre、NTv3_pretrained（标签 long-range, license:other） | 2026-11-02 / 944 / NOASSERTION；HF NTv3_650M_pre 下载 14030 | 可作长程编码器对照；HF 许可为 other，商用/再分发需读 | 开放 17 条，未读 | 已核实；任务书中的「ntv3-annotate」仓库名未找到，以 HF 与此仓库为准【未核实其注释头代码位置】 |
| alexeyshmelev/GENATATOR（HF：shmelev/genatator-*） | AIRI 的基因发现与分割；README 含 GENA-RMT + UNet 的 segmentation、ModernGENA、Caduceus 变体；边界模型（TSS/PolyA）与区域模型分开训练再合并 | 2026-11-10 / 3 / 无许可 | 方向最相关（长序列 + 记忆）；无许可证，不可直接复用代码，仅可参考设计 | 开放 0 条 | 已核实仓库、README、HF 模型 |
| HuggingFaceBio/Carbon-A-1.2B（HF 模型，非 GitHub） | 带 genome-annotation / token-classification 标签（generanno）的 DNA 模型 | HF 最近修改 2026-11-10 / 下载 804 / 点赞 28 / license:apache-2.0 | 可作对照；需 trust_remote_code | HF 讨论区未读 | 已核实 HF 页面；训练细节与基准【未核实】 |
| Gaius-Augustus/BRAKER | BRAKER3：RNA-seq + 蛋白证据流程 | 2026-11-18 / 471 / NOASSERTION | 传统强基线（需证据） | 开放 15 条，未读 | 已核实；issue【未核实】 |
| Gaius-Augustus/Augustus（含 CGP） | 经典 HMM；CGP 是比较基因组模式 | 2026-11-18 / 346 / 无许可标识 | 基线；CGP 可作比较特征的参照 | 开放 172 条（量大，未读） | 已核实；CGP 是否在同仓库内【未核实】 |
| GeMoMa | 同源映射注释 | GitHub 上未找到官方仓库（猜测的 Jstacs/GeMoMa 返回 404）；Zenodo 仅见 bioconda 记录 3551379 | 需从官网下载；jar 形式 | - | 【未核实】官方源码地址 |
| lh3/miniprot | 蛋白到基因组比对，可产出同源证据 | 2026-01-05 / 428 / MIT | 模块：可作外部蛋白证据特征 | 开放 8 条，未读 | 已核实；issue【未核实】 |
| hillerlab/TOGA | 基于全基因组比对的同源基因推断 | 2025-11-23 / 212 / MIT | 模块：可提供跨物种同源基因结构 | 开放 4 条，未读 | 已核实；issue【未核实】 |
| GeneDecoder | 任务书提到，找不到 | GitHub 搜索无匹配，HF 搜索无匹配 | - | - | 【未核实】未找到公开代码 |
| EI-CoreBioinformatics/moselecta（PyPI：moselecta 0.3.0） | 「MoSelecta」：CDS 结构感知的基因模型选择，可整合序列/蛋白/转录证据 | 2026-11-13 / 0 / MIT | 可作后处理 / 模型选择对照；与本项目「在候选结构里选」相邻 | 开放 0 条 | 已核实仓库与 PyPI；效果未评估 |

## 2. 基因级评估

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| gpertea/gffcompare | 位点/转录本级比对（含 class code，如 `=`、`c`、`j`、`k`、`m`、`n`、`o`） | 2026-11-12 / 297 / MIT | 模块：可直接用，class code 近似拆分/合并/剪接位点偏移分类 | 开放 51 条，未读 | 已核实；issue【未核实】 |
| EI-CoreBioinformatics/mikado | `mikado compare`：基因/转录本级比较，结果分类较细 | 2026-01-30 / 116 / LGPL-3.0 | 模块：可当第二评估器 | 开放 23 条，未读 | 已核实；issue【未核实】 |
| ezlab/busco | 单拷贝直系同源完整度 | 官方在 GitLab（gitlab.com/ezlab/busco），GitHub 上 repo: 限定查不到 | 模块（已在用） | - | 【未核实】GitHub 指标；GitLab 未取 |
| DessimozLab/OMArk | 蛋白集质量 / 污染 / 一致性 | 2026-10-23 / 97 / LGPL-3.0 | 模块：与 BUSCO 互补 | 开放 14 条，未读 | 已核实；issue【未核实】 |
| 拆分/融合/剪接位点偏移的专用错误分类工具 | - | 检索未发现独立专用工具 | 以 gffcompare class code + 自写脚本为准 | - | 【未核实】可能存在但未找到 |

## 3. 短窗口编码器上的长程头

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| booydar/recurrent-memory-transformer | RMT 官方（NeurIPS 22 / AAAI 24） | 2024-10-25 / 777 / 无许可 | 仅可参考，无许可证 | 开放 0 条 | 已核实 |
| lucidrains/recurrent-memory-transformer-pytorch | RMT 的 PyTorch 实现 | 2025-01-06 / 426 / MIT | 模块（MIT，可改） | 开放 8 条，未读 | 已核实；issue【未核实】 |
| AIRI-Institute/GENA_LM | DNA 专用 BERT + RMT，GENA-RMT 的出处（与 GENATATOR 同组） | 2026-11-21 / 235 / MIT | 模块：RMT 长序列 DNA 适配的现成参照 | 开放 6 条，未读 | 已核实；issue【未核实】 |
| state-spaces/mamba（PyPI mamba-ssm 2.3.2.post1） | Mamba 选择性状态空间，线性长度 | 2026-11-08 / 19014 / Apache-2.0 | 模块：可作碱基/块级长程层 | 开放 653 条（量大，未读） | 已核实；issue【未核实】 |
| HazyResearch/hyena-dna（含 safari） | Hyena 卷积，长达 1 Mb 单碱基 | hyena-dna 2025-04-22 / 811 / Apache-2.0；safari 2024-06-13 / 919 / Apache-2.0 | 模块或对照 | 开放 39 / 26 条，未读 | 已核实；issue【未核实】 |
| kimiyoung/transformer-xl | 段间循环记忆 | 2022-09-21 / 3718 / Apache-2.0 | 参考实现，已停更 | 开放 98 条，未读 | 已核实 |
| allenai/longformer | 滑窗 + 全局注意力 | 2023-02-08 / 2207 / Apache-2.0 | 参考，已停更 | 开放 140 条，未读 | 已核实 |
| Dao-AILab/flash-attention | 长序列注意力加速 | 2026-11-23 / 25343 / BSD-3-Clause | 模块 | 开放 1422 条，未读 | 已核实 |

## 4. 结构化预测

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| biobenkj/flash-semicrf（PyPI：flash-semicrf 0.2.0） | 半马尔可夫 CRF，Triton，内存 O(TKC)，基因组为目标场景之一 | 2026-04-07 / 2 / GitHub 识别 NOASSERTION；README 徽章为 PolyForm Noncommercial | 候选模块，但非商用许可需先确认 | #25 许可证不一致（README 与文件）、#27 待发 0.3.0 | 已核实；注意 star 极少、尚新 |
| harvardnlp/pytorch-struct（PyPI：torch-struct 0.5） | 批量 CRF / 半马尔可夫 CRF / k-best / 采样的 PyTorch 实现 | 2022-04-20 / 1132 / MIT | 模块（MIT，已停更）：含 SemiMarkov、梯度即边缘，可做 MBR / 采样参照 | 开放 29 条，未读 | 已核实；issue【未核实】 |
| harvardnlp/genbmm | 广义矩阵乘 CUDA 核，pytorch-struct 的加速依赖 | 2021-10-11 / 86 / 无许可 | 参考 | 开放 4 条，未读 | 已核实 |
| 最小风险 / 结构化损失、k-best Viterbi、FFBS 的独立仓库 | - | 未找到独立成熟仓库；pytorch-struct 自带 k-best 与采样 | 以 pytorch-struct 为起点自写 | - | 【未核实】可能存在小仓库 |
| CRAIG（2007 半马尔可夫 CRF 基因预测，Bernal 等） | - | GitHub 搜索无匹配 | 无代码可用 | - | 【未核实】作者主页是否仍提供源码 |

## 5. 动作分割中的过分割修正

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| yabufarha/ms-tcn | MS-TCN：多阶段 + 平滑损失（T-MSE）抑制过分割 | 2023-11-13 / 265 / NOASSERTION | 参照：T-MSE 平滑损失易移植 | 开放 20 条，未读 | 已核实；issue【未核实】 |
| sj-li/MS-TCN2 | MS-TCN++ 官方 | 2023-02-26 / 196 / MIT | 参照 | 开放 10 条，未读 | 已核实 |
| yiskw713/asrf | ASRF：加边界回归分支，用边界精修分割 | 2023-04-26 / 67 / MIT | 模块思路：边界头 + 精修；与「基因边界」直接对应 | 开放 16 条，未读 | 已核实；issue【未核实】 |
| happyharrycn/actionformer_release | ActionFormer：局部 Transformer 的时间定位 | 2024-04-11 / 580 / MIT | 参照 | 开放 4 条，未读 | 已核实 |
| Finspire13/DiffAct | DiffAct：扩散精修动作分割 | 2023-08-16 / 81 / MIT | 参照 | 开放 3 条，未读 | 已核实 |

## 6. 比较 / 同源特征

| 仓库 | 对应方向 | 最近 push / stars / license | 能否直接当基线或模块 | issue 里暴露的问题 | 核对状态 |
|---|---|---|---|---|---|
| songlab-cal/gpn（含 GPN、GPN-MSA、PhyloGPN、GPN-Star；HF：songlab/gpn-msa-sapiens、songlab/PhyloGPN） | 多序列比对输入的 DNA 模型；PhyloGPN 用系统发育框架 | 2026-11-13 / 388 / MIT；HF PhyloGPN 下载 631 | 模块：可抽取保守性/MSA 特征；GPN-MSA 主要面向人类 | 开放 21 条，未读 | 已核实；植物可用性【未核实】 |
| liemonade/clamsa | ClaMSA：对多序列比对做编码区分类 | 2021-03-09 / 4 / 无许可 | 可作「编码潜力」特征参照，无许可、已停更 | 开放 2 条，未读 | 已核实仓库；任务书所指是否同一项目【未核实】 |

## 缺口

- GeneDecoder、CRAIG、GeMoMa 官方源码、BUSCO 的 GitHub 镜像、拆分/融合专用评估工具：均未取得可信仓库地址。
- 多数仓库的 issue 只读到数量，未读内容；已读的仅 Tiberius、Helixer、GeneCAD、flash-semicrf。
- 免认证 GitHub API 每小时 60 次，已基本用尽，后续补查需等重置或使用 token。
