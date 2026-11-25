# 相关代码仓库对照表（2026-11-25）

来源：两家第 1–3 轮提到的仓库，加上 GeneCAD 笔记。状态由本地 `curl https://api.github.com/repos/<owner>/<repo>` 核对，2026-11-25 查询；原始结果见 `notes/_repo_check_20261125.tsv`。表中"最后推送"指 `pushed_at`。

| 仓库 | 对应方向 | 最后推送 | star / open issues | 许可 | 能否直接用 | 核对与备注 |
|---|---|---|---|---|---|---|
| plantcad/genecad | GeneCAD 基线；ReelProtein 打分；hybrid 合并参考 | 2026-11-25 | 43 / 2 | Apache-2.0 | 基线：已在 CAU 装好（v0.6.1，f641abd）；打分器可单独复用 | 已核实。合并规则不能照搬，见 `notes/GENECAD_arch_compare.md` |
| plantcad/plantcad | 1-bp 未池化特征（C5）；MMLR 标签清洗（C6） | 2026-11-23 | 112 / 5 | Apache-2.0 | 组件 | 已核实 |
| xjtu-omics/ANNEVO | 分层接受阈值（C4）参考 | 2026-08-11 | 168 / 10 | 非商用（NOASSERTION） | 只借思路，不并入代码 | 已核实。0.5 / 0.75 阈值来自我们读代码（`gene_decoding.py:245-250`），ChatGPT 未能从公开文本独立确认 |
| Gaius-Augustus/Tiberius | 基线；结构化损失参考 | 2026-11-10 | 147 / 20 | MIT | 基线（面板已跑） | 已核实；多支系版已发表（Sci Rep 2026） |
| salzberg-lab/PSAURON | C1 的非 pLM 蛋白合理性对照（必加） | 2026-05-17 | 68 / 3 | MIT | 组件 / 对照 | 已核实；论文 NAR Genom Bioinform 2025（预印本 10.1101/2024.05.15.594385 已核实）。TCN 分类器，不是 pLM；忽略内部终止子 |
| facebookresearch/esm → Biohub/esm-archive | C1：ESM-1v / ESM2 masked-marginal 打分 | 2024-02-07（已归档） | 4,175 | MIT | 组件（代码冻结） | 已核实已归档。长于 1,024 aa 的蛋白要分块 |
| agemagician/ProtTrans | ProtT5 嵌入（ReelProtein 特征） | 2025-05-22 | 1,323 / 20 | MIT（模型权重另有许可，ChatGPT 称 AFL-3.0，未核实） | 组件 | 已核实 |
| DessimozLab/OMArk | 同源一致性 QC 参考（阳性对照，不是单序列） | 2026-10-23 | 97 / 14 | LGPL-3.0（API）/ ChatGPT 称 GPL-3.0-or-later | 参考 | 已核实存在；许可两处说法不一 |
| OrthoFinder/OrthoFinder | C6 / C8 / D1 的同源组 | 2026-11-18 | 199 / 37 | GPL-3.0 | 工具 | 已核实；ChatGPT 提到 v3.1.3 的 ID 映射 issue，未逐条核实 |
| hillerlab/TOGA2 | 外显子投影参考（D1） | 2026-11-18 | 60 / 9 | MIT | 参考（主要在脊椎动物上验证） | 已核实 |
| hillerlab/TOGA | 同上 | 2025-11-23 | 212 / 4 | MIT | 参考 | 已核实 |
| Gaius-Augustus/GALBA | 关卡 B 的非 ML 基线 | 2026-04-13 | 150 / 14 | NOASSERTION | 基线（PANEL-BASELINES2） | 已核实 |
| lh3/miniprot | 关卡 B / D1 蛋白投影 | 2026-01-05 | 428 / 8 | MIT | 工具 | 已核实 |
| soedinglab/MMseqs2 | D0 同源分层 | 2026-11-23 | 2,176 / 261 | MIT | 工具 | 已核实 |
| bbuchfink/diamond | D0 备选 | 2026-11-21 | 1,339 / 224 | GPL-3.0 | 工具 | 已核实 |
| songlab-cal/gpn | PhyloGPN / GPN-Star（已淘汰方向，只作引用） | 2026-11-13 | 388 / 21 | MIT | 不用 | 已核实；维护版只支持 PhyloGPN 推理（ChatGPT 称） |
| bowang-lab/Orthrus | ortholog 对比学习先例（只引用） | 2025-12-10 | 135 / 3 | MIT | 不用 | 已核实 |
| harvardnlp/pytorch-struct | K-max / 采样写法参考 | 2022-04-20 | 1,132 / 29 | MIT | 只参考（停更） | 已核实；不要用它替换我们的稀疏精确 CRF |
| yzhangcs/parser | KMax / Sampled semiring 参考 | 2023-09-03 | 882 / 3 | MIT | 只参考 | 已核实 |
| KennthShang/MTDP | 多教师蛋白蒸馏（只引用） | 2024-05-31 | 13 / 2 | 无 | 不用 | 已核实 |

未在 GitHub 核实、只在文献中出现的：
- reelGene 原始流水线（Plant Journal 2025，玉米 ProtTrans + XGBoost）：未找到独立仓库，GeneCAD 内的 ReelProtein 是它的打包版本。
- Evigan / ReRanker（2008）：没有现代可运行的仓库，只作必须引用的先例。
- AUGUSTUS（MEA、后验采样）、FINDER、TSEBRA、GeMoMa、BUSCO、mbrs、ZurichNLP/mbr：ChatGPT 列出，本地未逐个查 API。
- 数据：Brassicaceae 23 物种 Progressive Cactus HAL（Zenodo 22137464，2026-08-28）与蛋白 / 基因家族聚类（Zenodo 22926478，2026-09-24），已核实存在；Gemini 称该比对的平均全基因组覆盖度只有 33%，【未核实】。
