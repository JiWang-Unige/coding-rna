# 40 新的预注册独立植物测试集（testset2）：选种规则与组装记录

来由：
- 现有 10 物种独立面板（报告 10 设计、报告 25 准备、报告 31 打分）已被多次分析。三方 deep research 综合（`docs/deep_research_20261124_arch/SYNTHESIS_arch_20261124.md`）建议把它降为开发/诊断集，另外预先写定一个新的独立植物测试集，只用于论文最终数字。
- 用户批准（2026-11-25 原话）："可以开始。传给主对话吧，让它开展对应的子对话，不要都在主对话里面挤着"。

本任务只做 CPU 与下载：写规则、按规则机械选种、在 ont 下载并建立与面板相同的派生输入。**不在新集上运行任何注释器（我方模型或任何基线）**，也不把数据复制到 win3090 或 Modal。

**写作顺序**：§1–§7 写于 2026-11-24，在查询任何候选物种之前提交（git 提交记录可证）。§8 是按这些规则机械执行后的结果，另行提交。§1–§7 之后不因选种结果修改；若执行中发现规则不能机械执行或彼此冲突，只在 §9 登记冲突并交用户决定，不在原文改规则。

## 1. 用途与封存

1. testset2 只用于论文的最终评估。在最终评估前，任何模型、基线、阈值、解码设置、检查点选择都不得以 testset2 的任何预测或分数为依据。
2. 允许在评估前做的事：下载、md5/sha256 记录、主核序列与参考统计（只读参考注释，不涉及模型）、暴露与蛋白同源审计（只读蛋白序列）。
3. 不允许：在 testset2 上运行任何注释器或语言模型推理（含"冒烟测试"）；把基因组或注释复制到 win3090、Modal 或其他计算点；用 testset2 序列做任何预训练、继续训练或无监督适配。
4. 最终评估的运行与打分协议另写（沿用报告 31 §2 的 ruler 与口径），在第一次推理前提交。

## 2. 排除规则（硬规则，物种级与属级）

物种名一律按 NCBI Taxonomy 的种级 taxid 比较（亚种、品种、变种并入种）；属按 NCBI 的属级 taxid。

**E1 项目已接触的物种：物种与属都排除**
- T2 训练物种：*Arabidopsis thaliana*、*Oryza sativa*（DEV 物种）。
- M34 T10 其余 8 个训练物种：*Populus trichocarpa*、*Brachypodium distachyon*、*Solanum lycopersicum*、*Phoenix dactylifera*、*Phaseolus vulgaris*、*Citrus sinensis*、*Daucus carota*、*Dioscorea cayenensis*（`experiments/M34-NTV2-SCALEUP/scripts/species.json`）。
- set B / M30 / M36 适配物种：*Dryas octopetala*、*Eschscholzia californica*。
- 现有面板 12 个物种（报告 25 §1，含敏感性物种 *Chenopodium album*、*Dipteris shenzhenensis*）。
- 项目封存属 *Setaria*。
- 以上物种所在的**属**也全部排除（避免同属近缘带来的"准同物种"泄漏与对现有面板的重复）。

**E2 我方骨干的预训练：属级排除**
- PlantCAD2 预训练 65 个基因组（每属一个，报告 10 附录 A）所在的 65 个属全部排除；Solanaceae 整科在 PlantCAD2 中被排除，但 *Solanum* 已由 E1 排除，不另作处理。

**E3 基线工具的训练/验证物种：物种级排除**（来源：报告 10 附录 A、报告 31 §4 与 `experiments/PANEL-P6/results/exposure_audit_p6.md`）
- Tiberius angiosperms：训练 45 + 验证 2（以补充表 S3 为准，YAML 缺的 *Aquilegia coerulea* 仍算训练）。
- Helixer a0080：S18 train_val 全集 77 个（含只用于验证的物种）。
- ANNEVO 论文版 Embryophyta：Train 40 + Val&Test 9。现行 Magnoliopsida 权重清单未公开，由 §3 的时间规则处理。
- PlantGeneAnn：微调训练 40 + 验证 8。
- GeneCAD 现行默认模型：微调 8 个物种（其骨干按 E2）。
- Vipsania Streptophyta `j9m0cdmk`：训练表 200 个装配（`docs/training_species.tsv`，HEAD 397660e），按物种排除（序列暴露）。
- Carbon-A：清单未公开，按报告 10 §1.1 的反推口径，凡在 2026-02-23 之前已有任何 GCF（RefSeq）装配的物种都排除（保守上界）。

**E4 不排除、但计入排序的暴露**
- 与 E3 各工具的训练/验证物种**同属**：逐工具计数，记为该候选的"同属暴露数"（§5 排序第 2 键）。
- 出现在任何工具的**测试集**（Helixer test 13、Tiberius test 7、ANNEVO Test 119、GeneCAD 留出、Vipsania test 表）：不排除，只登记。

## 3. 时间留出与来源分层

"首次注释日期"指该物种在 NCBI 中任何带注释装配（GCF 的 RefSeq 注释或 GCA 的提交注释）的最早注释发布日期（datasets v2 `annotation_info.release_date`，缺失时用装配 `release_date`）。

| 层 | 定义 | 说明 |
|---|---|---|
| A | RefSeq（NCBI EGAP）注释，且该物种首次注释日期 ≥ 2026-05-01 | 晚于 Carbon-A 权重（02-10）、Tiberius 训练数据（04-23）、ANNEVO 现行植物权重（04-23）与 PlantGeneAnn 下载（2025-04-10）；物种级时间留出 |
| B | GenBank 提交注释，且该物种首次注释日期 ≥ 2026-05-01 | 时间留出，但注释质量需下载后核验（§4 Q5） |
| C | RefSeq 注释，物种首次注释日期在 2026-02-23 至 2026-04-30 | 对 Carbon-A 留出；ANNEVO 现行权重无法确定 |
| D | GenBank 提交注释，首次注释日期 < 2026-05-01（且通过 E1–E3） | 只是来源留出，不是时间留出 |

每个槽位（§5）从最高的非空层取种；论文表中逐种标层。

## 4. 质量门槛

下载前（按 NCBI 元数据，机械判定）：
- Q1 装配级别 Chromosome（至少有 assembled-molecule 染色体），装配状态 current，非替代单倍型（alternate haplotype）装配。
- Q2 有蛋白编码基因注释，蛋白编码基因数 15,000–60,000（> 60,000 视为高倍性/冗余注释风险，与 Chenopodium album 的教训一致）。
- Q3 装配总长：被子植物槽位 ≤ 3.0 Gb；可选的裸子/蕨类槽位 ≤ 5.0 Gb。
- Q4 contig N50 ≥ 1 Mb；RefSeq 注释另需 BUSCO complete ≥ 90%（NCBI 报告的谱系）。
- 同一物种有多个合格装配时：RefSeq 优先，其次注释日期新者，再次 contig N50 大者。

下载后（只读参考注释，不涉及模型；不通过者由同槽位下一名替补，替补也在任何模型输出前完成）：
- Q5 主核序列（报告 25 §3 规则）上的蛋白编码基因 ≥ 85% 的全部注释基因；CDS-assessable 主参考 ≥ 90% 的解析编码基因；非标准剪接占比 ≤ 5%；单外显子主参考占比 ≤ 30%。阈值依据报告 25 §3、§6 中 Themeda、Acorus 的问题，事先写定。

## 5. 槽位与机械选种

**槽位**（9 个核心 + 1 个可选；按 NCBI Taxonomy 谱系判定）：

| 槽位 | 类群 |
|---|---|
| M1 | 单子叶 Poales |
| M2 | 单子叶 commelinids 中非 Poales（Arecales、Zingiberales、Commelinales、Dasypogonales） |
| M3 | 单子叶非 commelinids（Asparagales、Liliales、Alismatales、Dioscoreales、Pandanales、Petrosaviales、Acorales） |
| R1 | rosids：fabids |
| R2 | rosids：非 fabids（malvids、Vitales 等） |
| T1 | asterids：lamiids |
| T2 | asterids：非 lamiids（campanulids、Ericales、Cornales） |
| E | 其余真双子叶（Caryophyllales、Saxifragales、Santalales、Ranunculales、Proteales 等，不含 rosids/asterids） |
| B | 基部被子植物与木兰类（ANA 级、magnoliids、Chloranthales、Ceratophyllales） |
| X（可选） | 裸子植物或蕨类，一个物种 |

**选种步骤**（全部由脚本执行，输出完整候选表）：
1. 候选池：NCBI datasets v2 对 Viridiplantae 中 Embryophyta（taxid 3193）取"有注释"的全部当前装配（RefSeq 与 GenBank）。查询日期写入 §8。
2. 依次应用 E1–E3、Q1–Q4，记录每个候选被排除的第一条理由。
3. 按 §3 计算层，按谱系归入槽位。
4. 槽位内排序键：（1）层 A < B < C < D；（2）同属暴露数（E4）少者优先；（3）出现在任一工具测试集者靠后；（4）装配总长小者优先（算力）；（5）以固定 seed `20261125` 的随机数打破剩余平局（`random.Random(20261125)`，对按 taxid 排序的并列候选依次抽取）。
5. 全集约束：同一个目（order）最多 1 个物种；按槽位顺序 M1, M2, M3, R1, R2, T1, T2, E, B, X 依次取第一名，若与已选物种同目则取下一名。
6. 每个槽位同时记录前 3 名作为 Q5 替补的固定顺序。
7. 某槽位无合格候选时留空，不放宽规则；在 §9 登记，交用户决定。

目标规模 8–10 个物种；核心 9 槽位中少于 8 个有种时，视为规则冲突交用户决定。

## 6. 下载与派生输入（ont）

- 位置：ont `/home/ji/coding-rna-reorg/data/testset2/`（`raw/<accession>_<assembly_name>/`、`prepared/<key>/`、`genomes/`、`refcache/`）。
- 每个装配：`*_genomic.fna.gz`、`*_genomic.gff.gz`、`*_protein.faa.gz`、`*_assembly_report.txt`、`*_assembly_stats.txt`、`md5checksums.txt`、datasets v2 `dataset_report`；与 NCBI md5 逐一核对，另记 sha256 与下载时间。
- 派生输入（复用冻结代码，不修改）：
  - 主核序列与参考：`PANEL-PREP/scripts/panel_prep.py` 的 `prepare` / `stats`（报告 25 §3 规则）；
  - 整核基因组：`PANEL-P6/scripts/p6_genomes.py` 的 `build`（`<key>.nuclear.fa` 软屏蔽版、`<key>.nuclear.upper.fa` 大写版）；
  - M26 CDS-assessable 主转录本参考缓存：`p6_score.build_reference_panel` 同一代码路径（`common_ruler.select_reference`）。
  - 新代码只做路径与物种表的重定向（`experiments/TESTSET2/`）。
- 资源：单一下载流（串行 curl）；处理只用 1 个 Python 进程，`nice -n 19`，避让 TE 项目。

## 7. 记录

§8 表格逐种记录：物种、taxid、槽位、层、accession 与装配名、装配日期与级别、注释来源/名称（RefSeq `RS_YYYY_MM` 或提交者）/日期、BUSCO、蛋白编码基因数、总长、同属暴露（逐工具）、测试集出现情况、下载时间、GFF/FASTA md5。

## 8. 选种结果

（待按 §1–§7 执行后填写。）

## 9. 规则冲突与待用户决定

（待填写。）
