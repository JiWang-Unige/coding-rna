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

## 8. 选种结果（2026-11-24 执行，§1–§7 提交 774ebfe 之后）

**执行**：`experiments/TESTSET2/scripts/ts2_select.py`（fetch → select），工具训练名单 `ts2_exposure_lists.json`（来自报告 10 附录 A、ANNEVO 补充表 Table 24、Vipsania `training_species.tsv`/`test_species.tsv` 的 `j9m0cdmk` 行、GeneCAD `eight_species.yaml`）。
- NCBI 查询：2026-11-24 20:58 CET，datasets v2 `genome/taxon/3193`，`assembly_version=all_assemblies`；有注释的装配 1,139 个，RefSeq 装配 354 个（全版本）。原始响应缓存 `results/ncbi_cache/pool.json.gz`。
- Carbon-A 反推：2026-02-23 前已有 GCF 的物种 190 个（E3）。
- 工具名单名称经 NCBI Taxonomy 解析为种级 taxid（同物异名自动合并，如 *Mimulus guttatus* → *Erythranthe guttata*）；6 个连字符种加词按 NCBI 拼写修正后全部解析（`_name_fixes`）。
- 1,139 个装配逐个判定的第一条排除理由（`results/candidates.tsv`）：E2 340、E3 296、E1 152、Q1 149、Q4 29、Q2 18、Q3 11、非陆生维管植物 14；通过 130 个装配，合并为 104 个物种。各槽位候选物种数：M1 2、M2 **0**、M3 3、R1 20、R2 25、T1 17、T2 23、E 13、B 1、X **0**。

**实现时的两处处理**（不改规则，仅登记）：
1. §5 槽位 B 按定义正向判定（Amborellales、Nymphaeales、Austrobaileyales、Magnoliidae、Chloranthales、Ceratophyllales）。首轮代码用"被子植物减 eudicotyledons"判定，把 *Nelumbo*、*Coptis* 等基部真双子叶误归入 B：NCBI 现行谱系中 Ranunculales、Proteales 直接挂在 Mesangiospermae 下，不经过 eudicotyledons。已改正后重跑；结果以改正后为准。
2. §3 的层没有覆盖"RefSeq 注释、但该物种在 2026-02-23 前已有 GenBank 注释"的情况（例如 *Coptis chinensis*）。脚本记为 `D*`，按 D 排序（同为仅来源留出）。本次 8 个入选物种都不涉及（§9 第 3 条）。

**入选 8 种**（全集约束：每目 1 种，已满足；替补为 Q5 不通过时按序递补）：

| 槽位 | 层 | 物种（科，目） | Accession（装配名；级别） | 装配日期 | 注释（来源；名称/提交者；日期） | 蛋白编码基因 | 总长 Mb | BUSCO | 同属暴露（E4） | Q5 替补顺序 |
|---|---|---|---|---|---|---:|---:|---|---|---|
| M1 | D | *Alopecurus aequalis*（禾本科，Poales） | GCA_964340505.1（Alaeq_EIv0.2；Chromosome） | 2024-11-17 | GenBank；Earlham Institute；2024-11-16 | 33,758 | 2,849 | 未提供 | – | *Carex littledalei* GCA_011114355.1（D） |
| M2 | — | **空缺** | | | | | | | | |
| M3 | B | *Dendrobium moniliforme*（兰科，Asparagales） | GCA_062074677.1（ASM62074677v1；Complete Genome） | 2026-11-03 | GenBank；南京师范大学；2026-11-03 | 27,144 | 1,205 | 未提供 | Tiberius、Vipsania、Carbon-A（*D. catenatum*） | *D. chrysotoxum* GCA_019925795.1（D）；*D. thyrsiflorum* GCA_040670175.1（D） |
| R1 | A | *Urtica dioica*（荨麻科，Rosales） | GCF_054948205.1（U.dioica_male_clone48M_v1_H2；Chromosome） | 2026-02-06 | RefSeq `RS_2026_09`；2026-09-28 | 23,586 | 534 | 93.9 | – | *Pyrus* sp. GL-2026 GCA_060230425.1（B）；*Rhamnella rubrinervis*（D）；*Bauhinia variegata*（D） |
| R2 | B | *Descurainia sophia*（十字花科，Brassicales） | GCA_062020486.1（ASM62020486v1；Chromosome） | 2026-10-06 | GenBank；河北省农林科学院粮油作物研究所；2026-10-06 | 49,028 | 261 | 未提供 | – | *Brassica fruticulosa* GCA_062043729.1（B）；*Cardamine amara*（D）；*Melia azedarach*（D） |
| T1 | B | *Periploca sepium*（夹竹桃科，Gentianales） | GCA_062009544.1（ASM62009544v1；Chromosome） | 2026-09-29 | GenBank；宁夏大学；2026-09-29 | 19,190 | 382 | 未提供 | – | *Stachys geobombycis*（B）；*Orobanche cernua*（B）；*Agalinis fasciculata*（B） |
| T2 | B | *Campanula americana*（桔梗科，Asterales） | GCA_062016112.1（ASM62016112v1；Chromosome） | 2026-10-01 | GenBank；University of Virginia；2026-10-05 | 46,149 | 1,973 | 未提供 | – | *Helichrysum odoratissimum* GCA_980990915.2（B）；*Androsace vitaliana*（D）；*A. wulfeniana*（D） |
| E | A | *Nelumbo lutea*（莲科，Proteales） | GCF_056320005.1（American lotus-T2T；Complete Genome） | 2026-03-25 | RefSeq `RS_2026_09`；2026-09-24 | 22,264 | 838 | 98.5 | ANNEVO 论文版、Vipsania、Carbon-A（*N. nucifera*） | *Fibraurea recisa* GCA_059336085.1（B）；*Kalidium schrenkianum*（B）；*Phytolacca americana*（B） |
| B | A | *Nuphar pumila*（睡莲科，Nymphaeales） | GCF_984573655.1（dmNupPumi1.hap1.1；Chromosome） | 2026-06-15 | RefSeq `RS_2026_10`；2026-10-28 | 28,443 | 2,131 | 96.3 | – | 无（槽位唯一候选） |
| X | — | **空缺**（可选槽位） | | | | | | | | |
| | | **合计 8 种** | | | | 249,772 | **10,174** | | | |

- 层：A 3 种（RefSeq 时间留出），B 4 种（GenBank 提交注释的时间留出），D 1 种（*Alopecurus*，2024 年注释，仅来源留出）。
- 8 种都不出现在任何工具的测试集里（E4 第 2 条）。
- 下载、md5/sha256 与派生输入见 §10。

## 9. 规则冲突与待用户决定

1. **M2（commelinids 非 Poales）空缺**。该槽位全部候选都被排除：*Canna indica* GCA_034359265.1（753 Mb，Complete Genome）只因在 Vipsania 预训练表里（E3，序列暴露，不是标签暴露）；*Cocos nucifera* 因 contig N50 < 1 Mb（Q4）；*Curcuma*、*Elaeis*、*Zingiber* 在 Carbon-A 或 Tiberius 训练里；*Musa* 属于 PlantCAD2 属；*Phoenix* 属于 E1。可选：(a) 保持空缺；(b) 对 Vipsania 只做序列暴露标注，放行 *Canna indica*（这需要改 E3，属于规则修改）。
2. **X（裸子/蕨类，可选）空缺**。≤ 5 Gb 的染色体级候选全部被 E1/E3 排除或超限：*Azolla caroliniana* GCF_043228905.1（A 层，523 Mb）只是 Scaffold 级（Q1）；*Taxus baccata* GCF_982231675.1（A 层，10.2 Gb）、*Cupressus sempervirens* GCF_028749045.1（A 层，10.0 Gb）超过 Q3 的 5 Gb；*Lygodium*、*Cibotium*、*Adiantum*、*Pinus tabuliformis* 在 Vipsania 训练里。可选：保持空缺（协议允许），或放宽 Q1/Q3 收一个。
3. `D*` 层的规则空缺（§8 处理第 2 条）：对本次结果无影响，仅记录。
4. 不属于冲突、但请用户知悉的事实：
   - **与 T2 训练物种同科**：*Descurainia sophia* 与拟南芥同属十字花科，*Alopecurus aequalis* 与水稻同属禾本科。规则只排除到属，因此按规则入选。若希望对 T2 的两个训练物种做到科级排除，这是规则修改；R2 的下一候选 *Brassica fruticulosa* 也是十字花科，按科级排除时 R2 将改为 *Melia azedarach*（D 层）。
   - **同属暴露**：*Nelumbo lutea* 与 *N. nucifera*（ANNEVO 论文版训练、Vipsania 预训练、Carbon-A 快照内）同属；*Dendrobium moniliforme* 与 *D. catenatum*（Tiberius 训练、Carbon-A）同属。按规则只计入排序（§5 第 2 键，在层之后）。M3 槽位的 3 个候选全是 *Dendrobium*。
   - **规模**：8 种总长 10.2 Gb，约为现有核心 10 种（5.1 Gb）的 2 倍。*Alopecurus*（2.85 Gb）、*Nuphar*（2.13 Gb）、*Campanula*（1.97 Gb）三种占 6.95 Gb。最终评估的 GPU 时间需按此估算（我方按 17 kbp/s 约 170 GPU-h 量级，粗略外推）。
   - **注释质量**：8 种中 5 种是 GenBank 提交注释，没有 NCBI BUSCO。是否通过要等下载后的 Q5 核验（§10）。*Descurainia sophia* 在 261 Mb 上注有 49,028 个蛋白编码基因，密度偏高，需重点看 Q5。
   - **Tiberius 适用范围**：*Nuphar pumila*（Nymphaeales）不在 Tiberius angiosperms 模型的 Mesangiospermae 范围内，与现有面板的 Amborella 同样处理（只作敏感性行）。

5. **用户决定（2026-11-24，原话）**："M2、X 保持空缺，其余按规则不改"。据此：M2、X 两个槽位留空；第 4 条所列事项（与 T2 训练物种同科、同属暴露、规模、注释风格）不改规则，按现行规则执行。testset2 定为 §8 的 8 个物种。

## 10. 下载与派生输入（ont，2026-11-24 21:01–21:32 CET）

- 代码：`experiments/TESTSET2/scripts/`（`ts2_download.sh`、`ts2_common.py` 重定向冻结代码的路径与物种表、`ts2_prep.py`、`ts2_run.sh`）。PANEL-PREP / PANEL-P6 的冻结文件未改动（ont 与本地 md5 一致）。
- 资源：1 个串行 curl（下载 3 min，3.0 GB）；之后 1 个 Python 进程，`nice -n 19`；全程约 31 min。没有运行任何注释器或模型；数据只在 ont。
- 校验：8 种 × 5 个文件 = 40 个文件 md5 与 NCBI `md5checksums.txt` 全部一致；每个目录另有 `local_sha256.txt`（汇总 `experiments/TESTSET2/results/ont_sha256.txt`）与 `download_date.txt`。
- ont `/home/ji/coding-rna-reorg/data/testset2/`（物理位置 `~/coding-rna/data/testset2`）：`raw/` 3.0 GB；`prepared/` 11 GB；`genomes/` 20 GB（软屏蔽版 + 大写版整核 FASTA，`genomes_manifest.json`）；`refcache/` 193 MB（M26 CDS-assessable 主参考，`ref_<seq>.pkl`）。
- 参考缓存与 `reference_stats.json` 的条数逐种相同（8/8）。
- **Q5 全部通过**，无需替补。

| 物种 | 主核序列（条 / Mb） | 丢弃（条 / Mb / 注释基因） | 解析编码基因 | CDS-assessable 主参考（1 / 2–5 / ≥6 段） | 中位 CDS bp | CDS 跨度 > 24,576 bp | 非标准剪接 | 单外显子占比 | 注释（GFF md5 前 10 位） |
|---|---|---|---:|---|---:|---:|---:|---:|---|
| *Alopecurus aequalis* | 7 / 2,834.0 | 145 / 15.2 / 73 | 33,685 | 33,638（9,274 / 14,642 / 9,722） | 1,146 | 79 | 0.4% | 27.6% | Earlham 提交（9fadd21adc） |
| *Dendrobium moniliforme* | 19 / 1,205.3 | 0 | 27,144 | 27,142（5,157 / 13,231 / 8,754） | 915 | 4,346 | 1.9% | 19.0% | 南京师大提交（f84ea9d8af） |
| *Urtica dioica* | 13 / 530.9 | 53 / 3.1 / 921 | 23,479 | 23,359（4,218 / 11,143 / 7,998） | 1,092 | 83 | 1.6% | 18.1% | RS_2026_09（08130f5ac8） |
| *Descurainia sophia* | 14 / 261.0 | 0 | 49,028 | 48,385（10,646 / 20,902 / 16,837） | 1,032 | 6 | 0.0% | 22.0% | 河北农林科学院提交（9a43b6758b） |
| *Periploca sepium* | 11 / 381.5 | 0 | 19,190 | 19,097（3,793 / 8,848 / 6,456） | 975 | 92 | 0.2% | 19.9% | 宁夏大学提交（0d4d4213b7） |
| *Campanula americana* | 29 / 1,696.5 | 3,077 / 276.4 / 1,567 | 44,582 | 44,580（8,876 / 19,666 / 16,038） | 1,071 | 578 | 0.0% | 19.9% | UVA 提交（3b0025f7f8） |
| *Nelumbo lutea* | 8 / 838.5 | 1 / 0.2 / 132 | 22,179 | 22,083（3,594 / 9,745 / 8,744） | 1,161 | 2,854 | 1.8% | 16.3% | RS_2026_09（4aa44e66b4） |
| *Nuphar pumila* | 17 / 2,094.3 | 869 / 37.4 / 2,395 | 27,489 | 27,405（4,011 / 12,100 / 11,294） | 1,137 | 5,044 | 1.4% | 14.6% | RS_2026_10（ce7ec122e8） |
| **合计** | **118 / 9,842** | | 246,776 | **245,689** | | | | | |

观察（只描述参考注释，不涉及模型）：
1. *Descurainia* 与 *Campanula* 的非标准剪接恰为 0.0%，提示其提交注释的流程强制规范剪接位点（多见于从头预测为主的流程）；这类注释与 ab initio 工具风格相近，最终评估时宜把 RefSeq（A 层）与 GenBank（B/D 层）分开报告。
2. *Alopecurus* 单外显子占比 27.6%，接近 Q5 的 30% 上限。
3. 长基因：*Nuphar* 5,044（18.4%）、*Dendrobium* 4,346（16.0%）、*Nelumbo* 2,854（12.9%）个参考的 CDS 跨度超过 24,576 bp，长基因诊断（Gate A）在这几个物种上将是主要难点。
4. 蛋白同源审计（报告 25 §5 的做法）本次未做（mmseqs 多线程会与 TE 项目争 CPU），留待 ont 空闲时补。
