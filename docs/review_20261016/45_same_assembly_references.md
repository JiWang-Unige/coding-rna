# 45 同一 assembly、只换评测参照：工具分数与排名会变吗？（描述性，只读已有预测）

日期：2026-12-01。纯 CPU；不重跑任何工具，不训练，不改冻结口径。代码 `experiments/PANEL-ALTREF/`；数据在 ont `~/coding-rna-reorg/data/panel_altref/`。

## 0. 问题

报告 43 §4.7：Tiberius、ANNEVO、Carbon-A 在 RefSeq（Gnomon）参考的 5 种上中位 F1 比 GenBank（提交者注释）5 种高 7–8 点，T2 与 Helixer 反而低约 3 点；但两层是不同物种，来源与物种完全混杂。要回答：在同一 assembly、同一 DNA 上只换评测参照，分数和排名会变吗？

## 1. Gate 0：可行性（2026-12-01 查询）

查询来源：NCBI Datasets API（`genome/accession/<acc>/dataset_report`，含 `paired_assembly`、`annotation_info`）、NCBI FTP（`genomes/all/GCA|GCF/...`）、Ensembl Plants 与 Ensembl Rapid Release 的 FTP 目录、作者数据库页面。只下载公开注释文件，未上传任何项目数据。

### 1.1 面板 10 种逐个

| 物种 | 面板 assembly（来源） | 同一 assembly 上的第二套注释 | 结论 |
|---|---|---|---|
| amborella_trichopoda | GCF_054954075.1（RefSeq，Gnomon，RS_2026_09） | **有**：同一组装的 GenBank 版 GCA_054954075.1 带提交者（JGI）注释。NCBI 比对 GCA/GCF：只差叶绿体 Pltd（RefSeq 多加），13 条染色体与 12 条 scaffold 在 assembly report 中全部 `=`；已逐条核对序列（见 §1.2）。 | **可行** |
| akebia_trifoliata | GCF_017979445.1（RefSeq） | GCA_017979445.1 在 NCBI 无注释；但原作者数据库 CNCB-NGDC GWH 的 Shusen1（GWHBISH00000000，Huang 等 2020 Hortic Res 的组装）带 GFF（EVM 来源，24,001 基因）。面板计分的 16 条染色体与 GWH 序列逐条 md5 完全相同（见 §1.3）。 | **可行** |
| hakea_prostrata | GCF_041222555.1（RefSeq，配对 GCA_041222555.2） | GCA 无注释；UWA 研究库 hakea genome_v2 数据集（DOI 10.26182/210a-gz44）有 `gemoma_repolish_annotation.gff`，文件名提示 GeMoMa（同源投射）。下载被 Cloudflare 人机验证挡住（返回 "Just a moment..." 网页），按规则不绕过。序列是否与 GCA .2 一致也未知。 | 不可得 |
| dryas_octopetala | GCF_963921425.1（RefSeq） | GCA_963921425.1 无注释；Ensembl Rapid Release 无该物种（只有 Dryas_iulia_moderata，别的物种）；Ensembl Plants 无。 | 无 |
| eschscholzia_californica | GCF_041429995.1（RefSeq） | GCA_041429995.1 无注释；Ensembl 两库无；文献中的加州罂粟组装（Kazusa Hitoezaki；Plant Cell 2026 单倍型组装）是别的 assembly。 | 无 |
| zizania_latifolia | GCA_048537475.1（GenBank，武汉植物园提交） | 无 RefSeq 配对（`paired_accession` 空）；同物种其他 GCA（ASM5688228v1 等）是不同组装且无注释。 | 无 |
| themeda_triandra | GCA_057662145.1（GenBank，塔斯马尼亚大学） | 无 RefSeq 配对；其他 GCA 是不同组装、无注释。 | 无 |
| juncus_effusus | GCA_027726005.1（GenBank，MPIPZ） | 无 RefSeq 配对。Ensembl Rapid Release 有 Juncus_effusus，但在 GCA_946800655.1（lpJunEffu1.1，Sanger），是另一个组装。 | 无 |
| rhynchospora_breviuscula | GCA_027562975.1（GenBank，MPIPZ） | 无 RefSeq 配对，无其他同组装注释。 | 无 |
| acorus_gramineus | GCA_030737835.1（GenBank，福建农林大学） | 无 RefSeq 配对，无其他同组装注释。 | 无 |

Ensembl Plants（当前版）只含 Amborella 的旧组装 AMTR1.0，与面板的 Santa Cruz 75 HAP2 v2.0 不是同一组装。Phytozome 的 Amborella 注释（Dbxref `Phytozome:AmTrH2.*`）就是上面 GCA 的提交者注释，不是第三套。

### 1.2 Amborella 两套注释（同一序列）

| | R1（面板参照） | R2（第二套） |
|---|---|---|
| 来源 | NCBI RefSeq，`GCF_054954075.1-RS_2026_09` | JGI 提交者注释，随 `GCA_054954075.1` 发布，基因 ID `AmTrH2.*`（Phytozome） |
| 版本 / 日期 | RS_2026_09；证据冻结 2026-09-10，发布 2026-09-24 | 2026-02-09（GenBank 提交） |
| 基因数 | 23,148（蛋白编码 16,734，非编码 5,057，假基因 1,357） | 21,711（全部蛋白编码） |
| 方法 / 证据 | EGAP 10.6：Best-placed RefSeq + Gnomon + cmsearch + tRNAscan-SE；RNA-seq 88 个 run 比对；BUSCO embryophyta 完整 98.2% | GFF 头与 NCBI 元数据未写方法；JGI 提交，疑为 JGI 植物注释管线（RNA-seq + 同源），**此点未核实** |
| 面板 CDS 主参考条数（染色体 13 条，CDS ≥ 96 bp，CDS-assessable） | 16,467 | 21,574 |

序列一致性（`altref_prep.py`，`sequence_identity.json`）：面板计分的 13 条染色体，GCA 版与面板 `genome.fa`（RefSeq 名 NC_142336.1–NC_142348.1，GenBank 名 CM143150.1–CM143162.1）逐条比较长度与大写序列 md5，13/13 完全相同。注释坐标不需转换，只做序列名映射（assembly report 的 GenBank 名 → RefSeq 名）。

### 1.3 Akebia 两套注释（同一序列）

| | R1（面板参照） | R2（第二套） |
|---|---|---|
| 来源 | NCBI RefSeq，`GCF_017979445.1-RS_2026_07` | CNCB-NGDC GWH `GWHBISH00000000`（Shusen1），作者（四川农业大学，Huang 等 2020）注释 |
| 日期 | 发布 2026-07-28 | GWH 2022-04-26 |
| 基因数 | 32,005（蛋白编码 25,221，非编码 3,680，假基因 3,104） | 24,001（GFF 全部为带 CDS 的 mRNA 基因；扣除 scaffold 后在 16 条计分染色体上 23,182） |
| 方法 | EGAP 10.6：Gnomon + cmsearch + tRNAscan-SE；BUSCO embryophyta 完整 97.8% | GFF 来源列 `EVM`（EvidenceModeler 整合）；其证据组成（从头预测 / RNA-seq / 蛋白）未从论文核实 |
| 面板 CDS 主参考条数（16 条染色体） | 23,926 | 23,182 |

序列一致性：GWH FASTA（913 条序列，与面板同数）与面板 `genome.fa` 按（长度，大写序列 md5）匹配，面板 16 条计分染色体 16/16 完全相同（GWH 全序列总长 652,796,608 对面板 652,796,637 的 29 bp 差异落在未计分的小 scaffold 上，那些序列不参与）。GWH 序列名（GWHBISH000000xx）与 RefSeq 名没有发布的对应表，所以用 md5 匹配建立映射（`prepared/sequence_identity.json`）。GWH GFF 无 `gene_biotype`，转换时给所有 gene 行加 `gene_biotype=protein_coding`（23,182 行，全部为 mRNA 基因；参考构建只保留有完整 CDS 的转录本）。注：下载 CNCB 时连接频繁被重置，用分段续传完成，文件 gzip 校验通过。

### 1.4 达标判定

达标：至少 2 个物种在同一序列上有两套注释。Amborella（RefSeq vs JGI 提交者）与 Akebia（RefSeq vs 作者 EVM）两种达标，进入第二步。Hakea 因下载被人机验证挡住而不可得；其余 6 种无第二套注释。重要限制：可行的两个物种都是**面板里的 RefSeq 种**，即只能回答"以 Gnomon 为参照 vs 以另一套提交者注释为参照"，**无法**对 GenBank 5 种反向做（它们没有任何 RefSeq 或第二套同组装注释）。

## 3. 口径与描述性规则（规则由任务指令在计算前给出，见 §5 末尾的顺序说明）

- 参照：R1 = 面板冻结参照（`outputs/PANEL-P6/_refcache`，M26 CDS-assessable 主转录本，CDS ≥ 96 bp，`common_ruler.select_reference`）。R2 = 第二套注释经与 R1 完全相同的代码路径（PANEL-P6 `build_reference_panel` 的复制，路径指向 altref 的 prepared 目录）。只计面板计分序列（`lengths.json`）；序列名用面板名。
- 预测：不重新跑任何工具；读 PANEL-STRATA 的同一批预测（`panel_strata.load_chains`：每预测基因主转录本的唯一精确 CDS 链，CDS ≥ 96 bp），8 个工具（T2 面板 argmax、Helixer、Tiberius、ANNEVO、Carbon-A 未过滤 / 过滤、Vipsania ft / pre）。
- 指标：精确 CDS 链 F1 = 200·TP/(预测 + 参考)，及精度、召回。RS_m = F1(m, R1) − F1(m, R2)。
- 对账：R1 列必须与 `p6_panel_table.tsv` / 报告 43 §4.2 逐位一致。
- 参照间一致性：以 R2 链集为"预测"、R1 为真值，精确链 F1（对称，等于 200·|R1∩R2|/(|R1|+|R2|)），另报两个方向的精度 / 召回。这是"参照间分歧上限"的度量。
- T2 + 同源 hint：报告 41 的抽样块（每种 40 个 250 kb 核心区）的 T2 与 H（w*）链，在块内分别对 R1、R2 计 F1（预测 = 两条链 CDS ≥ 96 bp 且首个 CDS 起点在核心区内；参考同样的核心区归属规则），D = F1(H) − F1(T2)。仅此一个物种的块，不做面板外推。
- 规则：参照效应"有意义" = (a) 任一工具对的排名在同一物种两套参照间翻转；或 (b) 某工具 |RS_m| 比其他工具 |RS| 的中位数大 ≥ 3 点。规则不在看到结果后修改。样本量很小（≤ 2 个物种），只作描述，不作统计推断。

## 2. 第二步结果（两个物种；R1 列与报告 43 §4.2 逐位一致）

R1 = RefSeq（面板参照）；R2 = 第二套注释。F1 / 精度 / 召回（%）；RS_m = F1(R1) − F1(R2)。

### 2.1 Amborella（R1 Gnomon 16,467 条 vs R2 JGI 21,574 条）

| 工具 | R1 F1 / 精度 / 召回 | R2 F1 / 精度 / 召回 | RS_m | R1 排名 | R2 排名 |
|---|---|---|---|---|---|
| Carbon-A 过滤 | 66.9 / 70.8 / 63.5 | 60.9 / 75.0 / 51.3 | +6.0 | 1 | 1 |
| Carbon-A 未过滤 | 65.4 / 66.1 / 64.6 | 60.0 / 70.2 / 52.4 | +5.3 | 2 | 2 |
| ANNEVO | 61.4 / 58.5 / 64.6 | 57.5 / 62.8 / 53.0 | +3.9 | 3 | 3 |
| Vipsania ft | 52.6 / 54.5 / 50.9 | 48.0 / 57.7 / 41.1 | +4.6 | 4 | 5 |
| Tiberius（Amborella 在其模型范围外） | 52.0 / 46.9 / 58.3 | 50.4 / 51.7 / 49.1 | +1.6 | 5 | 4 |
| Vipsania pre | 49.0 / 50.4 / 47.7 | 45.3 / 54.1 / 39.0 | +3.7 | 6 | 6 |
| T2 | 38.9 / 35.6 / 42.8 | 37.6 / 39.3 / 36.1 | +1.3 | 7 | 7 |
| Helixer | 32.8 / 29.4 / 37.1 | 33.3 / 33.9 / 32.7 | −0.5 | 8 | 8 |

### 2.2 Akebia（R1 Gnomon 23,926 条 vs R2 EVM 23,182 条）

| 工具 | R1 F1 / 精度 / 召回 | R2 F1 / 精度 / 召回 | RS_m | R1 排名 | R2 排名 |
|---|---|---|---|---|---|
| Carbon-A 过滤 | 70.6 / 75.2 / 66.5 | 65.9 / 69.1 / 63.1 | +4.6 | 1 | 1 |
| Carbon-A 未过滤 | 68.6 / 69.9 / 67.4 | 64.1 / 64.2 / 63.9 | +4.5 | 2 | 2 |
| ANNEVO | 67.6 / 65.7 / 69.6 | 62.5 / 59.8 / 65.4 | +5.1 | 3 | 3 |
| Tiberius | 60.9 / 56.4 / 66.1 | 57.6 / 52.6 / 63.6 | +3.3 | 4 | 5 |
| Vipsania ft | 59.9 / 59.7 / 60.1 | 58.4 / 57.3 / 59.5 | +1.5 | 5 | 4 |
| Vipsania pre | 57.0 / 58.1 / 56.0 | 55.8 / 55.9 / 55.6 | +1.3 | 6 | 6 |
| T2 | 53.5 / 51.7 / 55.4 | 51.2 / 48.8 / 53.8 | +2.3 | 7 | 7 |
| Helixer | 40.5 / 35.0 / 48.0 | 38.8 / 33.1 / 46.8 | +1.7 | 8 | 8 |

预测链数两个参照下相同（工具输出不变）。

### 2.3 参照间一致性（"参照间分歧上限"）

| 物种 | R1 条数 | R2 条数 | 交集 | 对称精确链 F1 | R2 当预测 / R1 当真值：精度 / 召回 |
|---|---|---|---|---|---|
| Amborella | 16,467 | 21,574 | 11,426 | 60.1 | 53.0 / 69.4 |
| Akebia | 23,926 | 23,182 | 14,524 | 61.7 | 62.7 / 60.7 |

即两套参照在同一条 DNA 上彼此的精确 CDS 链一致率只有约 60%。多数工具对任一参照的 F1（Carbon-A、ANNEVO 为 57–71，其余更低）与此处于同一量级。

### 2.4 T2 + 同源 hint（报告 41 的抽样块，每种 40 块）

| 物种 | 块内参考数 R1 / R2（共有） | T2 F1 R1 / R2 | H F1 R1 / R2 | D = F1(H) − F1(T2)：R1 / R2 |
|---|---|---|---|---|
| Amborella | 282 / 344（202） | 37.5 / 36.4 | 43.1 / 42.3 | +5.5 / +5.9 |
| Akebia | 328 / 325（197） | 55.3 / 49.5 | 59.3 / 53.5 | +3.9 / +4.0 |

块级 H / T2 链可与两套参照对齐，故可算（`w*` 取报告 41 的 wstar.json）。D 在两套参照下几乎不变。每物种只有 40 块，不外推。

### 2.5 按 §3 预写规则的判读

- 规则 (a) 排名翻转：两个物种都满足，且是**同一对**：Tiberius 对 Vipsania ft，方向在两物种相反。Amborella：R1 Vipsania ft（52.6）> Tiberius（52.0），R2 Tiberius（50.4）> Vipsania ft（48.0）。Akebia：R1 Tiberius（60.9）> Vipsania ft（59.9），R2 Vipsania ft（58.4）> Tiberius（57.6）。其余 27 对排名在两物种两套参照下均不变；前三名（Carbon-A 过滤、未过滤、ANNEVO）与后两名（T2、Helixer）固定。翻转的两对相差在两套参照下都只有 0.6–2.4 点。
- 规则 (b)：|RS_m| 比其余工具 |RS| 中位数大 ≥ 3 点，无工具满足。最大者 Amborella Carbon-A 过滤 +2.3、Akebia ANNEVO +2.8。
- 按预写定义（任一条满足即"有意义"），规则 (a) 满足，规则 (b) 不满足。
- 事实性描述（不是预写规则）：16 个（工具，物种）格中 15 个 RS > 0（仅 Amborella Helixer −0.5）。RS 的大小因工具而异：Carbon-A 与 ANNEVO +3.9 至 +6.0，T2、Helixer、Vipsania pre 只 −0.5 至 +3.7。报告 43 的层间差（RefSeq 层 − GenBank 层：Tiberius、ANNEVO、Carbon-A +7 至 +8，T2 与 Helixer −3）是两层不同物种之差，本节的同一 DNA 换参照差是 +1 至 +6。两者在数值上不是同一量；本实验没有证明也没有排除"注释来源"能解释报告 43 的层间差。
- 局限：只有 2 个物种，且都是 RefSeq 种；R2 都是"另一套注释"而非"提交者无证据预测"，其证据组成（JGI、EVM）未核实；Tiberius 在 Amborella 不在模型范围。每个 R2 都是该物种唯一能找到的第二套，不是随机抽样的注释。

## 5. 复现

- 代码（`experiments/PANEL-ALTREF/scripts/`）：`altref_prep.py`（序列一致性核对 + 转为面板同名参考 GFF，stdlib）、`altref_score.py`（ont，generanno python，nice 19；复用 PANEL-P6 的 `build_reference_panel` 逻辑与 PANEL-STRATA 的 `load_chains`）、`altref_refkeys.py`、`altref_hint_D.py`、`altref_rules.py`。
- 结果：`experiments/PANEL-ALTREF/results/{score_<物种>.json, refkeys_<物种>.json, hint_D_<物种>.json, rules.json}`。
- 数据：ont `~/coding-rna-reorg/data/panel_altref/{amborella,akebia}/`（约 0.45 GB；`prepared/` 含 `reference.gff3`、`sequence_identity.json`）。下载：Amborella 来自 NCBI FTP GCA_054954075.1 的 `genomic.gff.gz` 与 `genomic.fna.gz`；Akebia 来自 `download.cncb.ac.cn/gwh/Plants/Akebia_trifoliata_Shusen1_GWHBISH00000000/`。
- 说明（顺序如实记录）：规则与口径（§3 的度量与两条规则）由任务指令在计算前给出，实现时未改；但 §3 这一节的文档文字是在 Amborella 的分数算出之后才落笔的，Akebia 在其后。规则文字没有因结果改动。
