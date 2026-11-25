# 41 关卡 B：同源蛋白 hint 的上限协议（2026-11-25；在任何比对、解码或打分之前写定）

## 来由与授权

- 三方 deep research 综合报告：`docs/deep_research_20261124_arch/SYNTHESIS_arch_20261124.md` §2 第 3 名、§3。关卡 A（协议 38 §8.2）判为 NO-GO，原文"转关卡 B（同源上限）"；关卡 C（协议 39 §8）判为 GO。
- 用户 2026-11-25 原话："GeneCAD等12-01后再跑，先做关卡B"。
- 计算地点：CAU（付费）。CPU（miniprot 等）在 LiuLiHe（0.05 元/核·h），带 hint 的解码在 ChaoBaiHe 1 × 4090（2.4 元/卡·h）。先做 ≤ 1 元的冒烟，再按实测报正式运行的元数，用户明确同意后才提交。ont 只做极少量 CPU 工作（TE 项目优先）。

## 1. 要回答的问题

T2 的错误大多是局部的（关卡 A：完美长内含子 oracle 只让 ≥ 10 kb 召回 +7.5 点）。外部同源信息（近缘物种蛋白比对）能否补上编码器缺的东西？

做法是测一个"上限式"的廉价版本：把蛋白比对得到的 hint 作为额外的对数势能，只在解码时加进 T2 的精确 CRF，不重新训练，只调一个权重。如果这样都提升不大，比较基因组 / 证据辅助方向整体放弃。

本协议只做诊断，不训练模型，不改冻结代码。

## 2. 数据与标尺

- **面板**：核心 10 种（报告 31；与协议 38、39 相同）：dryas_octopetala、eschscholzia_californica、akebia_trifoliata、hakea_prostrata、zizania_latifolia、themeda_triandra、juncus_effusus、rhynchospora_breviuscula、acorus_gramineus、amborella_trichopoda。
- **参考（真值）**：`~/c3-data/PANEL-P6/_refcache/ref_<contig>.pkl` 的 M26 CDS 可评估主转录本，按 CDS 链键去重，CDS ≥ 96 bp（与 `gatea_prep.py` 同口径）。
- **面板 T2 总量**：`experiments/GATEA-LONGGENE/data/panel_totals.json`（每物种 tp、n_pred、n_ref；与报告 31 的 T2 F1 表一致）。
- **命中**：精确 CDS 链匹配（预测链 CDS ≥ 96 bp），与报告 31、36、37 及协议 38、39 相同。
- **模型与解码**：T2 = `outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt`；编码、拼接、15 角色势能沿用 M34 面板推理（`m34_backend.region_potentials`，pc2，tau = 1）；解码用关卡 A 的冻结解码器副本 `gatea_decode.decode_masked`（许可全真，单元测试证明与冻结解码器逐位相同），外显子上限 128、检查点 8,192。
- **基因组**：
  - 面板：`ont:~/coding-rna/outputs/PANEL-P6/genomes/<key>.nuclear.fa`（整核，NCBI 软屏蔽；与 PANEL-BASELINES2 的 GALBA 输入相同）。其 contig 名与推理用的 `data/panel/prepared/<key>/genome.fa` 相同，窗口序列从它切出（大写；长度与参考缓存的 contig 长度核对）。
  - DEV：拟南芥 `ont:~/coding-rna/data/m1_screen/arabidopsis_thaliana/genome.fa`（GCF_000001735.4，整基因组），水稻 `.../oryza_sativa/genome.full.fa`（GCF_034140825.1，整基因组）。
- 面板与 DEV 基因组都是公开数据；不碰 testset2（协议 40）和任何封存数据。

## 3. Hint 的生成与势能

### 3.1 蛋白集（与 GALBA 基线相同）
- **面板**：直接用 `experiments/PANEL-BASELINES2/README.md` §2 的规则与已选出的集合（代号 s1–s10，文件 sha256 见 `experiments/PANEL-BASELINES2/protein_sets/sha256_faa.txt`）：每个目标 4 个 RefSeq 近缘物种的全部 `protein.faa`，排除目标物种及其整个属，每属至多一种。关卡 B 与 GALBA 用的是同一批蛋白。
- **DEV**：同一规则、同一快照（`refseq_viridiplantae_snapshot_20261124`、`lineages_20261124`）应用到拟南芥与水稻（2026-11-25 选出，在任何比对之前）：
  - 拟南芥：Camelina sativa GCF_030686135.1、Capsella rubella GCF_000375325.1（共有谱系节点 20），Raphanus sativus GCF_000801105.2、Brassica napus GCF_020379485.1（19）。
  - 水稻：Triticum urartu GCF_056163025.1、Aegilops tauschii GCF_002575655.3、Lolium perenne GCF_019359855.2、Hordeum vulgare GCF_904849725.1（均 18）。

### 3.2 比对与打分（与 GALBA v1.0.11 内部流程逐条相同）
1. `miniprot -t16 -d genome.mpi <整核基因组>`（建索引）；
2. `miniprot -I -ut16 --outn=1 --aln genome.mpi <蛋白集>`；
3. `miniprot_boundary_scorer -o miniprot.gff -s blosum62.csv`；
4. `miniprothint.py miniprot.gff --workdir . --ignoreCoverage --topNperSeed 10 --minScoreFraction 0.5`。

版本与 PANEL-BASELINES2 的 GALBA 环境一致：miniprot 0.18（bioconda）、miniprot-boundary-scorer（bioconda，`blosum62.csv` 取自作者仓库 b0d103ef）、miniprothint 07cc5abe。实际版本记入运行日志。比对对整核基因组做（不是只对抽样窗口做），这样 `--outn=1` 的最佳位置选择与全基因组注释时相同。

### 3.3 三类 hint（都带链）
- **CDS hint**：miniprothint 选出的代表性比对（`miniprot.gtf`，GALBA 中改名为 `miniprot_representatives.gtf`）里的全部 CDS 区间。
  - **更正（2026-11-25，CPU 冒烟后、任何 hint 解析和解码之前）**：括号里的文件名写错了。miniprothint 07cc5abe 同时写出 `miniprot.gtf`（全部比对转成 GTF，拟南芥冒烟 332,229 个转录本）和 `miniprot_representatives.gtf`（代表性比对，225,564 个）。按本条的规则原意（"代表性比对"），CDS hint 取 `miniprot_representatives.gtf`。规则本身不变。
- **内含子 hint**：`hc.gff`（严格阈值）与 `miniprothint.gff`（宽松阈值）中全部 intron 特征的并集（GALBA 给 AUGUSTUS 的内含子 hint 即这两者）。
- **剪接支持**：每个内含子 hint 两端的剪接位点：上游外显子末碱基（供体）、下游外显子首碱基（受体），方向按 hint 所在链定。
- start / stop hint 不用。
- GFF 的 1 起点闭区间统一换成 0 起点半开区间。

### 3.4 势能（只在解码时加；不重训）
对解码的那条链（定向坐标），构造 H ∈ {0, 1, 2, …}^{L × 15}：

| hint | 作用的位置 | 加 1 的角色 |
|---|---|---|
| CDS hint | 区间内每个碱基 | 全部编码角色：1–3 CDS、7–9 供体、10–12 受体、13 起始、14 终止 |
| 内含子 hint | 区间内每个碱基（GT…AG 全长） | 4–6 内含子 |
| 供体支持 | 内含子 hint 上游外显子末碱基（1 个位置） | 7–9 供体 |
| 受体支持 | 内含子 hint 下游外显子首碱基（1 个位置） | 10–12 受体 |

- 同一类 hint 在同一位置重叠只计一次（指示量取最大），不同类相加。
- 只用与解码链同链的 hint；另一条链的 hint 不影响这条链。
- 解码用 logits' = logits + w · H，w 是唯一的权重（§4）。这等价于每个被 hint 观测到的碱基 / 位点给相应角色 w 个 nat 的似然比；CRF 的每条路径在每个位置恰好走一个角色，所以"加到 hint 角色上"与"从其他角色减去"等价。
- w = 0 时 logits' 与 logits 逐位相同，解码结果与 T2 完全一致（单元测试）。

### 3.5 阴性对照（打乱 hint）
- 在每个解码窗口、每条链上，把整条 H 轨道循环平移 k 个位置，k 在 [⌈L/4⌉, ⌊3L/4⌋] 内均匀抽取（numpy `default_rng(0)`，按窗口顺序、先 '+' 后 '−' 依次抽）。
- 这样 hint 的数量、长度和相互结构都不变，只是和真实位置脱钩。
- 权重用 §4 选出的 w*。

## 4. DEV 上调一个权重

- **DEV 序列**：T2 训练时的验证染色体（`data/m34_train/catalog/<物种>/summary.json` 的 `split_of`）：拟南芥 NC_003071.7（19.70 Mb）、水稻 NC_089044.1（23.93 Mb）。面板物种不参与调权。
- **DEV 真值**：`data/m34_train/catalog/<物种>/transcripts.jsonl` 中 split = val、`CDS_assessable_primary` 为真、CDS ≥ 96 bp 的转录本，按 CDS 链键去重。
- **DEV 解码**：把整条验证染色体切成连续的 250 kb 核心区（最后一段较短），两侧各加 20 kb 侧翼（裁到染色体端），两条链都解码。计数规则同 §5.1（基因按 CDS 跨度起点所在的核心区归属）。
- **网格**：w ∈ {0.01, 0.03, 0.1, 0.3, 1, 3}，外加 w = 0（T2 基线，只作对照）。
- **目标**：DEV 合并精确链 F1 = 200 · ΣTP / (Σ预测 + Σ参考)，两个物种合并。
- **选择**：在 6 个正值里取 DEV F1 最高者为 w*；并列取较小者。即使所有正值都不如 w = 0，也取最好的正值（关卡要量的是 hint 在其最佳权重下的效果），并在结果中注明。
- w* 由作业脚本按此规则自动选出后才解码面板；面板上只解码 w*（不扫网格）。

## 5. 面板上的估计（不重解整基因组）

### 5.1 面板 F1：随机基因组块
- **抽样**：每个物种在计分 contig（参考缓存里的 contig）上随机抽 40 个 250 kb 核心区（numpy `default_rng(0)`；contig 按名字排序后首尾相接，起点在总长上均匀抽，跨 contig 端点或与已抽块重叠的拒绝重抽，直到 40 个）。每块两侧加 20 kb 侧翼（裁到 contig 端）。两条链都解码。
- **计数**（每块、每条件）：
  - 参考：去重后 CDS ≥ 96 bp 的参考链，CDS 跨度起点落在核心区内的；
  - 预测：CDS ≥ 96 bp 的预测链，CDS 跨度起点落在核心区内的（去重）；
  - TP：两者键相同的个数。
- **条件**：T2（w = 0）、hint（w*）、打乱 hint（w*）。三者用同一次编码。
- **外推**（比值估计，对参考数归一）：物种 s 的抽样合计 R_s = Σ参考、ΔT_s = Σ(TP_hint − TP_T2)、ΔP_s = Σ(预测_hint − 预测_T2)。
  - Δtp_s = ΔT_s / R_s × n_ref_s，Δpred_s = ΔP_s / R_s × n_ref_s（n_ref_s 等来自 `panel_totals.json`）；
  - F1_s' = 200 (tp_s + Δtp_s) / (n_pred_s + Δpred_s + n_ref_s)；
  - **面板中位 F1 增益** = median_s(F1_s') − median_s(F1_s)（与协议 38 §4.4 相同的取法）。
  - 打乱 hint 同样计算。

### 5.2 ≥ 10 kb 召回：长基因窗口
- **抽样**：每个物种从 CDS 跨度 ≥ 10 kb 的参考（去重、CDS ≥ 96 bp）里随机抽 min(150, N10_s) 条（`default_rng(0)`；候选按 (contig, 首 CDS 起点, 参考 id) 排序后抽）。
- **窗口**：参考 CDS 跨度两侧各加 20 kb，裁到 contig 端；只解码参考所在链；重叠窗口各自独立解码，按参考归属打分（同协议 38 §4.1）。
- **条件**：T2、hint（w*）、打乱 hint（w*）。
- **≥ 10 kb 召回增益**（点）= 100 · Σ_s N10_s · mean_s(hit_hint − hit_T2) / Σ_s N10_s，N10_s = `panel_totals.json` 的 `n_span10`。打乱 hint 同样计算。

### 5.3 不确定性
- bootstrap 2,000 次，seed 0：§5.1 在物种内对块有放回重抽，§5.2 在物种内对抽样参考有放回重抽（两者用同一个生成器，先块后参考），给 95% 百分位 CI。
- **判定用点估计**，CI 只报告（同协议 39）。

### 5.4 描述性指标（不进判定）
- **hint 覆盖率**（全部面板参考，不抽样；另给 DEV 和 ≥ 10 kb 层）：
  - 有 ≥ 1 个同链 CDS hint 与其 CDS 重叠的参考比例；
  - CDS 碱基被同链 CDS hint 覆盖的比例；
  - 参考内含子被同链内含子 hint 精确命中（两端都对）的比例；
  - 全部内含子都被精确命中的多外显子参考比例。
- 每物种的 F1_s'、改善的物种数；漏检参考按 R4 类别在 hint 下的回收（长基因窗口）。
- **按注释来源分层**：RefSeq（NCBI Gnomon：Dryas、Eschscholzia、Akebia、Hakea、Amborella）与 GenBank（其余 5 种）分开报 F1 增益。Gnomon 本身用近缘蛋白作证据，hint 在这 5 种上可能占便宜（与 PANEL-BASELINES2 §2 的已知局限相同）。
- **一致性检查**：
  - 块内 T2 条件的 F1 与全基因组 T2 预测在同一批核心区上的 F1 之差；
  - 长基因窗口 T2 条件命中率与全基因组 T2 在同一批参考上的命中率之差。
  - 任一差 > 5 点时在结论中注明窗口效应。增益在同一批窗口上计算，不受这一效应直接影响。
- **与 GALBA 对比**：PANEL-BASELINES2 的 GALBA（同一面板、同一蛋白、P6 口径）有结果时，并列报告 GALBA、T2、T2 + hint（外推）的面板中位 F1 和 ≥ 10 kb 召回；没有结果时注明"待补"，补上后追加。对比只描述，不进判定。

## 6. 判据（综合报告 §3 与会话任务原样；跑之前写定）

- **GO**：面板中位 F1 增益 ≥ +5 点，**且** ≥ 10 kb 召回增益 ≥ +20 点。
- **NO-GO**：面板中位 F1 增益 < +2 点。含义：比较 / 证据辅助方向整体放弃。
- **中间**（其余情况）：只描述，不立项。
- 阴性对照、覆盖率、GALBA 对比都只描述，不改变判定。

## 7. 计算、预算与代码

- **代码**：`experiments/GATEB-HOMOLOGY/`。复用关卡 A 的 `gatea_decode.py`（解码器副本）、`gatea_extract.py` 的切片思路和 `gatea_score.py`；不改 `pipeline/` 和其他实验的冻结代码。单元测试：
  - hint 方向：'+' 与 '−' 链上 CDS / 内含子 / 供体 / 受体落到正确的定向位置与角色；
  - w = 0 时解码结果与冻结解码器逐位相同；
  - 外推与 bootstrap 在玩具数据上与手算一致。
- **CAU 规则**：只在新的隐藏目录 `~/.cache/fontconfig-x2/g14` 工作（不碰 g10–g13），`umask 077`，作业名 `qc_*`（GPU）/ `idx_*`（CPU），参数全部放 cfg，`--nodes=1`，显式紧的 `--time`。环境：GPU 用 g10/env 的副本或只读软链接（无作业在用时），miniprot 等装在 g14 的私有 conda 环境里（登录节点安装，不计费）。目录与文件名不带工具、项目或物种名（物种用代号）。
- **冒烟**（≤ 1 元）：
  - CPU：一个完整物种（Dryas，230 Mb）走完 §3.2，测时间；
  - GPU：DEV 与面板各少量块和长基因窗口，三个条件端到端（含打分）。
- **正式**：按冒烟实测报元，用户明确同意后提交。
  - CPU：12 个基因组（10 面板 + 2 DEV），每个一个作业，16 核；
  - GPU：一个作业，先 DEV 网格选 w*，再解面板块与长基因窗口。
- 结果拉回本地后删除 CAU 上的输出。

## 8. 结果

（在本节追加，按 §6 机械判定。）

### 8.1 运行（2026-11-25，CAU g14）
- CPU：11 个正式作业 idx_01–idx_12（5988225–5988235，LiuLiHe 16 核），全部 COMPLETED，每个 8–20 分钟；At（v11）沿用冒烟作业 5980589 的 hint。12 个基因组的 hint 表与窗口序列都齐。
- GPU：一个作业 qc_f（5988450，ChaoBaiHe 1 卡），COMPLETED，用时 1:31:54。DEV 175 个块 × 7 个条件，面板 400 块 + 1,500 个长基因窗口 × 3 个条件，missing 0。
- 结果在 `experiments/GATEB-HOMOLOGY/results/full/`（result.json、score.txt、chains/、run_summary_*.json、sacct.tsv、times.tsv、o/<代号>/ 版本与日志）；hint 表在 `results/hints/`，覆盖率在 `results/coverage.json`。

### 8.2 DEV 选权（§4）
| w | 0 | 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|---|---|---|
| DEV 合并 F1 | **72.95** | 72.65 | 67.70 | 63.51 | 59.04 | 53.91 | 49.37 |

- 规则选出 **w\* = 0.01**。**6 个正值全部低于 w = 0**（按 §4 规则仍取最好的正值，在此注明）。
- 分物种（w0 → w0.01）：At 74.92 → 74.50；水稻 67.56 → 67.77。
- w ≥ 0.03 时预测数上升、TP 下降，F1 随 w 单调变差。

### 8.3 判定量（点估计；95% bootstrap CI，2,000 次，seed 0）
| 指标 | hint（w\*） | 打乱 hint（w\*） |
|---|---|---|
| 面板中位 F1（T2 = 55.05） | 57.52 [56.01, 59.27] | 54.57 [53.71, 55.34] |
| **面板中位 F1 增益** | **+2.47 [+0.95, +4.22]** | −0.48 [−1.34, +0.29] |
| **≥ 10 kb 召回增益** | **+12.24 [+9.87, +14.63]** | +1.29 [+0.45, +2.24] |
| F1 改善的物种数 | 9 / 10 [6, 10] | 0 / 10 [0, 4] |

**机械判定（§6）：中间。** 判定按点估计：F1 增益 +2.47 ≥ +2，所以不是 NO-GO；但 < +5，且长基因召回增益 +12.2 < +20，所以不是 GO。按 §6，中间只描述、不立项；比较方向不放弃，也不立项。

### 8.4 描述性指标（不进判定）
- **分物种 F1（T2 → hint）**：
  - Dryas 69.47 → 69.43；Eschscholzia 67.94 → 68.49；Akebia 53.49 → 57.36；Hakea 49.03 → 54.45；Zizania 56.61 → 57.68；
  - Themeda 34.96 → 35.18；Juncus 64.06 → 64.37；Rhynchospora 60.96 → 61.36；Acorus 40.87 → 42.87；Amborella 38.91 → 44.42。
- **按注释来源分层的平均 F1 增益**：RefSeq 5 种 +3.07 [+2.09, +4.22]；GenBank 5 种 +0.80 [+0.17, +1.43]。增益主要来自 RefSeq（Gnomon）物种。Gnomon 用近缘蛋白作证据，这部分增益可能偏高（§5.4）。
- **阴性对照**：打乱 hint 让中位 F1 小幅下降（−0.48），0 个物种改善，长基因召回只 +1.3。所以真实 hint 的增益来自位置信息本身，不是"多加势能"带来的偏置。
- **长基因窗口的类别（T2 → hint，共 1,500 条）**：
  - hit 370 → 494，split 466 → 250，absent_no_call 102 → 70，exon_missed 103 → 72；
  - complex_chain 256 → 338，exon_extra 35 → 80。
  - 即 hint 主要修复了长基因被拆开的问题，同时多出一些错误合并 / 多外显子。
- **hint 覆盖率（同链；面板全部参考 n = 247,709）**：
  - 全部参考：有 CDS hint 71.7%；CDS 碱基 75.0%；内含子精确命中 75.7%；多外显子参考全部内含子都命中 50.9%。
  - ≥ 10 kb 层（n = 20,738）：87.3% / 85.4% / 81.8% / 46.5%。
  - DEV：At 86.4% / 91.2% / 88.1% / 70.1%；水稻 71.0% / 71.1% / 72.9% / 49.8%。
  - 各物种内含子精确命中 66.5%（Acorus）– 84.8%（Dryas）。Themeda 的 CDS hint 覆盖最低（46.5% 的参考有 CDS hint）。
- **一致性**：块内 T2 F1 与全基因组 T2 在同一批核心区的差为 −0.53 点；长基因窗口 T2 命中率与全基因组的差为 +0.80 点。都 < 5，无窗口效应。
- **与 GALBA 对比**：PANEL-BASELINES2 的 GALBA 结果尚未产出（`experiments/PANEL-BASELINES2/results/` 为空），**待补**。补上后在此追加 GALBA、T2、T2 + hint 的面板中位 F1 与 ≥ 10 kb 召回。

### 8.5 解读（只描述）
- **DEV 与面板方向相反。** DEV 是 T2 自己训练物种的验证染色体，T2 在那里已经很准，任何 w > 0 都让 F1 下降。面板是远缘的新物种，在最小的网格权重 0.01 下，9/10 个物种改善。
- 选出的 w\* 落在网格下端，面板上的最优权重可能更大（未测；按协议不在面板上调权）。所以本结果是"DEV 选权"口径下的上界估计，不一定是 hint 的真正上限。
- 增益集中在 RefSeq 物种和长基因上，GenBank 物种只 +0.8。

### 8.6 实际花费
| 项 | 用时 | 元 |
|---|---|---|
| CPU 冒烟（5980560 失败 828 s + 5980589 9 s，16 核） | 3.72 核时 | 0.19 |
| GPU 冒烟（5980590，261 s） | 0.073 卡时 | 0.17 |
| CPU 正式（11 个作业，合计 9,492 s × 16 核） | 42.19 核时 | 2.11 |
| GPU 正式（5988450，5,514 s） | 1.532 卡时 | 3.68 |
| **合计** | | **≈ 6.15 元**（正式 5.79 元；报价 16.5 元，最坏 27 元） |

单价：LiuLiHe 0.05 元/核时，ChaoBaiHe 2.4 元/卡时（按 sacct ElapsedRaw）。
