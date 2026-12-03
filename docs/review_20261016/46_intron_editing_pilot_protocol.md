# 46 内含子反事实编辑先导实验：协议（§1–§4 在运行任何工具之前写定）

日期：2026-12-01。代码 `experiments/INTRON-EDIT/{scripts,results}`；ont 上同名目录，输出 `~/coding-rna/outputs/INTRON-EDIT/`。协议写定时只用 ont 与本地 Mac；2026-12-02 用户明确同意后，Tiberius（zizania、dryas）、Carbon-A、T2、ANNEVO、Vipsania ft 改在 Baobab 上运行（见 §5.2，预算 ≤ 1,500 credits），CAU、Modal 不用。不训练任何模型，不触发任何阈值变更。

## 1. 问题

报告 43 的分层显示：最长内含子 ≥ 20 kb 的参考基因召回，Helixer 5.3%、Vipsania pre 2.8% / ft 8.0%、Tiberius 29.1%、ANNEVO 31.7%、Carbon-A 40.0%；我们的 T2 在最长内含子 ≥ 8 kb 近乎 0。但长内含子基因同时更长、外显子更多、物种更难，分层只给相关性。本实验用反事实序列编辑检验因果：编码序列与剪接邻域保持不变、只改被编辑内含子的长度时，工具的完整基因结构召回是否跟着变。

## 2. 设计

**物种**（4 个）：hakea_prostrata、akebia_trifoliata、zizania_latifolia、dryas_octopetala（短内含子对照）。参考 = ont `outputs/PANEL-P6/_refcache/ref_<contig>.pkl` 的 `refs`（报告 43 同口径：M26 CDS-assessable 主转录本）；序列 = `outputs/PANEL-P6/genomes/<species>.nuclear.fa`（软屏蔽；Vipsania 用原大小写，其余工具上大写）。坐标约定：参考与预测的 CDS 链均为 0-based 半开 [a, b)（已用起始密码子 ATG、终止密码子、无内部终止、CDS 长度 mod 3 = 0 在全部 480 个样本上核对）。

**L 集（缩短，测 rescue）**，每物种随机（`random.Random('0|<species>|L')` 对全部参考洗牌，按序取满 60）：
- ≥ 2 个 CDS 外显子；最长内含子（CDS 外显子间隔，并列取先者）6,000–20,000 bp；该内含子内部在两条链上都没有任何参考 CDS（参考 + 同位异构体的全部 CDS 的并集）；
- 基因（CDS 跨度）± 20 kb 窗口完全落在 contig 内且无 N（任何非 ACGT）；
- 附加可行性条件（与工具无关，计算在任何工具之前）：存在可用的 sham 删除位点（见下），存在可用的 swap 来源；被拒数量记入 `manifest.json` 的 `stats`；
- 不同样本窗口互不重叠（L 与 S 之间、同一 contig 上）。

**S 集（延长，测诱导失败）**：每物种以 `random.Random('0|<species>|S')` 同样方式取 60 个：2–6 个 CDS 外显子，所有内含子 < 1,500 bp（并 ≥ 20 bp 以排除标注异常），被编辑内含子（外显子链中间那个，第 (n_int−1)//2 个，从 0 计）内部无任何参考 CDS，窗口条件同上。

**窗口**：CDS 跨度 ± 20,000 bp；每个条件一条独立 FASTA 记录（名 `<species>_<L|S><idx>_<condition>`，原坐标映射保存在 `manifest.json` 的 `pieces`）。

**条件**（被编辑内含子长度 L0，区间均为 0-based 半开）：

| 集 | 条件 | 操作 |
|---|---|---|
| L | WT | 原序列 |
| L | short_2k | 删去内含子中段，两端各保留 1,000 bp（内含子长 2,000） |
| L | short_4k | 两端各保留 2,000 bp（内含子长 4,000） |
| L | sham_del | 在基因转录上游侧翼（负链即基因组右侧）距 CDS 跨度 ≥ 2 kb 处删去 L0−2,000 bp（与 short_2k 等长）；位置从距基因 2 kb 处起以 500 bp 步长向外扫描，取第一个不与任何参考 CDS 重叠的位置；上游放不下则取下游 |
| L | swap | 内含子中段（两端各保留 1,000 bp）换成等长（L0−2,000 bp）的、同物种另一基因某个 ≥ 6 kb 内含子的中段（该内含子去两端各 1 kb，内部无参考 CDS、无 N，不与本样本窗口重叠；起点在中段内随机） |
| S | WT | 原序列 |
| S | ext_4k / ext_8k / ext_16k | 在被编辑内含子正中插入填充，使其长度恰为 4,000 / 8,000 / 16,000 bp（填充长度 T−L0，三者是同一填充序列的前缀） |
| S | sham_ins_8k | 与 ext_8k 完全相同的填充（长 8,000−L0），插到上游侧翼距 CDS 跨度 ≥ 2 kb、且 ±100 bp 内无参考 CDS 的位置（扫描规则同 sham_del） |
| S | ext_8k_shuf | ext_8k 的填充做保持二核苷酸频率的打乱（Altschul–Erikson 随机欧拉路径，种子由样本确定；软屏蔽位置保持不变） |

填充 / 替换来源：同物种其他参考基因（基因 ID 不同）的 ≥ 6 kb 内含子，内部无参考 CDS、去两端各 1 kb 后的中段无 N。每个样本用互不相同的来源（seed 固定；来源用尽时才重用，重用已标记）。**协议细化**：ext_16k 需要 ≥ 16 kb 的填充，而 dryas_octopetala 仅有 5 个 ≥ 18 kb 的内含子，故统一规则为：填充 = 依次取不同来源内含子的中段并连接，直至长度够 16,000 − L0（来源可有 1–4 个）；所有来源坐标记入 manifest。

**坐标映射**：编辑只发生在被编辑内含子或侧翼内，故所有 CDS 外显子保持逐碱基不变（已在全部 2,640 条记录上核对）。预测的 CDS 外显子边界由 `pieces` 映回原 contig 坐标；任何边界落在插入 / 替换的碱基上则该链不能命中。

## 3. 指标与统计

- **命中**：预测基因主转录本（`m30_score.load_gff_chains` 同款读取，CDS ≥ 96 bp 规则）映回后的精确 CDS 链 = 目标参考链。每个样本一次二元结果。
- **被编辑 junction 精确召回**：某预测基因主转录本中存在相邻两个 CDS 外显子，映回后的前一外显子终点 = 参考的被编辑内含子供体端、后一外显子起点 = 受体端。
- **基因拆分**：映回坐标后与目标参考 CDS 跨度同链重叠的预测基因数（取其平均数与 ≥ 2 的比例）。
- **主要量**：L 集 rescue = P(hit | short_2k) − P(hit | WT)，对照 sham_del、swap；S 集 induced failure = P(hit | WT) − P(hit | ext_8k)，对照 sham_ins_8k；完整剂量曲线（WT、ext_4k、ext_8k、ext_16k；WT、short_4k、short_2k）。
- **统计**：对样本做成对 bootstrap，2,000 次，`numpy.random.default_rng(0)`；合并结果在物种内重抽样（每物种 60 个样本，层间固定）；报告 95% 百分位 CI。分物种与合并两种。
- **预写判据 G1**（只描述，不触发训练）：某工具"内含子长度对完整结构有因果影响" = (a) S 集 ext_8k 诱导失败比 sham_ins_8k 多 ≥ 10 个百分点（即 P(hit | sham_ins_8k) − P(hit | ext_8k) ≥ 10 pp）且合并 bootstrap CI 下界 > 0；或 (b) L 集 short_2k 的 rescue 比 sham_del 与 swap 都多 ≥ 10 个百分点（P(hit | short_2k) − P(hit | sham_del) 与 P(hit | short_2k) − P(hit | swap) 均 ≥ 10 pp，且两个差的 CI 下界均 > 0）。合并样本判读，分物种只作描述。
- **窗口一致性**：WT 窗口内命中率与该工具全基因组预测（面板 `runs/<tool>/<species>/<contig>/prediction/full_grammar.gff3`；T2 用 `outputs/M34-NTV2-SCALEUP/panel/T2`）在同一批参考上的命中率之差；> 5 个百分点时注明。

## 4. 工具、命令与算力

- 工具优先级：Helixer、Vipsania ft、Tiberius、Carbon-A 未过滤、T2，ANNEVO 若时间允许。命令、版本、模型、参数与面板运行相同：`experiments/PANEL-P6/scripts/p6_native.sh`（Helixer 0.3.7 land_plant_v0.3_a_0080，Tiberius 2.0.8 angiosperms，ANNEVO v2.3.3 Magnoliopsida）、`p6_carbona.sh`（Carbon-A-1.2B，sdpa，batch 4，post_processing numba，不做置信度过滤）、`p6_vipsania.sh`（模型 j9m0cdmk，`--finetune`，finetune_B 随空闲显存取 2 或 1）、T2 = M34 pc2 后端 `model_002304.pt`、argmax 解码（`m34_infer.py` 经面板同款注册包装，窗口序列注册到 M29 助手中）。转换与读取复用 `p6_score.py` 的 `V.convert`（M38 `vip_score.convert`）与 `M29.load_txs`。
- Vipsania ft 的微调（自监督掩码语言模型）在每个物种的编辑 FASTA 上进行（含全部条件）；这与面板在整基因组上微调不同，是本实验的一个已知差异。
- GPU 规则：沿用 `p6_lib.sh` 的 TE 优先闸门（TE_GPU_CLAIM 有内容、有 TE 的 GPU 进程、TE 静默期 30 min 均不跑）；一次只跑一个工具；`nice -n 10`；本实验自己的 CPU 核用 1,3,5,7,9,11,13,15（避开 M39 的 2,4,6,10,12,14,16–24 与 Carbon-A 历史上出现段错误的 0、8），CPU 后处理用 25–31；与 M39 训练并行时 `P6_SHARE_WITH_CODING_RNA=1`，空闲显存需 ≥ 各工具 `NEED`（面板值）。
- 先做整条流程冒烟：1 物种 × 3 样本 × 2 条件 × 1 工具，WT 窗口命中应与全基因组预测在这些参考上基本一致。冒烟不计入结果。

## 5. 结果（六个工具全部完成；数据 ont `outputs/INTRON-EDIT/`，行表 `experiments/INTRON-EDIT/results/rows_<tool>_<species>.tsv`，统计 `ie_stats*.json`）

### 5.0 实施核对（在任何工具结果之前完成）
- 4 物种 × （L 60 + S 60）= 480 样本、2,640 条记录；全部样本核对：起始 / 终止密码子、无内部终止、CDS mod 3；每个条件下 CDS 序列逐碱基不变、被编辑内含子长度恰为目标值、坐标映射往返无误（`verify_windows.py` 全零）。
- 冒烟（hakea，3+3 样本 × 2 条件，Helixer 与 T2）：T2 的 WT 窗口命中与全基因组预测 6/6 一致；Helixer 见下述窗口缺陷。
- 协议细化（已写入 §2）：ext 填充可由多个来源连接。样本抽取的附加可行性拒绝数见各物种 `manifest.json` 的 `stats`。

### 5.1 Helixer（已完成）
**窗口一致性缺陷（须注明）**：全部 480 个 WT 窗口命中 20.0%，同一批参考的全基因组预测命中 42.3%，差 −22.3 点（> 5）。按参考链方向拆分：+ 链窗口 / 全基因组命中 L 25.0 / 24.2%、S 53.3 / 58.3%（差 +0.8、−5.0 点）；− 链窗口命中为 0（L 0.0 / 31.2%，S 0.0 / 55.8%）。原始 GFF 核对：短于 `--subsequence-length 64152` 的记录里 Helixer 不输出 − 链基因（例：S008_WT 只有一个 + 链基因）。这是工具在短序列上的行为，不是转换或映射错误（T2 同批窗口无此问题）。因此 Helixer 的主分析（全部样本，按 §3 预写）受 − 链全失败稀释；另做**事后敏感性分析：只用 + 链参考**（+ 链窗口一致性良好；该分析在看到窗口缺陷后加入，不在 §3 预写范围内，只作补充）。

命中率（%，S 集，n = 240 全部 / 120 仅 + 链）：

| 样本 | WT | ext_4k | ext_8k | ext_16k | sham_ins_8k | ext_8k_shuf |
|---|---|---|---|---|---|---|
| 全部 | 26.7 | 14.2 | 12.9 | 7.1 | 27.1 | 13.8 |
| 仅 + 链 | 53.3 | 28.3 | 25.8 | 14.2 | 54.2 | 27.5 |

L 集（n = 240 / 120）：

| 样本 | WT | short_2k | short_4k | sham_del | swap |
|---|---|---|---|---|---|
| 全部 | 13.3 | 15.0 | 13.8 | 13.8 | 11.2 |
| 仅 + 链 | 25.0 | 27.3 | 25.8 | 25.8 | 21.1 |

对比（百分点，95% bootstrap CI）：S 集 P(sham_ins_8k)−P(ext_8k)：全部 +14.2 [10.0, 18.8]；仅 + 链 +28.3 [20.0, 36.7]；诱导失败 ext_8k：全部 13.7 [9.6, 18.3]，仅 + 链 27.5 [19.2, 35.8]；sham_ins_8k 诱导失败 ≈ 0。ext_8k 与 ext_8k_shuf 无差别（+0.8 [−2.1, 3.8]），失败与填充序列内容无关、只与内含子长度有关。L 集 short_2k − sham_del：全部 +1.2 [−1.7, 4.6]，仅 + 链 +1.6 [−3.9, 7.0]；short_2k − swap：全部 +3.7 [0.8, 6.7]，仅 + 链 +6.2 [0.8, 11.7]；rescue_short2k：+1.7 [−0.8, 4.6]。
被编辑 junction 精确召回（全部）：S 集 WT 39.6、ext_4k 20.0、ext_8k 17.5、ext_16k 9.6、sham 39.2；L 集 WT 35.0、short_2k 36.7、sham_del 31.7、swap 29.6。拆分（预测基因数 ≥ 2 的比例）：S 集 WT 0.8%、ext_8k 10.8%、ext_16k 14.2%、sham 5.8%。

**G1（Helixer）**：S 条件（≥ 10 点且 CI 下界 > 0）满足（全部与仅 + 链均是）；L 条件不满足（short_2k 对 sham_del 的差 < 10 点）。因此 G1 满足，来源为"延长导致失败"；"缩短挽救"在 Helixer 上未见。

### 5.2 执行方式变更与实施记录（2026-12-02/03：其余工具改在 Baobab 上运行）
ont 上 Tiberius zizania 自 12-01 19:25 起被他人 GPU 进程（pid 4045400，约 15.9 GB，非 TE）卡住满 24 h；用户 2026-12-02 明确同意用 Baobab 推进。**ont 队列（`ie_queue.sh`，pid 3975228/3975230/4021751）已在 Baobab 冒烟与 Tiberius 等价性核对通过后停止**（`queue.log` 有记录）。本节以后的原始输出来自 Baobab，评分（`ie_score.py`、`ie_stats.py`、`ie_junction.py`）仍在 ont CPU 上做，与 Helixer 同一套代码。
- **输入**：Baobab 上的 `windows/<物种>/{records.fa,records.upper.fa,manifest.json}` 与 ont 逐字节相同（12 个文件 md5 全部一致）。
- **工具与模型**：Tiberius SIF、Helixer SIF、权重、ANNEVO 脚本与权重、Tiberius runtime 在 Baobab 的 M28 原生基线资产里，与 `PANEL-P6/results/assets.sha256` 的 41 行全部 sha256 一致（Slurm 作业 14732577）。Carbon-A 1.2B 权重 blob 同名（sha256 即文件名）、配置文件 md5 与 ont 一致。Vipsania 模型 j9m0cdmk 校验文件通过。ANNEVO / T2 / Vipsania 的 Python 环境由 ont `~/envs/{annevo_p6,plantcad2,generanno,m29_extra,m32_extra,vipsania_m38}` 原样复制到 Baobab `~/envs`（uv venv，解释器指向复制的同版本 CPython 3.10.19 / 3.11.15；vipsania_m38 在 ont 用系统 python 3.12.12，Baobab 用 conda 3.12.16，补丁版本不同，TensorFlow 2.19.1 与 pip 自带 CUDA 库不变）。T2 的 `model_002304.pt` 复制自 ont，md5 与面板 `model_T2.json` 一致（脚本核对）。代码在 Baobab `~/ie_root/coding-rna-reorg`（与 ont 同布局；不能放在以 `~/coding-rna` 开头的路径下，否则 M29 的 `repoint()` 会误改写路径）；Baobab 原有 `~/coding-rna` 的 git 工作树未改动（只新增了 `outputs/INTRON-EDIT*`、`refs/carbon-a-local` 等未跟踪内容）。驱动脚本 `experiments/INTRON-EDIT/baobab/{ie_bb.sh,submit.sh,finish_tool.sh}`；`ie_t2_infer.py` 的 M34 脚本路径改为相对本文件（ont 上结果相同）。
- **与 ont 命令的差异（已全部列出）**：(1) 无 TE 闸门、taskset、guard，由 Slurm 分配卡与核；线程数取分配的 4 核（Tiberius `OMP_NUM_THREADS`/`TF_NUM_INTRAOP_THREADS`、ANNEVO `-t/--num_workers`、T2 `--decode-workers` 均为 4；不影响结果）。(2) GPU 为 Ampere 24–40 GB 卡（RTX 3090、RTX A5000、A100-40GB；ont 为 RTX 4090），各作业用卡见 5.7。(3) **Carbon-A 后处理加 `--min_record_length 0`**：`post_processing.py` 默认丢弃短于 100,000 bp 的记录，窗口只有 40–60 kb，冒烟得到 0 个基因；这是为适配窗口长度必须做的唯一改动，不改变逐记录的 Viterbi 解码；ont 的 `ie_run.sh` 没有此参数，会得到同样的 0 基因（已作废）。其余命令、批大小（Tiberius 4、ANNEVO 32、Carbon-A 4）、Vipsania `--finetune`（`finetune_B` 随空闲显存取 2 或 1）不变。
- **冒烟（hakea，12 样本 × WT + 编辑条件 = 24 记录，每工具一次）**：Tiberius、ANNEVO、Carbon-A、T2 输出合法 GFF 并可被 `ie_score.py` 读取；Vipsania 因 ft 的一个 epoch 在窗口输入上也需约 40 min（固定步数 6,400 步，见 5.7），25 min 冒烟 TIMEOUT，改用 pre 模式（不微调）冒烟得到 75 个基因的合法 GFF。WT 命中（12 个 WT 窗口）：Tiberius 9（全基因组 9）、ANNEVO 9（8）、Carbon-A 9（8）、T2 7（6）。
- **Tiberius 与 ont 等价性（hakea 24 条冒烟记录，Baobab 3090 对 ont 4090 的完整运行 GFF）**：转录本 CDS 链 Baobab 94、ont 96，完全相同 93；Baobab 独有 1（一个外显子边界偏移），ont 独有 3（两个边缘基因）。不是逐比特相同，差异在 3 / 96 个转录本，符合不同 GPU 架构的数值差异；采用。T2 冒烟与 ont 冒烟 12 条记录的 CDS 坐标逐行相同（仅打分浮点列不同）。

### 5.3 Tiberius（4 物种；hakea、akebia 在 ont 4090，zizania、dryas 在 Baobab A5000）
窗口一致性：WT 窗口命中 56.3%，全基因组 53.5%，差 +2.7 点（≤ 5）。命中率（%，全部样本，每集 n = 240；列 1–6：S 集依次为 WT / ext_4k / ext_8k / ext_16k / sham_ins_8k / ext_8k_shuf，L 集依次为 WT / short_2k / short_4k / sham_del / swap；5.4–5.6 同）：

| 集 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| S | 62.5 | 42.9 | 38.8 | 31.7 | 61.3 | 41.7 |
| L | 50.0 | 53.3 | 53.8 | 48.8 | 43.8 | — |

对比（百分点，95% CI）：S 集 sham_ins_8k − ext_8k = +22.5 [17.5, 27.9]；ext_8k 与 ext_8k_shuf 差 2.9 [−2.5, 8.7]。L 集 short_2k − sham_del = +4.6 [1.3, 7.9]，short_2k − swap = +9.6 [5.0, 14.2]。被编辑 junction 命中（全部样本）：S WT 75.8、ext_8k 43.8、sham 75.4；L WT 64.6、short_2k 68.3、sham_del 64.6、swap 58.3。**G1：满足，来源 S 条件**；L 条件不满足（对 sham_del 仅 +4.6）。

### 5.4 Carbon-A 未过滤（4 物种，Baobab A5000；`--min_record_length 0`）
窗口一致性：WT 61.5%，全基因组 59.4%，差 +2.1 点。命中率（%，n = 240；列顺序同 5.3）：

| 集 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| S | 63.3 | 54.2 | 49.6 | 43.3 | 62.1 | 55.8 |
| L | 59.6 | 60.4 | 60.8 | 58.8 | 57.5 | — |

S 集 sham_ins_8k − ext_8k = +12.5 [8.3, 17.1]（ext_8k_shuf 比 ext_8k 高 6.2 [1.3, 11.2]：填充序列有少量影响）；L 集 short_2k − sham_del = +1.7 [−0.8, 4.6]，short_2k − swap = +2.9 [−0.4, 6.2]。junction（全部）：S WT 73.3 → ext_8k 57.9、sham 73.8；L WT 74.2、short_2k 75.4、sham_del 74.2、swap 72.1。**G1：满足，来源 S 条件**（延长造成的下降是已评工具中最小的）；L 条件不满足。

### 5.5 T2（M34 pc2 model_002304，4 物种，Baobab 3090）
窗口一致性：WT 窗口 34.4%，全基因组 33.3%，差 +1.0 点。命中率（%，n = 240）：

| 集 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| S | 61.7 | 23.3 | 0.8 | 0.0 | 61.3 | 4.2 |
| L | 7.1 | 40.8 | 26.7 | 7.1 | 0.8 | — |

S 集 sham_ins_8k − ext_8k = +60.4 [54.6, 66.7]；L 集 short_2k − sham_del = +33.8 [27.9, 39.6]，short_2k − swap = +40.0 [33.8, 46.2]；rescue_short2k = +33.8 [27.9, 40.0]，rescue_short4k = +19.6 [14.6, 25.0]，sham_del 为 0.0。junction：S WT 75.0 → ext_8k 0.8、ext_16k 0.0、sham 74.6；L WT 7.9、short_2k 72.9、short_4k 42.5、sham_del 8.3、swap 2.1。拆分（≥ 2 个预测基因的比例）：L WT 43.3% → short_2k 17.5%。**G1：满足，且 S 与 L 两个条件均满足**。T2 是唯一"缩短可挽救"的工具，且 rescue 随内含子长度呈剂量关系（2 kb 优于 4 kb）；延长到 8 kb 几乎完全失败。

### 5.6 ANNEVO（4 物种，Baobab 3090）
窗口一致性：WT 窗口 59.4%，全基因组 60.4%，差 −1.0 点。命中率（%，n = 240）：

| 集 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| S | 64.2 | 51.7 | 45.8 | 10.0 | 64.6 | 52.5 |
| L | 54.6 | 58.8 | 57.5 | 58.3 | 50.8 | — |

S 集 sham_ins_8k − ext_8k = +18.8 [13.8, 24.2]；ext_16k 命中骤降到 10.0（拆分 27.5%），而 ext_8k 仅降 18.3 点：8–16 kb 之间存在突变（可能与 ANNEVO 的内含子长度上限有关，未做机理核对）。L 集 short_2k − sham_del = +0.4 [−2.9, 4.2]，short_2k − swap = +7.9 [3.8, 12.1]。junction：S WT 78.3 → ext_8k 56.2、ext_16k 10.8；L WT 69.2、short_2k 75.4、sham_del 72.1、swap 63.7。**G1：满足，来源 S 条件**；L 条件不满足。

### 5.7a Vipsania ft（4 物种，Baobab，2026-12-03 完成）
- 作业 14737943 / 14737944 / 14737945 / 14737946 全部 COMPLETED（4.0 / 6.8 / 7.3 / 7.0 h，billing 16/h，合计约 402 credits）。窗口一致性差 −2.1 点（≤ 5）。
- 整链命中（%，全部样本）：S 集 WT 57.5 / ext_4k 46.2 / ext_8k 43.3 / ext_16k 25.0 / sham_ins_8k 57.9 / ext_8k_shuf 46.2；L 集 WT 46.2 / short_2k 50.8 / short_4k 49.2 / sham_del 45.4 / swap 46.7。
- 目标 junction 命中（%）：S 集 WT 72.1 / ext_8k 54.6 / sham_ins_8k 71.7 / ext_16k 30.4；L 集 short_2k 75.8 / sham_del 69.5。
- **G1：满足**（S 条件：sham_ins_8k − ext_8k 整链 +14.6 点，CI 下界 > 0；L 条件不满足，short_2k − sham_del 的 junction 净 rescue +6.2 [2.3, 10.9]）。与 Tiberius、Carbon-A、ANNEVO、Helixer 相同：延长诱导失败，缩短天然长内含子不挽救。

### 5.7 Vipsania ft 运行说明与 Baobab 作业记录
- Vipsania ft 的 `--finetune` 在窗口输入上一个 epoch 也是 6,400 步（约 2,373 s，3090 上约 371 ms/步），10 个 epoch ≈ 6.6 h/物种（与 ont 面板一致：dryas 全基因组 12,278 s 的主要部分也是固定步数的微调，与输入大小无关）。4 物种串行 ≈ 27 h，超过 24 h 单作业上限，也超过 shared 分区 12 h 上限，所以每物种一个作业（共 4 个，同一脚本同一参数，并行），而不是一个串行作业。作业 14737943（hakea）、14737944（akebia）、14737945（zizania）、14737946（dryas），请求 10 h；完成后在 Mac 上运行 `bash experiments/INTRON-EDIT/baobab/finish_tool.sh Vipsania_ft` 拷回 ont 并打分（含 junction），再运行 `ie_stats.py --tools Helixer,Tiberius,CarbonA_unf,T2,ANNEVO,Vipsania_ft` 并补本节。第一个串行作业 14733963（2.1 h）为改并行而取消，未使用其输出。
- 作业与实际 credits（billing × 小时；4 CPU，内存按冒烟与 ont MaxRSS 申请）：

| 作业 | 工具 | 物种 | 卡 | 运行 | billing/h | credits |
|---|---|---|---|---|---|---|
| 14733954 | Tiberius | zizania, dryas | A5000 | 22 min 35 s | 16 | 6.0 |
| 14733955 | ANNEVO | 4 | 3090 | 4 min 57 s | 13 | 1.1 |
| 14734755 | Carbon-A 未过滤 | 4 | A5000 | 3 h 32 min 50 s | 13 | 46.1 |
| 14733957 | T2 | 4 | 3090 | 2 h 31 min 17 s | 15 | 37.9 |
| 14733956（取消，4 h 限时太紧，重提） | Carbon-A | — | A100-40G | 22 min | 13 | 4.8 |
| 14733963（取消，改并行） | Vipsania ft | — | 3090 | 2 h 06 min | 16 | 33.8 |
| 冒烟与核对（14732577、14732857–61、14733695–97） | — | — | 3090 | 合计约 35 min | — | 约 9.3 |

已用约 139 credits（不含 Vipsania 的 4 个并行作业；它们按 16/h × 约 7–8 h ≈ 450–520 credits，请求上限 10 h 时 640），总预算 ≤ 1,500 满足。

## 6. 被编辑 junction 层面的重评（事后分析，结果出来前写定读法）

动机：§5.1 中 L 集"缩短不挽救"用的是整条 CDS 链精确命中。若缩短其实恢复了被编辑的那个 junction，但基因的其他部分仍错，整链就不会命中，那么"缩短不挽救"可能只是评价层级造成的表象。本节在看到任何 junction 层面的转换表之前，写定定义、统计与读法。这是事后分析（在 §5.1 结果之后增加），不属于 §3 预写范围；代码 `experiments/INTRON-EDIT/scripts/ie_junction.py`，结果 `results/ie_junction.json`、`results/ie_junction_tables.md`。只用 Helixer（Tiberius 尚未打分）。

**6.1 每个样本 × 条件的判定**（预测基因 = §3 同款读取，主转录本，CDS ≥ 96 bp，映回原坐标，必须与参考同链）：
- `tj`：目标 junction 精确命中 = 某预测转录本中存在相邻两个 CDS 外显子，映回后前一外显子终点 = 参考被编辑内含子的左端（基因组坐标上较小的一端）、后一外显子起点 = 右端；两端都须是原碱基。
- `left`、`right`：左端（外显子 k 的终点）、右端（外显子 k+1 的起点）各自是否被某个同链预测 CDS 外显子的边界命中（任一预测 CDS 外显子的对应边界映回后相等，不要求配对）。负链参考上左端对应生物学受体、右端对应供体，表中按基因组左右端报告，不换名。
- `other_hit / other_n`：参考其余（未编辑）junction 中被某同链预测转录本以相邻外显子精确恢复的个数，及其总数。
- `ngenes`：映回后与目标参考 CDS 跨度同链重叠的预测基因数（与 §3 一致）。
- `hit`：整链精确命中（与 §5.1 行表一致，用作交叉核对）。

**6.2 配对转换表与统计**：对每个对比条件，按样本配对 WT → 条件，目标 junction 分四类：错→对（rescue）、对→对、对→错（引入错误）、错→错。L 集条件 short_2k、short_4k、sham_del、swap；S 集条件 ext_4k、ext_8k、ext_16k、sham_ins_8k、ext_8k_shuf。报告各类占全部样本的比例，以及净 rescue = P(tj | 条件) − P(tj | WT) = 错→对 − 对→错（占全部样本比例），均配以样本配对 bootstrap 95% CI（2,000 次，`numpy.random.default_rng(0)`，物种内重抽样，物种间固定，与 §3 同）。对比量（short_2k 与 sham_del 的净 rescue 之差）用同一套重抽样索引计算。**主分析只用 + 链参考**（§5.1：Helixer 在短于 64,152 bp 的输入中不输出 − 链基因）；全部样本同时报告，作描述。

**6.3 预写读法**（以 + 链主分析判读；全部样本只作参照）：
- 若 L 集 short_2k 的目标 junction 净 rescue 比 sham_del 的净 rescue 高 ≥ 10 个百分点，且该差的 bootstrap 95% CI 下界 > 0，则判"缩短不挽救"是评价层级的表象（缩短恢复了被编辑的 junction，整链被其他错误掩盖）；
- 否则判缩短确实没有恢复长 junction，§5.1 的 L 集结论成立。
- 另报 L 集 WT 中"目标 junction 已对、但整链仍错"的比例（占 WT 中 tj = 1 的样本），即天然长基因其余部分的错误负担。

**6.4 输入长度核对**：ext_8k 与 sham_ins_8k 的填充长度都是 8,000 − L0，输入总长度应逐样本相同；列出 S 集 WT、ext_8k、sham_ins_8k 记录长度的分布（最小、四分位、最大），以及各自有多少记录长于 Helixer 子序列长度 64,152 bp（= 64,152 时不算跨过，另列等于的个数）。

**6.5 结果（Helixer，2026-12-02；全表见 `results/ie_junction_tables.md`，每记录行 `results/junction_rows_Helixer.tsv`；tj / 整链 hit / ngenes / npred 与 §5.1 行表逐记录核对一致，2,640/2,640）**。注：L 集 + 链参考实为 128 个（§5.1 表头写 120 有误，命中率 25.0% = 32/128 不受影响），S 集 + 链为 120 个。

- **L 集（+ 链，n = 128），目标 junction 命中率**：WT 60.2%、short_2k 66.4%、short_4k 65.6%、sham_del 57.8%、swap 50.8%（整链：25.0 / 27.3 / 25.8 / 25.8 / 21.1）。junction 层面基线远高于整链，说明天然长内含子基因的 junction 多数本来就对。
- **配对转换（占全部样本 %，错→对 / 对→错 / 净）**：short_2k 9.4 [4.7, 14.8] / 3.1 [0.8, 6.2] / +6.2 [0.8, 12.5]；short_4k 7.8 / 2.3 / +5.5 [0.8, 10.9]；sham_del 2.3 [0.0, 5.5] / 4.7 [1.6, 8.6] / −2.3 [−7.0, 2.3]；swap 8.6 / 18.0 / −9.4 [−18.0, −0.8]。WT 目标 junction 错的 51 个样本里，short_2k 挽救 12 个（23.5%）、sham_del 3 个（5.9%）。
- **读法判据**：short_2k 净 rescue − sham_del 净 rescue = +8.6 [2.3, 14.8] pp（+ 链主分析）；点估计 < 10 pp，**判据不满足**（全部样本 +5.0 [1.7, 8.8]）。按预写读法，结论是"缩短没有在 ≥ 10 pp 的幅度上恢复长 junction"。但须如实写明：CI 下界 > 0，缩短确有小幅 junction 层面的恢复（净约 +6 pp，对 sham 约 +9 pp），只是远小于 S 集延长造成的损失（ext_8k 净 −44.2 [−52.5, −35.8]；sham_ins_8k −0.8），也不足以带动整链（整链 +2.3 pp）。这是效应方向一致的弱证据，样本量（51 个可挽救）不足以把幅度定死，不改写预写判据。
- **整链被 junction 之外的错误拖住**：L 集 WT 中目标 junction 已对的 77 个（+ 链）里 45 个整链仍错（58.4% [47.6, 69.3]；全部样本 52/84 = 61.9%）。这是天然长基因其余部分的错误负担，也解释了为什么 junction 层面 +6 pp 只换来整链 +2 pp。
- **S 集（+ 链，n = 120）**：目标 junction WT 79.2% → ext_4k 40.0、ext_8k 35.0、ext_16k 19.2，sham_ins_8k 78.3、ext_8k_shuf 37.5；ext_8k 净 −44.2，对→错 45.0%，错→对 0.8%；sham − ext_8k = +43.3 [34.2, 51.7]。延长引起的是被编辑 junction 本身的丢失（左 / 右端各自命中也同步下降），junction 层面的结论与整链层面一致，不是评价层级造成。ext_8k 的 ≥ 2 预测基因比例 13.3%（WT 0.8%）：丢失伴随基因被拆开。
- **输入长度核对**：S 集 ext_8k 与 sham_ins_8k 记录长度逐样本相同（240/240，最大差 0），ext_8k_shuf 亦同；S 集 WT 40,288–45,541 bp（中位 41,796），ext_8k / sham 48,168–53,054（中位 49,417），ext_16k 最长 61,054；**S 集全部条件均 ≤ 64,152，无一跨过**。L 集 WT 与 swap 有 39/240 条 > 64,152（最长 143,603），short_2k 与 sham_del 12/240，short_4k 17/240，没有恰等于 64,152 的。含义：S 集的失败不是输入长度跨过 Helixer 子序列长度造成的（sham 与 ext 等长且结果相反）；L 集缩短会使部分记录从 > 64,152 降到 ≤ 64,152，Helixer 的滑窗处理不同，这是 L 集缩短与 sham_del 对照共有而 WT 没有的因素（sham_del 与 short_2k 等长，所以对照已吸收）。
- 局限：仅 Helixer；事后分析；其余 junction 的恢复率不随条件变（L 82.9→83.2% vs sham 82.8%），说明编辑只影响被编辑的那个 junction。

**6.6 其余工具的 junction 层结果（2026-12-03；同一代码 `ie_junction.py TOOL`，读法与 6.3 相同；全表 `results/ie_junction_tables_<TOOL>.md`，`ie_junction_<TOOL>.json`，每记录行 `junction_rows_<TOOL>.tsv`；Vipsania ft 待补）**。主分析仅 + 链参考（L 集 n = 128，S 集 n = 120）。目标 junction 命中率 %（L：WT / short_2k / short_4k / sham_del / swap；S：WT / ext_4k / ext_8k / ext_16k / sham_ins_8k / ext_8k_shuf）：

| 工具 | L 集 | S 集 |
|---|---|---|
| Helixer | 60.2 / 66.4 / 65.6 / 57.8 / 50.8 | 79.2 / 40.0 / 35.0 / 19.2 / 78.3 / 37.5 |
| Tiberius | 68.0 / 69.5 / 71.9 / 67.2 / 60.2 | 75.8 / 42.5 / 44.2 / 30.8 / 75.0 / 42.5 |
| Carbon-A 未过滤 | 76.6 / 76.6 / 77.3 / 76.6 / 75.8 | 73.3 / 55.8 / 56.7 / 45.0 / 73.3 / 61.7 |
| T2 | 5.5 / 75.0 / 46.1 / 6.2 / 3.1 | 75.8 / 25.8 / 0.8 / 0.0 / 74.2 / 5.0 |
| ANNEVO | 72.7 / 78.1 / 76.6 / 76.6 / 69.5 | 80.0 / 60.8 / 58.3 / 9.2 / 80.0 / 61.7 |

净 rescue（占全部样本 %，short_2k；sham_del），及 6.3 判据"short_2k 净 rescue − sham_del 净 rescue ≥ 10 点且 CI 下界 > 0"（+ 链主分析）：

| 工具 | short_2k 净 rescue [CI] | sham_del 净 rescue | 差 [CI] | 判据 | 全部样本差 [CI] | WT 中 junction 已对但整链错 |
|---|---|---|---|---|---|---|
| Helixer | +6.2 [0.8, 12.5] | −2.3 | +8.6 [2.3, 14.8] | 不满足 | +5.0 [1.7, 8.8] | 45/77（58.4%） |
| Tiberius | +1.6 [−3.1, 7.0] | −0.8 | +2.3 [−2.3, 7.0] | 不满足 | +3.8 [0.0, 7.5] | 20/87（23.0%） |
| Carbon-A | 0.0 [−2.3, 2.3] | 0.0 | 0.0 [−2.3, 2.3] | 不满足 | +1.2 [−0.4, 2.9] | 21/98（21.4%） |
| T2 | +69.5 [62.5, 77.3] | +0.8 | +68.8 [60.9, 75.8] | **满足** | +64.6 [58.7, 70.0] | 1/7（14.3%） |
| ANNEVO | +5.5 [1.5, 10.2] | +3.9 | +1.6 [−2.3, 5.5] | 不满足 | +3.3 [0.4, 6.2] | 24/93（25.8%） |

WT 目标 junction 错的样本里被 short_2k 挽救的比例（对比 sham_del）：Helixer 23.5%（5.9%），Tiberius 17.1%（9.8%），Carbon-A 3.3%（0.0%），T2 73.6%（1.7%），ANNEVO 22.9%（14.3%）。S 集 ext_8k 的目标 junction 净变化：Helixer −44.2，Tiberius −31.7，Carbon-A −16.7，T2 −75.0，ANNEVO −21.7；sham_ins_8k 均在 ±1.7 内。读法结论：只有 T2 的"缩短挽救"在 junction 与整链两个层级上都成立；其余四个工具在整链层与 junction 层都不满足，结论与 5.1 的 Helixer 一致，不是评价层级造成的表象。T2 的 WT 目标 junction 命中仅 5.5%，而 L 集 WT 整链 7.1%，说明 T2 在 6–20 kb 内含子基因上的失败就是该 junction 的失败（WT 中 junction 已对的仅 7 个）。

## 7. 延长内含子失败的机制：网络输出 vs HelixerPost 后处理（事后分析；定义与读法在任何网络输出被读取之前写定）

动机：§5–§6 显示 Helixer 0.3.7 把短内含子延长到 8 kb 后，被编辑 junction 命中 79.2% → 35.0%（+ 链，n = 120），同样 8 kb 插到侧翼则 78.3%，且与填充序列内容无关。两种机制：(A) 网络：HelixerBW 逐碱基输出在长内含子中段把 genic（= 1 − intergenic）概率降到接近 intergenic；(B) 后处理：HelixerPost 先用滑动窗口（`--window-size 100`、`--edge-threshold 0.1`、`--peak-threshold 0.8`、`--min-coding-length 60`）筛出连续 genic 候选区，中段概率低谷把候选区切断，HMM 看不到完整基因，即使网络概率仍有信号。本节不训练、不改任何冻结阈值，只读取网络输出并改 HelixerPost 参数重新后处理。代码 `experiments/INTRON-EDIT/scripts/helixer_mech.py`（及 `helixer_mech_infer.py`、`helixer_mech_job.sh`），结果 `results/helixer_mech.json`、`results/helixer_mech_tables.md`。

**7.1 网络输出的获得**：ie_run.sh 的 Helixer 运行在结束时删除了临时目录（genome h5 与 predictions h5 未保留，已核对 ont 上无 `.h5`），故重跑 HelixerBW 推理并保留 h5：同一 SIF（`Helixer-0.3.7.sif`，sha256 `b2caeb0e…5080078`）、同一模型 `land_plant_v0.3_a_0080.h5`、`--subsequence-length 64152`、overlap 默认、`--deterministic`，逻辑与 `Helixer.py` 的 fasta→h5→HybridModel 完全一致（只是不删临时目录、不在其内调用后处理）；批大小只影响吞吐。在 Baobab 单 GPU 小作业上运行（预算 ≤ 200 credits，先冒烟）。HelixerPost 为同一 SIF 内的 `/usr/local/bin/helixer_post_bin`（sha256 `fb810b7f…c28e04a`）。核对：默认参数（100 / 0.1 / 0.8 / 60）重新后处理得到的 GFF 与 §5 保存的原始 `prediction.gff3` 在这批记录上比较（基因行逐条一致的记录比例；跨 GPU 型号的浮点差异若造成不同则如实报告，并以本次重跑的默认设置为 B 的基线，不用旧 GFF）。

**7.2 样本**：只用 + 链参考样本（Helixer 在 < 64,152 bp 输入里不输出 − 链基因，见 §5.1）。S 集 120 个（4 物种）的 WT、ext_4k、ext_8k、ext_16k、sham_ins_8k；L 集 128 个的 WT、short_2k。共 856 条记录。

**7.3 (A) 网络概率统计**。逐碱基 genic = 1 − P(intergenic)（predictions h5 第 0 类为 intergenic），按 genome h5 的 `start_ends` 把每个 chunk 的有效区间拼回记录。被编辑内含子在记录坐标中取 [记录中外显子 k 末碱基 + 1, 外显子 k+1 首碱基)（外显子逐碱基不变，故可由 `pieces` 反推）；内部区间 = 去掉两端各 200 bp。对每条记录：
- `min`、`median`：内部区间 genic 概率的最小值与中位数；
- `run01`：内部区间中 genic < 0.1 的最长连续段长度（bp）；`frac01`：内部区间中 genic < 0.1 的碱基比例；
- `valley`：`run01` ≥ 100 bp（= HelixerPost 默认窗口大小，一个窗口完全落在低谷里）；
- 近似 HelixerPost 窗口：内部区间上 100 bp 滑动窗口（步长 1）genic 均值的最小值 `wmin`，及 `wvalley` = `wmin` < 0.1（这是对 HelixerPost 内部窗口得分的近似，不是其源码复刻；(B) 的实际检验以重新后处理为准）。
内部区间为空（内含子 ≤ 400 bp，S 集 WT / sham 常见）的记录不计入该统计，并报告各条件的可计算数。为让短内含子对照也有数，另给**描述性补充变体**（同一份概率，只改去端长度为 20 bp，字段后缀 `_20`；不进入判据）。比较：ext_8k 对 sham_ins_8k（同样 8 kb、被编辑内含子保持短）；S 集 WT（短内含子）对 L 集 WT（天然长内含子，6–20 kb）与 short_2k。报告各量的均值 / 中位数 / 四分位，及 valley、wvalley 的比例，样本级成对 bootstrap（2,000 次，`default_rng(0)`，物种内重抽样）95% CI。

**7.4 (B) 只改 HelixerPost 的 edge-threshold**：edge ∈ {0.1（默认）, 0.05, 0.02, 0.01}，其余（window-size 100、peak-threshold 0.8、min-coding-length 60）不变，网络输出固定。每个设置对每个条件报告：被编辑 junction 命中 `tj`（§6.1 口径）、整链命中 `hit`、预测基因数（CDS ≥ 96 bp 的预测基因，记录内全部，均值）、`ngenes`（与目标参考 CDS 跨度同链重叠的预测基因数）与其 ≥ 2 的比例、**脱靶基因数**（记录内不与目标参考 CDS 跨度重叠、任一链的预测基因数均值；窗口内可能存在未入参考集的真基因，故只看随 edge 的变化量）、其余 junction 恢复率。对 sham_ins_8k 与 S 集 WT 同样计算，作为"是否以错误合并为代价"的对照：若降低 edge 使这些无编辑区域的 tj / hit 下降，或脱靶基因数增加，则恢复含错误合并成本。打分口径复用 `ie_score.py` / `ie_junction.py`（`M29.load_txs`、`E.map_back/map_chain`）。L 集 WT / short_2k 同样报告，作描述。

**7.5 预写读法**（均在 + 链 S 集，n = 120，以被编辑 junction `tj` 判读；基线为本次重跑的 edge = 0.1）：
- 记 gap = P(tj | sham_ins_8k, edge 0.1) − P(tj | ext_8k, edge 0.1)，恢复量 rec(e) = P(tj | ext_8k, e) − P(tj | ext_8k, 0.1)。
- **(B) 主要是后处理**：存在某个 e ∈ {0.05, 0.02, 0.01} 使 rec(e) ≥ 22 个百分点（≈ gap 的一半），且 sham_ins_8k 的 tj 命中较其 edge 0.1 下降不超过 5 个百分点。
- **(A) 主要是网络**：ext_8k 内部区间 `valley` 的比例 ≥ 70%（分母 = 可计算内部区间的 ext_8k 样本），且全部 e 下 rec(e) < 10 个百分点。
- 其余（含 10 ≤ rec < 22、或 rec ≥ 22 但 sham 下降 > 5、或 valley < 70% 且 rec < 10）判"混合 / 不确定"；`wvalley` 比例只作机制旁证，不进入判据。
- 所有差值配样本级成对 bootstrap 95% CI（2,000 次，seed 0，物种内重抽样）；CI 与点估计一并报告，判据按点估计执行。边界值（≥ 22、< 10、> 5）按字面。

**7.6 结果（2026-12-02；全表 `experiments/INTRON-EDIT/results/helixer_mech_tables.md`，数值 `helixer_mech.json`，逐记录 `helixer_mech_rows.tsv`；Baobab 作业 14733059，输出 `outputs/INTRON-EDIT-MECH/`，保留的 h5 在其 `out/<species>/tmp/` 下，sha256 见各物种 `h5.sha256`）**

- **运行与核对**：冒烟作业 14732662（8 条记录，54 s）、正式作业 14733059（856 条记录，42 min 11 s，1 GPU（A100-80G）+ 4 CPU + 12 GB，billing 16/h）；估算 ≈ 11 credits（冒烟 < 0.3），远低于 200 预算。SIF sha256 `b2caeb0ebefff60130e7c6e5cda66e902bceabfcff5fcaafd98242dab5080078`；模型 `land_plant_v0.3_a_0080.h5` sha256 `a15906dbd8d60ec8dd01eb1b905d4886c2554fbf04851adfd2242a5ceac41fdb`；`helixer_post_bin` sha256 `fb810b7f14406de2d3317b60ec0ee6c9aa3273584e5a7811e5dcbbaefc28e04a`。`Helixer.py` 内置后处理与显式 `helixer_post_bin 100 0.1 0.8 60` 的 GFF 逐字节相同。默认设置重跑与 §5 原始 GFF 比较：798/856 条记录的 gene/CDS/exon 行集完全一致，58 条不同（浮点非确定性：本次在 A100，§5 在 4090；分布 S/WT 13、L/WT 11、S/ext_4k 11、S/ext_8k 7、L/short_2k 6、S/sham 5、S/ext_16k 5，无条件偏向）；S 集 tj 重跑 WT 79.2、ext_8k 34.2（§6：35.0）、sham 78.3，与 §6 一致。B 的基线取本次重跑的 edge 0.1。
- **(B) 后处理**：edge 0.1 → 0.05 / 0.02 / 0.01，S 集 ext_8k 的 tj 命中 34.2 → 34.2 / 34.2 / 34.2（恢复量 0.0 pp，CI [0, 0]），整链 25.0 不变；ext_4k +0.8、ext_16k 0.0，S/WT +1.7 ~ +2.5（tj）、整链 +0.8；sham_ins_8k tj 与整链均不变（78.3 / 54.2）。预测基因数随 edge 降低只缓慢增加（ext_8k 每记录 +0.09 / +0.14 / +0.17 个；sham +0.03 / +0.12 / +0.14；脱靶基因数增量同量级，+0.07 ~ +0.13），几乎无错误合并代价，也几乎无恢复。L 集 WT、short_2k 的 tj 与整链完全不随 edge 变化。**判据 B 不满足**（最大恢复 0.0 < 22 pp）。
- **(A) 网络概率**（被编辑内含子内部，去两端各 200 bp，+ 链，物种内重抽样 CI）：ext_8k 内部 genic 的 min 均值 0.52（中位 0.57，Q25–Q75 0.17–0.86）、median 均值 0.61（中位 0.74）；ext_4k min 均值 0.63、ext_16k 0.36（中位 0.22）；对照 L/WT（天然 6–20 kb 内含子，中位 8.3 kb）min 均值 0.71，L/short_2k 0.83（短内含子保持 ≥ 0.96 的高值）。`valley`（最长 genic < 0.1 段 ≥ 100 bp）比例：ext_4k 10.8%、**ext_8k 18.3% [12.5, 25.8]**、ext_16k 30.8% [23.3, 39.2]、L/WT 10.9%、L/short_2k 6.2%；`wvalley`（100 bp 窗口均值 < 0.1）与之几乎相同（ext_8k 18.3%）。ext_8k 内部 genic 概率 < 0.1 的碱基比例均值 14.0%（frac01）；多数样本（run01 的 Q75 = 0）内部没有任何 < 0.1 的碱基。sham_ins_8k 与 S/WT 的被编辑内含子仍是短内含子（中位 163 bp），t200 下仅 33/120 可计算，valley 0%（t20 变体全部 120：S/WT 4.2%、sham 5.0%）。**判据 A 不满足**（valley 18.3% < 70%）。
- **判定：预写读法下"混合 / 不确定"**——既非 (B)（降低 edge-threshold 无恢复），也非 (A)（只有约 1/5 的 ext_8k 样本在内含子中段出现 ≥ 100 bp 的 genic < 0.1 低谷）。读法之外的描述：网络在延长的内含子中段确有系统性的概率下降（genic min 均值 0.52 vs sham/WT 短内含子 0.82–0.84，约 0.3 的差，且随长度递增），但多数记录下降到 0.1 以下的低谷并不存在，所以更宽松的 edge 阈值挽救不了 tj；失败更可能来自 genic 概率之外（HelixerBW 对长内含子区段把 intron 类概率改判为 CDS / UTR 等其他 genic 类，或 HelixerPost 的 HMM 对长内含子的状态转移约束），本节只用了 1 − P(intergenic)，未拆分四类，故无法区分。局限：事后分析；机制 (B) 只测了 edge-threshold（未改 window-size、peak-threshold）；wvalley 只是对 HelixerPost 窗口得分的近似；h5 已保留，拆分 intron / CDS / UTR 类概率与改其他后处理参数均为可零 GPU 的后续。

## 7.7 四类概率与失败样本分类（事后分析，零 GPU；读法在计算前写定）

动机：§7.6 的 genic = 1 − P(intergenic) 在延长内含子中段只有适度下降，且放宽 edge-threshold 无恢复。本节问：(1) HelixerBW 在被编辑内含子内部把概率给了哪一类（intron 是否被 CDS / UTR 取代）；(2) ext_8k 中目标 junction 失败的样本，Helixer 实际预测的是什么。使用 §7.6 保留的 genome / predictions h5（不再跑 GPU；概率读取在 Baobab CPU 作业内的同一 SIF 中进行，分类在 ont 上用 §7.6 的 edge 0.1 GFF）。代码 `experiments/INTRON-EDIT/scripts/helixer_mech_cls.py`，结果 `results/helixer_mech_cls.json`、`results/helixer_mech_cls_tables.md`。

**7.7.1 四类概率**：类别顺序已在 HelixerPost 源码核对（`rater.rs`：Intergenic, UTR, Coding, Intron）。区域：(i) 被编辑内含子内部（去两端各 200 bp，同 §7.3）；(ii) 填充区 = 记录中来自插入（`pieces` 中 orig_start = −1）的全部碱基，仅 ext_4k / ext_8k / ext_16k（位于内含子内）与 sham_ins_8k（位于上游侧翼，与 ext_8k 填充序列相同）有；S/WT、L/WT、L/short_2k 只有 (i)。每条记录、每个区域给：四类平均概率；argmax 类别所占碱基比例（逐碱基取四类最大者）。汇总 = 记录间的宏平均（S 集 n = 120，L 集 n = 128；S/WT 与 sham 的内含子内部在 t200 下只有 33 条可计算，同时给 t20 变体），样本级 bootstrap 95% CI（2,000 次，`default_rng(0)`，物种内重抽样）。只用 + 链（forward chunk）概率。
关注量：ext_8k 内含子内部 / 填充区中 intron 类是否仍是 argmax 主导，以及 CDS + UTR 的 argmax 比例相对 sham 填充区（同长同序列、位于侧翼）的差（百分点）。

**7.7.2 失败样本分类**（S 集 + 链，edge 0.1 GFF，预测基因 = CDS ≥ 96 bp 的转录本；坐标全部换算到记录坐标；目标内含子 = [istart, iend)，参考外显子 k 与 k+1 映到记录坐标）。对每个 tj = 0 的样本（ext_8k 为主，sham_ins_8k 为对照；ext_4k、ext_16k 描述），按以下**先到先得**的顺序归类：
- (a) 填充区内有预测：存在任一预测 CDS 外显子（任意链）与填充区重叠 ≥ 1 bp（sham：与侧翼插入区重叠）；
- (b) 断成两段：非 (a)，同链预测基因覆盖外显子 k 与覆盖外显子 k+1 的转录本集合互不相交且都非空（"覆盖" = 预测 CDS 与参考外显子重叠 ≥ 1 bp）；
- (c) 单基因同时覆盖外显子 k 与 k+1，但 junction 不精确（跳过外显子、边界偏移、提前终止于下游等；"提前终止在目标内含子之前"归入 (d)）；
- (d) 外显子 k 或 k+1 只有一侧被同链预测覆盖（另一侧没有，含基因在内含子处终止 / 起始）；
- (e) 其他（两侧均未被同链预测覆盖，或无任何预测）。
各类给数量、占失败样本比例、至多 3 个例子（记录名、目标内含子记录坐标、预测基因的记录坐标区间）。同一样本只归一类。

**7.7.3 预写读法**：
- **网络把填充区读成编码 / 转录区**：(a)+(b) ≥ 60% 的 ext_8k 失败样本，且 ext_8k 填充区的 CDS + UTR argmax 比例比 sham 填充区高 ≥ 10 个百分点；
- **HMM / 后处理的长度惩罚**：(b) 占 ext_8k 失败样本的多数（> 50%），且 ext_8k 填充区中 intron 仍是 argmax 主导（intron argmax 比例 > 50% 且为四类最高）。HelixerPost HMM 的内含子长度机制已在源码核对（`analysis/hmm.rs`）：**没有内含子长度分布、长度上限或显式长度惩罚参数**；代价只来自逐碱基 −log2 P(类) 减去该位置最小值的累积、剪接位点权重（DONOR_WEIGHT = ACCEPTOR_WEIGHT = 1，START / STOP = 1000）以及最佳优先搜索 `MAX_EVALS = 1e11`（超出会 panic，本批作业全部正常结束，未触发）。因此若满足本条，"长度惩罚"只能理解为逐碱基概率代价随内含子长度线性累积，而非显式长度先验；
- 其余如实描述。

**7.7.4 结果（2026-12-02；Baobab CPU 作业 14734319，29 s，2 CPU，≈ 0.03 credits，未用 GPU；全表 `results/helixer_mech_cls_tables.md`、`helixer_mech_cls.json`）**

- **四类概率**（+ 链，记录宏平均，CI 见全表）：内含子内部 / 填充区的 intron 平均概率与 argmax 比例——S/WT（int20）0.83 / 0.88，sham_ins_8k 的短内含子 0.82 / 0.87，L/WT 0.76 / 0.80，L/short_2k 0.82 / 0.85；**ext_4k 0.64 / 0.68，ext_8k 0.58 / 0.63，ext_16k 0.46 / 0.47**。被拿走的概率几乎全部给了 **intergenic**（ext_4k / ext_8k / ext_16k：P 0.30 / 0.38 / 0.51，argmax 比例 0.29 / 0.36 / 0.52），**CDS 与 UTR 没有取代 intron**（ext_8k 填充区 P(CDS) 0.020、P(UTR) 0.017，argmax 合计 1.2%；sham 侧翼同序列填充区 1.7%，差 +0.95 pp）。sham 侧翼填充区本身 argmax 93% 是 intergenic（位于基因间区，符合预期），所以 ext_8k 的填充区与 sham 的差别是"在内含子里仍以 intron 为主（63%），但约 36% 的碱基判成 intergenic"，且该比例随长度递增。
- **失败分类（edge 0.1）**：ext_8k 失败 79 个（S 集 120，tj 34.2% 命中，WT 25 个失败）：(a) 填充区内有预测 CDS 52（65.8%）、(b) 2（2.5%）、(c) 3（3.8%）、(d) 2（2.5%）、(e) 20（25.3%）。sham_ins_8k 失败 26 个：(a) 13（其中 10 条是侧翼插入区内的额外基因、两侧外显子均无覆盖）、(c) 7、(e) 6；S/WT 失败 25 个：(c) 8、(d) 2、(e) 15（原本就错）。ext_4k 72：a 41 / b 1 / c 3 / d 3 / e 24；ext_16k 97：a 68 / b 3 / c 1 / d 2 / e 23。先到先得顺序下 (a) 吃掉了许多"断成两段"的样本，故补充 (a) 内部结构（描述性）：ext_8k 的 52 个 (a) 中，两侧各一个基因 15、单基因覆盖两侧但在填充区内另有基因 14、仅一侧 9、两侧都未覆盖 14（ext_16k：两段 27 / 单基因 12 / 一侧 17 / 无 12）。因此 ext_8k 失败中至少 15 + 2 = 17（21.5%）为明确的"断成两段"，另有 ≥ 14 + 20 = 34（43%）完全没有基因覆盖外显子 k 与 k+1（整基因丢失 / 移位）。例子（记录坐标）：(a) akebia_trifoliata_S002_ext_8k 内含子 [20427, 28427)，预测 + 链基因 20000–20445（2 个外显子）与 25130–29793（5 个外显子，起点落在填充区内）；(b) akebia_trifoliata_S045_ext_8k 内含子 [21113, 29113)，基因 20000–21139 与 29115–30639；(b) hakea_prostrata_S058_ext_8k [21555, 29555)，基因 20000–21567 与 29570–30839；(c) akebia_trifoliata_S046_ext_8k 单基因 20000–31799（7 个外显子）；其余见全表。
- **预写读法**：(a)+(b) = 68.4% ≥ 60%，但填充区 CDS + UTR argmax 比例比 sham 高仅 0.95 pp（要求 ≥ 10），**第一条不满足**；(b) 只占 2.5%（非多数），**第二条不满足**。判定：**两条预写读法都不满足，按描述报告**。
- **HelixerPost HMM 的长度机制（源码核对，`analysis/hmm.rs` 与 README）**：没有内含子长度分布、长度上限或显式长度惩罚参数；状态转移代价只含剪接位点权重（DONOR_WEIGHT = ACCEPTOR_WEIGHT = 1，START / STOP = 1000）、逐碱基 −log2 P(类 / 相位) 减去该位置最小代价，以及最佳优先搜索上限 `MAX_EVALS = 1e11`（超出才 panic，本批未触发）。edge-threshold / peak-threshold / window 仅决定候选区。
- **解释（描述，不是读法判定）**：网络并没有把长内含子中段读成 CDS / UTR，而是把一部分碱基（8 kb 时约 36%）判成 intergenic、其余仍是 intron；HMM 对每个内含子碱基累计 −log2 P(intron) 相对最小类的代价，8 kb 上这些零散的 intergenic 倾向累计起来，使"在内含子中间结束基因再另起一个基因（常以填充区内的预测为起点）"或整基因被放弃比维持一个 8 kb 内含子更便宜——这是逐碱基概率代价随长度累积的隐式长度效应，而非显式长度惩罚。该解释未用额外实验检验（例如把填充区概率人为改回 intron 后重跑后处理），也不能区分"网络概率下降"与"HMM 累积"各自的贡献；与 §7.6（放宽 edge 无恢复）一致。局限：事后分析；分类顺序为先到先得；(e) 类含大量 WT 中本就错的样本（WT 失败 25 个中 15 个 (e)）。

## 7.8 检验"逐碱基 intergenic 倾向在 HMM 中累积"：全局 intron 偏置 β 的后处理缓解测试（事后分析；零 GPU 的主体；定义、网格与读法在计算前写定）

动机：§7.7 显示 ext_8k 内含子里 intron 仍是 argmax 主导（63%），但约 36% 的碱基被判成 intergenic，HelixerPost 的 HMM 没有显式长度惩罚，只有逐碱基 −log2 P 的累积代价。若这个"累积"解释成立，则在送入 HelixerPost 前把 intron 类概率整体抬高应当使长内含子的基因结构得以保留。本节用固定的 h5 检验，并同时量化精度代价。不训练、不改任何冻结阈值，不使用任何参考信息。

**7.8.1 变换**：对保留的 predictions h5（§7.6 作业 14733059，每个物种一份）的 `predictions` 数据集（四类概率，顺序 intergenic / UTR / CDS / intron）作**全局、与位置无关**的变换：p_intron ← p_intron · (1 + β)，随后每个位置四类重新归一化（等价于 log 空间对 intron 加常数 log(1+β)）；对整个文件的**所有位置、所有 chunk（含 − 链 chunk 与填充）一视同仁**，`predictions_phase` 不动，不读取任何参考或编辑坐标。β ∈ {0, 0.1, 0.25, 0.5, 1.0}（β = 0 = 恒等，其 GFF 应与 §7.6 的 edge 0.1 GFF 完全一致，作为核对）。HelixerPost 参数固定为默认（window 100、edge 0.1、peak 0.8、min-coding 60）。结果以 float16 写回（与 Helixer 原输出同精度）。注意 HelixerPost 的 genic 窗口得分是 1 − P(intergenic)，故 β 同时会通过重新归一化轻微抬高 genic 分数。

**7.8.2 评价（S / L 集，+ 链参考，856 条记录，同 §7.2）**：每个 β 下对 S 集 WT、ext_4k、ext_8k、ext_16k、sham_ins_8k，L 集 WT、short_2k 报告：目标 junction `tj` 与整链 `hit`（§6.1 口径）、每记录预测基因数（CDS ≥ 96 bp）；以及**精度代价**。记录内参考基因 = `_refcache` 中 M26 参考（主转录本）中 CDS 全部落在该记录窗口内者，经 `pieces` 映到记录坐标（任意链；窗口内的参考基因不止目标一个）。
- `off_ref`：每记录与任何参考 CDS（同链、CDS 外显子重叠 ≥ 1 bp）都不重叠的预测基因数（注意参考集不完整，故绝对值偏高，只看随 β 的变化）；
- 错误合并：一个预测基因的 CDS 外显子（同链）与 ≥ 2 个不同参考基因的 CDS 外显子重叠，计为 1 次错误合并；**错误合并率** = 错误合并预测基因数 / 预测基因数（按条件合并后的比例）；
- 整链精度：预测基因主转录本的精确 CDS 链（记录坐标，同链）等于某个记录内参考链的比例 = 精确命中预测数 / 预测基因数（按条件合并）。
所有差值相对同条件 β = 0 配对（样本级成对 bootstrap，2,000 次，`default_rng(0)`，物种内重抽样，95% 百分位 CI）。

**7.8.3 真实场景检查（小规模整区段）**：Baobab 上没有面板原始 Helixer 的 h5（面板运行在 ont，临时 h5 已删），故用一个小 GPU 作业（同一 SIF / 参数，便宜卡、≤ 1 卡时、预算 ≤ 30 credits）对 hakea_prostrata 做：`random.Random(0)` 从 ≥ 1 Mb 且有面板参考缓存（`_refcache/ref_<contig>.pkl`，只有染色体级 contig 有；未置位的 NW_ 支架没有参考，不能评价精度）的 contig 中随机取 5 条（按 contig 名排序后 `sample`），每条在 `random.Random(0)` 的起点处截取 1 Mb（`PANEL-P6/genomes/hakea_prostrata.nuclear.upper.fa`，记录名含 contig 与起点），推理并保留 h5，对同一 β 网格重做后处理。参考 = 该 contig `_refcache` 参考中 CDS 全部落在区段内者（两条链）。指标：精确 CDS 链的召回 / 精度 / F1、错误合并率、`off_ref` 基因数、预测基因数，按 β 对 β = 0 的变化（区段为单位 bootstrap，仅 5 个区段，CI 仅作参照）。这**不是**全基因组精度检查，仅为 5 Mb 的合理性检查；若该作业无法运行，则在此注明"未做全基因组精度检查"，不影响 7.8.2。

**7.8.4 预写读法**（S 集 + 链、n = 120，以目标 junction `tj` 判读，基线 β = 0）：记 rec(β) = tj(ext_8k, β) − tj(ext_8k, 0)（sham 差距 gap ≈ 44 pp，其一半 ≈ 22 pp）。
- **"逐碱基累积"解释得到支持（该 β 记为候选缓解）**：存在 β 使 rec(β) ≥ 22 pp，且 sham_ins_8k 与 S/WT 的 tj 相对 β = 0 的降幅各 ≤ 3 pp，且 S 集 sham_ins_8k 与 WT（无编辑目标）合并的错误合并率较 β = 0 增加 < 2 个百分点；多个 β 满足时取最小者。
- **该解释不被支持**：没有任何 β 使 rec(β) ≥ 10 pp。
- 其余（10 ≤ rec < 22，或 rec ≥ 22 但上述任一代价条件被违反）：**部分支持 / 有代价**，如实描述。
- 真实场景检查（7.8.3）与整链精度、`off_ref` 只作代价参照，不进入上述三条判据；若真实场景 F1 明显下降（点估计降 > 2 pp），在结论中注明候选缓解的外部有效性存疑。

**7.8.5 结果（2026-12-02；全表 `results/helixer_mech_beta_tables.md`、`helixer_mech_beta.json`，逐记录 `helixer_mech_beta_rows.tsv`）**。作业：CPU 14734421（S/L 四物种 × 5 个 β，10.5 min，billing 10/h）、GPU 14734429（真实场景推理，A5000，2 min 5 s，billing 13/h）、CPU（real_hakea 的 β 网格，< 1 min）；合计约 2.5 credits，远低于 30 预算。β = 0 的 GFF 与 §7.6 的 edge 0.1 GFF 在四个物种上逐字节相同（核对通过）。
- **S 集 ext_8k 目标 junction 命中**（β = 0 / 0.1 / 0.25 / 0.5 / 1.0）：34.2 / 37.5 / 38.3 / 40.0 / 41.7；恢复量 rec = +3.3 / +4.2 / +5.8 / **+7.5 pp [2.5, 13.3]**（gap ≈ 44 pp）。整链 hit 25.0 → 25.8 / 25.8 / 25.8 / 27.5。ext_4k +0.0 ~ +2.5、ext_16k +0.0 ~ +1.7，同样微弱。S/WT tj 79.2 → 80.0 / 80.0 / 81.7 / 81.7，sham_ins_8k 78.3 → 78.3 / 80.0 / 79.2 / 78.3（变化均在 ±2 pp 内）。最大恢复 7.5 pp < 10 pp。
- **精度代价**（S 集）：β 越大预测基因数与 off_ref 越少（ext_8k 6.35 → 5.97 基因 / 3.73 → 3.48 off_ref；WT 5.76 → 5.44 / 3.23 → 2.91），整链精度反而略升（WT 23.7 → 25.7 %、ext_8k 16.4 → 18.3 %、sham 21.0 → 23.1 %，β = 1.0）。错误合并率本来极低（< 1%）：sham + WT 合并 0.42 % → 0.35 / 0.42 / 0.50 / 0.81 %，较 β = 0 的变化 −0.07 / +0.01 / +0.08 / **+0.39 pp [0.02, 0.83]**（均 < 2 pp）。L 集：WT tj 60.2 → 66.4（β = 1.0，+6.2 [3.1, 10.9]）、整链 25.0 → 31.2（+6.2 [1.6, 11.7]），short_2k 66.4 → 68.8（+2.3）；L 集 WT 是天然长内含子（6–20 kb），β 对它们的帮助同样很小但方向一致，精度升 +2.8 pp。
- **真实场景（hakea 5 × 1 Mb，两条链；仅供参照，不是全基因组检查）**：β = 0 召回 46.5 / 精度 37.3 / F1 41.4（127 个参考基因、158 个预测）；β = 1.0 为 48.8 / 39.7 / 43.8，F1 +2.4 pp（[−1.9, 7.0]，仅 5 个区段）；错误合并率 0；off_ref 36 → 38（β = 0.5 / 1.0）。没有显示精度下降，也没有可靠的召回提升。注：5 个区段中 3 个含 200 个 N 碱基；`_refcache` 只覆盖染色体级 contig，因此取样限于这类 contig。
- **读法判定：该"逐碱基累积"解释不被支持**——没有任何 β 使 ext_8k 恢复 ≥ 10 pp（最大 7.5 pp，点估计远小于 22 pp 的候选缓解阈值，也小于 10 pp 的"部分支持"阈值）。附记：β 的作用方向（延长内含子命中升、L 集 WT 命中与精度也升）与"intron 概率偏低造成损失"一致，但量级只够解释 ext_8k 损失（约 44 pp）的约 1/6；因此 HelixerBW 对长内含子给出的概率结构本身（填充区 36% 的碱基以 intergenic 为 argmax，其余在 intron 与 intergenic 间波动）而不是 HMM 里的轻微偏置，才是失败的主要来源。该推断未经进一步检验。代价方面 β ≤ 1.0 未见精度损失，可视为一个无害但几乎无效的小幅调整；若要采用须在全基因组上另行验证（本节未做全基因组精度检查）。局限：事后分析；仅 + 链 S / L 记录与 5 Mb 真实区段；float16 写回；β 只作用于 intron 类，没有试 UTR / CDS 或 window / peak 阈值的联合调整。

## 8. 投稿前补实验：预注册（2026-12-03 写定，早于下列任何新运行；用户 2026-12-03 批准在 Baobab 上执行，本阶段预算上限 3,000 credits）

来源：ChatGPT 第 3 轮"投稿前必须补"清单（`docs/analysis_paper_20261201/DECISION_LOG.md` 第 9 步）。不训练 T2 或任何新模型，不改动 §1–§7 已有结果；新结果全部写在本节之后的 §9。

### 8.1 零 GPU 分析（用已有行表）
- **A1 天然长基因的错误类型分层**：L 集 WT 中每个工具的失败样本按 §6.1 字段分为 (i) 目标 junction 对、整链错；(ii) 目标 junction 错、两端至少一端对；(iii) 两端都错；(iv) 无同链重叠预测基因。再看 short_2k 下各类的 rescue 率（错→对）。读法：若 (i) 占失败 ≥ 50%，则"缩短不挽救天然长基因"主要因为它们的错误不在被编辑的 junction 上，写入正文；否则如实描述。
- **A2 工具间配对交互统计**：同一样本上，工具 a 与 b 的诱导失败差 Δ = [hit(sham_ins_8k) − hit(ext_8k)]_a − [同]_b，样本配对 bootstrap（§3 同法），15 对；Holm 校正 p（bootstrap 双侧）。另报 tool × 长度 剂量斜率（WT→ext_4k→ext_8k→ext_16k 的 logistic 斜率，物种为固定效应）的工具间差。描述性，不设通过门槛。

### 8.2 公平性控制
- **F1 ANNEVO 窗口几何**：在发现集 S 集上新增条件 sham_ins_16k（与 ext_16k 同一填充、插到上游侧翼，规则同 sham_ins_8k）；并对 WT 与 ext_16k 做窗口起点平移 offset ∈ {0, 5,120, 10,240, 15,360} bp（从记录左端截去 offset，右端从原 contig 补同长，坐标映射照改）。读法：若 sham_ins_16k − ext_16k ≥ 10 pp 且 CI 下界 > 0，且 ext_16k 命中在各 offset 间极差 < 10 pp，则 ANNEVO 的 16 kb 骤降归为内含子长度效应；若极差 ≥ 10 pp，归为窗口几何敏感，正文注明。sham_ins_16k 也给其余 5 个工具跑（便宜，补全剂量对照）。
- **F2 Helixer 正常长度输入**：对 Helixer 重建发现集窗口，侧翼由 ±20 kb 改为 ±45 kb（所有记录 ≥ 90 kb > `--subsequence-length` 64,152），编辑与 sham 位置相对基因不变。检查：WT 窗口命中与全基因组预测之差按两条链分别 ≤ 5 pp。主分析用两条链全部参考；G1 判据与 §3 相同。若两链窗口一致性仍不达标，另行注明并回退到 + 链。
- **F3 Vipsania 冻结权重**：优先方案 = 用面板整基因组微调得到的物种权重（若面板运行保留了微调后的权重）直接注释编辑窗口，不再微调；若面板未保留，则在每物种只含 WT 记录的 FASTA 上按面板同参数微调一次，再用该冻结权重注释全部条件。另报 pre（零微调）作下界。G1 判据同 §3。

### 8.3 确认性复现（C1）
- **物种**（写定，按规则不看任何工具结果）：eschscholzia_californica（RefSeq）与 themeda_triandra（GenBank，禾本科须芒草族）。规则：CORE10 中未用于发现集；排除 amborella（Carbon-A 训练集含该种）、acorus（Tiberius 训练含同属）；其余候选中 RefSeq 只剩 eschscholzia，GenBank 中（themeda、juncus、rhynchospora）取 `panel_species.json` 的 doc10_pcg 最多者 themeda（43,880；其族 Andropogoneae 与发现集 zizania 的 Oryzeae 不同）。若某物种可行样本 < 150，按可行数运行并注明，不换物种。
- **样本**：每物种 S 集 150 个，抽样规则同 §2（种子串 `'C|<species>|S'`），窗口互不重叠。条件：WT、ext_4k、ext_8k、sham_ins_8k、ext_16k、sham_ins_16k（无 shuf）。
- **工具**：六个工具，命令与发现集相同；Helixer 用 F2 的 ±45 kb 窗口；Vipsania 用 ft（与发现集一致）以及 F3 的冻结方案。
- **确认判据（主，预写）**：对每个工具，合并两物种，sham_ins_8k − ext_8k 的整链命中差 bootstrap 95% CI 下界 > 0，且六个工具中 ≥ 5 个满足 → "延长诱导失败"确认。效应量 ≥ 10 pp（G1 强度）另报；分物种描述。被编辑 junction（§6.1 tj）同法作次要终点。
- 窗口一致性：WT 命中与该工具面板全基因组预测在同批参考上的差，> 5 pp 时注明。

### 8.4 RNA 支持的天然 junction（R1，CPU）
- 目的：排除"长内含子处参考注释本身更常出错"。首选证据：RefSeq Gnomon 参考的 `model_evidence`/Note 中"support for all annotated introns"（RNA-seq 支持全部内含子）的转录本；只适用于 RefSeq 物种（CORE10 中 5 种）。若该字段缺失，则对 1–2 个物种用公开 RNA-seq（SRA，短读）比对得到的剪接连接（≥ 3 条唯一比对读）作支持集。
- 重做报告 44 的 junction 召回-内含子长度曲线（7 个工具），只计 RNA 支持的 junction；读法：若各工具 ≥ 20 kb 档召回与全部 junction 版的差都 < 10 pp（或方向一致、下降仍存在），则长度效应不是参考错误造成的。

### 8.5 NTv3 与 GeneCAD（N1，时限 2026-12-17）
- GeneCAD（plantcad/genecad，plant 模式默认模型）与 NTv3 的基因注释输出（若有公开的注释头 / post-trained 模型）在发现集 S、L 全部条件与 C1 窗口上运行，判据同 §3 / §8.3。环境在 Baobab 上搭建（不用 CAU，CAU 付费未获批）。若 12-17 前任一工具无法得到合法 GFF，记录原因并在文中列为局限；按 DECISION_LOG 的路线改投 Briefings in Bioinformatics。

### 8.6 算力与记录
- Baobab：便宜卡优先（2080 Ti / 3080 / 3090 / A5000），4 CPU，内存按已有 MaxRSS ×1.3；每类先冒烟。每个作业的实际 credits 记入 §9。合计 > 3,000 credits 时停下汇报。
- 所有新代码放 `experiments/INTRON-EDIT/scripts/`（新文件，不改已有文件的既有行为）；新结果放 `experiments/INTRON-EDIT/results/{fair,confirm,rna,ntv3_genecad}/`。

## 9. §8 补实验结果（2026-12-03/04；详表见各 REPORT.md）
- **A1 / A2**（`results/extra/REPORT.md`）：A1 预写读法不满足——天然长基因失败中"目标 junction 对、整链错"占 33–47%（T2 0.8%），不是多数。A2：T2 诱导失败比其余五个工具大 38–48 pp；剂量斜率 T2 ≫ ANNEVO > {Helixer, Tiberius, Vipsania} > Carbon-A（描述性）。
- **F1**（`results/fair/REPORT.md`）：sham_ins_16k − ext_16k 六个方案全部 ≥ 10 pp 且 CI 下界 > 0（+19.2 至 +61.3）；sham_ins_16k 与 WT 相差 ≤ 2.5 pp。ANNEVO ext_16k 跨窗口起点极差 29.2 pp ≥ 10 → **判定为窗口几何敏感**，发现集的 10.0% 不代表其 16 kb 效应幅度（其他起点 sham16 − ext16 为 +26 至 +39 pp）。
- **F2**：Helixer ±45 kb 窗口一致性 −1.7 pp（+ 链 +0.8、− 链 −4.3），两条链都可用；G1 满足（S：+27.9 [22.1, 33.8]，两条链分别 +24.2、+31.7），L 不满足。
- **F3**：面板全基因组微调检查点保留，冻结方案 G1 满足（S：+20.8 [15.8, 25.8]）；pre +20.0；L 不满足。延长效应不是在编辑窗口上微调造成的。
- **C1**（`results/confirm/REPORT.md`）：eschscholzia + themeda 各 150 个 S 样本；六个工具 sham8 − ext8 的 CI 下界全部 > 0（6/6 ≥ 5）→ **"延长诱导失败"确认**；效应 +14.7（Vipsania ft）至 +51.7（T2）；窗口一致性全部 ≤ 2 pp；themeda 上效应约为 eschscholzia 的一半。
- **R1**（`results/rna/REPORT.md`）：只计 RNA-seq 支持全部内含子的 RefSeq 参考，7 个工具长内含子召回下降与全部 junction 版差 ≤ 5.0 pp → 判定满足，长度效应不是参考出错造成的。
- **N1**（`results/ntv3_genecad/REPORT.md`）：GeneCAD 发现集 G1 的 S、L 两条都满足（+29.2；short_2k − sham_del +11.7、− swap +20.4），确认集 +38.7 [33.3, 44.0]。NTv3：公开注释模型 `InstaDeepAI/NTv3_annot_plants` 需用户本人申请权重访问，截至 12-04 未运行。
- **事后观察（非预注册）**：能被缩短挽救的只有 T2 与 GeneCAD（均以 PlantCAD2 为骨干）。
- **credits**：F 28.4 + C1 约 199.6 + GeneCAD 约 170 = 约 398（预算 3,000）。

## 10. 写作前最后两项补充（2026-12-04 写定，早于计算；来源：ChatGPT 第 4 轮）
### 10.1 R2 独立 RNA-seq 验证天然 junction（CPU）
- 物种：akebia_trifoliata、hakea_prostrata（RefSeq；≥ 12 kb 内含子主要来自这两种与 amborella，后者在 Carbon-A 训练集中，不选）。
- 数据：SRA 公开短读 RNA-seq，**排除**该物种 RefSeq 注释报告（Annotation Release 的 evidence 列表）中列出的所有 SRA run；每物种取 ≤ 6 个 run（不同组织优先，按 run 的发布时间排序取最新，规则不看结果）。若可用的独立 run < 2 个，该物种记"不可做"，不换物种。
- 比对：HISAT2 或 STAR（两遍），唯一比对；junction 支持 = 精确 donor/acceptor、链一致、≥ 3 条唯一读、每侧锚定 ≥ 8 bp。
- 分析：与 §8.4 同口径的 7 工具 junction 召回 × 内含子长度曲线，只计独立 RNA 支持的参考 junction；另报"参考 junction 被独立 RNA 支持的比例 × 长度"。读法同 §8.4：各工具长档（≥ 12 kb）召回比 < 2 kb 低且 CI 上界 < 0 → 长度效应在独立 RNA 证据下仍成立。
- 预算：Baobab CPU ≤ 300 credits。

### 10.2 Helixer 网络输出分解（零 GPU，用 §7 已保留的 h5）
- 对 S 集 + 链（与 §7.7 同批）ext_8k vs WT/sham_ins_8k，把被编辑内含子分为：(a) 原有内含子碱基（WT 中存在、编辑后保留）；(b) 新插入填充碱基；(c) donor / acceptor 两侧各 50 bp 邻域；另取 (d) 同记录中远离编辑位点（> 5 kb）的其他参考内含子碱基。逐区报告四类 argmax 比例与平均 P(intron)。读法（描述性）：若 (a) 的 intron argmax 相对 WT 下降 ≥ 10 pp，则长度效应改变了原有序列的上下文表示，而不只是把新插入序列判为 intergenic。

### 10.3 写作前审计（零 GPU）
确认集统计审计（配对单位、CI、样本排除、预注册时间戳与 sha256）、编辑有效性审计（剪接邻域 ±50 bp 逐碱基不变、新连接点不形成 GT/AG 新剪接位点的比例）、各工具版本 / 权重 / 训练物种 / 窗口 / 默认参数表。
