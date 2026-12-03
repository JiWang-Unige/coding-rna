# N1（协议 46 §8.5）：GeneCAD 与 NTv3 结果报告（2026-12-03）

范围与状态：GeneCAD 已在发现集 4 物种（S、L 全部条件）与确认集 2 物种（C1）上完成并按 §3 / §8.3 判据判定；NTv3 的公开基因注释模型存在，但权重为 gated 仓库，当前账号无权限，**NTv3 尚未运行**（脚本与解码已就绪并做过无权重自检）。所有数字来自本目录结果文件。

## 1. GeneCAD

### 1.1 环境与版本（Baobab，作业 14754364，CPU 8 核 32 GB，30 min）
- 仓库 plantcad/genecad，commit `f641abde6149deb71284fac3e549b524214a0b6b`（0.6.1，可编辑安装，`~/ie_root/gc/repo`），plant 模式默认模型，与 CAU 速度测试同一 commit。
- 环境 `~/envs/genecad`：conda（Mamba 模块）Python 3.12 + cuda-toolkit 12.6 + gcc12；pip：torch 2.7.1（cu126）、transformers 4.57.6、lightning 2.5.x，其余见 `~/ie_root/gc/logs/freeze.txt`。
- 源码编译（TORCH_CUDA_ARCH_LIST="8.0;8.6"，覆盖 A100、3090、A5000/A5500）：causal-conv1d 1.5.0.post8、mamba-ssm 2.2.4（GitHub tag 包）；flash-attn 2.8.3 直接用 PyPI/预编译 wheel（Baobab glibc 2.34，装得上并可 import；CAU 上因 glibc 2.28 才必须源码编译）。CPU 节点上 `import mamba_ssm` 因无 GPU 驱动报 triton 错，属预期；GPU 冒烟确认三个包都能用。
- 权重（HF 直连，`HF_HOME=~/ie_root/gc/hf`，运行时 `HF_HUB_OFFLINE=1`）：`plantcad/genecad_plant`、`emarro/pcad2-200M-cnet-baseline`、`plantcad/reelprotein`、`Rostlab/prot_t5_xl_half_uniref50-enc`（ReelProtein 精修是 `genecad predict` 第 8/8 步，最终 GFF 必经，已预下载）。
- 命令（`baobab/gc_run.sh`，经 `baobab/gc_submit.sh` 提交）：`genecad predict -i <records.upper.fa> -o <out> -s <species> -m plant --cpu-workers 4`（默认 batch、hybrid 解码、默认参数；输出取 `<species>_GeneCAD_final.gff`，即含 ReelProtein 精修的最终 GFF）。输入为各物种/确认集的整个窗口 FASTA（大写，每条记录视为一个 scaffold）。
- 冒烟：hakea 前 10 条记录（作业 14755817，3090，6.7 min）完整走完 8 步并产生 GFF（35 基因），再经 `ie_score_gc.py convert/rows` 在 ont 上读通（输出 660 行，格式正确），之后才提交全量。

### 1.2 新增脚本（均为新文件，未改既有脚本行为）
- `baobab/gc_build.sh`、`baobab/gc_run.sh`、`baobab/gc_submit.sh`、`baobab/gc_genome.sh`
- `scripts/ie_score_gc.py`：给 `ie_score.py` 加 GeneCAD 工具名（读 `$IE_OUT/genecad/<species><tag>/prediction.gff3`，经 `V.convert` 同一规范化与 CDS 链读取；无全基因组预测，`hit_genome` 列无意义）；`ie_stats_gc.py`：包装 `ie_stats.py`（窗口一致性块去掉）；`ie_confirm_gc.py`：C1 读出（同一 bootstrap：物种内重抽样、2,000 次、`default_rng(0)`）；`ie_genome_gc.py`：单染色体窗口一致性。
- ont 上命令：`ie_score_gc.py convert|rows GeneCAD <species> [--tag _C]`、`ie_junction.py GeneCAD`（未改）、`ie_stats_gc.py --tools GeneCAD`、`ie_confirm_gc.py`；均 `nice -n 19 taskset -c 25-31`。

### 1.3 发现集结果（§3 口径，整链命中 %，合并 4 物种，S/L 各 n = 240）

| 集 | WT | ext_4k | ext_8k | ext_16k | sham_ins_8k | ext_8k_shuf |
|---|---|---|---|---|---|---|
| S | 63.3 | 44.6 | 34.6 | 18.3 | 63.7 | 31.7 |

| 集 | WT | short_2k | short_4k | sham_del | swap |
|---|---|---|---|---|---|
| L | 43.8 | 56.2 | 53.8 | 44.6 | 35.8 |

对比量（点估计 [95% CI]，pp）：
- S：sham_ins_8k − ext_8k = +29.2 [24.2, 35.0]；WT − ext_8k = +28.8 [23.8, 34.2]；WT − ext_16k = +45.0 [39.2, 50.8]；ext_8k_shuf vs ext_8k = −2.9 [−8.3, +2.5]（打乱填充同样失败）。
- L：short_2k rescue = +12.5 [8.3, 16.7]；short_2k − sham_del = +11.7 [7.9, 15.8]；short_2k − swap = +20.4 [15.4, 25.4]。
- **G1**：(a) S 判据成立（+29.2 pp ≥ 10，CI 下界 24.2 > 0）；(b) L 判据成立（两个差均 ≥ 10 pp，下界 7.9 与 15.4 > 0）；**G1 满足**（两条都满足）。
- 分物种（描述性，S：WT → ext_8k → ext_16k）：hakea 73.3 → 43.3 → 23.3；akebia 61.7 → 43.3 → 30.0；zizania 46.7 → 28.3 → 16.7；dryas 71.7 → 23.3 → 3.3；sham_ins_8k 与 WT 基本相同。L 的 short_2k − WT：hakea +18.3，akebia +15.0，zizania +6.7，dryas +10.0。
- 被编辑 junction（§6 口径，+ 链参考，S 集 n = 120）：tj WT 78.3 → ext_4k 50.8 → ext_8k 41.7 → ext_16k 28.3，sham_ins_8k 78.3；L 集（n = 128）：tj WT 58.6 → short_2k 78.1，sham_del 58.6，swap 46.9；short_2k 对 WT 错者的挽救 47.2%（sham_del 5.7%，swap 5.7%）。详见 `ie_junction_tables_GeneCAD.md`。基因拆分（≥ 2 基因 %）：S 集 WT 0 → ext_8k 5.8 → ext_16k 5.8（+ 链）。
- 数据文件：`rows_GeneCAD_<species>.tsv`、`stats/ie_stats.json`、`stats/ie_hit_tables.md`、`junction_rows_GeneCAD.tsv`、`ie_junction_GeneCAD.json`。

### 1.4 窗口一致性
面板没有 GeneCAD 的全基因组预测，所以 §3 的"WT 窗口 vs 全基因组"**未做全基因组一致性**（`ie_stats` 输出中该项为 NaN）。补做一条染色体：dryas_octopetala NC_141372.1（21.7 Mb，作业 14756667，A5000，47.9 min，`genecad predict` 同命令加 `--clean-intermediates`，2,133 个 mRNA），在该染色体上 19 个样本（L 8、S 11）的参考上：WT 窗口命中 11/19，全染色体命中 11/19，差 0.0 pp，两个方向的不一致均为 0（`window_consistency_GeneCAD_dryas_octopetala_NC_141372.1.json`）。样本数小，仅说明该染色体上窗口与全基因组一致，不覆盖其他物种。

### 1.5 确认集 C1（eschscholzia_californica、themeda_triandra，各 150 个 S 样本，窗口 ±20 kb，整链命中 %，合并 n = 300）

| WT | ext_4k | ext_8k | sham_ins_8k | ext_16k | sham_ins_16k |
|---|---|---|---|---|---|
| 52.3 | 30.7 | 13.7 | 52.3 | 8.3 | 52.3 |

- sham_ins_8k − ext_8k = +38.7 pp [33.3, 44.0]；sham_ins_16k − ext_16k = +44.0 [38.7, 49.0]。
- 分物种：eschscholzia WT 73.3 → ext_8k 18.0（sham 72.7）；themeda WT 31.3 → ext_8k 9.3（sham 32.0）。
- 被编辑 junction（tj）：WT 61.3、ext_8k 16.3、sham_ins_8k 61.0；sham8 − ext8 = +44.7 [39.3, 50.3]；sham16 − ext16 = +50.7 [45.0, 56.3]。
- §8.3 主判据对该工具：CI 下界 > 0 且效应 ≥ 10 pp，均满足 → GeneCAD 单工具"延长诱导失败"确认（六工具中 ≥ 5 个的汇总由主代理做）。文件：`confirm_GeneCAD.json`、`confirm_rows/`。窗口一致性：同样未做全基因组（注明）。
- 注：此处读出脚本 `ie_confirm_gc.py` 与确认代理的 `confirm_stats.json` 方法相同（物种内重抽样、2,000 次、seed 0），但为独立实现；并入时请核对同口径。

### 1.6 作业与 credits（billing × 小时，来自 sacct）
| 作业 | 内容 | 资源 | 用时 | credits |
|---|---|---|---|---|
| 14754364 | 环境构建 + 权重 | CPU 8 / 32 GB | 0.50 h | 8 |
| 14755817 | 冒烟 10 条记录 | 3090，billing 16 | 0.11 h | 1.8 |
| 14756624/5/6/7 | 发现集 4 物种 | 3090×3 / A5500，billing 14 | 1.74 / 1.70 / 1.54 / 1.69 h | 约 93 |
| 14756641/2 | 确认集 2 物种 | 3090 / A100-40G，billing 14 | 2.23 / 1.54 h | 约 53 |
| 14756667 | 单染色体窗口一致性 | A5000，billing 18 | 0.80 h | 14 |
| 合计 | | | | 约 170 |
（预算 800）。吞吐：约 10 s / 50 kb 记录 / 3090（2,640 条记录 ≈ 1.7 h/物种）。

## 2. NTv3

### 2.1 核实结果
- 存在公开（gated）的、可输出基因结构的模型：**`InstaDeepAI/NTv3_annot_plants`**（703M，逐碱基 15 类：intergenic、intron_p0-2、CDS_p0-2、splice acceptor/donor p0-2、start、stop；1,048,576 bp 窗口，保留中央 75%，不足用 N 填充；输入软屏蔽；`conditions_tokens=[]`；bf16 autocast）。另有 `NTv3_annot_mammals`、`NTv3_annot_insects`。仓库内带 5 个测试物种的整基因组 GFF（含 eschscholzia_californica，是 NTv3 自己的留出测试物种）。
- 解码代码公开：HF Space `InstaDeepAI/ntv3` 的 `src/genome_annotation/{decoding,inference,model,data}.py`（15 态 Tiberius 式 HMM、起始/剪接/终止基序约束的 Viterbi，转换成 gene/CDS GFF3；Space 的版本是"简化移植，无 U12 内含子通道"，会如实标注）；`config.json` 的 `annotation` 字段含 HMM 参数。因此**不需要自己训练解码器**，也**存在 §3 判据所需的合法 GFF 输出路径**。
- 阻塞：仓库是 gated（人工审核，需姓名/单位/机构邮箱/用途，许可为 InstaDeep Open Model Licence，非商用，且条款也覆盖模型输出）。当前 HF 账号（JiUNIGE2024）`hf_fs` 返回 ACCESS_DENIED。申请需用户本人提交，已通知主代理，我没有尝试任何绕过。模型建模代码在 `InstaDeepAI/NTv3_pretrained`（`trust_remote_code`），也要权重访问后才能一起验证。Baobab 上还需该账号的 HF token（或用户登录）。
- 已就绪（无权重自检通过）：`scripts/ntv3_infer.py`——用 Space 的 `inference.py` / `decoding.py` 逐记录推理（1 Mb 窗口、N 填充、bf16、`hmm_constrained` 解码、过滤内部终止 / CDS < 201 bp），把 gene/CDS 转成含 mRNA/exon/CDS 的 GFF3，写 `prediction.gff3`，之后可直接走 `ie_score_gc.py`（需把工具名放宽到 NTv3；一行改动）。`--selftest`（随机 log-prob 经真实 Viterbi → 基因调用 → GFF 转换）在 ont（generanno 环境）通过。预期资源：1 Mb 窗口单链 bf16 峰值约 31 GB（Space 文档），需 A100-40G（billing 约 14–18/h）；2,640 + 1,800 条记录（每条一个 1 Mb 窗口）估计数小时到十余小时，约 150–250 credits，在剩余预算内。
- 记录名/窗口：发现集与确认集各记录 40–60 kb，每条放在 1 Mb 窗口里（按 Space 管线，记录从保留区起点开始，其余 N），符合模型卡对短序列的处理。

### 2.2 替代指标（若 GFF 路线出现意外）
事后替代、**非 §3 判据**：被编辑 junction 的剪接供体/受体逐碱基概率——对每个 L/S 样本取 WT 中参考供体、受体位置经 `pieces` 映射到各条件记录后的位置，读 NTv3 在该位点（及供体/受体类的 p0-p2 之和）的 softmax 概率，比较 sham 与 ext/short 下的均值与配对差。目前不需要，因为存在解码路线；仅在权重到手后 GFF 解码失败时启用。

### 2.3 状态
未运行（等权重访问）；运行时需要：用户在 HF 申请访问 `InstaDeepAI/NTv3_annot_plants` 并给 Baobab 一个 token → 我（或主代理）在 Baobab 上跑 `ntv3_infer.py`（先 10 条记录冒烟），再走 `ie_score_gc.py` / `ie_stats_gc.py` / `ie_confirm_gc.py`。若 12-17 前仍无权限，按 §8.5 记入局限。

## 3. 限制与说明
- 面板无 GeneCAD 全基因组预测：窗口一致性只在一个物种的一条染色体上补做（19 个样本，差 0 pp）。
- 窗口输入为大写序列（与 CAU 测试及多数工具一致）；GeneCAD 无软屏蔽输入需求。
- 发现集内含子编辑范围与 §2 相同；GeneCAD 无 sham_ins_16k（该条件由 F1 的发现集窗口另行产生，未在本次发现集窗口中），确认集含 sham_ins_16k 并已用。
- 不涉及 T2 训练或其他模型训练。
