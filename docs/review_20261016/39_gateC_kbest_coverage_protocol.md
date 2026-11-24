# 39 关卡 C：CRF 候选集对正确基因结构的覆盖率（oracle@K）协议（2026-11-25；在任何采样结果之前写定）

## 来由与授权

- 三方 deep research 综合报告：`docs/deep_research_20261124_arch/SYNTHESIS_arch_20261124.md` §3 "关卡 C" 一行。
- 用户 2026-11-25 原话（经侧会话转达）："可以开始。传给主对话吧，让它开展对应的子对话，不要都在主对话里面挤着"。
- 计算地点：CAU ChaoBaiHe（付费）。先做 ≤ 1 元的冒烟，再按实测报正式运行的元数，用户明确同意后才提交。

## 1. 要回答的问题

T2 的精确全基因语法 CRF（19,078 个状态，外显子上限 128）在一个基因座上给出的是整个结构分布，MAP 解码只取其中一条。
如果正确的基因结构经常已经在 CRF 的高概率候选集里、只是没有排第一，那么"基因级风险训练 / 重排序"有回报；如果不在，错误发生在势能本身，重排序无用。

本协议只做诊断，不训练新模型，不改冻结代码。

## 2. 数据与标尺

- **面板**：核心 10 种（报告 31）：dryas_octopetala、eschscholzia_californica、akebia_trifoliata、hakea_prostrata、zizania_latifolia、themeda_triandra、juncus_effusus、rhynchospora_breviuscula、acorus_gramineus、amborella_trichopoda。
- **参考（真值）**：本地 `~/c3-data/PANEL-P6/_refcache/ref_<contig>.pkl`（M26 CDS 可评估主转录本），按 CDS 链键去重，CDS ≥ 96 bp（与协议 38 / `gatea_prep.py` 同口径）。
- **全基因组 T2 预测**：`~/c3-data/M34-NTV2-SCALEUP/panel/post_T2/<物种>/tau1/`；命中 = 精确 CDS 链匹配（预测链 CDS ≥ 96 bp）。
- **模型**：T2 = `outputs/M34-NTV2-SCALEUP/pc2_T2/model_002304.pt`；编码、拼接、15 角色势能沿用 M34 面板推理（`m34_backend.region_potentials`，pc2 后端），tau = 1，只算参考所在链。

## 3. 抽样与窗口

- **总体**：每个物种中 CDS 跨度（首个 CDS 起点到末个 CDS 终点）< 10,000 bp 的参考，分两层：
  - **漏层 M**：全基因组 T2 未精确命中；
  - **中层 H**：全基因组 T2 精确命中。
- **抽样**：每物种每层各随机抽 min(200, N) 条（numpy `default_rng(0)`，先漏层后中层，同一个生成器；候选按 (contig, 首 CDS 起点, 参考 id) 排序后抽）。最多 4,000 条。
- **窗口**：参考 CDS 跨度两侧各加 20 kb，裁到 contig 边界。窗口重叠时各自独立处理，按参考归属打分。
- 窗口序列在 ont 上从面板基因组切出（与关卡 A 同一套 `gatea_extract.py` 做法，nice 19，只占少量 CPU），只上传窗口序列。

## 4. 候选集

对每个窗口，在参考链上：

- **top-1**：精确 Viterbi（MAP）。用关卡 A 的冻结解码器副本（`gatea_decode.decode_masked`，许可全真，单元测试证明与冻结解码器逐位相同）。
- **FFBS 样本**：从精确 CRF 分布 p(路径 | 窗口) ∝ exp(Σ_i [logit_i(角色) − logit_i(背景)]) 独立抽 64 条完整路径。状态表、转移、外显子上限 128 与冻结解码器完全相同（`_state_table(128)`），tau = 1（势能不缩放）。实现为"后向滤波 + 前向采样"，与"前向滤波 + 后向采样"是同一分布。不做剪枝、不做截断。
- **结构**：每条路径（Viterbi 或样本）转成基因列表（与冻结解码器同一套链提取规则），每个基因 = CDS 外显子元组（基因组坐标）。只保留与参考 CDS 跨度重叠、CDS ≥ 96 bp 的基因。
- **去重**：按基因结构（CDS 链）去重，不按状态路径去重。
- **候选列表**：
  - list@1 = {top-1 的结构}；
  - list@K（K = 5、20、64）= {top-1 的结构} ∪ {前 K 个样本的结构}。
- **oracle@K 命中**：参考 CDS 链精确出现在 list@K 中。

选用 FFBS 64，不做 K-best = 32（综合报告允许二选一）。

## 5. 指标

### 5.1 oracle@K 召回（主指标）
- 物种 s、层 ℓ ∈ {M, H}：抽样参考中 oracle@K 命中率 r_{s,ℓ}(K)；总体数 N_{s,ℓ}。
- 物种估计：R_s(K) = [N_{s,M}·r_{s,M}(K) + N_{s,H}·r_{s,H}(K)] / (N_{s,M} + N_{s,H})。
- 合并估计（10 种）：R(K) = Σ_s [N_{s,M}·r_{s,M}(K) + N_{s,H}·r_{s,H}(K)] / Σ_s (N_{s,M} + N_{s,H})，即 < 10 kb 参考的总体加权召回。
- **增益** G = R(64) − R(1)，单位：百分点。

### 5.2 单剪接点偏移的可回收比例
- 对每个抽样参考，用 top-1 结构在窗口内做 M29 R4 分类（`experiments/C3-CALIB/scripts/long_gene_strata.py:classify`，与关卡 A 的 `gatea_score.score_window` 相同：近邻参考、其他异构体都按窗口内参考计）。
- 单剪接点偏移 = R4 类别 `single_junction_shift`（同外显子数，恰有一个剪接点不同，含 `+endpoint` 子类）。
- **可回收比例** F_SJS = 这些参考中在 list@64 里出现的比例，按 N_{s,ℓ}/n_{s,ℓ} 加权（抽样权重），10 种合并。

### 5.3 描述性指标（不进判定）
- 每个 R4 类别（top-1 的类别）的可回收比例（list@64）；
- oracle@K 曲线（K = 1、5、20、64），合并与逐物种；
- list@K 中不同结构数的均值与中位数；
- 64 个样本中与参考相同的样本比例（参考链的采样后验概率估计）的分布；
- 一致性检查：top-1 在窗口内的命中与全基因组 T2 命中的差（按抽样参考，逐层）。差 > 5 点时在结论中注明窗口效应。

### 5.4 不确定性
- bootstrap 2,000 次，seed 0，在物种 × 层内对抽样参考有放回重抽，重算 G 与 F_SJS，给 95% 百分位 CI。
- **判定用点估计**，CI 只报告。

## 6. 判据（综合报告 §3 原样，跑之前写定）

在 < 10 kb 基因上：

- **GO（做基因级风险训练）**：G ≥ 8 点，**且** F_SJS ≥ 40%。
- **放弃**：G < 4 点。
- **中间**（其余情况，包括 G ≥ 8 但 F_SJS < 40%）：只描述，不立项。

## 7. 计算与预算

- **代码**：`experiments/GATEC-KBEST/`（关卡 A 解码器副本的扩展；不改 `pipeline/` 和其他实验的冻结代码）。单元测试：
  - 小合成格子上 FFBS 样本频率与穷举的精确概率一致；
  - 真实语法（小外显子上限、短序列）上 FFBS 的对数配分函数与冻结 `_forward_messages` 一致，样本频率与穷举一致；
  - 最大积版本的路径 = 冻结 Viterbi 解码器的路径（top-1 = Viterbi）。
- **冒烟**（≤ 1 元）：少量窗口端到端（编码、Viterbi、FFBS 64、打分），测吞吐。
- **正式**：按冒烟实测报元，用户同意后提交。CAU 规则：新隐藏目录 `~/.cache/fontconfig-x2/g12`（不碰 g10、g11），`umask 077`，作业名 `qc_*`，参数放 cfg，`--nodes=1 --gres=gpu:1 --time=<紧>`，ChaoBaiHe 2.4 元/卡·h。环境只读软链接 g10/env。结果拉回后删除。
- 面板基因组均为公开数据，无封存数据。

## 8. 结果

在本节追加，按 §6 机械判定。
