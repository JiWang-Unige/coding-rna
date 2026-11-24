# PANEL-GENECAD：GeneCAD 在 CAU HPC 上的环境与速度测试（2026-11-25）

只做了环境和速度测试，没有跑面板，没有打分。

## 版本
- 仓库 `plantcad/genecad` main，commit `f641abde6149deb71284fac3e549b524214a0b6b`，版本 0.6.1（可编辑安装）。README 的 `install_release.sh` 装的是 0.6.0 wheel，这里用 0.6.1 源码。
- 模型（plant 模式，经 hf-mirror.com）：头 `plantcad/genecad_plant`（snapshot 21c98c7f），基座 `emarro/pcad2-200M-cnet-baseline`，精修 `plantcad/reelprotein` + `Rostlab/prot_t5_xl_half_uniref50-enc`。**ReelProtein 精修是 `genecad predict` 的第 8/8 步，最终 GFF 必经；它需要 ProtT5，第一次因没预下载而在第 8 步失败，补下载后续跑成功。**
- 环境 `~/.cache/fontconfig-x2/g11/env`（conda-forge Python 3.12 + cuda-toolkit 12.6 + gcc12），pip：torch 2.7.1（PyPI 版是 cu126，不是 README 的 cu128；驱动 575 可用）、transformers 4.57.6、numpy 2.1.3、numba 0.61.2、triton 3.3.1、xgboost 3.4.1，完整 `speedtest/logs/freeze.txt`。
- 从源码编译（CPU 分区 LiuLiHe，TORCH_CUDA_ARCH_LIST=8.9，`--no-build-isolation`）：causal-conv1d 1.5.0.post8、mamba-ssm 2.2.4（PyPI sdist 缺 csrc，改用 GitHub tag tar 包，经 ghfast.top）、flash-attn 2.8.3。**flash-attn 预编译 wheel 需要 GLIBC 2.32（集群 2.28），不能用**；源码构建只编 sm_80 SASS（4090 的 sm_89 可运行）并关掉反向核（仅推理），24 核 7.9 分钟。torch 2.7.1 的 cxx11 ABI=True。
- GPU 节点：RTX 4090 24 GB，驱动 575.57.08。
- 命令（见 `cau/run.sh`、`cau/cfg_speed.env`、`cau/submit.sh`）：`genecad predict -i sub.fa -o out -s sp -m plant --cpu-workers 8`（批大小自动 = 20，decoder = hybrid，默认参数）；`sbatch -p ChaoBaiHe --nodes=1 --gres=gpu:1 --cpus-per-task=10 --mem=60G --time=01:00:00`。

## 速度测试
输入：Dryas octopetala 的 NC_141374.1（染色体 9，20.286 Mb，大写版，取自 `PANEL-P6/genomes/dryas_octopetala.nuclear.upper.fa`，md5 d715ef20…）。

| 阶段 | 墙钟 | 说明 |
|---|---:|---|
| 抽取序列 + 加载模型 | 107 s | 04:18:20–04:20:06 |
| GPU 逐碱基预测 | 1,320.7 s | 窗口 8192、步长 4096，双链；**15.4 kbp/s**（README 的 A100 为 17.7 kbp/s） |
| CPU：Viterbi、GFF 导出、过滤、ORF 修复、hybrid 解码 | 329 s | 8 个 CPU worker，期间 GPU 空占 |
| ReelProtein 精修（2,155 条候选蛋白） | 130 s | 嵌入 101 s；续跑作业总计 153 s |
| **合计** | **约 1,886 s = 31.4 min** | **93 s/Mb，38.7 Mb/h** |

- 峰值显存：预测阶段 17.1 GB（batch 20，GPU 利用率约 95%）；精修阶段 22.0 GB（ProtT5 按空闲显存自动撑大，不是下限）。
- 输出：2,155 基因 / 2,155 mRNA / 11,632 CDS（Dryas 此染色体，无评分）；`out/sp1/sp_GeneCAD_final.gff` md5 cf80640c55d71ffd7c16490f8a076125，另存 hybrid GFF 与 ORF 报告。中间文件约 1.2 GB（60 MB/Mb），面板跑要加 `--clean-intermediates`。
- 实际花费：GPU 34.4 min（含两次失败的几十秒）约 1.38 元；CPU 构建 5.8 核时约 0.29 元；**合计约 1.7 元**。

## 面板全量估计
基因组总长取报告 31 §1.3：核心 10 种整核 5,123.9 Mb（`nuclear.upper.fa` 全部序列），其中计分主序列 4,793.3 Mb（119 条）。

| 方案 | GPU 小时 | 元（2.4/卡时） | 加 30% 余量 |
|---|---:|---:|---|
| 整核 5,123.9 Mb，一条命令 | 132.4 | 318 | 172 h / 413 元 |
| 仅主序列 4,793.3 Mb（需按序列长度选条目） | 123.8 | 297 | 161 h / 386 元 |
| 拆阶段：GPU 只做预测+精修（76.8 s/Mb），CPU 解码另在 LiuLiHe 跑（约 9 元） | 109.3 | 262 + 9 | 约 353 元 |

- 一块 4090 串行约 5.5 天；本账号 GPU 队列不稳（精修续跑排了约 2.3 小时），实际墙钟要更长。
- 外推是线性的；大染色体上 CPU 解码（hybrid 约 0.05 GB 内存/Mb）与预测的缩放没测，故留 30% 余量。数千条小 scaffold 的物种（Rhynchospora 1,505 条、Akebia 913 条）按设计分组解码，启动开销未测。
- 约 17.7 kbp/s 的 A100 在同一代码上约快 15%，但 JuMaHe 3.6 元/卡时更贵，4090 仍更省。

## 清理
CAU 上已删除输出、输入 FASTA、Triton 缓存、pip/conda 缓存；保留 `g11/env`（12 GB）、`g11/hf`（6.3 GB 权重）、`g11/repo`、构建源码。g10 未动。
