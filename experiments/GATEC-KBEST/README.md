# GATEC-KBEST：协议 39 的 FFBS oracle@K 覆盖率（关卡 C）

协议：`docs/review_20261016/39_gateC_kbest_coverage_protocol.md`（判据在任何结果之前写定，代码不改判据）。

## 文件
- `scripts/gatec_prep.py`：Mac 上从 `~/c3-data` 抽样（每物种 CDS 跨度 < 10 kb 的参考，漏层 M / 中层 H 各 min(200, N)，`default_rng(0)`），窗口 = CDS 跨度 ±20 kb。输出 `data/panel_totals.json`（含总体 N_M、N_H）、`data/windows_manifest.json`、`data/windows_request.tsv`。
- 窗口序列：ont 上用关卡 A 的 `gatea_extract.py` 从 `/home/ji/coding-rna/data/panel/prepared/<物种>/genome.fa` 切出。`data/windows.fa`（172 MB，不入库），sha256 见 `data/SHA256SUMS`。
- `scripts/gatec_ffbs.py`：精确全基因语法 CRF（冻结 `_state_table(128)`）上的批量 FFBS（后向滤波 + 前向 Gumbel-max 采样）与最大积解码，torch，GPU/CPU 通用。
- `scripts/gatec_infer.py`：每窗口编码一次（M34 `region_potentials`，pc2，T2，tau = 1，参考链），top-1 用关卡 A 的冻结解码器副本 `gatea_decode.decode_masked`（许可全真），FFBS 64 个样本，写 `res/<id>.json`。
- `scripts/gatec_score.py`：oracle@K（K = 1、5、20、64），top-1 的 R4 类别（复用 `gatea_score.score_window`），总体加权，bootstrap 2000（seed 0），§6 机械判定。
- `cau/`：`rc.sh`（作业）、`submit_c.sh`、`cfg/*.env`、`smoke_ids.txt`。CAU 目录 `~/.cache/fontconfig-x2/g12`；环境是 `g10/env` 的只读软链接，PlantCAD2 权重是 `g10/home/plantcad2_work` 的软链接。
- `tests/`：`~/gatea-venv/bin/python -m pytest -q experiments/GATEC-KBEST/tests`（合成格子与真实语法小上限上，样本频率 = 穷举精确概率；对数配分函数 = 冻结 `_forward_messages`；最大积路径 = 冻结 Viterbi；前端补齐不改变分布）。
