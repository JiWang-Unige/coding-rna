# GATEB-HOMOLOGY：协议 41 的同源蛋白 hint 上限（关卡 B）

协议：`docs/review_20261016/41_gateB_homology_hint_protocol.md`（判据在任何比对、解码之前写定；代码不改判据）。

## 文件
- `scripts/gateb_prep.py`：Mac 上从 `~/c3-data` 与 `data/dev_truth.json` 抽样。面板随机块（每物种 40 × 250 kb，`default_rng(0)`）、长基因窗口（每物种 min(150, N10)，CDS 跨度 ≥ 10 kb）、DEV 切块（拟南芥 NC_003071.7、水稻 NC_089044.1，连续 250 kb）。输出 `data/{blocks,long,dev}_manifest.json`、`data/request.tsv`、`data/species_codes.json`（CAU 上用代号 v01–v12）。
- `data/dev_truth.json`：ont `data/m34_train/catalog/<物种>/transcripts.jsonl` 中验证染色体上的 `CDS_assessable_primary` 转录本（只读取出）。
- `data/panel_totals.json`：关卡 A 的面板 T2 总量（副本）。
- `scripts/gateb_hints.py`：miniprothint 输出 → 紧凑 hint 表（C = 代表性比对的 CDS，I = hc ∪ miniprothint 的内含子）→ 定向 hint 势能 H [L, 15]；打乱偏移。
- `scripts/gateb_extract.py`：CAU CPU 作业里从 gz 基因组切窗口序列。
- `scripts/gateb_infer.py`：GPU 作业。DEV 网格（w0 与 6 个正值）→ 自动选 w* → 面板块（两条链）与长基因窗口（参考链）上解 T2 / H / S 三个条件。编码沿用 M34 `region_potentials`（pc2，T2），解码用关卡 A 的 `gatea_decode.decode_masked`（许可全真）。
- `scripts/gateb_score.py`：块计数、DEV 选权、面板外推、bootstrap（2000，seed 0）、一致性检查、§6 机械判定。
- `scripts/gateb_coverage.py`：hint 覆盖率（全部面板参考、≥ 10 kb 层、DEV）。
- `cau/`：`setup_m.sh`（登录节点装 miniprot 0.18、boundary scorer、miniprothint 07cc5abe）、`run_c.sh`（CPU：比对 + hint + 切窗口）、`run_g.sh`（GPU）、`sub.sh`、`cfg/*.env`。CAU 目录 `~/.cache/fontconfig-x2/g14`。
- `tests/`：`~/gatea-venv/bin/python -m pytest -q experiments/GATEB-HOMOLOGY/tests`（hint 方向两条链、真实基因结构在两条链上被 hint 拉回、w = 0 与冻结解码器逐位相同、打乱范围、块计数与外推手算）。

## 结果（2026-11-25）
见协议 41 §8。判定：**中间**（面板中位 F1 +2.47 [+0.95, +4.22]；≥ 10 kb 召回 +12.2 [+9.9, +14.6]；打乱 hint −0.48 / +1.3）。w\* = 0.01（DEV 上所有正值都低于 w = 0）。实际花费约 6.15 元。
链文件（results/full/chains/，33 MB）与 hint 表（results/hints/，26 MB）只留本地，不进 git。
