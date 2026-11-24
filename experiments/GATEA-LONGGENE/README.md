# GATEA-LONGGENE：协议 38 §4 的 A2 / A1 oracle 解码

协议：`docs/review_20261016/38_gateA_long_gene_diagnosis_protocol.md` §2、§4、§6（判据已写定，代码不改判据）。

## 文件
- `scripts/gatea_prep.py`：Mac 上从 `~/c3-data` 算面板 T2 总量（与报告 31 的 T2 F1 表逐物种一致）、抽样（每物种 min(200,N) 条，numpy `default_rng(0)`）、窗口（CDS 跨度 ±20 kb，裁到 contig）。输出 `data/panel_totals.json`、`data/windows_manifest.json`、`data/windows_request.tsv`。
- `scripts/gatea_extract.py`：在 ont 上从面板 `prepared/<物种>/genome.fa` 切窗口序列（顺序扫描，nice 19）。`data/windows.fa`（111 MB，不入库）、`data/SHA256SUMS`。
- `scripts/gatea_masks.py`：B / A2 / A1 的角色许可掩码（定向坐标，'-' 链用 L-1-p 映射）。
- `scripts/gatea_decode.py`：冻结 skyline 解码器的带许可掩码副本（B 与冻结解码器逐位相同，单元测试）。角色编号：0 背景，1-3 CDS，4-6 内含子，7-9 供体，10-12 受体，13 起始，14 终止（`pipeline/m28/src/m28/labels.py:3-6,13`）。
- `scripts/gatea_infer.py`：同一窗口编码一次（M34 `region_potentials`，pc2，T2 step 2304，只算参考链）、解码三次。
- `scripts/gatea_score.py`：精确 CDS 链命中、窗口预测基因数、R4 拆分 / 融合（复用 `long_gene_strata.classify`）。
- `scripts/gatea_extrapolate.py`：§4.4 外推、bootstrap（2000 次，seed 0）、§4.5 机械判定、一致性检查。
- `cau/`：`rg.sh`（作业）、`submit_g.sh`、`cfg/*.env`、`smoke_ids.txt`。
- `tests/`：`~/gatea-venv/bin/python -m pytest -q experiments/GATEA-LONGGENE/tests`。
- `results/smoke/`：CAU 冒烟输出。
