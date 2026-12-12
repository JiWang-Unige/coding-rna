# M34 长基因采样方向偏差：复现、统计与修复（2026-12-12）

来源：Codex 跨仓审阅（2026-12-12）指出「跨度约 50 kb 的基因按基因采样时可能完全抽不到右端；原始两个训练物种 28,469 个 CDS 父转录本中只有 3 个受影响」。

## 偏差是什么
`scripts/m34_common.py::gene_cells`（与 M30 `Labeler.labeled_windows` 同一规则，M36 / M39 有同样的副本）在「按基因采样」（gene-first，占 M34 抽样的 50%）时，只取 CDS 起点所在网格窗口 i 的前后各 2 个窗口（i-2..i+2）。窗口宽 24,576 bp、步长 12,288 bp，所以：
- CDS 跨度超过窗口 i 起点后 36,864 bp（窗口 i+3 的起点），右侧重叠窗口开始被丢掉；
- 超过窗口 i 起点后 49,152 bp（窗口 i+2 的终点），基因右端的碱基在任何 gene-first 窗口里都看不到。
左端不受影响，所以是「方向性」偏差。另一半抽样（全基因组均匀抽窗口）不受影响，右端仍会被随机窗口看到。

## 受影响多少（ont 上用实际训练染色体的注释复算）
`scripts/m34_longgene_audit.py`（两个原始物种）→ `m34_longgene_coverage.json`；`scripts/m34_longgene_audit_allspecies.py`（全部 10 个物种）→ `m34_longgene_coverage_allspecies.json`。

| 范围 | 转录本数 | ≥1 个重叠窗口被丢 | 有碱基永远不在 gene-first 窗口里 |
|---|---:|---:|---:|
| 原始两物种，GFF 全部 CDS 父转录本（训练染色体） | 28,469（与 Codex 一致） | 3（与 Codex 一致；均为水稻：XM_066304282.1 47.0 kb、XM_066306618.1 40.8 kb、XM_066306072.1 33.6 kb） | 1（XM_066304282.1，右端 5,841 bp） |
| 原始两物种，实际进入 gene-first 抽样池的 eligible 基因 | 16,609 | **0** | **0** |
| 8 个新物种，eligible 训练基因 | 187,128 | 1,164（0.62%） | 496（0.27%） |
| 其中 海枣 phoenix_dactylifera | 23,116 | 664 | 296 |

要点：Codex 的 3 个是「有重叠窗口被丢」的口径，其中只有 1 个真的有右端碱基看不到；而且这 3 个都不在 eligible 抽样池里（非主转录本或不满足 eligible 条件），**最终模型 T2（只用拟南芥 + 水稻训练）的 gene-first 抽样实际受影响的基因数是 0**。受影响的只有加了新物种的 T4/T6/T10/k50/k25 臂，比例 0.6%（主要是海枣）。

## 修复
- 新函数 `m34_common.gene_cells_full(span, length)`：返回与 CDS 跨度重叠的全部网格窗口。原 `gene_cells` 不动。
- `m34_schedule.py` 新开关：臂配置里加 `gene_cells='full'` 才用新规则；不加（所有已有臂）等于 `'m30'`，逐位不变。
- 测试 `tests/test_m34_gene_cells_full.py`：复现 50 kb 基因右端缺失、36,864 bp 起丢窗口；新函数等于暴力枚举并完整覆盖；开关缺省与显式 `'m30'` 的抽样逐行相同、`'full'` 能抽到右端窗口且随机流不变。
- 验证：Mac 上 `~/gatea-venv/bin/python -m pytest -q experiments/M34-NTV2-SCALEUP/tests/test_m34_gene_cells_full.py experiments/M34-NTV2-SCALEUP/tests/test_m34.py`（10 passed, 2 skipped：需 ont 数据的两项）；ont 上（代码副本 `~/coding-rna-reorg/experiments/M34-FIXCHECK-20261212`）连同 `test_m34_train.py::test_schedule_regeneration_is_bitwise_deterministic` 用真实目录逐位重生成 T2 / T4 抽样表：13 passed。
- 没有改动任何已有臂、已有抽样表或已训练的模型；没有重训。M36 / M39 的同名副本没改（它们各自的 common 里另有一份）。

## 结论
这个偏差解释不了长基因预测失败：失败是在最终模型 T2 上测的，而 T2 的 gene-first 抽样池里没有一个基因受影响（两个原始物种的 eligible 训练基因中 CDS 跨度 ≥ 24,576 bp 的只有 2 个，全部在拟南芥，且都没有被丢窗口）。长基因的问题要从训练分布里几乎没有长基因、窗口长度和跨窗口拼接/解码上找，见 `docs/review_20261016/47_M34_sampling_fix_and_gateA_reopen.md`。
