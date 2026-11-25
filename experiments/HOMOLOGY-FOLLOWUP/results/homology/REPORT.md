# 同源检索与聚类（D0 / D1 / C8）阶段报告（2026-11-25 13:40；子代理回报，主会话存档）

## 1. 蛋白组（清单：`manifest.tsv`；大文件在 ont `~/coding-rna/data/homology_followup/`，不入库）
- **训练物种（T10 的 10 个）**：RefSeq 蛋白组在 ont `~/coding-rna/data/m34_train/raw/`。
  - 拟南芥 + 水稻共 91,198 条，即 M34 审计用的 T2 库；
  - 每基因取最长蛋白后共 277,459 条，作为 OrthoFinder 输入。
- **面板 10 个物种**：从面板基因组按参考 CDS 链翻译，共 247,709 条。
  - 与 NCBI 官方蛋白逐字相同的比例为 98.5–100%，内部终止 0，起始 M 100%；
  - Themeda 有 213 条 CDS 链重复，去重后 40,992 条。
- **命中口径验证**：用同一解析代码重算 T2、ANNEVO 的精确 CDS 链 F1，9 个物种与报告 31 完全相同，Themeda 因去重高约 0.1。
- 没有碰 testset2。

## 2. D0（判定未出）
- 检索：MMseqs2 18.8cc5c，`-s 7.5 -e 1e-5`，在 ont 上运行。
- 收尾：自动脚本 `homology_08_auto_finish.sh` 在检索结束后生成标签表和 D 值，完成后写 `results/AUTO_DONE`；拉回用 `scripts/homology_fetch_results.sh`。
- 零假设自检：打乱标签后 D = −0.07，CI [−0.65, 0.28]。

## 3. D1（判定未出）
- 同源对用互为最佳命中（RBH），检索进行中；定义见协议 42 §7.3。
- OrthoFinder 完成后按 1:1 orthogroup 复算，需要补比对串的接口（尚未写）。

## 4. C8 OrthoFinder
- 启动：2026-11-25 13:30:57（ont），PID 220700，nice 19，检索和分析各 4 线程，命令 `scripts/homology_07_orthofinder.sh 4 4 -og`。
- 日志：`ont:~/coding-rna/data/homology_followup/logs/orthofinder.log`；输出：`orthofinder_out/`。
- 估时：约 17 CPU 小时，墙钟预计 20 小时以上。

## 5. 待办
1. 等 `AUTO_DONE` 出现，拉回结果，按协议 §3.2 给 D0、D1 判定。
2. 跑只含训练染色体蛋白库的敏感性检索：`homology_02_search.sh trainchrom 4`。
3. OrthoFinder 完成后复算 D1。
