# §8.1 A1 / A2 报告（零 GPU，用已有行表）

日期：2026-12-03。脚本 `experiments/INTRON-EDIT/scripts/ie_extra_stats.py`；全表 `tables.md`，数字 `ie_extra_stats.json`（均在本目录）。输入只有 `results/rows_<tool>_<species>.tsv` 与 `results/junction_rows_<tool>.tsv`，6 个工具 × 4 物种 × 2,640 记录，无新运行、无 GPU、无 credits（本地 Mac，约 10 秒，numpy 2.0.2，virtualenv 在 scratchpad）。bootstrap 与 §3 相同：2,000 次、`default_rng(0)`、物种内重抽样（物种间固定）、百分位 95% CI；同一组重抽样索引用于全部工具（因此工具间差是同样本配对）。

## 实现细节（均在看结果前由脚本固定，§8.1 未规定的部分在此声明）
- A1 分类：失败 = L 集 WT 整链未命中（`hit=0`）。按 `junction_rows` 字段依次判：`ngenes=0` → (iv)；否则 `tj=1` → (i)；否则 `left` 或 `right` 为 1 → (ii)；否则 (iii)。rescue = 该类 WT 失败样本在 short_2k 下整链 `hit=1` 的比例；对照同时报 sham_del；(ii)–(iv) 另报 short_2k 下目标 junction 恢复率（`tj`）。占比与 rescue 率的 CI 是比率的 bootstrap（物种内重抽样）。**主分析 + 链参考（n=128，Helixer 在短输入中不输出 − 链，按 §6.2），全部样本（n=240）同时报告。**
- A2 Δ = hit(sham_ins_8k) − hit(ext_8k)（整链 `hit`，S 集，样本配对）；两工具之差在同一样本上取 Δ_a − Δ_b 后 bootstrap；p = 2·min(#{draw≤0}+1, #{draw≥0}+1)/2001（双侧，加 1 平滑，故最小 p≈0.001），15 对做 Holm。**主分析用全部 240 个 S 样本（§3 同口径）**，仅 + 链（120）作 Helixer 敏感性。
- 剂量斜率：logistic（logit 链接），对 WT、ext_4k、ext_8k、ext_16k 四个条件，物种为固定效应（4 个截距），一个共同斜率，岭惩罚 0.01（防止 T2 在 ext_8k/16k 近乎全 0 时的完全分离），阻尼牛顿法。剂量 x = log2(被编辑内含子长度/kb)；WT 的长度用该样本实际内含子长度（由 ext_4k 与 WT 记录长度之差反推：L0 = 4000 − (reclen_ext_4k − reclen_WT)，S 集中位 0.18 kb，见 json `L0_kb_median`），ext 条件用 4/8/16 kb；敏感性分析用序数 x = 0,1,2,3。bootstrap 按样本重抽样（四个条件随样本一起），斜率差用同一组抽样。斜率单位 logit/（log2 长度倍增）。该编码与岭系数是实现选择，预注册未规定，已如实声明；两种编码的结论一致。
- 脚本首次运行时 Newton 迭代偶发数值溢出，仅加了步长阻尼（上限 3）后重跑，没有改其他任何选择。macOS Accelerate 的 matmul 对正常输入也会抛 RuntimeWarning，已用独立 einsum 核对梯度（<1e-13）与所有斜率有限。

## A1：天然长基因 L 集的失败类型分层

### 判定（§8.1 预写读法：若 (i) 占失败 ≥ 50%，则"缩短不挽救"主要因为错误不在被编辑的 junction 上，写入正文；否则如实描述）
**六个工具在主分析（+ 链）与全部样本中，(i) 占 WT 失败的比例点估计均 < 50%，读法条件不满足，如实描述，不写成"主要因为错误不在 junction 上"。** 最接近的是 Helixer：46.9% [36.7, 56.8]（CI 跨 50%，不能排除 ≥ 50%；全部样本 25.0% [19.1, 30.9]）。

L 集 WT 失败样本的类型构成（+ 链，% [CI]；n 为样本数）：

| 工具 | WT 命中 | 失败数 | (i) junction 对、整链错 | (ii) junction 错、一端对 | (iii) 两端都错 | (iv) 无同链重叠预测基因 |
|---|---|---|---|---|---|---|
| Helixer | 25.0% | 96 | 46.9 [36.7, 56.8] (45) | 26.0 [18.0, 34.7] (25) | 8.3 [3.3, 14.0] (8) | 18.8 [11.8, 26.0] (18) |
| Vipsania ft | 49.2% | 65 | 40.0 [28.3, 51.6] (26) | 12.3 [4.9, 21.1] (8) | 12.3 [4.8, 21.3] (8) | 35.4 [24.6, 47.0] (23) |
| Tiberius | 52.3% | 61 | 32.8 [20.8, 44.4] (20) | 29.5 [19.0, 40.7] (18) | 14.8 [7.0, 23.7] (9) | 23.0 [12.5, 33.8] (14) |
| Carbon-A 未过滤 | 60.2% | 51 | 41.2 [27.8, 54.2] (21) | 5.9 [0.0, 13.5] (3) | 11.8 [3.9, 21.2] (6) | 41.2 [28.1, 55.1] (21) |
| T2 | 4.7% | 122 | 0.8 [0.0, 2.5] (1) | 61.5 [53.6, 69.4] (75) | 19.7 [12.9, 26.4] (24) | 18.0 [11.9, 24.4] (22) |
| ANNEVO | 53.9% | 59 | 40.7 [28.1, 52.4] (24) | 23.7 [13.8, 35.3] (14) | 13.6 [6.0, 22.4] (8) | 22.0 [12.1, 32.8] (13) |

（全部样本版见 `tables.md`；(i) 占比 Helixer 25.0、Vipsania ft 33.3、Tiberius 29.2、Carbon-A 36.1、T2 0.9、ANNEVO 32.1，Helixer 的 − 链样本多落入 (iii)/(iv)。）

### short_2k 下各类的 rescue 率（整链错→对；+ 链；括号内为命中数 / sham_del 对照）
| 工具 | (i) | (ii) | (iii) | (iv) | 全部失败 |
|---|---|---|---|---|---|
| Helixer | 0/45 (sham 4/45) | 6/25 = 24.0% [8.7, 42.3] (sham 1/25) | 0/8 | 0/18 | 6.2% [2.0, 11.7] (sham 5.2%) |
| Vipsania ft | 0/26 | 3/8 (sham 0) | 2/8 (sham 0) | 1/23 | 9.2% (sham 0) |
| Tiberius | 3/20 (sham 2) | 5/18 = 27.8% (sham 3) | 0/9 | 0/14 | 13.1% (sham 8.2%) |
| Carbon-A | 2/21 (sham 1) | 1/3 | 0/6 | 0/21 | 5.9% (sham 2.0%) |
| T2 | 0/1 | 32/75 = 42.7% [32.0, 53.8] (sham 1) | 10/24 = 41.7% (sham 0) | 1/22 | 35.2% [27.2, 43.5] (sham 0.8%) |
| ANNEVO | 2/24 | 5/14 = 35.7% (sham 4) | 0/8 | 0/13 | 11.9% (sham 13.6%) |

### 解读（数字均出自上表与 `tables.md`）
1. **目标 junction 已对但整链仍错的样本，缩短几乎不挽救**：非 T2 的五个工具合计 (i) 类 short_2k rescue 为 7/136 = 5.1%（Helixer 0/45、Vipsania ft 0/26、Tiberius 3/20、Carbon-A 2/21、ANNEVO 2/24），与 sham_del 同量级（Helixer 4/45、Tiberius 2/20、Carbon-A 1/21、ANNEVO 4/24）。这符合预期：这些样本的错误在别处，缩短被编辑内含子无从修复。这部分占失败的 33–47%（T2 除外），是"缩短不挽救"的一部分原因，但**不是多数原因**。
2. **其余 53–67% 的失败里 junction 本身（或整个基因）是错的**：(ii)+(iii)+(iv)。其中少量 rescue 集中在 (ii)（至少一端对）：Helixer 24.0%、Tiberius 27.8%、ANNEVO 35.7%，且 Helixer 在该类的 short_2k 对 sham_del 为 6/25 对 1/25；(iii)、(iv) 几乎为 0。也就是说，缩短有小幅 junction 层面的帮助（与 §6.5 的 +6 pp 方向一致），但天然长基因的失败大多不是靠缩短一个内含子能解决的：约四分之一到五分之二是根本没有同链重叠预测基因（(iv)，Vipsania ft 35.4%、Carbon-A 41.2%）。
3. **T2 是另一种形态**：失败几乎全落在 (ii)/(iii)（81.2%），(i) 仅 1 个；short_2k 对 (ii) 与 (iii) 的整链 rescue 为 42.7% 与 41.7%，对 sham_del 几乎为 0（1/75 与 0/24），与 §6.6 "T2 在长内含子上的失败就是该 junction 的失败"一致；(iv)（无预测基因）几乎不被挽救（1/22）。
4. 判定用词建议：正文不能写"缩短不挽救是因为错误不在被编辑 junction 上"；可写"约 1/3–1/2 的天然长基因失败（T2 除外）发生在被编辑 junction 之外，缩短对这部分无效；其余失败在 junction 本身，缩短仅对至少一端已对者有小幅帮助（Helixer、Tiberius、ANNEVO 24–36%），对两端都错或无预测基因者基本无效"。

## A2：工具间诱导失败配对差与剂量斜率

### 各工具诱导失败 Δ = hit(sham_ins_8k) − hit(ext_8k)（全部 240 个 S 样本，pp [CI]）
Helixer 14.2 [10.0, 18.8]；Vipsania ft 14.6 [10.8, 19.2]；Tiberius 22.5 [17.5, 27.9]；Carbon-A 12.5 [8.3, 17.1]；T2 60.4 [54.6, 66.7]；ANNEVO 18.8 [13.8, 24.2]。（仅 + 链：Helixer 28.3 [20.0, 36.7]，其余基本不变——Helixer 在全部样本里被 − 链零命中稀释。）

### 15 对配对差 Δ_a − Δ_b（pp [CI]，bootstrap 双侧 p，Holm）
| a vs b | 差 [CI] | p_Holm |
|---|---|---|
| T2 vs Helixer / Vipsania ft / Tiberius / Carbon-A / ANNEVO | +46.2 [39.2, 52.9] / +45.8 [39.2, 52.5] / +37.9 [30.4, 45.0] / +47.9 [40.8, 55.0] / +41.7 [34.6, 48.8] | 均 0.015 |
| Tiberius vs Helixer | +8.3 [2.5, 14.2] | 0.045 |
| Tiberius vs Carbon-A | +10.0 [4.2, 15.8] | 0.020 |
| Tiberius vs Vipsania ft | +7.9 [2.5, 13.3] | 0.056 |
| ANNEVO vs Carbon-A | +6.2 [1.2, 11.7] | 0.105 |
| Helixer vs Vipsania ft / Carbon-A / ANNEVO | −0.4 / +1.7 / −4.6（CI 均跨 0） | 1.0 / 1.0 / 0.88 |
| Vipsania ft vs Carbon-A / ANNEVO；Tiberius vs ANNEVO | +2.1 / −4.2 / +3.8（CI 跨 0） | 1.0 / 0.94 / 0.94 |

（"Δ_a − Δ_b" 的符号：Δ 大者诱导失败更重。表中把 T2 与 Tiberius 写在前面，符号已按"前者 − 后者"换算；原始表在 `tables.md`，a/b 顺序为 Helixer, Vipsania_ft, Tiberius, CarbonA_unf, T2, ANNEVO。）

读法（描述性）：T2 的诱导失败显著大于其余五个工具（Holm 后全部 p = 0.015，是 2,000 次 bootstrap 能达到的最小量级）；其余五个工具之间只有 Tiberius 明显高于 Helixer 与 Carbon-A（Holm p < 0.05），Vipsania ft、Helixer、Carbon-A、ANNEVO 彼此不可区分。仅 + 链的敏感性分析里，Helixer 的 Δ（28.3）高于 Vipsania ft 与 Carbon-A（Holm p = 0.063 与 0.015），说明 Helixer 与 Carbon-A 的排序受 − 链稀释影响；T2 与其余工具的差在两种口径下方向与显著性一致。

### tool × 长度 剂量斜率（logit / log2 长度倍增；物种固定效应；[CI]）
| 工具 | log2 长度编码 | 序数编码（敏感性） |
|---|---|---|
| Helixer | −0.21 [−0.27, −0.16] | −0.49 [−0.65, −0.37] |
| Vipsania ft | −0.18 [−0.23, −0.14] | −0.43 [−0.53, −0.36] |
| Tiberius | −0.21 [−0.26, −0.16] | −0.42 [−0.52, −0.34] |
| Carbon-A | −0.12 [−0.16, −0.08] | −0.27 [−0.35, −0.20] |
| T2 | −0.59 [−0.68, −0.54] | −2.12 [−2.38, −1.94] |
| ANNEVO | −0.30 [−0.36, −0.26] | −0.77 [−0.88, −0.68] |

斜率工具间差（log2 编码，Holm）：T2 比其余五个都陡（差 0.38–0.47，Holm p = 0.015）；ANNEVO 比 Helixer、Vipsania ft、Tiberius、Carbon-A 陡（差 0.09–0.18，Holm p 0.044 / 0.015 / 0.015 / 0.015）；Carbon-A 比 Helixer、Vipsania ft、Tiberius 平（差 0.09、0.06、0.09，Holm p 0.018 / 0.035 / 0.015）；Helixer、Vipsania ft、Tiberius 三者彼此不可区分（Holm p 0.72–0.86）。序数编码的结论相同（Helixer–Tiberius 等同样不可区分）。仅 + 链时 Helixer 斜率 −0.26，与 ANNEVO 也不可区分（p_Holm 0.83）。排序：T2 ≫ ANNEVO > {Helixer, Tiberius, Vipsania ft} > Carbon-A（陡 → 平）。

注意：Δ 的排序（Tiberius 高于 ANNEVO 略）与斜率排序（ANNEVO 更陡）不同，因为 Δ 只比较 ext_8k 与 sham 一个剂量点，而 ANNEVO 的失败主要出现在 ext_16k（命中 64.2 → 10.0%，ext_8k 为 45.8%），斜率把 16 kb 点也计入。

## 小结与对 §9 / 正文的使用建议
- A1：预写读法不满足（(i) < 50% 对全部工具）；写成"约 1/3–1/2 的失败在被编辑 junction 之外，其余失败在 junction 本身或根本没有预测基因；缩短只对至少一端已对者有小幅帮助"。T2 例外（几乎全部失败在被编辑 junction 上，且缩短 rescue 约 35%，sham 约 1%）。
- A2：T2 的内含子长度敏感性（Δ、斜率）显著强于其余五个工具；其余工具中 Carbon-A 最平、ANNEVO 在 16 kb 处最陡；Helixer、Vipsania ft、Tiberius 的剂量斜率不可区分。描述性，无通过门槛。
- 局限：全部为已有行表的二次分析；A1 各类样本数小（(ii) 在 Carbon-A 仅 3 个，rescue CI 很宽）；斜率的岭与剂量编码是实现选择；p 值最小分辨率约 0.001（2,000 次重抽样）；L 集 + 链 n=128、全部 240，S 集 + 链 n=120、全部 240，样本来自 4 个物种各 60，物种间固定。
