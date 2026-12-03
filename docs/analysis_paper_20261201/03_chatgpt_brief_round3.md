第 3 轮：你第 2 轮建议的 P1、P2 和 Helixer 机制测试都做完了（用了 Baobab，约 555 credits）。请据此给出最终判断。

## 1. 反事实内含子编辑：六个工具全部完成
设计不变：4 个物种（hakea、akebia、zizania、dryas）。S 集是每种 60 个短内含子基因，把中间那个内含子延长；L 集是每种 60 个最长内含子为 6–20 kb 的天然基因，把这个内含子的中段删短。CDS 逐碱基不变。sham_ins_8k 是同一段 8 kb 插在基因上游侧翼，输入总长度与 ext_8k 逐样本相同。所有记录 ≤ 64,152 bp。窗口命中与全基因组命中之差，除 Helixer 外都 ≤ 5 点。Helixer 在短输入上不输出负链基因，这是已知的 GitHub issue #197，所以 Helixer 只用正链。

S 集整链命中（%），依次为 WT / ext_4k / ext_8k / ext_16k / sham_ins_8k / ext_8k_shuf：
- Helixer（正链）53.3 / 28.3 / 25.8 / 14.2 / 54.2 / 27.5
- T2 61.7 / 23.3 / 0.8 / 0.0 / 61.3 / 4.2
- Tiberius 62.5 / 42.9 / 38.8 / 31.7 / 61.3 / 41.7
- Vipsania ft 57.5 / 46.2 / 43.3 / 25.0 / 57.9 / 46.2
- ANNEVO 64.2 / 51.7 / 45.8 / 10.0 / 64.6 / 52.5
- Carbon-A 63.3 / 54.2 / 49.6 / 43.3 / 62.1 / 55.8

预写的 G1 判据（sham − ext_8k ≥ 10 点且 CI 下界 > 0）**六个工具全部满足**：Helixer +28.3、T2 +60.4、Tiberius +22.5、ANNEVO +18.8、Vipsania +14.6、Carbon-A +12.5。被编辑 junction 层面的方向一致，例如 Tiberius 75.8 → 43.8，sham 75.4。ext_8k_shuf（二核苷酸打乱的填充）与 ext_8k 几乎相同。

L 集（缩短天然长内含子）：**只有 T2 被挽救**（整链 7.1 → 40.8；junction 净 rescue 比 sham 多 +33.8 [27.9, 39.6]）。公开工具整链只变化 +0.4 到 +4.6，junction 净 rescue 有小而显著的恢复（Helixer +8.6、Vipsania +6.2，均 < 10）。天然长基因里，目标 junction 已经预测对、但整链仍错的约占一半以上。

## 2. Helixer 机制（固定网络输出，只改后处理，零 GPU）
- HelixerPost 的 edge-threshold 从 0.1 降到 0.01：ext_8k 的 junction 恢复 0 点。
- 填充区里流失的 intron 概率几乎全转给了 intergenic：ext_8k 的 intron argmax 63%，S/WT 为 88%；CDS+UTR argmax 只有 1.2%，与 sham 相差 < 1 点。
- HelixerPost 源码（hmm.rs）没有内含子长度先验。对整条记录统一给 intron 类加偏置（β ≤ 1.0），junction 只恢复 +7.5 [2.5, 13.3]，不到 10 点；错误合并仅 +0.39 点。
- 结论：长度效应主要发生在网络表示层（内含子一长，中段被判为 intergenic），不在解码 / 后处理层；简单的后处理缓解不够。

## 3. 未解决 / 注意
- ANNEVO 在 8 → 16 kb 骤降（45.8 → 10.0）。它的推理窗口是 30,720 + 两侧各 5,120 bp，可能与窗口几何有关，但我们只有 8 kb 的 sham，没有 16 kb 的 sham。
- Vipsania ft 是在编辑后的 FASTA 上自监督微调的，与面板在整基因组上微调不同。
- 全部结果都来自同一组 4 个物种的 discovery 样本，还没有在新的 locus / assembly 上做确认性复现。
- 天然 junction 还没有用 RNA-seq 支持的高可信子集重做；NTv3、GeneCAD 不在比较中。
- 你第 2 轮提的 UniSplicer、Splam、拟南芥 U2 内含子三篇我们尚未核实。

## 请回答
1. 现在的最终裁决：值不值得写？一句话核心 claim 和 4 张主图怎么排？
2. 投哪个期刊、投稿顺序？与 NTv3（长基因召回更好）、Tiberius 多类群（CDS 长度分层）相比，我们的增量怎么表述最站得住？
3. 投稿前**必须**补的（会被直接拒的缺口）与可以留到修稿的，各列出来，给 GPU 卡时估计。特别是：确认性复现要多大规模？ANNEVO 的 16 kb sham 要不要做？RNA 支持的天然 junction 要不要做？
4. "延长诱导失败、缩短不挽救天然长基因"这个不对称，在文章里怎么讲才诚实又有用？
5. 给使用者的可操作建议能写什么（例如长内含子物种选哪个工具、哪些基因的注释要人工复核）？Helixer 后处理调参无效这个阴性结果放正文还是补充？
