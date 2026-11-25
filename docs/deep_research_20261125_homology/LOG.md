# 两方 AI 协作 deep research：训练 / 预训练时利用同源性（2026-11-25 起）

主题短语：`homology-training`（文件名统一用 `20261125_homology-training_<家>_R<k>.md`）。

起因：用户头脑风暴（原话见任务）——基因在不同物种间有同源性，能否在训练或预训练时利用直系 / 旁系同源、基因家族（结构相似但有差异）让模型学到"基因的本质特征"，提升 de novo 基因结构注释的泛化；甚至基于这种信息做预训练模型。另一部分：借鉴别家架构（重点 GeneCAD），写 `notes/GENECAD_arch_compare.md`，放进第 2 轮及以后的讨论。

与关卡 B 的区别：关卡 B（协议 41，CAU 运行中）测的是**推理时**加同源蛋白 hint 的上限；本课题问的是**训练 / 预训练时**利用同源，推理仍只看目标序列。

参与方：ChatGPT 深度研究（项目「Gene Annotation」）、Gemini Deep Research；Claude Code 作主持人（按 skill 的省额度规则，不做 Claude 网页端，不做本地调研子代理；GeneCAD 架构笔记属于任务本身要求的本地工作，由一个子代理写）。

## 第 1 轮
- 提示：`PROMPT_deep_research_EN.txt`（中立，不含项目细节，只说"gLM 编码器 + LoRA + 精确基因语法 CRF、植物为主"）。
- 2026-11-25 提交（内置浏览器）：
  - ChatGPT 深度研究：项目「Gene Annotation」（此前为空项目），https://chatgpt.com/g/g-p-6b0430add38081918ac46e9efe20bde1-gene-annotation/c/6b06aa6e-13f4-83eb-aa65-513b23d9df42
  - Gemini Deep Research：模式"自动"，来源只勾"搜索"（Gmail、云端硬盘、对话均为 false，JS 核对），https://gemini.google.com/app/884ca83522da6187
- 本地：GeneCAD 架构对比子代理（Opus、medium）→ `notes/GENECAD_arch_compare.md`。
- Gemini 第 1 轮收回（10:53）：页面卡在"整合"阶段，重新打开对话 URL 后显示已完成（报告时间 10:42）。用页面自生成 Blob 下载报告面板全文 → `deep_research/20261125_homology-training_Gemini_R1.md`（52,978 B）。下载同时落了 `~/Downloads/20261125_homology-training_Gemini_R1.md`（sha256 相同，已删）和一个临时文件（已挪进项目）。注意：第一次复制时误拿到 11-24 的旧临时文件 `.Q6L2…gDYC9L`（上一课题的 ChatGPT R3+4），已删除错误副本；~/Downloads 里 11-24 的 4 个旧临时文件属于上一课题，未动。
- ChatGPT 第 1 轮收回（10:54）：研究用时 10 分钟、40 次引用、495 个搜索。报告卡片"导出到 Markdown"，默认名 `deep-research-report.md`（下载前查过 ~/Downloads、~/Desktop 无同名文件）；面板隐藏，文件短暂落盘后被浏览器挪走，由后台拷贝循环截获 → `deep_research/20261125_homology-training_ChatGPT_R1.md`（38,513 B）。~/Downloads 无残留。

## 第 2 轮（互评 + 揭底 + GeneCAD 对比，合并发出）
- 合并原因：我们已有两条结果（T10 加物种无增益、M36 蛋白证据种子适配 −5.8/−7.7）直接反驳两家第 1 名，不揭底的互评会浪费一轮；任务也要求 GeneCAD 对比从第 2 轮起进讨论。所以第 2 轮同时揭底（文字摘要，不给仓库链接）并附架构对比表。第 3 轮改为"仓库 + 跨领域 + 打分收敛"。
- 提示：`discussion/PROMPT_round2_{chatgpt,gemini}_EN.txt`（两份只差"另一家要点"一节）。主持人判断先写：`discussion/20261125_homology-training_Claude_R2.md`。
- 用户 2026-11-25 指示"从第 2 轮起按新流程做"：skill 第 4 节新规矩——收回前确认面板可见；每家每轮回复都下载原文（ChatGPT 普通回复和 Gemini 都用页面 Blob 下载，直接写规定文件名）；每轮开始前 `touch .round_marker`，收尾时清理桌面 / 下载文件夹（有副本的移到废纸篓）。第 1 轮补做清理检查：10:30 之后桌面、下载文件夹无 .md / .pdf / .Q6L2* 残留。
- 发出：ChatGPT（同一对话，普通模式"高"）；Gemini（同一对话，Deep Research 未选，普通模式）。Gemini 窄视口下报告面板遮住输入框，关闭面板后发送。
- ChatGPT 第 2 轮回复在 §3.2 决策表处中断（覆盖问题 1、2 和 3.1；缺 3.2–6）。中断部分用页面 Blob 下载 → `discussion/20261125_homology-training_ChatGPT_R2_partA.md`（20,061 B，逐字页面文本；面板可见，但文件仍以 `.Q6L2…cS9yY3` 临时文件落在 ~/Downloads，已 `mv -n` 改名挪入）。
- 用户在同一对话发了"继续"，ChatGPT 据此启动了一次新的"Round 2 Deep Research 交叉审查"（深度研究，不是接着 §3.2 续写）。
- ChatGPT 第 2 轮深度研究完成（用户补发"继续"后启动，5 分钟、21 条引用、174 个搜索）：报告卡片"导出到 Markdown"（面板可见，落在 ~/Desktop/deep-research-report.md）→ `discussion/20261125_homology-training_ChatGPT_R2.md`（42,659 B）。中断的普通回复保留为 `…_ChatGPT_R2_partA.md`。
- Gemini 第 2 轮：普通模式下两次回复都只露出内部思考（用户补发一条"只输出最终答案"的追问），正文以新版 "Research Report"（11:15）面板呈现。从面板 h2"1. 对另一位审稿人…"起截取页面逐字文本，Blob 下载 → `discussion/20261125_homology-training_Gemini_R2.md`（24,373 B，落在 ~/Desktop 后已挪入）。泄漏的思考部分未保存。
- 第 2 轮清理检查：.round_marker 之后桌面、下载文件夹无 .md / .pdf / .Q6L2* 残留。
- 清理补充：~/Desktop 出现 0 字节的 `20261125_homology-training_ChatGPT_R2_partA.md`（下载占位，sha256 为空文件），已移到废纸篓；项目内副本为 20,061 B 的完整文件。

## 第 2 轮收束 → 第 3 轮（仓库 + 跨领域 + 打分收敛，合并发出）
- 第 2 轮两家高度收敛（详见 `discussion/20261125_homology-training_Claude_R3.md`）：pLM 重排序关卡 C 候选（+ MBR 对照）第 1；有打分的相邻合并 + 分层阈值第 2；在失败的 10 物种语料上做同源引导的未知位标记第 3；一致性正则、同源组预训练淘汰。两家都独立提出 6-bp 池化诊断（已核对代码 `pc2_adapter.py`：每 6 bp 一个均值向量，token 内位置只靠原始 DNA 卷积）。
- 新核实：Tiberius 多支系版 Sci Rep 2026（10.1038/s41598-026-79789-0）；PlantCAD2 Cell Genomics 2026；ANNEVO Nat Methods 2026；PhyloGPN RECOMB 2025；Brassicaceae 23 路 HAL（Zenodo 22137464）与基因家族集（Zenodo 22926478）存在。
- 合并原因：第 2 轮已收敛，单独的仓库轮和打分轮价值低；一条消息里问仓库、撞车检查（pLM 重排序是否已有人做：PSAURON、OMArk、ReelProtein、FINDER 等）、跨领域、对 C1–C8 打分并裁决 4 个分歧。
- 提示：`discussion/PROMPT_round3_EN.txt`（两家相同）。.round_marker 已更新。
- 发出：ChatGPT（同一对话，普通模式，未选深度研究）、Gemini（同一对话，普通模式；提示要求"只输出最终答案、不改报告"）。
- 第 3 轮收回（12:02，面板可见）：ChatGPT 普通回复页面 Blob 下载 → `discussion/20261125_homology-training_ChatGPT_R3.md`（49,231 B）；Gemini 正文在 11:32 的 Research Report 面板（页面另显示"已达到当前用量限额"），从"1. 代码库与可用数据资源核查"起截取 → `discussion/20261125_homology-training_Gemini_R3.md`（23,331 B）。两份都落在 ~/Desktop 后立即挪入；清理检查无残留。
- 第 3 轮新事实核实：ReRanker/Evigan（BMC Bioinformatics 2008，10.1186/1471-2105-9-433）、NetStart 2.0（BMC Bioinformatics 2025，10.1186/s12859-025-06220-2）、《The promise of AlphaFold for gene structure annotation》（NAR 2026，10.1093/nar/gkag369）、PSAURON（预印本 10.1101/2024.05.15.594385）、Salazar 2020 MLM scoring、Effland & Collins 2021 均已核实。Gemini 引的第三方评测 bioRxiv 2025.12.22.695963 未核实。仓库状态见 `REPOS.md` 与 `notes/_repo_check_20261125.tsv`（facebookresearch/esm 已归档）。
- **跳过第 4、5 轮**：揭底已在第 2 轮完成；第 3 轮两家对前三项、淘汰项和 4 个分歧的裁决一致（只有 C1/C3 先后不同），没有需要再互评的新事实。
- 收束：`SYNTHESIS_homology_20261125.md`、`REPOS.md`。
- 用户决定（12:1x）：接受、批准批次 1、批次 2 与 C6 用 CAU、门槛与 ChatGPT 商议后定稿、C8 作评测框架（记入 SYNTHESIS §9）。第 4 轮门槛定稿提示已发 ChatGPT（同一对话，普通模式）：`discussion/PROMPT_round4_thresholds_EN.txt`。
