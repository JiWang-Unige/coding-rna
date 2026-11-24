# 三方 deep research：借鉴 LLM 新方法改进 gLM 基因结构注释（2026-11-24 起）

起因：用户看完系统梳理第二版后提出 8 点（阳性结果不足、Carbon-A 不再作为对手、GLM 注释不是首创、动物缺失、C3 有意义但不足、C4 与 Tiberius/ANNEVO 比与输入长度、双链与系统发育、借鉴 LLM 新架构），要求用三方 deep research 讨论。

## 第 1 轮
- 提示：`PROMPT_deep_research_EN.txt`（中立，不含项目细节）
- 2026-11-24 提交（内置浏览器）：
  - ChatGPT 深度研究：https://chatgpt.com/c/6b05bab5-ced8-83ed-a7cc-68c809be744a （新对话，不在项目）
  - Gemini Deep Research：模式"自动"，来源只勾 Google 搜索；https://gemini.google.com/app/fd4c9767012b4096 （第一次提交没有生成对话，重新提交）
  - Claude 网页端「研究」：https://claude.ai/chat/bd640871-3d94-45c3-9121-45250a4ef22a （账号"记忆"开关是开的，未改；提示要求不用记忆）
- 本地：3 个子代理并行，笔记 notes/A_sota_annotators.md、B_llm_ideas.md、C_strand_phylo_crossdomain.md
- Gemini 第二次提交后先回复"我只是一个语言模型……帮不上忙"（Deep Research 已选、模式自动）；在同一对话补发一条简短请求后生成计划并开始研究。
- Claude 网页端研究页面显示"访问范围：Google Drive、Google Slides"（连接器可用），提示已要求不用连接器；收回报告时检查是否引用了个人文件。
- 本地 v0：`REPORT_v0_local.md`（GeneDecoder arXiv 2505.03377、Attention Residuals arXiv 2603.15031 已用 arXiv API 核实）。
- 第 1 轮收回（17:43–17:46）：三家都通过页面下载（浏览器面板隐藏，文件以 `~/Downloads/.Q6L2SF6YDW.com.anthropic.claudefordesktop.*` 临时文件落盘，复制进 `deep_research/`；临时文件属浏览器，未删）。
  - Claude 网页端：从会话 API 取 artifact 原文 + 118 条引用；ChatGPT：报告卡片"导出为 Markdown"（引用为 turn 标记）；Gemini：页面抽取（末尾混有进度文字）。
- 合并：`REPORT_round1.md`。事实核对子代理 → `notes/D_factcheck_round1.md`。
- 第 2 轮（互评）17:5x 发出：三家各收到另两家的英文要点（`discussion/PROMPT_round2_*_EN.txt`）；Gemini 关掉 Deep Research 改普通模式，Claude 网页端"研究"开关为关。Claude 侧：不看项目的盲审子代理 → `discussion/ROUND2_ClaudeCode_blind.md`。
- 第 2 轮收回：`discussion/ROUND2_{ChatGPT,Gemini,ClaudeWeb}.md`（ChatGPT、Gemini 为页面抽取下载；Claude 为会话 API 原文）。收束：`discussion/SYNTH_ROUND2.md`。
- 第 3+4 轮合并发出（原因：四方已收敛到"先诊断后建模"，第 3 轮单独做仓库与跨领域的价值降低；把揭底和仓库 / 跨领域问题放在一条消息里，问题针对三个关卡）。提示：`discussion/PROMPT_round34_EN.txt`。揭底只给文字摘要，没有给仓库链接。
- Claude 侧第 3 轮：仓库检索子代理 → `REPOS.md`。
- 仓库核对完成：`REPOS.md`。
- 暂停点（用量上限）：第 3+4 轮已发给三家（ChatGPT https://chatgpt.com/c/6b05bab5-ced8-83ed-a7cc-68c809be744a 、Gemini https://gemini.google.com/app/fd4c9767012b4096 、Claude https://claude.ai/chat/bd640871-3d94-45c3-9121-45250a4ef22a ），回复未收回。待办：收回第 3+4 轮 → 第 5 轮打分收敛 → SYNTHESIS。
- 第 3+4 轮收回（18:22）：`discussion/ROUND34_{ChatGPT,Gemini,ClaudeWeb}.md`。三家都排 A → C → B；ChatGPT、Claude 网页端都主张"转向：机制 + 廉价修复"。
- **跳过第 5 轮（打分收敛）**：前 3 名和淘汰项四方已一致（关卡 A 先行；长程连接第 1；MoE / AttnRes / 动态分词 / 时长 / TTT / 加物种淘汰），没有新事实需要互相打分。
- 新核实：CRAIG（PLoS Comput Biol 2007，PMID 17367206）、Galba（BMC Bioinformatics 2023，PMID 37653395）、GeneCAD（2025 预印本）。LTContext 未核实。
- 收束：`SYNTHESIS_arch_20261124.md`。
