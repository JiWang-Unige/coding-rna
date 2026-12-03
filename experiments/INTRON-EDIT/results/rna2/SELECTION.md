# §10.1 R2 选择记录（计算之前写定，2026-12-03）

数据源：NCBI FTP 注释目录的 `*_rnaseq_runs.txt` 与 `*_annotation_report.xml`（RunStats 列表，二者一致）= RefSeq Gnomon 注释证据 run；ENA portal API（`tax_tree(<taxid>)`，read_run）列出该物种全部公开 run。元数据存于 `meta/`。

## 证据 run（须排除）
- akebia_trifoliata（GCF_017979445.1-RS_2026_07）：176 个 run（DRR822499…，PRJDB38219 等），全部在 ENA 的 217 个 run 中。
- hakea_prostrata（GCF_041222555.1-RS_2026_10）：28 个 run（ERR2040151/2、SRR22135859–884，PRJEB21674、PRJNA896696）。

## 候选与规则操作化（只用元数据，不看任何比对结果）
合格独立 run = 不在证据列表；Illumina 双端短读；RNA 来源（library_source 为 TRANSCRIPTOMIC/METATRANSCRIPTOMIC，或 library_selection=Oligo-dT / 标题明示 RNA-Seq）；读数 ≥ 5 M 对（深度下限，避免 0.1–3 M 的小 run 无法支持长内含子 junction；此下限在选择时写定）。再按"组织不同优先，release 日期最新优先，同日按 accession 降序"取 ≤ 6。

### akebia_trifoliata：ENA 共 217 run，其中 176 为证据 run，41 个非证据
- 非 RNA 或不合格（WGS/Hi-C/PacBio/amplicon/WGA；SRR12805495 WGS PCR 文库 206 M 对、基因组重测序）：排除。
- 小 RNA 类 run，读数 < 5 M 排除：SRR24723893（果皮 RNA-Seq，0.70 M，PRJNA975838）、SRR22271160–66（Oligo-dT 叶，0.1–3.4 M，PRJNA884501）。
- 合格：PRJNA1131985（SRR29709750–58，叶，5-氮杂胞苷盐碱处理，HiSeq 4000，23–25 M 对，2024-07-09）；PRJNA1236631（SRR32708182–90，叶，酸雨+姜黄素，NovaSeq 6000，22–25 M 对，2025-03-16/18）。组织都是叶，无法按组织区分，按发布日期取最新 6 个：
  **SRR32708190（2025-03-18）、SRR32708189、SRR32708188、SRR32708187、SRR32708186、SRR32708185（2025-03-16，accession 降序）**。
- 注意：这些 run 在 ENA 标为 library_strategy=OTHER、source=METATRANSCRIPTOMIC，可能因此未被 RefSeq 取作证据；已核对不在证据 run 列表中，BioProject 也与证据不同。

### hakea_prostrata：不可做
ENA tax_tree(1136207) 共 30 个 run：28 个为证据 run，其余 2 个（SRR25498432 Illumina WGS、SRR25498431 Nanopore 基因组）为基因组 DNA，不是 RNA-seq。NCBI SRA（Organism=Hakea prostrata）计数 30，同上。独立 RNA run = 0 < 2 → 按 §10.1 记"不可做"，不换物种。（另有 Hakea laurina 的 RNA-seq SRR30944443–448，但属另一物种，不用。）

## 分析口径（写定）
STAR 两遍（--twopassMode Basic），每 run 单独比对，唯一比对；SJ 过滤放宽到 1 条（--outSJfilter* 全部最小），随后在下游按 §10.1 判定：汇总 6 个 run 的唯一比对读数 ≥ 3、max overhang ≥ 8 bp（每侧锚定）、精确 donor/acceptor；链一致 = SJ 的 motif 推断链与参考链相同（链未定义的非典型 motif 视为不一致，不计支持）。参考 junction 键 = (链, 内含子 0-based 起点, 终点)，与 rna_support.py 一致（STAR start-1, end）。
