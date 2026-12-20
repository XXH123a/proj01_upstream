# 10x 单细胞转录组上游定量与交付级自动化质控判定工具 (scRNA-seq Upstream Quantification & QC Decision Tool)

本项目打通从 10x Genomics 原始测序下机文件（FASTQ）到合格单细胞表达矩阵的上游全链路：使用 `Cell Ranger`（`GRCh38-2024-A`、`Include Introns = true`）完成高效定量，并针对官方 `qc_report.html` 交互网页不便批量对比与客户交付的痛点，开发了一套轻量级 Python 自动化重绘与多指标联合判定工具，自动输出 300 DPI 出版级静态图件与“合格交付 / 重上机 / 加测 / 重建库”可执行处置报告。

---

## 一、 核心工程痛点与解决方案

| 痛点 | 传统做法局限 | 本项目工程实现 |
| :--- | :--- | :--- |
| **交互网页难交付** | `qc_report.html` 单样本孤立展示，截图分辨率低、排版粗糙 | 解析 `raw/filtered_feature_bc_matrix` 与底层指标表，重绘 300 DPI 出版级静态图 |
| **单指标阈值易误判** | 仅看单列合格与否，无法区分“该加测”还是“加测无效必须重建库” | 构建分层规则归因决策树（覆盖 5 类故障排查层面、6 条异常规则及 7 种处置结论），输出处置动作、触发证据与异常归因 |
| **上下游衔接断层** | Cell Ranger 按 UMI 分选，不主动拦截高线粒体受损细胞 | 自动扫描过滤矩阵，定量提示残余高 `%MT` 及低复杂度尾巴供下游过滤 |
| **存储与 I/O 开销大** | 默认输出几十 GB 的 BAM 文件，拖慢计算并占用空间 | 参数化 `run_cellranger.sh` 默认设置 `--create-bam=false` 匹配多核计算资源 |

---

## 二、 实测验收结果（10x 官方 `pbmc_1k_v3` 基准数据）

* **运行参数**：`Single Cell 3' v3` · `GRCh38-2024-A` · `Include Introns = true` · `--create-bam=false` · `32 cores / 128 GB`
* **综合结论**：`ALL PASS` — 11 项上游准入指标全部达标（`1,221` 细胞、细胞内读段 `95.6%`、转录组比对 `81.4%`、测序饱和度 `70.8%`、均深 `54,547` 读段/细胞、中位检出 `3,290` 基因）。
* **下游交接提示**：扫描过滤矩阵发现残余 **`48` 个（`3.9%`）线粒体比例 > 20%** 及 **`43` 个（`3.5%`）基因数 < 500** 的受损细胞尾巴，已自动写入 [`qc_decision_report.md`](01_results/qc_delivered/qc_decision_report.md) 交接给下游 `Scanpy` / `Seurat` 流程按阈值清洗。

![条形码排序拐点与单细胞活性质控](01_results/qc_delivered/01_barcode_rank_and_cell_qc.png)
![自动化质控准入仪表盘与基因组比对分布](01_results/qc_delivered/02_sequencing_mapping_qc_dashboard.png)

---

## 三、 异常处置决策矩阵（已通过单元测试验证）

| 触发条件（多指标联立） | 自动化判定结论 | 业务处置建议 |
| :--- | :--- | :--- |
| `Q30` 低于警戒线（Barcode/UMI `<80%` 或 RNA `<65%`） | `RESEQUENCE_RUN` | 测序仪碱基质量故障，**联系平台重上机**（无需重做湿实验） |
| 有效条形码或合法 UMI `<75%` | `CHECK_DEMUX_OR_REPREP` | 核查试剂盒版本与混库拆分规则，损坏则重建库 |
| 转录组精准比对率 `<30%` | `CHECK_REF_OR_REPREP` | 优先排查**参考基因组物种是否误配**，确认无误仍低则重建库 |
| 细胞内读段 `<70%` 或回收细胞 `<500` | `REPREP_CELL_INTEGRITY` | 细胞裂解、游离 RNA 背景污染严重，**废弃重建库** |
| 饱和度 `>=60%` **且** 中位基因 `<500` | `REPREP_EXHAUSTED` | 文库已测透且起始分子匮乏，**加测无效，必须重建库** |
| 前置全通过，仅饱和度 `<60%` 或均深 `<20,000` | `ADD_DEPTH` | 文库质量良好、复杂性未耗尽，**直接对原剩余文库加测补深度** |

---

## 四、 快速复现与目录结构

```text
proj01_upstream/
├── 02_scripts/
│   ├── run_cellranger.sh                  # 参数化 Cell Ranger 定量脚本
│   └── generate_cellranger_qc_report.py   # 300 DPI 重绘与多指标联合归因判定工具
├── 01_results/qc_delivered/               # 交付级图件与决策报告（原始大文件已通过 .gitignore 隔离）
│   ├── 01_barcode_rank_and_cell_qc.png
│   ├── 02_sequencing_mapping_qc_dashboard.png
│   ├── qc_verdict_summary.csv
│   └── qc_decision_report.md
├── tests/
│   └── test_qc_decision.py                # 覆盖 5 类典型质控场景的自动化单元测试
└── requirements.txt
# 1. 运行上游定量（按需传入样本名、FASTQ 目录与参考基因组路径）
bash 02_scripts/run_cellranger.sh pbmc_1k_v3 00_rawdata/pbmc_1k_v3_fastqs /path/to/refdata-gex-GRCh38-2024-A 32 128

# 2. 生成交付级静态图件与自动化决策报告
python 02_scripts/generate_cellranger_qc_report.py \
  --outs-dir 01_results/pbmc_1k_v3_out/outs \
  --out-dir 01_results/qc_delivered

# 3. 运行质控决策分支自动化测试
python -m unittest discover -s tests -v
