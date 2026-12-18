# 上游单细胞测序质控与交付决策报告 — `pbmc_1k_v3_out`

## 1. 综合交付结论：`ALL PASS — 准予交付，可直接进入下游单细胞分析`

| 决策优先级与结论 | 触发证据 | 处置建议 | 原因解析 |
| :--- | :--- | :--- | :--- |
| **PASS-准予交付 (DELIVER_TO_DOWNSTREAM)** | 11 项上游准入指标全部达标；filtered 矩阵共 1,221 细胞（中位基因 3,290，中位 %MT 6.76%） | 可直接作为标准输入矩阵交付下游；建议下游 Scanpy/Seurat 按常规阈值（如 %MT <= 20% 且基因 >= 500）过滤掉残余 48 个（3.9%）高线粒体及 43 个（3.5%）低复杂度受损细胞尾巴 | 测序质量、有效条形码、参考比对率、细胞捕获纯度及测序深度均满足 10x 单细胞 3' v3 交付标准，无需重上机、无需加测、无需重建库。 |

## 2. 11 项核心质控指标明细

| 评估维度 | 指标名称 | 实测值 | 准入阈值 | 判定状态 | 异常处置建议 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Capture / Indexing | Valid Barcodes | 97.4% | >= 75% | **PASS** | 合格放行 |
| Library Integrity | Valid UMI Sequences | 99.9% | >= 75% | **PASS** | 合格放行 |
| Sequencing Quality | Q30 Barcodes | 94.1% | >= 80% | **PASS** | 合格放行 |
| Sequencing Quality | Q30 UMI | 92.7% | >= 80% | **PASS** | 合格放行 |
| Sequencing Quality | Q30 RNA Read | 90.2% | >= 65% | **PASS** | 合格放行 |
| Ambient RNA / Cell Integrity | Reads in Cells | 95.6% | >= 70% | **PASS** | 合格放行 |
| Reference / Degradation | Transcriptome Mapped | 81.4% | >= 30% | **PASS** | 合格放行 |
| Depth Sufficiency | Sequencing Saturation | 70.8% | >= 60% | **PASS** | 合格放行 |
| Cell Recovery | Estimated Cells | 1,221 | >= 500 | **PASS** | 合格放行 |
| Sequencing Depth | Mean Reads per Cell | 54,547 | >= 20,000 | **PASS** | 合格放行 |
| Transcript Complexity | Median Genes per Cell | 3,290 | >= 500 | **PASS** | 合格放行 |

## 3. 交付级质控图件索引
- `01_barcode_rank_and_cell_qc.png`: 条形码排序拐点图及单细胞复杂度/线粒体活性分布图
- `02_sequencing_mapping_qc_dashboard.png`: 8 项关键比例准入仪表盘与基因组区域比对构成图
