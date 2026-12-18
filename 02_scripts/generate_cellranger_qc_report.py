#!/usr/bin/env python3
"""Parse Cell Ranger outs/ metrics and matrices to generate delivery-grade QC figures, pass/fail table, and actionable disposition decisions."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


def load_10x_mtx(mtx_dir: Path):
    barcodes = pd.read_csv(mtx_dir / "barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).values
    features = pd.read_csv(mtx_dir / "features.tsv.gz", sep="\t", header=None)
    mtx = mmread(str(mtx_dir / "matrix.mtx.gz")).tocsc()
    if features.shape[1] >= 3:
        gex_mask = (features[2].astype(str) == "Gene Expression").values
    else:
        gex_mask = np.ones(features.shape[0], dtype=bool)
    return barcodes, features, mtx, gex_mask


def load_metrics(outs_dir: Path):
    sample_df = pd.read_csv(outs_dir / "qc_sample_metrics.csv")
    lib_df = pd.read_csv(outs_dir / "qc_library_metrics.csv")
    lib_gex = lib_df[lib_df["Library Type"].astype(str) == "Gene Expression"].copy()
    lib_gex["Metric Value"] = pd.to_numeric(lib_gex["Metric Value"], errors="coerce")
    metrics = lib_gex.groupby("Metric Name")["Metric Value"].mean().to_dict()
    sample_row = sample_df.iloc[0].to_dict()
    return sample_row, metrics


def compute_filtered_cell_stats(filt_feats, filt_mtx, filt_gex):
    cell_umis = np.asarray(filt_mtx[filt_gex, :].sum(axis=0)).ravel()
    cell_genes = np.asarray((filt_mtx[filt_gex, :] > 0).sum(axis=0)).ravel()
    mt_mask = np.zeros(filt_mtx.shape[0], dtype=bool)
    mt_mask[filt_gex] = filt_feats.loc[filt_gex, 1].astype(str).str.upper().str.startswith("MT-").values
    cell_mt = (np.asarray(filt_mtx[mt_mask, :].sum(axis=0)).ravel() / np.maximum(cell_umis, 1)) * 100.0
    stats = {
        "n_cells": int(len(cell_umis)),
        "median_mt": float(np.median(cell_mt)),
        "n_high_mt_20": int((cell_mt > 20.0).sum()),
        "pct_high_mt_20": float((cell_mt > 20.0).mean()),
        "n_low_gene_500": int((cell_genes < 500).sum()),
        "pct_low_gene_500": float((cell_genes < 500).mean()),
    }
    return cell_umis, cell_genes, cell_mt, stats


def build_verdict_table(sample_row: dict, metrics: dict) -> pd.DataFrame:
    rules = [
        ("Valid Barcodes", metrics.get("Valid barcodes", np.nan), 0.75, ">=", "pct", "Capture / Indexing",
         "核查试剂盒版本、文库接头或下机拆分标签，不可逆则重建库",
         "有效条形码低于 75% 通常源于文库索引错配或建库失败"),
        ("Valid UMI Sequences", metrics.get("Valid UMI Sequences", np.nan), 0.75, ">=", "pct", "Library Integrity",
         "核查建库试剂与序列结构，异常则重建库",
         "合法 UMI 序列比例过低提示接头结构异常或严重测序错误"),
        ("Q30 Barcodes", metrics.get("Q30 barcodes", np.nan), 0.80, ">=", "pct", "Sequencing Quality",
         "联系测序平台重上机测序",
         "条形码区段碱基质量低于 80% 会直接导致大量细胞识别失败"),
        ("Q30 UMI", metrics.get("Q30 UMI", np.nan), 0.80, ">=", "pct", "Sequencing Quality",
         "联系测序平台重上机测序",
         "UMI 区域测序质量偏低会导致定量去重失真"),
        ("Q30 RNA Read", metrics.get("Q30 RNA read", np.nan), 0.65, ">=", "pct", "Sequencing Quality",
         "联系测序平台重上机测序",
         "转录本读段碱基质量低于 65% 表明测序仪运行状态异常"),
        ("Reads in Cells", metrics.get("Confidently mapped reads in cells", np.nan), 0.70, ">=", "pct", "Ambient RNA / Cell Integrity",
         "优化样本解离与活率后重新取材建库（若 <50% 加测无效）",
         "细胞内读段占比过低反映细胞大量裂解、游离 RNA 渗入背景液滴"),
        ("Transcriptome Mapped", metrics.get("Confidently mapped to transcriptome", np.nan), 0.30, ">=", "pct", "Reference / Degradation",
         "优先核查参考基因组物种是否误配；排除后仍低则重新建库",
         "转录组比对率低于 30% 常因物种参考库选错、RNA 降解或 gDNA 污染"),
        ("Sequencing Saturation", metrics.get("Sequencing saturation", np.nan), 0.60, ">=", "pct", "Depth Sufficiency",
         "若前置指标正常且中位基因偏低，直接对原剩余文库加测补深度",
         "测序饱和度低于 60%（尤其 <40%）说明文库复杂性未耗尽，加测收益明确"),
        ("Estimated Cells", float(sample_row.get("GEX: Cells", metrics.get("Cells", np.nan))), 500, ">=", "int", "Cell Recovery",
         "检查上样细胞计数与堵孔情况，必要时重新捕获取样建库",
         "回收细胞数低于 500 难以支撑后续亚群精细注释与统计学检验"),
        ("Mean Reads per Cell", metrics.get("Mean reads per cell", np.nan), 20000, ">=", "int", "Sequencing Depth",
         "若捕获与比对正常且饱和度不高，建议加测补足单细胞测序深度",
         "单细胞均深低于 20,000 易导致低丰度关键基因漏检"),
        ("Median Genes per Cell", float(sample_row.get("GEX: Median genes per cell", np.nan)), 500, ">=", "int", "Transcript Complexity",
         "结合饱和度判定：高饱和度则必须重建库；低饱和度可先评估加测",
         "单细胞中位检出基因过少提示分子捕获效率低或测序极浅"),
    ]
    rows = []
    for name, val, thr, op, fmt, cat, fail_act, fail_reason in rules:
        if pd.isna(val):
            status = "MISSING"
        elif name == "Sequencing Saturation" and 0.40 <= val < 0.60:
            status = "WARN (Low Depth)"
        elif val >= thr:
            status = "PASS"
        else:
            status = "FAIL"
        rows.append({
            "Category": cat,
            "Metric": name,
            "Observed": val,
            "Threshold": thr,
            "Rule": f"{op} {thr:.0%}" if fmt == "pct" else f"{op} {int(thr):,}",
            "Observed_Display": f"{val:.1%}" if fmt == "pct" else f"{int(round(val)):,}",
            "Status": status,
            "Action_If_Abnormal": "合格放行" if status == "PASS" else fail_act,
            "Diagnostic_Reason": "指标正常" if status == "PASS" else fail_reason,
        })
    return pd.DataFrame(rows)


def diagnose_sample(sample_row: dict, metrics: dict, cell_stats: dict):
    q30_bc = metrics.get("Q30 barcodes", 0.0)
    q30_umi = metrics.get("Q30 UMI", 0.0)
    q30_rna = metrics.get("Q30 RNA read", 0.0)
    valid_bc = metrics.get("Valid barcodes", 0.0)
    valid_umi = metrics.get("Valid UMI Sequences", 0.0)
    reads_in_cells = metrics.get("Confidently mapped reads in cells", 0.0)
    tx_mapped = metrics.get("Confidently mapped to transcriptome", 0.0)
    sat = metrics.get("Sequencing saturation", 0.0)
    mean_reads = metrics.get("Mean reads per cell", 0.0)
    est_cells = float(sample_row.get("GEX: Cells", metrics.get("Cells", 0.0)))
    med_genes = float(sample_row.get("GEX: Median genes per cell", 0.0))

    findings = []

    # 1. Sequencing instrument / basecalling failure
    if q30_bc < 0.80 or q30_umi < 0.80 or q30_rna < 0.65:
        findings.append((
            "P1-重上机测序 (RESEQUENCE_RUN)",
            f"Q30_bc={q30_bc:.1%}, Q30_umi={q30_umi:.1%}, Q30_rna={q30_rna:.1%}",
            "联系测序平台排查上机状态并重上机测序（无需重做湿实验抓细胞）",
            "测序碱基质量低于警戒线，属于上机测序环节异常而非细胞样本本身问题。"
        ))

    # 2. Library / barcode / demux failure
    if valid_bc < 0.75 or valid_umi < 0.75:
        findings.append((
            "P2-核查拆分或重建库 (CHECK_DEMUX_OR_REPREP)",
            f"Valid_barcodes={valid_bc:.1%}, Valid_UMI={valid_umi:.1%}",
            "核查试剂盒版本与混库拆分规则；若文库结构损坏则重新建库",
            "有效条形码或合法分子标签比例过低，通常由引物/接头配置错或建库失败引起。"
        ))

    # 3. Reference mismatch or RNA degradation
    if tx_mapped < 0.30:
        findings.append((
            "P3-核查参考库或重建库 (CHECK_REF_OR_REPREP)",
            f"Transcriptome_mapped={tx_mapped:.1%}, Intergenic={metrics.get('Confidently mapped to intergenic regions', 0.0):.1%}",
            "首先核查 Cell Ranger 参考基因组物种是否选错；确认无误仍极低则废弃重建库",
            "转录组精准比对率低于 30%，可能存在人鼠参考库错配、严重 RNA 降解或基因组 DNA 残留。"
        ))

    # 4. Cell lysis / ambient RNA / severe recovery loss
    if reads_in_cells < 0.70 or est_cells < 500:
        findings.append((
            "P4-废弃重建库 (REPREP_CELL_INTEGRITY)",
            f"Reads_in_cells={reads_in_cells:.1%}, Estimated_cells={int(est_cells):,}",
            "建议重新取材、优化解离活性后重建库（加测无法洗去背景游离污染）",
            "细胞内有效读段占比过低或回收细胞严重不足，表明细胞裂解破裂、游离 RNA 背景污染过重。"
        ))

    # 5. Joint diagnosis: Depth (ADD_DEPTH) vs Library Exhaustion (REPREP_EXHAUSTED)
    upstream_ok = (q30_bc >= 0.80 and q30_umi >= 0.80 and q30_rna >= 0.65 and
                   valid_bc >= 0.75 and valid_umi >= 0.75 and
                   tx_mapped >= 0.30 and reads_in_cells >= 0.70 and est_cells >= 500)

    if med_genes < 500 and sat >= 0.60:
        findings.append((
            "P5-加测无效，建议重建库 (REPREP_EXHAUSTED)",
            f"Saturation={sat:.1%} (>=60%), Median_genes={int(med_genes):,} (<500)",
            "停止追加测序，建议重新制样并提升反转录/建库效率后重建库",
            "测序饱和度已高、文库接近测透，但每细胞中位基因仍极低，说明起始捕获分子严重匮乏，加测几乎零收益。"
        ))
    elif upstream_ok and (sat < 0.60 or mean_reads < 20000):
        urgency = "强烈建议直接加测补深度 (ADD_DEPTH)" if (sat < 0.40 or mean_reads < 20000) else "可按预算酌情加测补深度 (WARN_ADD_DEPTH)"
        findings.append((
            f"P5-{urgency}",
            f"Saturation={sat:.1%}, Mean_reads={int(mean_reads):,}, Median_genes={int(med_genes):,}",
            "保留现有合格文库，直接送测序平台加测补数据量（无需重新抓细胞建库）",
            "测序质量、细胞捕获纯度与比对率均达标，仅测序饱和度或单细胞均深偏低，文库复杂性尚未耗尽，加测即可提升基因检出。"
        ))
    elif med_genes < 500 and sat < 0.60:
        findings.append((
            "P5-低基因低饱和度待评估 (EVALUATE_PILOT_ADD_DEPTH)",
            f"Saturation={sat:.1%}, Median_genes={int(med_genes):,}",
            "建议先小规模补测验证斜率，若补充后仍提升微弱则需重新建库",
            "中位基因数低于底线且饱和度未满，需排查是纯粹测序极浅所致还是建库捕获本身偏低。"
        ))

    if not findings:
        overall = "ALL PASS — 准予交付，可直接进入下游单细胞分析"
        findings.append((
            "PASS-准予交付 (DELIVER_TO_DOWNSTREAM)",
            f"11 项上游准入指标全部达标；filtered 矩阵共 {cell_stats['n_cells']:,} 细胞（中位基因 {int(med_genes):,}，中位 %MT {cell_stats['median_mt']:.2f}%）",
            f"可直接作为标准输入矩阵交付下游；建议下游 Scanpy/Seurat 按常规阈值（如 %MT <= 20% 且基因 >= 500）过滤掉残余 {cell_stats['n_high_mt_20']} 个（{cell_stats['pct_high_mt_20']:.1%}）高线粒体及 {cell_stats['n_low_gene_500']} 个（{cell_stats['pct_low_gene_500']:.1%}）低复杂度受损细胞尾巴",
            "测序质量、有效条形码、参考比对率、细胞捕获纯度及测序深度均满足 10x 单细胞 3' v3 交付标准，无需重上机、无需加测、无需重建库。"
        ))
    else:
        overall = f"ACTION REQUIRED — 触发 {len(findings)} 项异常处置决策"

    return overall, findings


def plot_fig1_cell_qc(outs_dir: Path, sample_row: dict, metrics: dict,
                      cell_umis, cell_genes, cell_mt, cell_stats: dict, out_path: Path):
    raw_bcs, _, raw_mtx, raw_gex = load_10x_mtx(outs_dir / "raw_feature_bc_matrix")
    filt_bcs = pd.read_csv(outs_dir / "filtered_feature_bc_matrix/barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).values

    umi_raw = np.asarray(raw_mtx[raw_gex, :].sum(axis=0)).ravel()
    order = np.argsort(-umi_raw)
    umi_sorted = umi_raw[order]
    bc_sorted = raw_bcs[order]
    pos_mask = umi_sorted > 0
    umi_pos = umi_sorted[pos_mask]
    bc_pos = bc_sorted[pos_mask]

    called_set = set(filt_bcs)
    is_called = np.array([b in called_set for b in bc_pos])
    ranks = np.arange(1, len(umi_pos) + 1)

    plt.rcParams.update({"font.size": 10, "axes.linewidth": 1.0})
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))

    ax = axes[0]
    bg_idx = np.where(~is_called)[0]
    if len(bg_idx) > 3000:
        sample_pos = np.unique(np.geomspace(1, len(bg_idx), 3000).astype(int) - 1)
        bg_idx = bg_idx[sample_pos]
    ax.loglog(ranks[bg_idx], umi_pos[bg_idx], color="#B0BEC5", lw=1.8, label="Background Droplets")
    ax.loglog(ranks[is_called], umi_pos[is_called], color="#0077B6", lw=2.6, label=f"Called Cells (n = {is_called.sum():,})")
    cutoff_rank = int(is_called.sum())
    ax.axvline(cutoff_rank, color="#D62828", ls="--", lw=1.2, alpha=0.85, label=f"Cutoff (Rank = {cutoff_rank:,})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Barcode Rank (Sorted by UMI Count)", fontweight="bold")
    ax.set_ylabel("UMI Counts per Barcode", fontweight="bold")
    ax.set_title("A. Barcode Rank Knee Plot (Cell Calling)", fontweight="bold", loc="left", pad=10)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False, loc="lower left")

    reads_in_cells = metrics.get("Confidently mapped reads in cells", 0.0)
    med_umi = int(sample_row.get("GEX: Median UMI counts per cell", np.median(cell_umis)))
    med_gene = int(sample_row.get("GEX: Median genes per cell", np.median(cell_genes)))
    info_txt = (
        f"Called Cells: {cutoff_rank:,}\n"
        f"Reads in Cells: {reads_in_cells:.1%}\n"
        f"Median UMI: {med_umi:,}\n"
        f"Median Genes: {med_gene:,}"
    )
    ax.text(0.97, 0.96, info_txt, transform=ax.transAxes, ha="right", va="top",
            fontsize=9.5, bbox=dict(boxstyle="round,pad=0.45", fc="#F0F7FA", ec="#0077B6", lw=1.0))

    ax2 = axes[1]
    sc = ax2.scatter(cell_umis, cell_genes, c=cell_mt, cmap="viridis_r", s=16, alpha=0.8,
                     edgecolors="none", vmin=0, vmax=max(15, np.percentile(cell_mt, 98)))
    cbar = plt.colorbar(sc, ax=ax2, pad=0.02)
    cbar.set_label("Mitochondrial Reads (%)", fontweight="bold")
    ax2.axvline(np.median(cell_umis), color="#D62828", ls="--", lw=1.1, alpha=0.8,
                label=f"Median ({int(np.median(cell_umis)):,} UMI, {int(np.median(cell_genes)):,} Genes)")
    ax2.axhline(np.median(cell_genes), color="#D62828", ls="--", lw=1.1, alpha=0.8)
    ax2.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none",
               loc="upper left", bbox_to_anchor=(0.30, 0.99), fontsize=9)
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{int(x/1000)}k" if x >= 1000 else str(int(x))))
    ax2.set_xlabel("UMI Counts per Cell", fontweight="bold")
    ax2.set_ylabel("Detected Genes per Cell", fontweight="bold")
    ax2.set_title("B. Called Cell Complexity & Viability QC", fontweight="bold", loc="left", pad=10)
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(0.97, 0.05, f"Median %MT: {cell_stats['median_mt']:.2f}%\n(High-%MT tail: filter downstream)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=9.5,
             bbox=dict(boxstyle="round,pad=0.4", fc="#F8F9FA", ec="#6C757D", lw=0.9))

    fig.suptitle(f"Upstream Cell Ranger QC Summary — {sample_row.get('Sample ID', 'Sample')} (GRCh38-2024-A, Introns Included)",
                 fontsize=12.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_dashboard(verdict_df: pd.DataFrame, sample_row: dict, metrics: dict, overall_status: str, out_path: Path):
    pct_df = verdict_df[verdict_df["Observed_Display"].str.endswith("%")].copy().iloc[::-1]

    plt.rcParams.update({"font.size": 10, "axes.linewidth": 1.0})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0), gridspec_kw={"width_ratios": [1.35, 1.0]})

    ax = axes[0]
    y_pos = np.arange(len(pct_df))
    vals = pct_df["Observed"].values * 100.0
    thrs = pct_df["Threshold"].values * 100.0
    colors = ["#2A9D8F" if s == "PASS" else ("#E9C46A" if "WARN" in s else "#E76F51") for s in pct_df["Status"]]

    ax.barh(y_pos, vals, height=0.58, color=colors, edgecolor="none", alpha=0.9)
    for y, t, v, s in zip(y_pos, thrs, vals, pct_df["Status"]):
        ax.plot([t, t], [y - 0.36, y + 0.36], color="#D62828", lw=2.0)
        tag = "PASS" if s == "PASS" else ("WARN" if "WARN" in s else "FAIL")
        ax.text(min(v + 1.5, 102), y, f"{v:.1f}%  [{tag}]", va="center", ha="left", fontsize=9, fontweight="bold", color="#264653")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(pct_df["Metric"], fontweight="bold")
    ax.set_xlim(0, 122)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Observed Percentage (%)   |   Red Marker = Minimum Pass Threshold", fontweight="bold")
    ax.set_title("A. Automated QC Gate Check (8 Core Rate Metrics)", fontweight="bold", loc="left", pad=10)
    ax.grid(axis="x", ls=":", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax2 = axes[1]
    exonic = metrics.get("Confidently mapped to exonic regions", 0.0) * 100.0
    intronic = metrics.get("Confidently mapped to intronic regions", 0.0) * 100.0
    intergenic = metrics.get("Confidently mapped to intergenic regions", 0.0) * 100.0
    other = max(0.0, 100.0 - exonic - intronic - intergenic)

    cats = ["Exonic\nRegions", "Intronic\nRegions", "Intergenic\nRegions", "Unmapped /\nMulti-mapped"]
    m_vals = [exonic, intronic, intergenic, other]
    m_cols = ["#0077B6", "#48CAE4", "#ADB5BD", "#DEE2E6"]
    bars = ax2.bar(cats, m_vals, width=0.55, color=m_cols, edgecolor="#495057", lw=0.6)
    for b, v in zip(bars, m_vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontweight="bold", fontsize=9.5)

    ax2.set_ylim(0, 82)
    ax2.set_ylabel("Fraction of Total Reads (%)", fontweight="bold")
    ax2.set_title("B. Genomic Mapping Breakdown & Delivery Verdict", fontweight="bold", loc="left", pad=10)
    ax2.grid(axis="y", ls=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    n_reads = int(metrics.get("Number of reads", 0))
    mean_reads = int(metrics.get("Mean reads per cell", 0))
    sat = metrics.get("Sequencing saturation", 0.0)
    is_pass = overall_status.startswith("ALL PASS")
    short_status = "ALL PASS (Ready)" if is_pass else "ACTION REQUIRED (See Report)"
    box_fc = "#EAF7F4" if is_pass else "#FFF3E0"
    box_ec = "#2A9D8F" if is_pass else "#E76F51"
    verdict_box = (
        f"Total Reads: {n_reads/1e6:.1f}M\n"
        f"Mean Reads/Cell: {mean_reads:,}\n"
        f"Saturation: {sat:.1%}\n"
        f"Status: {short_status}"
    )
    ax2.text(0.97, 0.96, verdict_box, transform=ax2.transAxes, ha="right", va="top", fontsize=9.0,
             bbox=dict(boxstyle="round,pad=0.45", fc=box_fc, ec=box_ec, lw=1.2))

    fig.suptitle("Delivery-Grade Sequencing & Mapping QC Dashboard", fontsize=12.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_markdown_report(sample_row: dict, verdict_df: pd.DataFrame, overall: str, findings: list, out_md: Path):
    sample_id = sample_row.get("Sample ID", "Unknown")
    lines = [
        f"# 上游单细胞测序质控与交付决策报告 — `{sample_id}`",
        "",
        f"## 1. 综合交付结论：`{overall}`",
        "",
        "| 决策优先级与结论 | 触发证据 | 处置建议 | 原因解析 |",
        "| :--- | :--- | :--- | :--- |",
    ]
    for tag, evi, act, reason in findings:
        lines.append(f"| **{tag}** | {evi} | {act} | {reason} |")

    lines.extend([
        "",
        "## 2. 11 项核心质控指标明细",
        "",
        "| 评估维度 | 指标名称 | 实测值 | 准入阈值 | 判定状态 | 异常处置建议 |",
        "| :--- | :--- | :--- | :--- | :--- | :--- |",
    ])
    for _, r in verdict_df.iterrows():
        lines.append(f"| {r['Category']} | {r['Metric']} | {r['Observed_Display']} | {r['Rule']} | **{r['Status']}** | {r['Action_If_Abnormal']} |")

    lines.extend([
        "",
        "## 3. 交付级质控图件索引",
        "- `01_barcode_rank_and_cell_qc.png`: 条形码排序拐点图及单细胞复杂度/线粒体活性分布图",
        "- `02_sequencing_mapping_qc_dashboard.png`: 8 项关键比例准入仪表盘与基因组区域比对构成图",
    ])
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Generate delivery-grade QC plots, verdict CSV, and disposition decision report from Cell Ranger outs.")
    parser.add_argument("--outs-dir", required=True, help="Path to Cell Ranger outs/ directory")
    parser.add_argument("--out-dir", required=True, help="Output directory for figures and QC reports")
    args = parser.parse_args()

    outs_dir = Path(args.outs_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sample_row, metrics = load_metrics(outs_dir)
    _, filt_feats, filt_mtx, filt_gex = load_10x_mtx(outs_dir / "filtered_feature_bc_matrix")
    cell_umis, cell_genes, cell_mt, cell_stats = compute_filtered_cell_stats(filt_feats, filt_mtx, filt_gex)

    verdict_df = build_verdict_table(sample_row, metrics)
    overall, findings = diagnose_sample(sample_row, metrics, cell_stats)

    verdict_csv = out_dir / "qc_verdict_summary.csv"
    verdict_md = out_dir / "qc_decision_report.md"
    verdict_df.to_csv(verdict_csv, index=False)
    write_markdown_report(sample_row, verdict_df, overall, findings, verdict_md)

    fig1 = out_dir / "01_barcode_rank_and_cell_qc.png"
    fig2 = out_dir / "02_sequencing_mapping_qc_dashboard.png"
    plot_fig1_cell_qc(outs_dir, sample_row, metrics, cell_umis, cell_genes, cell_mt, cell_stats, fig1)
    plot_fig2_dashboard(verdict_df, sample_row, metrics, overall, fig2)

    print("=== AUTOMATED QC GATE & DISPOSITION REPORT ===")
    print(f"OVERALL: {overall}\n")
    for tag, evi, act, reason in findings:
        print(f"[{tag}]\n  - Evidence: {evi}\n  - Action:   {act}\n  - Reason:   {reason}\n")
    print(verdict_df[["Category", "Metric", "Observed_Display", "Rule", "Status"]].to_string(index=False))
    print(f"\nSaved:\n- {fig1}\n- {fig2}\n- {verdict_csv}\n- {verdict_md}")


if __name__ == "__main__":
    main()
