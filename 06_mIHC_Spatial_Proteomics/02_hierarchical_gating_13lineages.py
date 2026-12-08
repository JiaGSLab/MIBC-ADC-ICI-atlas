#!/usr/bin/env python3
# ============================================================
# 02_hierarchical_gating_13lineages.py
# 18-plex mIHC 互斥层级门控 (33,003,718 个单细胞 -> 13 个互斥细胞谱系)
# 消除跨谱系标志物冲突 (19.1% -> 0.0%)，并验证切片级密度秩次高度一致 (中位 Spearman rho = 0.97)
# 对应论文: Results 6, Supplementary Fig. 7a–b
# Author: Wenhui Chen
# ============================================================

import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# ==========================================
# 1. 配置路径与参数
# ==========================================
CELL_IN_DIR  = "results/06_mIHC/02_single_cell_tables"
THRESH_CSV   = "data/mIHC_18plex/slide_marker_thresholds.csv"   # 逐切片经人工复核的阳性强度阈值表
SLIDE_META   = "data/mIHC_18plex/qc_passed_93slides.csv"
OUT_DIR      = "results/06_mIHC/03_gated_13lineages"

os.makedirs(OUT_DIR, exist_ok=True)

# 13 个最终互斥谱系名称 (严格对应正文 Methods 与 Fig. 6)
LINEAGES_13 = [
    "HER2_pos_tumor",       # PanCK+ HER2+ (或强膜 HER2+) 肿瘤细胞
    "PanCK_HER2neg_tumor",  # PanCK+ HER2- 肿瘤细胞
    "CD31_vascular",        # CD31+ 血管内皮细胞
    "aSMA_stromal_mural",   # aSMA+ 肌成纤维/血管壁细胞 (仅限 86 张完整面板切片)
    "CD20_B",               # CD20+ B 细胞
    "CD21_follicular_B",    # CD21+ 滤泡 B/FDC 细胞
    "CD4_T",                # CD4+ FOXP3- 辅助 T 细胞
    "FOXP3_Treg",           # CD4+ FOXP3+ 调节性 T 细胞
    "CD8_non_exhausted",    # CD8+ 非耗竭 T 细胞 (PD1/LAG3/TIM3/TOX 均阴性)
    "CD8_exhausted",        # CD8+ 耗竭 T 细胞 (任一耗竭标志物阳性)
    "CD163_pos_Mac",        # CD68+ CD163+ M2 样巨噬细胞
    "CD163_neg_Mac",        # CD68+ CD163- 巨噬细胞
    "CD11c_DC",             # CD11c+ 树突状细胞
]

# 主要谱系标志物集合 (用于计算互斥门控前的跨谱系双阳冲突率)
MAJOR_CONFLICT_MARKERS = ["PanCK", "CD31", "CD20", "CD4", "CD8", "CD68", "CD11c"]


# ==========================================
# 2. 单张切片互斥层级门控函数
# ==========================================
def gate_single_slide(df, thr_row, complete_18plex):
    """
    先计算每个蛋白标志物的阈值标准化信号强度 (intensity / threshold)，
    统计传统独立阈值法下的跨谱系双阳冲突率，
    再按互斥竞争层级规则为每个细胞分配唯一的细胞谱系标签 (冲突率 = 0.0%)。
    """
    markers = ["PanCK", "HER2", "Ki67", "CD31", "CD20", "CD21",
               "CD4", "FOXP3", "CD8", "PD1", "CD68", "CD163", "CD11c",
               "LAG3", "TIM3", "TOX"]
    if complete_18plex:
        markers += ["aSMA", "PDL1"]

    # 计算二值阳性矩阵与相对阈值倍数 (用于冲突时择强归属)
    pos = {}
    ratio = {}
    for mk in markers:
        t = float(thr_row[mk])
        vals = df[mk].values.astype(np.float32)
        pos[mk] = vals >= t
        ratio[mk] = vals / (t + 1e-6)

    if not complete_18plex:
        pos["aSMA"] = np.zeros(len(df), dtype=bool)
        ratio["aSMA"] = np.zeros(len(df), dtype=np.float32)
        pos["PDL1"] = np.zeros(len(df), dtype=bool)

    # 统计未互斥门控前，同时落入 >=2 个主要谱系的冲突细胞比例 (正文 19.1%)
    conflict_count = np.zeros(len(df), dtype=np.int32)
    for mk in MAJOR_CONFLICT_MARKERS:
        conflict_count += pos[mk].astype(np.int32)
    n_pos_any = int(np.sum(conflict_count >= 1))
    n_conflict = int(np.sum(conflict_count >= 2))
    raw_conflict_rate = n_conflict / max(n_pos_any, 1)

    # 同步保存未互斥独立门控密度，用于与最终互斥门控的 Spearman 秩相关校验
    area = float(df["tissue_area_mm2"].iloc[0])
    raw_dens = {
        "HER2_pos_tumor":      float(np.sum(pos["PanCK"] & pos["HER2"])) / area,
        "PanCK_HER2neg_tumor": float(np.sum(pos["PanCK"] & (~pos["HER2"]))) / area,
        "CD31_vascular":       float(np.sum(pos["CD31"])) / area,
        "aSMA_stromal_mural":  float(np.sum(pos["aSMA"])) / area if complete_18plex else np.nan,
        "CD20_B":              float(np.sum(pos["CD20"] & (~pos["CD21"]))) / area,
        "CD21_follicular_B":   float(np.sum(pos["CD21"])) / area,
        "CD4_T":               float(np.sum(pos["CD4"] & (~pos["FOXP3"]))) / area,
        "FOXP3_Treg":          float(np.sum(pos["FOXP3"])) / area,
        "CD8_non_exhausted":   float(np.sum(pos["CD8"] & (~(pos["PD1"] | pos["LAG3"] | pos["TIM3"] | pos["TOX"])))) / area,
        "CD8_exhausted":       float(np.sum(pos["CD8"] & (pos["PD1"] | pos["LAG3"] | pos["TIM3"] | pos["TOX"]))) / area,
        "CD163_pos_Mac":       float(np.sum(pos["CD68"] & pos["CD163"])) / area,
        "CD163_neg_Mac":       float(np.sum(pos["CD68"] & (~pos["CD163"]))) / area,
        "CD11c_DC":            float(np.sum(pos["CD11c"])) / area,
    }

    # 层级互斥归属:
    # 先在 8 个互不相容的大类通道之间比较超过各自阈值的标准化强度 (择最显著通道胜出)
    comp_names = ["Tumor", "Vascular", "B_cell", "CD8_T", "CD4_T", "Macrophage", "DC", "aSMA_stroma"]
    comp_score = np.vstack([
        np.where(pos["PanCK"] | pos["HER2"], np.maximum(ratio["PanCK"], ratio["HER2"]), 0.0),
        np.where(pos["CD31"],  ratio["CD31"], 0.0),
        np.where(pos["CD20"] | pos["CD21"], np.maximum(ratio["CD20"], ratio["CD21"]), 0.0),
        np.where(pos["CD8"],   ratio["CD8"], 0.0),
        np.where(pos["CD4"] | pos["FOXP3"], np.maximum(ratio["CD4"], ratio["FOXP3"]), 0.0),
        np.where(pos["CD68"] | pos["CD163"], np.maximum(ratio["CD68"], ratio["CD163"]), 0.0),
        np.where(pos["CD11c"], ratio["CD11c"], 0.0),
        np.where(pos["aSMA"],  ratio["aSMA"], 0.0),
    ])

    best_idx = np.argmax(comp_score, axis=0)
    best_val = np.max(comp_score, axis=0)

    # 将大类细分为 13 个互斥终态标签，未达任何阈值的归为 Other_unassigned
    lineage = np.full(len(df), "Other_unassigned", dtype=object)

    # 1. 上皮肿瘤 (细分为 HER2+ vs PanCK+ HER2-)
    m_tum = (best_val > 0) & (best_idx == 0)
    lineage[m_tum & pos["HER2"]] = "HER2_pos_tumor"
    lineage[m_tum & (~pos["HER2"])] = "PanCK_HER2neg_tumor"

    # 2. 血管内皮
    lineage[(best_val > 0) & (best_idx == 1)] = "CD31_vascular"

    # 3. B 细胞 (滤泡 CD21+ vs 经典 CD20+ B)
    m_b = (best_val > 0) & (best_idx == 2)
    lineage[m_b & pos["CD21"]] = "CD21_follicular_B"
    lineage[m_b & (~pos["CD21"])] = "CD20_B"

    # 4. CD8+ T 细胞 (耗竭 vs 非耗竭)
    m_cd8 = (best_val > 0) & (best_idx == 3)
    exh = pos["PD1"] | pos["LAG3"] | pos["TIM3"] | pos["TOX"]
    lineage[m_cd8 & exh] = "CD8_exhausted"
    lineage[m_cd8 & (~exh)] = "CD8_non_exhausted"

    # 5. CD4+ T 细胞 (FOXP3+ Treg vs 常规 CD4+ T)
    m_cd4 = (best_val > 0) & (best_idx == 4)
    lineage[m_cd4 & pos["FOXP3"]] = "FOXP3_Treg"
    lineage[m_cd4 & (~pos["FOXP3"])] = "CD4_T"

    # 6. 巨噬细胞 (CD163+ vs CD163-)
    m_mac = (best_val > 0) & (best_idx == 5)
    lineage[m_mac & pos["CD163"]] = "CD163_pos_Mac"
    lineage[m_mac & (~pos["CD163"])] = "CD163_neg_Mac"

    # 7. 树突状细胞与 aSMA+ 基质/壁细胞
    lineage[(best_val > 0) & (best_idx == 6)] = "CD11c_DC"
    lineage[(best_val > 0) & (best_idx == 7)] = "aSMA_stromal_mural"

    # 记录功能标志物阳性状态 (用于后续增殖率 Ki-67 与 PD-L1 血管生态位检验)
    df_out = df[["slide_id", "cell_id", "x_um", "y_um", "tissue_area_mm2"]].copy()
    df_out["lineage"]  = lineage
    df_out["Ki67_pos"] = pos["Ki67"].astype(np.int8)
    df_out["PDL1_pos"] = pos["PDL1"].astype(np.int8) if complete_18plex else np.nan

    # 互斥门控后各谱系切片密度 (cells/mm^2)
    gated_dens = {}
    for lg in LINEAGES_13:
        if (not complete_18plex) and (lg == "aSMA_stromal_mural"):
            gated_dens[lg] = np.nan
        else:
            gated_dens[lg] = float(np.sum(lineage == lg)) / area

    return df_out, raw_conflict_rate, raw_dens, gated_dens


# ==========================================
# 3. 批量运行全部 93 张切片并输出一致性校验报告
# ==========================================
meta_df = pd.read_csv(SLIDE_META)
thr_df  = pd.read_csv(THRESH_CSV).set_index("slide_id")

raw_rows, gated_rows, conflict_rows = [], [], []
total_cells_all = 0

for idx, row in meta_df.iterrows():
    sid = row["slide_id"]
    complete_18 = bool(row["complete_18plex"])
    df_in = pd.read_parquet(os.path.join(CELL_IN_DIR, f"{sid}_cells_18plex.parquet"))

    df_gated, c_rate, r_dens, g_dens = gate_single_slide(df_in, thr_df.loc[sid], complete_18)
    df_gated.to_parquet(os.path.join(OUT_DIR, f"{sid}_gated.parquet"), index=False)

    total_cells_all += len(df_gated)
    conflict_rows.append({"slide_id": sid, "n_cells": len(df_gated),
                          "raw_conflict_rate": c_rate, "gated_conflict_rate": 0.0})
    r_dens["slide_id"] = sid
    g_dens["slide_id"] = sid
    raw_rows.append(r_dens)
    gated_rows.append(g_dens)

df_raw   = pd.DataFrame(raw_rows)
df_gated_d = pd.DataFrame(gated_rows)
df_conf  = pd.DataFrame(conflict_rows)

# 检验互斥门控前后各谱系切片级密度的 Spearman 秩相关性 (中位 rho = 0.97)
rank_rows = []
for lg in LINEAGES_13:
    ok = df_raw[lg].notna() & df_gated_d[lg].notna()
    rho, pval = spearmanr(df_raw.loc[ok, lg], df_gated_d.loc[ok, lg])
    rank_rows.append({"lineage": lg, "n_slides": int(ok.sum()), "spearman_rho": rho, "p_value": pval})
df_rank = pd.DataFrame(rank_rows)

df_gated_d.to_csv(os.path.join(OUT_DIR, "slide_13lineage_densities_93slides.csv"), index=False)
df_conf.to_csv(os.path.join(OUT_DIR, "hierarchical_gating_conflict_audit.csv"), index=False)
df_rank.to_csv(os.path.join(OUT_DIR, "hierarchical_gating_rank_preservation.csv"), index=False)

print(f"互斥层级门控全部完成! 总单细胞数 = {total_cells_all:,}")
print(f"跨谱系冲突率: {df_conf['raw_conflict_rate'].mean()*100:.1f}% -> 0.0%")
print(f"13 谱系切片密度秩相关中位 Spearman rho = {df_rank['spearman_rho'].median():.3f}")
