#!/usr/bin/env python3
# ============================================================
# 01_mif_krt5_upk2_her2_quant.py
# 人膀胱癌切片三色多重免疫荧光 (KRT5 / UPK2 / HER2) 单细胞定量分析
# InstanSeg 核分割 + 非重叠 3-µm 核周环信号提取 + Otsu 阈值 + 配对与局部邻域检验
# 对应论文: Results 3, Fig. 2e–f
# Author: Wenhui Chen
# ============================================================

import os
import cv2
import numpy as np
import pandas as pd
import tifffile
from scipy.stats import wilcoxon
from skimage.filters import threshold_otsu
from skimage.segmentation import expand_labels

# ==========================================
# 1. 配置路径与参数
# ==========================================
IMAGE_DIR   = "data/mIF_KRT5_UPK2_HER2/ome_tiffs"     # 8 张切片 (来自 6 例患者: P03, P06, P08, P12, P20, P29)
META_CSV    = "data/mIF_KRT5_UPK2_HER2/sections.csv"  # 含 section_id, patient_id, timepoint
OUTPUT_DIR  = "results/02_mIF_and_InVitro/mif_quant"

PIXEL_UM    = 0.4995          # Vectra Polaris 扫描分辨率 (µm/pixel)
RING_UM     = 3.0             # 非重叠核周环宽度 (3 µm)
RING_PX     = int(round(RING_UM / PIXEL_UM))
GRID_UM     = 128.0           # 局部匹配上皮邻域网格大小 (128 × 128 µm)
GRID_PX     = GRID_UM / PIXEL_UM
N_BOOT      = 20000
SEED        = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)

# 通道索引: 0=DAPI, 1=KRT5 (Opal 520), 2=UPK2 (Opal 570), 3=HER2 (Opal 620), 4=Autofluorescence
CH_DAPI, CH_KRT5, CH_UPK2, CH_HER2, CH_AF = 0, 1, 2, 3, 4


# ==========================================
# 2. 核心辅助函数: 光谱去串扰与单细胞核周环提取
# ==========================================
def subtract_autofluorescence(signal_img, af_img):
    """基于线性回归扣除组织自发荧光背景，负值截断为 0。"""
    s = signal_img.astype(np.float32)
    a = af_img.astype(np.float32)
    mask = a > np.percentile(a, 50)
    slope = np.sum(s[mask] * a[mask]) / (np.sum(a[mask] ** 2) + 1e-8)
    cleaned = np.clip(s - slope * a, 0.0, None)
    return cleaned


def extract_perinuclear_rings(nuc_labels, img_krt5, img_upk2, img_her2):
    """
    从 InstanSeg 分割好的细胞核标签图向外膨胀 3 µm 形成非重叠核周环，
    提取每个细胞的中心坐标与核周环平均荧光强度。
    """
    expanded = expand_labels(nuc_labels, distance=RING_PX)
    ring_mask = np.where((expanded > 0) & (nuc_labels == 0), expanded, 0)

    cell_ids = np.unique(nuc_labels)
    cell_ids = cell_ids[cell_ids > 0]
    n_cells  = len(cell_ids)

    # 快速向量化按标签求核周环均值
    flat_ring = ring_mask.ravel()
    valid     = flat_ring > 0
    r_ids     = flat_ring[valid]
    max_id    = int(nuc_labels.max())

    ring_area = np.bincount(r_ids, minlength=max_id + 1)
    krt5_sum  = np.bincount(r_ids, weights=img_krt5.ravel()[valid], minlength=max_id + 1)
    upk2_sum  = np.bincount(r_ids, weights=img_upk2.ravel()[valid], minlength=max_id + 1)
    her2_sum  = np.bincount(r_ids, weights=img_her2.ravel()[valid], minlength=max_id + 1)

    # 计算细胞质心坐标，供 128 × 128 µm 局部匹配邻域检验使用
    yy, xx   = np.indices(nuc_labels.shape)
    nuc_flat = nuc_labels.ravel()
    n_valid  = nuc_flat > 0
    nuc_area = np.bincount(nuc_flat[n_valid], minlength=max_id + 1)
    cx       = np.bincount(nuc_flat[n_valid], weights=xx.ravel()[n_valid], minlength=max_id + 1) / np.maximum(nuc_area, 1)
    cy       = np.bincount(nuc_flat[n_valid], weights=yy.ravel()[n_valid], minlength=max_id + 1) / np.maximum(nuc_area, 1)

    keep = (ring_area[cell_ids] > 0) & (nuc_area[cell_ids] >= 15)
    cids = cell_ids[keep]

    df = pd.DataFrame({
        "cell_id": cids,
        "x_px": cx[cids],
        "y_px": cy[cids],
        "krt5": krt5_sum[cids] / ring_area[cids],
        "upk2": upk2_sum[cids] / ring_area[cids],
        "her2": her2_sum[cids] / ring_area[cids],
    })
    print(f"    共提取有效细胞数: {len(df)} (原始核数: {n_cells})")
    return df


# ==========================================
# 3. 逐切片处理: 阈值判定与 UPK2+ vs KRT5+ 配对 HER2 阳性率统计
# ==========================================
meta_df = pd.read_csv(META_CSV)
section_rows = []

for _, row in meta_df.iterrows():
    sec_id = row["section_id"]
    pid    = row["patient_id"]
    print(f"正在处理切片: {sec_id} (患者 {pid})")

    # 读取多通道图像及预先运行 InstanSeg (v0.1.1) 得到的细胞核标签图
    img_stack  = tifffile.imread(os.path.join(IMAGE_DIR, f"{sec_id}.ome.tiff"))
    nuc_labels = tifffile.imread(os.path.join(IMAGE_DIR, f"{sec_id}_instanseg_labels.tiff"))

    # 扣除自发荧光
    krt5_clean = subtract_autofluorescence(img_stack[CH_KRT5], img_stack[CH_AF])
    upk2_clean = subtract_autofluorescence(img_stack[CH_UPK2], img_stack[CH_AF])
    her2_clean = subtract_autofluorescence(img_stack[CH_HER2], img_stack[CH_AF])

    df_cell = extract_perinuclear_rings(nuc_labels, krt5_clean, upk2_clean, her2_clean)

    # 每张切片独立应用 Otsu 阈值进行二值化判定
    df_cell["krt5_pos"] = df_cell["krt5"] >= threshold_otsu(np.log1p(df_cell["krt5"]))
    df_cell["upk2_pos"] = df_cell["upk2"] >= threshold_otsu(np.log1p(df_cell["upk2"]))
    df_cell["her2_pos"] = df_cell["her2"] >= threshold_otsu(np.log1p(df_cell["her2"]))

    # 互斥纯阳性群: UPK2-only (腔面分化细胞) vs KRT5-only (基底样细胞)
    upk2_only = df_cell[df_cell["upk2_pos"] & (~df_cell["krt5_pos"])]
    krt5_only = df_cell[df_cell["krt5_pos"] & (~df_cell["upk2_pos"])]

    her2_upk2 = 100.0 * upk2_only["her2_pos"].mean()
    her2_krt5 = 100.0 * krt5_only["her2_pos"].mean()

    # 局部 128 × 128 µm 匹配上皮邻域检验 (同一局部网格同时含 >=5 个 UPK2+ 和 >=5 个 KRT5+ 细胞)
    df_cell["gx"] = (df_cell["x_px"] // GRID_PX).astype(int)
    df_cell["gy"] = (df_cell["y_px"] // GRID_PX).astype(int)
    local_diffs = []
    for (_, _), g in df_cell.groupby(["gx", "gy"]):
        u_sub = g[g["upk2_pos"] & (~g["krt5_pos"])]
        k_sub = g[g["krt5_pos"] & (~g["upk2_pos"])]
        if len(u_sub) >= 5 and len(k_sub) >= 5:
            local_diffs.append(100.0 * (u_sub["her2_pos"].mean() - k_sub["her2_pos"].mean()))

    section_rows.append({
        "section_id": sec_id,
        "patient_id": pid,
        "timepoint": row["timepoint"],
        "n_cells": len(df_cell),
        "n_upk2_only": len(upk2_only),
        "n_krt5_only": len(krt5_only),
        "her2_pct_UPK2": her2_upk2,
        "her2_pct_KRT5": her2_krt5,
        "diff_UPK2_minus_KRT5": her2_upk2 - her2_krt5,
        "local_128um_median_diff": float(np.median(local_diffs)) if local_diffs else np.nan,
        "n_matched_local_tiles": len(local_diffs),
    })

res_df = pd.DataFrame(section_rows)
res_df.to_csv(os.path.join(OUTPUT_DIR, "mif_8sections_UPK2_vs_KRT5_HER2.csv"), index=False)

# ==========================================
# 4. 切片配对 Wilcoxon 检验与患者加权 20,000 次 Bootstrap 95% CI
# ==========================================
stat, p_val = wilcoxon(res_df["her2_pct_UPK2"], res_df["her2_pct_KRT5"])
pt_means    = res_df.groupby("patient_id")["diff_UPK2_minus_KRT5"].mean().values

rng = np.random.default_rng(SEED)
boot_means = [rng.choice(pt_means, size=len(pt_means), replace=True).mean() for _ in range(N_BOOT)]
ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])

print(f"\n全队列 8 张切片汇总 (6 例患者):")
print(f"  UPK2+ 相对 KRT5+ 核周 HER2 阳性率平均优势: +{pt_means.mean():.1f} 百分点 (95% CI: {ci_lo:.1f}–{ci_hi:.1f})")
print(f"  双侧配对 Wilcoxon P = {p_val:.4g}")
