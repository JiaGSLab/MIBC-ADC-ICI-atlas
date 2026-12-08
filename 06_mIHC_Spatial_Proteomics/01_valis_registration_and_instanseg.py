#!/usr/bin/env python3
# ============================================================
# 01_valis_registration_and_instanseg.py
# 18-plex 全切片多重免疫荧光 (3 张连续 4-µm 切片 × 6 标志物 + 连续 H&E)
# 沿用作者 valis_registration.py 流程: VALIS v1.1.0 连续切片非刚性配准 +
# InstanSeg v0.1.1 全切片细胞核分割与单细胞 18 蛋白标志物定量
# 对应论文: Results 6, Fig. 6a, Supplementary Fig. 7a
# Author: Wenhui Chen
# ============================================================

import os
import glob
import numpy as np
import pandas as pd
import tifffile
from skimage.segmentation import expand_labels
from valis import registration
from instanseg import InstanSeg

# ==========================================
# 1. 配置路径与参数
# ==========================================
RAW_SLIDE_DIR = "data/mIHC_18plex/raw_serial_sections"    # 每个样本一个子目录，含 Panel1/2/3 与 serial H&E
SLIDE_META    = "data/mIHC_18plex/qc_passed_93slides.csv" # 93 张通过质控的切片 (57 例患者: 44 发现 + 13 验证)
REG_DIR       = "results/06_mIHC/01_valis_registered"
CELL_OUT_DIR  = "results/06_mIHC/02_single_cell_tables"

PIXEL_UM      = 0.4995          # 扫描分辨率 (µm/pixel)
RING_UM       = 3.0             # 核周胞质/膜信号提取环宽度 (3 µm)
RING_PX       = int(round(RING_UM / PIXEL_UM))
TILE_SIZE     = 2048            # InstanSeg 分块推理窗口大小 (pixel)
TILE_OVERLAP  = 128

# 三个连续 6-marker 染色面板 (共 18 个蛋白标志物; 7 张早期发现切片不含 aSMA 和 PD-L1)
PANEL_MARKERS = {
    "Panel1": ["DAPI", "PanCK", "HER2", "Ki67", "CD31", "aSMA", "PDL1"],
    "Panel2": ["DAPI", "CD20", "CD21", "CD4", "FOXP3", "CD8", "PD1"],
    "Panel3": ["DAPI", "CD68", "CD163", "CD11c", "LAG3", "TIM3", "TOX"],
}

os.makedirs(REG_DIR, exist_ok=True)
os.makedirs(CELL_OUT_DIR, exist_ok=True)


# ==========================================
# 2. VALIS v1.1.0 连续切片配准 (3 张 mIHC + 1 张连续 H&E)
# ==========================================
def register_serial_sections(slide_id, src_folder, dst_folder):
    """使用 VALIS 对同一蜡块连续 4 张切片做刚性 + 非刚性配准，并导出 OME-TIFF。"""
    os.makedirs(dst_folder, exist_ok=True)
    reg_out = os.path.join(dst_folder, "registered_slides")

    registrar = registration.Valis(
        src_dir=src_folder,
        dst_dir=dst_folder,
        reference_img_f=f"{slide_id}_Panel1.ome.tiff",   # 以 Panel1 (含 PanCK/HER2/CD31) 作为参考坐标系
        align_to_reference=True,
        max_processed_image_dim_px=1024,
        max_non_rigid_registration_dim_px=2048,
    )
    rigid_registrar, non_rigid_registrar, error_df = registrar.register()
    registrar.warp_and_save_slides(reg_out, crop="reference", compression="lzw")
    registration.kill_jvm()

    err_fp = os.path.join(dst_folder, f"{slide_id}_registration_error.csv")
    error_df.to_csv(err_fp, index=False)
    print(f"    VALIS 配准完成: {slide_id} (已保存误差报告)")
    return reg_out


# ==========================================
# 3. InstanSeg v0.1.1 细胞核分割与单细胞 18-marker 荧光定量
# ==========================================
def segment_and_quantify_slide(slide_id, reg_out, has_complete_18plex, model_instanseg):
    """
    在参考切片 Panel1 的 DAPI 通道运行 InstanSeg 核分割，
    再以统一细胞核与 3-µm 核周环掩膜提取全部配准通道的单细胞荧光均值。
    """
    p1_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel1.ome.tiff"))
    p2_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel2.ome.tiff"))
    p3_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel3.ome.tiff"))

    # 计算有效组织面积 (mm^2): 非零 DAPI 有效区域并集
    dapi_ref = p1_img[0]
    tissue_mask = dapi_ref > np.percentile(dapi_ref[dapi_ref > 0], 5)
    tissue_area_mm2 = float(np.sum(tissue_mask)) * (PIXEL_UM / 1000.0) ** 2

    # 使用 InstanSeg (fluorescence_nuclei_and_cells) 对参考核通道做分块推理
    labeled_nuc = model_instanseg.eval_whole_slide_image(
        image=dapi_ref,
        pixel_size=PIXEL_UM,
        tile_size=TILE_SIZE,
        overlap=TILE_OVERLAP,
    )
    if isinstance(labeled_nuc, tuple):
        labeled_nuc = labeled_nuc[0]
    nuc_labels = np.asarray(labeled_nuc, dtype=np.int32)

    # 构建非重叠 3-µm 核周环用于胞质与膜蛋白定量，核内区域用于核标志物 (Ki67/FOXP3/TOX)
    expanded = expand_labels(nuc_labels, distance=RING_PX)
    cell_mask = expanded

    cell_ids = np.unique(nuc_labels)
    cell_ids = cell_ids[cell_ids > 0]
    max_id = int(nuc_labels.max())

    # 计算单细胞核面积与物理中心坐标 (µm)
    yy, xx = np.indices(nuc_labels.shape)
    nuc_flat = nuc_labels.ravel()
    n_valid = nuc_flat > 0
    nuc_area = np.bincount(nuc_flat[n_valid], minlength=max_id + 1)
    cx_um = (np.bincount(nuc_flat[n_valid], weights=xx.ravel()[n_valid], minlength=max_id + 1)
             / np.maximum(nuc_area, 1)) * PIXEL_UM
    cy_um = (np.bincount(nuc_flat[n_valid], weights=yy.ravel()[n_valid], minlength=max_id + 1)
             / np.maximum(nuc_area, 1)) * PIXEL_UM

    cell_flat = cell_mask.ravel()
    c_valid = cell_flat > 0
    cell_area = np.bincount(cell_flat[c_valid], minlength=max_id + 1)

    keep = (nuc_area[cell_ids] >= 12) & (cell_area[cell_ids] > 0)
    cids = cell_ids[keep]

    cell_table = {
        "slide_id": slide_id,
        "cell_id": cids,
        "x_um": cx_um[cids].astype(np.float32),
        "y_um": cy_um[cids].astype(np.float32),
        "nuc_area_px": nuc_area[cids],
        "tissue_area_mm2": tissue_area_mm2,
    }

    # 逐面板提取所有标志物的单细胞均值
    panels = [("Panel1", p1_img), ("Panel2", p2_img), ("Panel3", p3_img)]
    nuclear_markers = {"DAPI", "Ki67", "FOXP3", "TOX"}

    for pname, img_stack in panels:
        markers = PANEL_MARKERS[pname]
        for ch_idx, mk in enumerate(markers):
            if mk == "DAPI" and pname != "Panel1":
                continue
            if (not has_complete_18plex) and (mk in {"aSMA", "PDL1"}):
                cell_table[mk] = np.nan
                continue
            ch_arr = img_stack[ch_idx].astype(np.float32).ravel()
            if mk in nuclear_markers:
                vals = np.bincount(nuc_flat[n_valid], weights=ch_arr[n_valid], minlength=max_id + 1)
                mean_v = vals[cids] / np.maximum(nuc_area[cids], 1)
            else:
                vals = np.bincount(cell_flat[c_valid], weights=ch_arr[c_valid], minlength=max_id + 1)
                mean_v = vals[cids] / np.maximum(cell_area[cids], 1)
            cell_table[mk] = mean_v.astype(np.float32)

    df_cells = pd.DataFrame(cell_table)
    out_pq = os.path.join(CELL_OUT_DIR, f"{slide_id}_cells_18plex.parquet")
    df_cells.to_parquet(out_pq, index=False)
    print(f"    单细胞定量完成: {slide_id} | 细胞数 = {len(df_cells):,} | 组织面积 = {tissue_area_mm2:.2f} mm^2")
    return len(df_cells), tissue_area_mm2


# ==========================================
# 4. 批量处理全部 93 张通过质控的全切片
# ==========================================
meta_df = pd.read_csv(SLIDE_META)
model_instanseg = InstanSeg("fluorescence_nuclei_and_cells", verbosity=0)

qc_rows = []
for idx, row in meta_df.iterrows():
    sid = row["slide_id"]
    complete_18 = bool(row["complete_18plex"])  # 86 张为 True，7 张早期发现切片为 False
    src_dir = os.path.join(RAW_SLIDE_DIR, sid)
    dst_dir = os.path.join(REG_DIR, sid)

    print(f"[{idx + 1}/{len(meta_df)}] 处理切片: {sid} (18-plex完整={complete_18})")
    reg_out = register_serial_sections(sid, src_dir, dst_dir)
    n_cells, area_mm2 = segment_and_quantify_slide(sid, reg_out, complete_18, model_instanseg)
    qc_rows.append({"slide_id": sid, "n_cells": n_cells, "tissue_area_mm2": area_mm2})

pd.DataFrame(qc_rows).to_csv(os.path.join(CELL_OUT_DIR, "slide_cell_count_summary_93slides.csv"), index=False)
print("全部 93 张 18-plex mIHC 切片配准与单细胞定量完成!")
