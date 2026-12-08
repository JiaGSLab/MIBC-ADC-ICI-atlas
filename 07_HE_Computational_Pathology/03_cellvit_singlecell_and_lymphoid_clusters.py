#!/usr/bin/env python3
# ============================================================
# 03_cellvit_singlecell_and_lymphoid_clusters.py
# 常规 H&E 单细胞浸润分支 (冻结 CellViT-SAM-H-x20 + Lizard 5 类细胞核分型)
# 在每张切片最多均匀抽样 64 个连续 2×2 组织块 (225.3-µm 块视野; 256 个 20x 图像块)，
# 屏蔽预测平滑肌/逼尿肌概率 p_SMA >= 0.35 的块，计算 3 个等权单细胞空间指标:
#   1) 肿瘤核心区淋巴细胞邻近度 (距结缔基质 >35 µm 的肿瘤核中，25 µm 内存在淋巴/浆细胞的比例)
#   2) 非免疫排斥肿瘤比例 (取反: 含 >=10 肿瘤核且 <2 淋巴/浆细胞的非肌层图像块占比)
#   3) DBSCAN 致密淋巴细胞簇 (eps = 22 µm, min_samples = 6; 保守称为致密淋巴细胞簇)
# 同一冻结流水线直接无修改应用于本院基线、治疗后 (n = 34) 及 TCGA-BLCA (n = 79) 切片
# 对应论文: Results 7, Fig. 7a,f,h–i, Supplementary Fig. 9c–e
# Author: Wenhui Chen
# ============================================================

import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

# ==========================================
# 1. 配置路径与严格物理阈值 (全部与正文 Methods 一致)
# ==========================================
CELLVIT_DIR   = "data/HE_WSI/cellvit_samh_lizard_outputs"  # 冻结 CellViT-SAM-H-x20 输出的单切片核坐标与 Lizard 类别表
PSMA_DIR      = "results/07_HE_Pathology/02_uni2h_virtual_cn"
MANIFEST_CSV  = "data/HE_WSI/all_slides_manifest.csv"
OUT_DIR       = "results/07_HE_Pathology/03_cellvit_singlecell"

os.makedirs(OUT_DIR, exist_ok=True)

MAX_BLOCKS_2X2     = 64     # 每张切片最多均匀抽样 64 个 2×2 连续块 (= 256 tiles)
SMA_BLOCK_THRESH   = 0.35   # 屏蔽平滑肌/逼尿肌块阈值 (p_SMA >= 0.35)
CORE_STROMA_UM     = 35.0   # 肿瘤核心区定义: 距最近结缔基质核 > 35 µm
LYMPH_PROX_UM      = 25.0   # 核心区肿瘤核近邻淋巴/浆细胞距离阈值 (25 µm)
EXCL_MIN_TUMOR     = 10     # 免疫排斥图像块定义: >=10 肿瘤核 且 <2 淋巴/浆细胞
EXCL_MAX_LYMPH     = 2
DBSCAN_EPS_UM      = 22.0   # DBSCAN 致密淋巴细胞簇半径 (22 µm)
DBSCAN_MIN_SAMPLES = 6      # DBSCAN 最小成簇核数 (>=6 个淋巴/浆细胞核)

# Lizard 5 类细胞核标签映射 (CellViT-SAM-H-x20 标准输出)
# 1 = Neoplastic (肿瘤上皮), 2 = Lymphocyte/Inflammatory (淋巴/浆细胞),
# 3 = Connective (结缔组织基质), 4 = Dead/Necrosis, 5 = Benign Epithelial
CLS_NEOPLASTIC = 1
CLS_LYMPHOCYTE = 2
CLS_CONNECTIVE = 3


# ==========================================
# 2. 单张切片 3 项单细胞浸润与致密淋巴簇特征提取函数
# ==========================================
def extract_singlecell_features(slide_id, split_name):
    """
    读取冻结 CellViT-SAM-H-x20 推理产生的核坐标与 Lizard 类别表，
    屏蔽 p_SMA >= 0.35 的肌层/基质块后，计算 3 个无监督单细胞空间指标。
    若整张切片无有效细胞核 (例如外部 TCGA-GD-A3OS)，返回 NaN 而不做插补。
    """
    nuc_fp = os.path.join(CELLVIT_DIR, f"{slide_id}_cellvit_nuclei.parquet")
    if not os.path.exists(nuc_fp):
        return None

    nuc = pd.read_parquet(nuc_fp)  # 列: block_id, tile_id, x_um, y_um, cell_type
    if len(nuc) == 0:
        return {
            "slide_id": slide_id, "split": split_name, "n_nuclei_valid": 0,
            "core_lymph_proximity": np.nan,
            "non_excluded_tumor_frac": np.nan,
            "dense_lymph_cluster_frac": np.nan,
        }

    # 加载 20x 虚拟邻域模型预测的块级 p_SMA，过滤平滑肌/逼尿肌块 (p_SMA >= 0.35)
    psma_fp = os.path.join(PSMA_DIR, f"{slide_id}_tile_pSMA.npy")
    if os.path.exists(psma_fp) and "tile_idx" in nuc.columns:
        p_sma = np.load(psma_fp)
        blk_sma = nuc.groupby("block_id")["tile_idx"].apply(lambda s: float(np.mean(p_sma[s.values])))
        valid_blocks = blk_sma[blk_sma < SMA_BLOCK_THRESH].index.tolist()
    else:
        valid_blocks = sorted(nuc["block_id"].unique().tolist())

    # 最多均匀保留 64 个 2×2 连续组织块
    if len(valid_blocks) > MAX_BLOCKS_2X2:
        step = np.linspace(0, len(valid_blocks) - 1, MAX_BLOCKS_2X2, dtype=int)
        valid_blocks = [valid_blocks[i] for i in step]

    sub = nuc[nuc["block_id"].isin(valid_blocks)].copy()
    if len(sub) == 0:
        return {
            "slide_id": slide_id, "split": split_name, "n_nuclei_valid": 0,
            "core_lymph_proximity": np.nan,
            "non_excluded_tumor_frac": np.nan,
            "dense_lymph_cluster_frac": np.nan,
        }

    # --- 指标 1: 肿瘤核心区淋巴细胞邻近度 (>35 µm 远离结缔基质, 25 µm 内有淋巴/浆细胞) ---
    core_hits = 0
    core_total = 0
    # --- 指标 3: DBSCAN 致密淋巴细胞簇 (22 µm 半径内 >= 6 核) ---
    cluster_lymph_nuclei = 0
    total_valid_nuclei = len(sub)

    for blk_id, bdf in sub.groupby("block_id"):
        xy  = bdf[["x_um", "y_um"]].values.astype(np.float32)
        cls = bdf["cell_type"].values

        neo_xy = xy[cls == CLS_NEOPLASTIC]
        lym_xy = xy[cls == CLS_LYMPHOCYTE]
        con_xy = xy[cls == CLS_CONNECTIVE]

        # 肿瘤核心区判定 (仅对含肿瘤核的块计算)
        if len(neo_xy) > 0:
            if len(con_xy) > 0:
                d_con, _ = cKDTree(con_xy).query(neo_xy, k=1)
                core_neo = neo_xy[d_con > CORE_STROMA_UM]
            else:
                core_neo = neo_xy

            if len(core_neo) > 0:
                core_total += len(core_neo)
                if len(lym_xy) > 0:
                    d_lym, _ = cKDTree(lym_xy).query(core_neo, k=1)
                    core_hits += int(np.sum(d_lym <= LYMPH_PROX_UM))

        # DBSCAN 致密淋巴细胞簇识别
        if len(lym_xy) >= DBSCAN_MIN_SAMPLES:
            db = DBSCAN(eps=DBSCAN_EPS_UM, min_samples=DBSCAN_MIN_SAMPLES).fit(lym_xy)
            cluster_lymph_nuclei += int(np.sum(db.labels_ >= 0))

    core_lymph_prox = float(core_hits) / float(core_total) if core_total > 0 else np.nan
    dense_cluster_frac = float(cluster_lymph_nuclei) / float(total_valid_nuclei)

    # --- 指标 2: 非免疫排斥肿瘤图像块比例 (取反: 1 - 排斥肿瘤块占比) ---
    tile_stats = sub.groupby("tile_id")["cell_type"].agg(
        n_neo=lambda s: int(np.sum(s == CLS_NEOPLASTIC)),
        n_lym=lambda s: int(np.sum(s == CLS_LYMPHOCYTE)),
    )
    tumor_tiles = tile_stats[tile_stats["n_neo"] >= EXCL_MIN_TUMOR]
    if len(tumor_tiles) > 0:
        excl_frac = float(np.mean(tumor_tiles["n_lym"] < EXCL_MAX_LYMPH))
        non_excl_frac = 1.0 - excl_frac
    else:
        non_excl_frac = np.nan

    return {
        "slide_id": slide_id,
        "split": split_name,
        "n_nuclei_valid": total_valid_nuclei,
        "core_lymph_proximity": core_lymph_prox,
        "non_excluded_tumor_frac": non_excl_frac,
        "dense_lymph_cluster_frac": dense_cluster_frac,
    }


# ==========================================
# 3. 批量运行全部基线、治疗后 (n = 34) 与外部 TCGA-BLCA (n = 79) 切片
# ==========================================
manifest = pd.read_csv(MANIFEST_CSV)
rows = []

for idx, row in manifest.iterrows():
    sid = row["slide_id"]
    sp  = row["split"]
    res = extract_singlecell_features(sid, sp)
    if res is not None:
        rows.append(res)
    if (idx + 1) % 20 == 0 or (idx + 1) == len(manifest):
        print(f"已完成单细胞浸润特征提取: {idx + 1}/{len(manifest)}")

df_sc = pd.DataFrame(rows)
out_csv = os.path.join(OUT_DIR, "all_slides_cellvit_3metrics.csv")
df_sc.to_csv(out_csv, index=False)

print(f"\n冻结 CellViT-SAM-H-x20 单细胞分支提取完成! 汇总表已保存至: {out_csv}")
print("各子队列有效提取切片数:")
print(df_sc.groupby("split")["core_lymph_proximity"].apply(lambda s: int(s.notna().sum())))
