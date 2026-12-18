#!/usr/bin/env python3
# ==============================================================================
# 03_cellvit_singlecell_and_lymphoid_clusters.py
# Single-cell nuclear segmentation/typing (CellViT-SAM-H-x20) and spatial
# lymphoid infiltration quantification on routine H&E slides.
# Figures: Fig. 7a,f,h-i; Supplementary Fig. 9c-e
# ==============================================================================

import os
import subprocess
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

# ==============================================================================
# 1. Input paths and parameters
# ==============================================================================
WSI_DIR            = "data/HE_WSI/raw_wsis"                                  # Raw H&E whole-slide images
CELLVIT_DIR        = "data/HE_WSI/cellvit_samh_lizard_outputs"               # Per-slide CellViT segmented nuclei parquet tables
CELLVIT_CKPT       = "pretrained/CellViT/CellViT-SAM-H-x20-AMP.pth"          # Pretrained CellViT-SAM-H-x20 model weights
PSMA_DIR           = "results/07_HE_Pathology/02_uni2h_virtual_cn"           # Tile-level p_SMA predictions from Script 02
MANIFEST_CSV       = "data/HE_WSI/all_slides_manifest.csv"                   # All H&E slides manifest
OUT_DIR            = "results/07_HE_Pathology/03_cellvit_singlecell"
RUN_CELLVIT_CLI    = False

os.makedirs(OUT_DIR, exist_ok=True)

MAX_BLOCKS_2X2     = 64
SMA_BLOCK_THRESH   = 0.35
CORE_STROMA_UM     = 35.0
LYMPH_PROX_UM      = 25.0
EXCL_MIN_TUMOR     = 10
EXCL_MAX_LYMPH     = 2
DBSCAN_EPS_UM      = 22.0
DBSCAN_MIN_SAMPLES = 6

# Lizard nuclear class labels: 1=Neutrophil, 2=Neoplastic/Epithelial, 3=Lymphocyte, 4=Plasma, 5=Eosinophil, 6=Connective
CLS_NEUTROPHIL = 1
CLS_NEOPLASTIC = 2
CLS_LYMPHOCYTE = 3
CLS_PLASMA     = 4
CLS_EOSINOPHIL = 5
CLS_CONNECTIVE = 6
LYMPHOID_PLASMA_SET = {CLS_LYMPHOCYTE, CLS_PLASMA}


def run_cellvit_inference_cli(slide_id: str, wsi_path: str) -> None:
    """Run CellViT-SAM-H-x20 WSI nuclear detection."""
    cmd = [
        "python", "-m", "cellvit.detect_cells",
        "--model", CELLVIT_CKPT,
        "--wsi_path", wsi_path,
        "--outdir", os.path.join(CELLVIT_DIR, slide_id),
        "--magnification", "20",
    ]
    subprocess.run(cmd, check=True)


# ==============================================================================
# 2. Per-slide single-cell spatial feature extraction
# ==============================================================================
def load_tile_psma_map(slide_id: str):
    csv_fp = os.path.join(PSMA_DIR, f"{slide_id}_tile_pSMA.csv")
    if os.path.exists(csv_fp):
        df_p = pd.read_csv(csv_fp)
        return dict(zip(df_p["tile_id"].tolist(), df_p["p_SMA"].astype(float).tolist()))
    npy_fp = os.path.join(PSMA_DIR, f"{slide_id}_tile_pSMA.npy")
    if os.path.exists(npy_fp):
        arr = np.load(npy_fp)
        return {int(i): float(v) for i, v in enumerate(arr)}
    return None


def extract_singlecell_features(slide_id: str, split_name: str):
    """Compute single-cell spatial infiltration metrics for one H&E slide."""
    nuc_fp = os.path.join(CELLVIT_DIR, f"{slide_id}_cellvit_nuclei.parquet")
    if not os.path.exists(nuc_fp):
        return None

    nuc = pd.read_parquet(nuc_fp)
    empty_res = {
        "slide_id": slide_id, "split": split_name, "n_nuclei_valid": 0,
        "n_non_detrusor_tiles": 0,
        "core_lymph_proximity": np.nan,
        "non_excluded_tumor_frac": np.nan,
        "dense_lymph_cluster_frac": np.nan,
        "N_neo_frac": np.nan,
        "log2_LP_to_Neo": np.nan,
    }
    if len(nuc) == 0:
        return empty_res

    psma_map = load_tile_psma_map(slide_id)
    if psma_map is not None and "tile_id" in nuc.columns:
        uniq_tiles = nuc[["block_id", "tile_id"]].drop_duplicates().copy()
        uniq_tiles["p_SMA"] = uniq_tiles["tile_id"].map(psma_map)
        blk_sma = uniq_tiles.groupby("block_id")["p_SMA"].mean()
        valid_blocks = sorted(blk_sma[blk_sma < SMA_BLOCK_THRESH].index.tolist())
        valid_tiles_df = uniq_tiles[
            uniq_tiles["block_id"].isin(valid_blocks) & (uniq_tiles["p_SMA"] < SMA_BLOCK_THRESH)
        ]
    else:
        valid_blocks = sorted(nuc["block_id"].unique().tolist())
        valid_tiles_df = nuc[["block_id", "tile_id"]].drop_duplicates()

    if len(valid_blocks) > MAX_BLOCKS_2X2:
        step = np.linspace(0, len(valid_blocks) - 1, MAX_BLOCKS_2X2, dtype=int)
        valid_blocks = [valid_blocks[i] for i in step]

    valid_tiles_df = valid_tiles_df[valid_tiles_df["block_id"].isin(valid_blocks)]
    valid_tile_ids = set(valid_tiles_df["tile_id"].tolist())
    n_non_detrusor_tiles = len(valid_tile_ids)

    sub = nuc[nuc["tile_id"].isin(valid_tile_ids)].copy()
    if len(sub) == 0 or n_non_detrusor_tiles == 0:
        return empty_res

    core_hits = 0
    core_total = 0
    cluster_lp_nuclei = 0
    total_valid_nuclei = len(sub)

    for _, bdf in sub.groupby("block_id"):
        xy = bdf[["x_um", "y_um"]].to_numpy(dtype=np.float32)
        cls = bdf["cell_type"].to_numpy(dtype=np.int32)

        neo_xy = xy[cls == CLS_NEOPLASTIC]
        lp_xy = xy[np.isin(cls, list(LYMPHOID_PLASMA_SET))]
        con_xy = xy[cls == CLS_CONNECTIVE]

        # Tumour-core lymphocyte proximity
        if len(neo_xy) > 0:
            if len(con_xy) > 0:
                d_con, _ = cKDTree(con_xy).query(neo_xy, k=1)
                core_neo = neo_xy[d_con > CORE_STROMA_UM]
            else:
                core_neo = neo_xy
            if len(core_neo) > 0:
                core_total += len(core_neo)
                if len(lp_xy) > 0:
                    d_lp, _ = cKDTree(lp_xy).query(core_neo, k=1)
                    core_hits += int(np.sum(d_lp <= LYMPH_PROX_UM))

        # DBSCAN dense lymphoid clusters
        if len(lp_xy) >= DBSCAN_MIN_SAMPLES:
            db = DBSCAN(eps=DBSCAN_EPS_UM, min_samples=DBSCAN_MIN_SAMPLES).fit(lp_xy)
            cluster_lp_nuclei += int(np.sum(db.labels_ >= 0))

    core_lymph_prox = float(core_hits) / float(core_total) if core_total > 0 else np.nan
    dense_cluster_frac = float(cluster_lp_nuclei) / float(total_valid_nuclei)

    # Non-excluded tumour fraction
    tile_stats = sub.groupby("tile_id")["cell_type"].agg(
        n_neo=lambda s: int(np.sum(s == CLS_NEOPLASTIC)),
        n_lp=lambda s: int(np.sum(np.isin(s, list(LYMPHOID_PLASMA_SET)))),
    )
    n_excluded_tiles = int(np.sum((tile_stats["n_neo"] >= EXCL_MIN_TUMOR) & (tile_stats["n_lp"] < EXCL_MAX_LYMPH)))
    non_excl_frac = 1.0 - (float(n_excluded_tiles) / float(n_non_detrusor_tiles))

    # Post-treatment nuclear fractions (Supp. Fig. 9d-e)
    n_neo_tot = int(np.sum(sub["cell_type"].to_numpy() == CLS_NEOPLASTIC))
    n_lp_tot = int(np.sum(np.isin(sub["cell_type"].to_numpy(), list(LYMPHOID_PLASMA_SET))))
    n_neo_frac = float(n_neo_tot) / float(total_valid_nuclei)
    log2_lp_neo = float(np.log2((n_lp_tot + 1.0) / (n_neo_tot + 1.0)))

    return {
        "slide_id": slide_id,
        "split": split_name,
        "n_nuclei_valid": total_valid_nuclei,
        "n_non_detrusor_tiles": n_non_detrusor_tiles,
        "core_lymph_proximity": core_lymph_prox,
        "non_excluded_tumor_frac": non_excl_frac,
        "dense_lymph_cluster_frac": dense_cluster_frac,
        "N_neo_frac": n_neo_frac,
        "log2_LP_to_Neo": log2_lp_neo,
    }


# ==============================================================================
# 3. Batch extraction across slides
# ==============================================================================
manifest = pd.read_csv(MANIFEST_CSV)
rows = []

for idx, row in manifest.iterrows():
    sid = str(row["slide_id"])
    sp = str(row["split"])
    if RUN_CELLVIT_CLI and "wsi_path" in row and not os.path.exists(os.path.join(CELLVIT_DIR, f"{sid}_cellvit_nuclei.parquet")):
        run_cellvit_inference_cli(sid, os.path.join(WSI_DIR, str(row["wsi_path"])))
    res = extract_singlecell_features(sid, sp)
    if res is not None:
        rows.append(res)
    if (idx + 1) % 20 == 0 or (idx + 1) == len(manifest):
        print(f"Extracted CellViT single-cell features: {idx + 1}/{len(manifest)}")

df_sc = pd.DataFrame(rows)
out_csv = os.path.join(OUT_DIR, "all_slides_cellvit_3metrics.csv")
df_sc.to_csv(out_csv, index=False)

print(f"\nCompleted frozen CellViT-SAM-H-x20 single-cell extraction -> {out_csv}")
print("Valid slides with non-missing single-cell metrics by split:")
print(df_sc.groupby("split")["core_lymph_proximity"].apply(lambda s: int(s.notna().sum())))
