#!/usr/bin/env python3
# ==============================================================================
# 03_cellvit_singlecell_and_lymphoid_clusters.py
# Routine H&E single-cell infiltration branch using frozen CellViT-SAM-H-x20
# with native Lizard 6-class nuclear typing (Neutrophil, Neoplastic/Epithelial,
# Lymphocyte, Plasma, Eosinophil, Connective) across <=64 spatially stratified
# 2x2 tissue blocks (225.3-um fields; 256 20x tiles), masking detrusor blocks
# via tile-level p_SMA >= 0.35 (matched cleanly by tile_id from script 02).
# Computes the 3 primary spatial metrics plus post-treatment N_neo_frac and
# log2(LP/Neo) hallmarks:
#   1) Tumour-core lymphocyte proximity (>35 um from connective nuclei, <=25 um to LP)
#   2) Non-excluded tumour fraction (1 - excluded_tiles / all_non_detrusor_tiles)
#   3) DBSCAN dense lymphoid clusters (eps = 22 um, min_samples = 6)
# Manuscript mapping: Fig. 7a,f,h-i; Supplementary Fig. 9c-e
# ==============================================================================

import os
import subprocess
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

# ==============================================================================
# 1. Paths and physical thresholds (strictly aligned with Methods)
# ==============================================================================
WSI_DIR            = "data/HE_WSI/raw_wsis"
CELLVIT_DIR        = "data/HE_WSI/cellvit_samh_lizard_outputs"
CELLVIT_CKPT       = "pretrained/CellViT/CellViT-SAM-H-x20-AMP.pth"
PSMA_DIR           = "results/07_HE_Pathology/02_uni2h_virtual_cn"
MANIFEST_CSV       = "data/HE_WSI/all_slides_manifest.csv"
OUT_DIR            = "results/07_HE_Pathology/03_cellvit_singlecell"
RUN_CELLVIT_CLI    = False  # Set True to invoke CellViT-SAM-H-x20 CLI if parquet files are absent

os.makedirs(OUT_DIR, exist_ok=True)

MAX_BLOCKS_2X2     = 64     # Maximum uniformly sampled 2x2 blocks per slide (<=256 20x tiles)
SMA_BLOCK_THRESH   = 0.35   # Tile-level detrusor/smooth-muscle exclusion cutoff (p_SMA >= 0.35)
CORE_STROMA_UM     = 35.0   # Tumour-core threshold: >35 um from nearest connective nucleus
LYMPH_PROX_UM      = 25.0   # Core tumour-to-lymphocyte/plasma proximity radius (25 um)
EXCL_MIN_TUMOR     = 10     # Immune-excluded tile definition: >=10 neoplastic & <2 LP nuclei
EXCL_MAX_LYMPH     = 2
DBSCAN_EPS_UM      = 22.0   # DBSCAN dense lymphoid cluster radius (22 um)
DBSCAN_MIN_SAMPLES = 6      # Minimum clustered lymphocyte/plasma nuclei

# Native Lizard 6-class nuclear typing output by CellViT-SAM-H-x20
# 1 = Neutrophil, 2 = Epithelial/Neoplastic, 3 = Lymphocyte,
# 4 = Plasma, 5 = Eosinophil, 6 = Connective
CLS_NEUTROPHIL = 1
CLS_NEOPLASTIC = 2
CLS_LYMPHOCYTE = 3
CLS_PLASMA     = 4
CLS_EOSINOPHIL = 5
CLS_CONNECTIVE = 6
LYMPHOID_PLASMA_SET = {CLS_LYMPHOCYTE, CLS_PLASMA}


def run_cellvit_inference_cli(slide_id: str, wsi_path: str) -> None:
    """Optional wrapper calling the official frozen CellViT-SAM-H-x20 WSI CLI."""
    cmd = [
        "python", "-m", "cellvit.detect_cells",
        "--model", CELLVIT_CKPT,
        "--wsi_path", wsi_path,
        "--outdir", os.path.join(CELLVIT_DIR, slide_id),
        "--magnification", "20",
    ]
    subprocess.run(cmd, check=True)


# ==============================================================================
# 2. Per-slide single-cell extraction with exact tile-level p_SMA masking
# ==============================================================================
def load_tile_psma_map(slide_id: str):
    """Load tile_id -> p_SMA lookup table exported by 02_train_uni2h_virtual_cn_10fold.py."""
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
    """
    Extract the 3 primary single-cell spatial metrics plus post-treatment
    neoplastic nuclear fraction (N_neo_frac) and log2(LP/Neo) ratio.
    Returns NaN (no imputation) if a slide yields zero valid nuclei after masking.
    """
    nuc_fp = os.path.join(CELLVIT_DIR, f"{slide_id}_cellvit_nuclei.parquet")
    if not os.path.exists(nuc_fp):
        return None

    nuc = pd.read_parquet(nuc_fp)  # Required columns: block_id, tile_id, x_um, y_um, cell_type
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

    # Tile-level detrusor masking (p_SMA >= 0.35) using unique (block_id, tile_id) pairs
    # so hypocellular smooth-muscle tiles carry equal tile weight (not nucleus-weighted)
    psma_map = load_tile_psma_map(slide_id)
    if psma_map is not None and "tile_id" in nuc.columns:
        uniq_tiles = nuc[["block_id", "tile_id"]].drop_duplicates().copy()
        uniq_tiles["p_SMA"] = uniq_tiles["tile_id"].map(psma_map)
        # Keep tiles with p_SMA < 0.35 (and blocks whose tile-mean p_SMA < 0.35)
        blk_sma = uniq_tiles.groupby("block_id")["p_SMA"].mean()
        valid_blocks = sorted(blk_sma[blk_sma < SMA_BLOCK_THRESH].index.tolist())
        valid_tiles_df = uniq_tiles[
            uniq_tiles["block_id"].isin(valid_blocks) & (uniq_tiles["p_SMA"] < SMA_BLOCK_THRESH)
        ]
    else:
        valid_blocks = sorted(nuc["block_id"].unique().tolist())
        valid_tiles_df = nuc[["block_id", "tile_id"]].drop_duplicates()

    # Uniformly sample up to 64 contiguous 2x2 non-detrusor blocks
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

        # 1) Tumour-core lymphocyte/plasma proximity (>35 um from connective; <=25 um to LP)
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

        # 3) DBSCAN dense lymphoid clusters (eps = 22 um, min_samples = 6)
        if len(lp_xy) >= DBSCAN_MIN_SAMPLES:
            db = DBSCAN(eps=DBSCAN_EPS_UM, min_samples=DBSCAN_MIN_SAMPLES).fit(lp_xy)
            cluster_lp_nuclei += int(np.sum(db.labels_ >= 0))

    core_lymph_prox = float(core_hits) / float(core_total) if core_total > 0 else np.nan
    dense_cluster_frac = float(cluster_lp_nuclei) / float(total_valid_nuclei)

    # 2) Non-excluded tumour fraction:
    #    Denominator = ALL retained non-detrusor tiles (safe on post-treatment CR slides with 0 tumour tiles)
    tile_stats = sub.groupby("tile_id")["cell_type"].agg(
        n_neo=lambda s: int(np.sum(s == CLS_NEOPLASTIC)),
        n_lp=lambda s: int(np.sum(np.isin(s, list(LYMPHOID_PLASMA_SET)))),
    )
    n_excluded_tiles = int(np.sum((tile_stats["n_neo"] >= EXCL_MIN_TUMOR) & (tile_stats["n_lp"] < EXCL_MAX_LYMPH)))
    non_excl_frac = 1.0 - (float(n_excluded_tiles) / float(n_non_detrusor_tiles))

    # Post-treatment remodelling hallmarks (Supp. Fig. 9d-e): N_neo_frac & log2(LP/Neo)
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
# 3. Batch extraction across baseline, post-treatment (n = 34) & TCGA-BLCA (n = 79)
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
