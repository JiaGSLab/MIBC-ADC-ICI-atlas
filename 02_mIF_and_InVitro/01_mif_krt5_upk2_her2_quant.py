#!/usr/bin/env python3
# ==============================================================================
# 01_mif_krt5_upk2_her2_quant.py
# Three-plex multiplex immunofluorescence (KRT5 / UPK2 / HER2) single-cell
# quantification in human bladder cancer FFPE sections: autofluorescence
# subtraction, tile-wise InstanSeg v0.1.1 segmentation + non-overlapping 3-um
# perinuclear rings, log1p-space Otsu thresholding, paired Wilcoxon testing,
# 20,000-resample patient-weighted bootstrap, and 128 x 128 um local epithelial
# neighbourhood matched testing.
# Manuscript mapping: Fig. 2e-f
# ==============================================================================

import os
import numpy as np
import pandas as pd
import tifffile
from scipy.stats import wilcoxon
from skimage.filters import threshold_otsu
from skimage.segmentation import expand_labels

# ==============================================================================
# 1. Paths and analysis parameters
# ==============================================================================
IMAGE_DIR   = "data/mIF_KRT5_UPK2_HER2/ome_tiffs"     # 8 FFPE sections across 6 patients
META_CSV    = "data/mIF_KRT5_UPK2_HER2/sections.csv"  # Columns: section_id, patient_id, timepoint
OUTPUT_DIR  = "results/02_mIF_and_InVitro/mif_quant"

PIXEL_UM    = 0.4995          # Vectra Polaris scan resolution (um/pixel)
RING_UM     = 3.0             # Non-overlapping perinuclear ring width (3 um)
RING_PX     = int(round(RING_UM / PIXEL_UM))
GRID_UM     = 128.0           # Local matched epithelial neighbourhood tile size (128 x 128 um)
GRID_PX     = GRID_UM / PIXEL_UM
TILE_PX     = 2048            # Memory-safe tile size (avoids full-slide np.indices OOM)
HALO_PX     = RING_PX + 16
N_BOOT      = 20000
SEED        = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)

# Channel indices: 0=DAPI, 1=KRT5 (Opal 520), 2=UPK2 (Opal 570), 3=HER2 (Opal 620), 4=Autofluorescence
CH_DAPI, CH_KRT5, CH_UPK2, CH_HER2, CH_AF = 0, 1, 2, 3, 4


# ==============================================================================
# 2. Helper functions: autofluorescence subtraction, segmentation & tiled rings
# ==============================================================================
def subtract_autofluorescence(signal_img: np.ndarray, af_img: np.ndarray) -> np.ndarray:
    """Subtract linear tissue autofluorescence background and clip negatives to zero."""
    s = signal_img.astype(np.float32)
    a = af_img.astype(np.float32)
    mask = a > np.percentile(a, 50)
    slope = float(np.sum(s[mask] * a[mask]) / (np.sum(a[mask] ** 2) + 1e-8))
    return np.clip(s - slope * a, 0.0, None)


def segment_nuclei_instanseg_tiled(
    dapi_img: np.ndarray, tile_px: int = TILE_PX, overlap_px: int = 64
) -> np.ndarray:
    """
    Overlapping tile-wise InstanSeg v0.1.1 fluorescence nuclear segmentation.
    Moves CUDA tensors cleanly to CPU before NumPy conversion and retains only
    nuclei whose centroids fall inside each tile's non-overlapping core so
    nuclei spanning tile edges are not split.
    """
    from instanseg import InstanSeg

    model = InstanSeg("fluorescence_nuclei_and_cells", image_reader="tiffslide", verbosity=0)
    h, w = dapi_img.shape
    labels_full = np.zeros((h, w), dtype=np.int32)
    next_id = 1

    for y0 in range(0, h, tile_px):
        y1 = min(h, y0 + tile_px)
        py0, py1 = max(0, y0 - overlap_px), min(h, y1 + overlap_px)
        cy0, cy1 = y0 - py0, y1 - py0
        for x0 in range(0, w, tile_px):
            x1 = min(w, x0 + tile_px)
            px0, px1 = max(0, x0 - overlap_px), min(w, x1 + overlap_px)
            cx0, cx1 = x0 - px0, x1 - px0

            patch = dapi_img[py0:py1, px0:px1]
            if float(patch.max()) <= 0:
                continue
            out = model.eval_small_image(patch, pixel_size=PIXEL_UM)
            arr = out[0] if isinstance(out, tuple) else out
            if hasattr(arr, "detach"):
                arr = arr.detach().cpu().numpy()
            else:
                arr = np.asarray(arr)
            if arr.ndim == 4:
                arr = arr[0, 0]
            elif arr.ndim == 3:
                arr = arr[0]
            nuc = arr.astype(np.int32)
            max_loc = int(nuc.max())
            if max_loc == 0:
                continue

            # Keep only instances whose centroid lies inside the non-overlapping tile core
            ny, nx = np.nonzero(nuc)
            n_ids = nuc[ny, nx]
            areas = np.bincount(n_ids, minlength=max_loc + 1)
            cent_y = np.bincount(n_ids, weights=ny.astype(np.float64), minlength=max_loc + 1) / np.maximum(areas, 1)
            cent_x = np.bincount(n_ids, weights=nx.astype(np.float64), minlength=max_loc + 1) / np.maximum(areas, 1)
            keep_ids = np.where((areas > 0) & (cent_y >= cy0) & (cent_y < cy1) & (cent_x >= cx0) & (cent_x < cx1))[0]
            keep_ids = keep_ids[keep_ids > 0]
            if len(keep_ids) == 0:
                continue

            remap = np.zeros(max_loc + 1, dtype=np.int32)
            remap[keep_ids] = np.arange(next_id, next_id + len(keep_ids), dtype=np.int32)
            next_id += len(keep_ids)
            remapped = remap[nuc]
            mask_write = remapped > 0
            # Write whole retained nuclei (including pixels slightly crossing core boundary) without overwriting
            dst_view = labels_full[py0:py1, px0:px1]
            write_mask = mask_write & (dst_view == 0)
            dst_view[write_mask] = remapped[write_mask]
    return labels_full


def extract_perinuclear_rings_tiled(
    nuc_labels: np.ndarray,
    img_krt5: np.ndarray,
    img_upk2: np.ndarray,
    img_her2: np.ndarray,
    tile_px: int = TILE_PX,
    halo_px: int = HALO_PX,
) -> pd.DataFrame:
    """
    Memory-safe tile-wise extraction of non-overlapping 3-um perinuclear rings,
    nuclear centroids, and mean perinuclear KRT5, UPK2, and HER2 intensities.
    """
    h, w = nuc_labels.shape
    max_id = int(nuc_labels.max())
    if max_id == 0:
        return pd.DataFrame(columns=["cell_id", "x_px", "y_px", "krt5", "upk2", "her2"])

    nuc_area = np.zeros(max_id + 1, dtype=np.int64)
    sum_x = np.zeros(max_id + 1, dtype=np.float64)
    sum_y = np.zeros(max_id + 1, dtype=np.float64)
    ring_area = np.zeros(max_id + 1, dtype=np.int64)
    krt5_sum = np.zeros(max_id + 1, dtype=np.float64)
    upk2_sum = np.zeros(max_id + 1, dtype=np.float64)
    her2_sum = np.zeros(max_id + 1, dtype=np.float64)

    for y0 in range(0, h, tile_px):
        y1 = min(h, y0 + tile_px)
        py0, py1 = max(0, y0 - halo_px), min(h, y1 + halo_px)
        cy0, cy1 = y0 - py0, y1 - py0

        for x0 in range(0, w, tile_px):
            x1 = min(w, x0 + tile_px)
            px0, px1 = max(0, x0 - halo_px), min(w, x1 + halo_px)
            cx0, cx1 = x0 - px0, x1 - px0

            nuc_pad = nuc_labels[py0:py1, px0:px1]
            if not np.any(nuc_pad):
                continue

            # Expand within padded tile so rings along tile borders remain exact, then crop core
            exp_pad = expand_labels(nuc_pad, distance=RING_PX)
            nuc_core = nuc_pad[cy0:cy1, cx0:cx1]
            exp_core = exp_pad[cy0:cy1, cx0:cx1]
            ring_core = np.where((exp_core > 0) & (nuc_core == 0), exp_core, 0)

            # Accumulate nuclear centroids without allocating full-slide index arrays
            ny, nx = np.nonzero(nuc_core)
            if len(ny) > 0:
                n_ids = nuc_core[ny, nx]
                nuc_area += np.bincount(n_ids, minlength=max_id + 1)
                sum_x += np.bincount(n_ids, weights=(nx + x0).astype(np.float64), minlength=max_id + 1)
                sum_y += np.bincount(n_ids, weights=(ny + y0).astype(np.float64), minlength=max_id + 1)

            # Accumulate non-overlapping perinuclear ring intensities
            ry, rx = np.nonzero(ring_core)
            if len(ry) > 0:
                r_ids = ring_core[ry, rx]
                k_core = img_krt5[y0:y1, x0:x1]
                u_core = img_upk2[y0:y1, x0:x1]
                h_core = img_her2[y0:y1, x0:x1]
                ring_area += np.bincount(r_ids, minlength=max_id + 1)
                krt5_sum += np.bincount(r_ids, weights=k_core[ry, rx].astype(np.float64), minlength=max_id + 1)
                upk2_sum += np.bincount(r_ids, weights=u_core[ry, rx].astype(np.float64), minlength=max_id + 1)
                her2_sum += np.bincount(r_ids, weights=h_core[ry, rx].astype(np.float64), minlength=max_id + 1)

    valid_ids = np.where((ring_area > 0) & (nuc_area >= 15))[0]
    valid_ids = valid_ids[valid_ids > 0]
    df = pd.DataFrame({
        "cell_id": valid_ids,
        "x_px": sum_x[valid_ids] / nuc_area[valid_ids],
        "y_px": sum_y[valid_ids] / nuc_area[valid_ids],
        "krt5": krt5_sum[valid_ids] / ring_area[valid_ids],
        "upk2": upk2_sum[valid_ids] / ring_area[valid_ids],
        "her2": her2_sum[valid_ids] / ring_area[valid_ids],
    })
    print(f"    Extracted valid cells: {len(df):,}")
    return df


# ==============================================================================
# 3. Per-section Otsu thresholding (log1p scale) & UPK2+ vs KRT5+ HER2 comparison
# ==============================================================================
meta_df = pd.read_csv(META_CSV)
section_rows = []
all_local_rows = []

for _, row in meta_df.iterrows():
    sec_id = str(row["section_id"])
    pid = str(row["patient_id"])
    print(f"Processing section: {sec_id} (patient {pid})")

    img_stack = tifffile.imread(os.path.join(IMAGE_DIR, f"{sec_id}.ome.tiff"))
    lbl_fp = os.path.join(IMAGE_DIR, f"{sec_id}_instanseg_labels.tiff")
    if os.path.exists(lbl_fp):
        nuc_labels = tifffile.imread(lbl_fp).astype(np.int32)
    else:
        nuc_labels = segment_nuclei_instanseg_tiled(img_stack[CH_DAPI])

    krt5_clean = subtract_autofluorescence(img_stack[CH_KRT5], img_stack[CH_AF])
    upk2_clean = subtract_autofluorescence(img_stack[CH_UPK2], img_stack[CH_AF])
    her2_clean = subtract_autofluorescence(img_stack[CH_HER2], img_stack[CH_AF])

    df_cell = extract_perinuclear_rings_tiled(nuc_labels, krt5_clean, upk2_clean, her2_clean)

    # Compute Otsu thresholds in log1p space and compare strictly in log1p space
    log_krt5 = np.log1p(df_cell["krt5"].to_numpy(dtype=np.float64))
    log_upk2 = np.log1p(df_cell["upk2"].to_numpy(dtype=np.float64))
    log_her2 = np.log1p(df_cell["her2"].to_numpy(dtype=np.float64))

    df_cell["krt5_pos"] = log_krt5 >= threshold_otsu(log_krt5)
    df_cell["upk2_pos"] = log_upk2 >= threshold_otsu(log_upk2)
    df_cell["her2_pos"] = log_her2 >= threshold_otsu(log_her2)

    # Mutually exclusive pure lineage subsets: UPK2-only (luminal) vs KRT5-only (basal)
    upk2_only = df_cell[df_cell["upk2_pos"] & (~df_cell["krt5_pos"])]
    krt5_only = df_cell[df_cell["krt5_pos"] & (~df_cell["upk2_pos"])]

    her2_upk2 = 100.0 * float(upk2_only["her2_pos"].mean()) if len(upk2_only) else np.nan
    her2_krt5 = 100.0 * float(krt5_only["her2_pos"].mean()) if len(krt5_only) else np.nan

    # Local 128 x 128 um matched epithelial neighbourhood analysis (>=5 UPK2+ and >=5 KRT5+ cells)
    df_cell["gx"] = (df_cell["x_px"] // GRID_PX).astype(int)
    df_cell["gy"] = (df_cell["y_px"] // GRID_PX).astype(int)
    local_u, local_k = [], []
    for (gx, gy), g in df_cell.groupby(["gx", "gy"]):
        u_sub = g[g["upk2_pos"] & (~g["krt5_pos"])]
        k_sub = g[g["krt5_pos"] & (~g["upk2_pos"])]
        if len(u_sub) >= 5 and len(k_sub) >= 5:
            hu = 100.0 * float(u_sub["her2_pos"].mean())
            hk = 100.0 * float(k_sub["her2_pos"].mean())
            local_u.append(hu)
            local_k.append(hk)
            all_local_rows.append({
                "section_id": sec_id, "patient_id": pid, "gx": gx, "gy": gy,
                "her2_pct_UPK2": hu, "her2_pct_KRT5": hk, "diff_pp": hu - hk,
            })

    local_diffs = np.asarray(local_u) - np.asarray(local_k)
    local_p = float(wilcoxon(local_u, local_k).pvalue) if len(local_u) >= 5 else np.nan

    section_rows.append({
        "section_id": sec_id,
        "patient_id": pid,
        "timepoint": row["timepoint"],
        "n_cells": len(df_cell),
        "n_upk2_only": len(upk2_only),
        "n_krt5_only": len(krt5_only),
        "her2_pct_UPK2": her2_upk2,
        "her2_pct_KRT5": her2_krt5,
        "diff_UPK2_minus_KRT5_pp": her2_upk2 - her2_krt5,
        "local_128um_median_diff_pp": float(np.median(local_diffs)) if len(local_diffs) else np.nan,
        "local_128um_wilcoxon_p": local_p,
        "n_matched_local_tiles": len(local_diffs),
    })

res_df = pd.DataFrame(section_rows)
res_df.to_csv(os.path.join(OUTPUT_DIR, "mif_8sections_UPK2_vs_KRT5_HER2.csv"), index=False)
if all_local_rows:
    pd.DataFrame(all_local_rows).to_csv(
        os.path.join(OUTPUT_DIR, "mif_local_128um_matched_tiles.csv"), index=False
    )

# ==============================================================================
# 4. Section-level paired Wilcoxon, local neighbourhood test & patient bootstrap
# ==============================================================================
_, p_section = wilcoxon(res_df["her2_pct_UPK2"], res_df["her2_pct_KRT5"])
valid_local = res_df["local_128um_median_diff_pp"].dropna()
p_local_cohort = float(wilcoxon(valid_local).pvalue) if len(valid_local) >= 5 else np.nan

pt_means = res_df.groupby("patient_id")["diff_UPK2_minus_KRT5_pp"].mean().to_numpy(dtype=np.float64)
rng = np.random.default_rng(SEED)
boot_means = [rng.choice(pt_means, size=len(pt_means), replace=True).mean() for _ in range(N_BOOT)]
ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])

print("\nSummary across 8 FFPE sections (6 patients):")
print(f"  Patient-weighted mean paired HER2+ advantage (UPK2+ vs KRT5+): "
      f"+{pt_means.mean():.1f} percentage points (95% CI: {ci_lo:.1f}-{ci_hi:.1f})")
print(f"  Two-sided paired Wilcoxon across sections: P = {p_section:.4g}")
print(f"  128 x 128 um local matched epithelial neighbourhood Wilcoxon across sections: P = {p_local_cohort:.4g}")
