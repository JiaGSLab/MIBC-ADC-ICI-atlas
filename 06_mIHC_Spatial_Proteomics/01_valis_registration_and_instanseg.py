#!/usr/bin/env python3
# ==============================================================================
# 01_valis_registration_and_instanseg.py
# 18-plex whole-slide multiplex immunohistochemistry (3 serial 4-um sections x
# 6 markers + serial H&E): VALIS v1.1.0 serial rigid + non-rigid registration
# (dispatched per slide in an isolated spawned subprocess so registration.kill_jvm()
# remains inside the per-slide worker, preventing Bio-Formats JVM heap leaks across
# 93 slides without triggering JPype JVM-restart errors) + tiled InstanSeg v0.1.1
# nuclear segmentation and 3-um non-overlapping perinuclear ring quantification.
# Manuscript mapping: Fig. 6a; Supplementary Fig. 7a
# ==============================================================================

import multiprocessing as mp
import os
import numpy as np
import pandas as pd
import tifffile
from skimage.segmentation import expand_labels

# ==============================================================================
# 1. Paths, parameters, and exact 3-panel 18-plex marker definitions
# ==============================================================================
RAW_SLIDE_DIR = "data/mIHC_18plex/raw_serial_sections"     # Per-slide folder: Panel1/2/3 + serial H&E
SLIDE_META    = "data/mIHC_18plex/qc_passed_93slides.csv"  # 93 QC-passed slides (57 patients; 86 complete 18-plex)
REG_DIR       = "results/06_mIHC/01_valis_registered"
CELL_OUT_DIR  = "results/06_mIHC/02_single_cell_tables"

PIXEL_UM      = 0.4995          # Vectra Polaris scan resolution (um/pixel)
RING_UM       = 3.0             # Non-overlapping perinuclear ring width (3 um)
RING_PX       = int(round(RING_UM / PIXEL_UM))
TILE_SIZE     = 2048            # Memory-safe tile size for InstanSeg and ring extraction
HALO_PX       = RING_PX + 16

# Exact 3 serial 6-plex panels matching Supplementary Table 2 and Methods
# (Panel 2 carries PanCK/aSMA/CD31/HER2/Ki67/PDL1 and serves as the reference frame;
#  7 early discovery slides lack aSMA and PDL1)
PANEL_MARKERS = {
    "Panel1": ["DAPI", "HLADR", "CD11c", "CD20", "CD163", "CD21", "CD68"],
    "Panel2": ["DAPI", "PanCK", "aSMA", "CD31", "HER2", "Ki67", "PDL1"],
    "Panel3": ["DAPI", "FOXP3", "CD4", "TIM3", "CD45RO", "PD1", "CD8"],
}
PANEL2_EARLY_5CH = ["DAPI", "PanCK", "CD31", "HER2", "Ki67"]  # 7 early discovery slides without aSMA/PDL1
NUCLEAR_MARKERS = {"DAPI", "Ki67", "FOXP3"}

os.makedirs(REG_DIR, exist_ok=True)
os.makedirs(CELL_OUT_DIR, exist_ok=True)


# ==============================================================================
# 2. VALIS v1.1.0 serial registration (per-slide worker keeping kill_jvm() inside)
# ==============================================================================
def _register_slide_worker(slide_id: str, src_folder: str, dst_folder: str) -> None:
    """
    Isolated per-slide VALIS worker process.
    Keeps registration.kill_jvm() inside the per-slide execution so Bio-Formats
    JVM heap is completely released after every whole slide, while spawning a
    clean process per slide avoids JPype's single-JVM-per-process restart limit.
    """
    from valis import registration

    os.makedirs(dst_folder, exist_ok=True)
    reg_out = os.path.join(dst_folder, "registered_slides")
    try:
        registrar = registration.Valis(
            src_dir=src_folder,
            dst_dir=dst_folder,
            reference_img_f=f"{slide_id}_Panel2.ome.tiff",  # Panel 2 (PanCK/HER2/CD31) reference frame
            align_to_reference=True,
            max_processed_image_dim_px=1024,
            max_non_rigid_registration_dim_px=2048,
        )
        _, _, error_df = registrar.register()
        registrar.warp_and_save_slides(reg_out, crop="reference", compression="lzw")
        error_df.to_csv(os.path.join(dst_folder, f"{slide_id}_registration_error.csv"), index=False)
        print(f"    VALIS registration complete: {slide_id}")
    finally:
        registration.kill_jvm()


def register_serial_sections(slide_id: str, src_folder: str, dst_folder: str) -> str:
    """Launch per-slide VALIS registration in a fresh spawned process."""
    ctx = mp.get_context("spawn")
    proc = ctx.Process(target=_register_slide_worker, args=(slide_id, src_folder, dst_folder))
    proc.start()
    proc.join()
    if proc.exitcode != 0:
        raise RuntimeError(f"VALIS registration subprocess failed for slide {slide_id} (exit code {proc.exitcode})")
    return os.path.join(dst_folder, "registered_slides")


# ==============================================================================
# 3. Tiled InstanSeg v0.1.1 segmentation & 3-um perinuclear ring quantification
# ==============================================================================
def segment_dapi_tiled(dapi_img: np.ndarray, model_instanseg, overlap_px: int = 64) -> np.ndarray:
    """
    Overlapping tile-wise InstanSeg v0.1.1 nuclear segmentation via eval_small_image(),
    moving CUDA tensors safely to CPU, squeezing 4D outputs, and retaining only
    nuclei whose centroids fall inside each tile's non-overlapping core.
    """
    h, w = dapi_img.shape
    nuc_labels = np.zeros((h, w), dtype=np.int32)
    next_id = 1

    for y0 in range(0, h, TILE_SIZE):
        y1 = min(h, y0 + TILE_SIZE)
        py0, py1 = max(0, y0 - overlap_px), min(h, y1 + overlap_px)
        cy0, cy1 = y0 - py0, y1 - py0
        for x0 in range(0, w, TILE_SIZE):
            x1 = min(w, x0 + TILE_SIZE)
            px0, px1 = max(0, x0 - overlap_px), min(w, x1 + overlap_px)
            cx0, cx1 = x0 - px0, x1 - px0

            patch = dapi_img[py0:py1, px0:px1]
            if float(patch.max()) <= 0:
                continue
            out = model_instanseg.eval_small_image(patch, pixel_size=PIXEL_UM)
            arr = out[0] if isinstance(out, tuple) else out
            if hasattr(arr, "detach"):
                arr = arr.detach().cpu().numpy()
            else:
                arr = np.asarray(arr)
            if arr.ndim == 4:
                arr = arr[0, 0]
            elif arr.ndim == 3:
                arr = arr[0]
            tile_lbl = arr.astype(np.int32)
            max_loc = int(tile_lbl.max())
            if max_loc == 0:
                continue

            ny, nx = np.nonzero(tile_lbl)
            n_ids = tile_lbl[ny, nx]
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
            remapped = remap[tile_lbl]
            dst_view = nuc_labels[py0:py1, px0:px1]
            write_mask = (remapped > 0) & (dst_view == 0)
            dst_view[write_mask] = remapped[write_mask]
    return nuc_labels


def segment_and_quantify_slide(slide_id: str, reg_out: str, has_complete_18plex: bool, model_instanseg):
    """
    Segment reference Panel 2 DAPI nuclei with InstanSeg v0.1.1, then extract
    nuclear intensities (DAPI, Ki67, FOXP3) and true non-overlapping 3-um
    perinuclear ring intensities (all membrane/cytoplasmic markers) tile-wise.
    """
    p1_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel1.ome.tiff"))
    p2_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel2.ome.tiff"))
    p3_img = tifffile.imread(os.path.join(reg_out, f"{slide_id}_Panel3.ome.tiff"))

    dapi_ref = p2_img[0]
    nz_dapi = dapi_ref[dapi_ref > 0]
    tissue_mask = dapi_ref > (np.percentile(nz_dapi, 5) if len(nz_dapi) else 0)
    tissue_area_mm2 = float(np.sum(tissue_mask)) * (PIXEL_UM / 1000.0) ** 2

    nuc_labels = segment_dapi_tiled(dapi_ref, model_instanseg)
    max_id = int(nuc_labels.max())
    if max_id == 0:
        raise RuntimeError(f"No nuclei segmented on slide {slide_id}")

    h, w = nuc_labels.shape
    nuc_area = np.zeros(max_id + 1, dtype=np.int64)
    ring_area = np.zeros(max_id + 1, dtype=np.int64)
    sum_x = np.zeros(max_id + 1, dtype=np.float64)
    sum_y = np.zeros(max_id + 1, dtype=np.float64)

    panel2_markers = (
        PANEL2_EARLY_5CH if (not has_complete_18plex and p2_img.shape[0] == len(PANEL2_EARLY_5CH))
        else PANEL_MARKERS["Panel2"]
    )
    panel_stacks = [
        ("Panel1", p1_img, PANEL_MARKERS["Panel1"]),
        ("Panel2", p2_img, panel2_markers),
        ("Panel3", p3_img, PANEL_MARKERS["Panel3"]),
    ]
    marker_sums = {}
    for pname, _, mk_list in panel_stacks:
        for mk in mk_list:
            if mk == "DAPI" and pname != "Panel2":
                continue
            if (not has_complete_18plex) and (mk in {"aSMA", "PDL1"}):
                continue
            marker_sums[mk] = np.zeros(max_id + 1, dtype=np.float64)

    # Tile-wise centroid and nuclear / perinuclear-ring accumulation (avoids full-slide np.indices)
    for y0 in range(0, h, TILE_SIZE):
        y1 = min(h, y0 + TILE_SIZE)
        py0, py1 = max(0, y0 - HALO_PX), min(h, y1 + HALO_PX)
        cy0, cy1 = y0 - py0, y1 - py0

        for x0 in range(0, w, TILE_SIZE):
            x1 = min(w, x0 + TILE_SIZE)
            px0, px1 = max(0, x0 - HALO_PX), min(w, x1 + HALO_PX)
            cx0, cx1 = x0 - px0, x1 - px0

            nuc_pad = nuc_labels[py0:py1, px0:px1]
            if not np.any(nuc_pad):
                continue

            exp_pad = expand_labels(nuc_pad, distance=RING_PX)
            nuc_core = nuc_pad[cy0:cy1, cx0:cx1]
            exp_core = exp_pad[cy0:cy1, cx0:cx1]
            ring_core = np.where((exp_core > 0) & (nuc_core == 0), exp_core, 0)

            ny, nx = np.nonzero(nuc_core)
            ry, rx = np.nonzero(ring_core)
            n_ids = nuc_core[ny, nx] if len(ny) else np.empty(0, dtype=np.int32)
            r_ids = ring_core[ry, rx] if len(ry) else np.empty(0, dtype=np.int32)

            if len(n_ids):
                nuc_area += np.bincount(n_ids, minlength=max_id + 1)
                sum_x += np.bincount(n_ids, weights=(nx + x0).astype(np.float64), minlength=max_id + 1)
                sum_y += np.bincount(n_ids, weights=(ny + y0).astype(np.float64), minlength=max_id + 1)
            if len(r_ids):
                ring_area += np.bincount(r_ids, minlength=max_id + 1)

            for pname, stack, mk_list in panel_stacks:
                for ch_idx, mk in enumerate(mk_list):
                    if mk == "DAPI" and pname != "Panel2":
                        continue
                    if mk not in marker_sums:
                        continue
                    ch_tile = stack[ch_idx, y0:y1, x0:x1].astype(np.float32)
                    if mk in NUCLEAR_MARKERS:
                        if len(n_ids):
                            marker_sums[mk] += np.bincount(n_ids, weights=ch_tile[ny, nx], minlength=max_id + 1)
                    else:
                        if len(r_ids):
                            marker_sums[mk] += np.bincount(r_ids, weights=ch_tile[ry, rx], minlength=max_id + 1)

    cids = np.where((nuc_area >= 12) & (ring_area > 0))[0]
    cids = cids[cids > 0]

    cell_table = {
        "slide_id": slide_id,
        "cell_id": cids,
        "x_um": ((sum_x[cids] / nuc_area[cids]) * PIXEL_UM).astype(np.float32),
        "y_um": ((sum_y[cids] / nuc_area[cids]) * PIXEL_UM).astype(np.float32),
        "nuc_area_px": nuc_area[cids],
        "tissue_area_mm2": tissue_area_mm2,
    }
    for pname, _, _ in panel_stacks:
        for mk in PANEL_MARKERS[pname]:
            if mk == "DAPI" and pname != "Panel2":
                continue
            if mk not in marker_sums:
                cell_table[mk] = np.nan
            elif mk in NUCLEAR_MARKERS:
                cell_table[mk] = (marker_sums[mk][cids] / np.maximum(nuc_area[cids], 1)).astype(np.float32)
            else:
                cell_table[mk] = (marker_sums[mk][cids] / np.maximum(ring_area[cids], 1)).astype(np.float32)

    df_cells = pd.DataFrame(cell_table)
    df_cells.to_parquet(os.path.join(CELL_OUT_DIR, f"{slide_id}_cells_18plex.parquet"), index=False)
    print(f"    Quantification complete: {slide_id} | cells = {len(df_cells):,} | area = {tissue_area_mm2:.2f} mm^2")
    return len(df_cells), tissue_area_mm2


# ==============================================================================
# 4. Batch processing across all 93 QC-passed whole slides
# ==============================================================================
if __name__ == "__main__":
    from instanseg import InstanSeg

    meta_df = pd.read_csv(SLIDE_META)
    model_instanseg = InstanSeg("fluorescence_nuclei_and_cells", verbosity=0)

    qc_rows = []
    for idx, row in meta_df.iterrows():
        sid = str(row["slide_id"])
        complete_18 = bool(row["complete_18plex"])
        src_dir = os.path.join(RAW_SLIDE_DIR, sid)
        dst_dir = os.path.join(REG_DIR, sid)

        print(f"[{idx + 1}/{len(meta_df)}] Processing slide: {sid} (complete_18plex={complete_18})")
        reg_out = register_serial_sections(sid, src_dir, dst_dir)
        n_cells, area_mm2 = segment_and_quantify_slide(sid, reg_out, complete_18, model_instanseg)
        qc_rows.append({"slide_id": sid, "n_cells": n_cells, "tissue_area_mm2": area_mm2})

    pd.DataFrame(qc_rows).to_csv(os.path.join(CELL_OUT_DIR, "slide_cell_count_summary_93slides.csv"), index=False)
    print("Completed VALIS registration and InstanSeg single-cell quantification for all 93 slides.")
