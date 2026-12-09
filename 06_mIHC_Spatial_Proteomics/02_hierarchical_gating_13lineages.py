#!/usr/bin/env python3
# ==============================================================================
# 02_hierarchical_gating_13lineages.py
# Mutually exclusive hierarchical gating across 33,003,718 single cells from
# 93 QC-passed 18-plex mIHC whole slides into 13 mutually exclusive lineages
# (using the exact 18-marker panel: Panel 1 HLA-DR/CD11c/CD20/CD163/CD21/CD68,
# Panel 2 PanCK/aSMA/CD31/HER2/Ki67/PDL1, Panel 3 FOXP3/CD4/TIM3/CD45RO/PD1/CD8).
# Eliminates cross-lineage conflicts (19.1% -> 0.0%) while preserving slide-level
# density rankings across the 86 complete 18-plex slides (median Spearman rho = 0.97).
# Manuscript mapping: Supplementary Fig. 1e-f; Supplementary Fig. 7a-b
# ==============================================================================

import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# ==============================================================================
# 1. Paths, markers, and 13 mutually exclusive lineage definitions
# ==============================================================================
CELL_IN_DIR = "results/06_mIHC/02_single_cell_tables"
THRESH_CSV  = "data/mIHC_18plex/slide_marker_thresholds.csv"
SLIDE_META  = "data/mIHC_18plex/qc_passed_93slides.csv"
OUT_DIR     = "results/06_mIHC/03_gated_13lineages"

os.makedirs(OUT_DIR, exist_ok=True)

ALL_18_MARKERS = [
    "HLADR", "CD11c", "CD20", "CD163", "CD21", "CD68",
    "PanCK", "aSMA", "CD31", "HER2", "Ki67", "PDL1",
    "FOXP3", "CD4", "TIM3", "CD45RO", "PD1", "CD8",
]

LINEAGES_13 = [
    "HER2_pos_tumor",       # PanCK+/HER2+ (or membrane HER2+) tumour cells
    "PanCK_HER2neg_tumor",  # PanCK+ HER2- tumour cells
    "CD31_vascular",        # CD31+ vascular endothelial cells
    "aSMA_stromal_mural",   # aSMA+ stromal/mural cells (86 complete 18-plex slides)
    "CD20_B",               # CD20+ CD21- B cells
    "CD21_follicular_B",    # CD21+ follicular B / FDC cells
    "CD4_T",                # CD4+ FOXP3- helper T cells
    "FOXP3_Treg",           # FOXP3+ regulatory T cells
    "CD8_non_exhausted",    # CD8+ PD-1- TIM-3- T cells
    "CD8_exhausted",        # CD8+ PD-1+ and/or TIM-3+ exhausted T cells
    "CD163_pos_Mac",        # CD68+/CD163+ M2-like macrophages
    "CD163_neg_Mac",        # CD68+ CD163- macrophages
    "CD11c_DC",             # CD11c+ dendritic cells
]

MAJOR_CONFLICT_MARKERS = ["PanCK", "CD31", "CD20", "CD4", "CD8", "CD68", "CD11c"]


# ==============================================================================
# 2. Per-slide mutually exclusive hierarchical gating
# ==============================================================================
def gate_single_slide(df: pd.DataFrame, thr_row: pd.Series, complete_18plex: bool):
    """
    Compute threshold-normalised marker ratios (guarding NaN values prior to
    argmax), quantify pre-gating cross-lineage dual-positivity conflict rates,
    and assign each cell to a single mutually exclusive lineage among the 13
    canonical lineages (or Other_unassigned).
    """
    core_markers = [m for m in ALL_18_MARKERS if m not in {"aSMA", "PDL1"}]
    active_markers = ALL_18_MARKERS if complete_18plex else core_markers

    pos = {}
    ratio = {}
    for mk in active_markers:
        t = float(thr_row[mk])
        vals = np.nan_to_num(df[mk].to_numpy(dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        pos[mk] = vals >= t
        ratio[mk] = vals / max(t, 1e-6)

    if not complete_18plex:
        pos["aSMA"] = np.zeros(len(df), dtype=bool)
        ratio["aSMA"] = np.zeros(len(df), dtype=np.float32)
        pos["PDL1"] = np.zeros(len(df), dtype=bool)
        ratio["PDL1"] = np.zeros(len(df), dtype=np.float32)

    # Pre-gating cross-lineage conflict rate (cells positive for >=2 major lineage markers)
    conflict_count = np.zeros(len(df), dtype=np.int32)
    for mk in MAJOR_CONFLICT_MARKERS:
        conflict_count += pos[mk].astype(np.int32)
    n_pos_any = int(np.sum(conflict_count >= 1))
    n_conflict = int(np.sum(conflict_count >= 2))
    raw_conflict_rate = n_conflict / max(n_pos_any, 1)

    # Independent (non-mutually-exclusive) raw densities using consistent marker logic
    area = float(df["tissue_area_mm2"].iloc[0])
    exh_flag = pos["PD1"] | pos["TIM3"]
    raw_dens = {
        "HER2_pos_tumor":      float(np.sum((pos["PanCK"] | pos["HER2"]) & pos["HER2"])) / area,
        "PanCK_HER2neg_tumor": float(np.sum(pos["PanCK"] & (~pos["HER2"]))) / area,
        "CD31_vascular":       float(np.sum(pos["CD31"])) / area,
        "aSMA_stromal_mural":  float(np.sum(pos["aSMA"])) / area if complete_18plex else np.nan,
        "CD20_B":              float(np.sum(pos["CD20"] & (~pos["CD21"]))) / area,
        "CD21_follicular_B":   float(np.sum(pos["CD21"])) / area,
        "CD4_T":               float(np.sum(pos["CD4"] & (~pos["FOXP3"]))) / area,
        "FOXP3_Treg":          float(np.sum(pos["FOXP3"])) / area,
        "CD8_non_exhausted":   float(np.sum(pos["CD8"] & (~exh_flag))) / area,
        "CD8_exhausted":       float(np.sum(pos["CD8"] & exh_flag)) / area,
        "CD163_pos_Mac":       float(np.sum((pos["CD68"] | pos["CD163"]) & pos["CD163"])) / area,
        "CD163_neg_Mac":       float(np.sum(pos["CD68"] & (~pos["CD163"]))) / area,
        "CD11c_DC":            float(np.sum(pos["CD11c"])) / area,
    }

    # Mutually exclusive competition across 8 parent compartments (NaN-free)
    comp_score = np.vstack([
        np.where(pos["PanCK"] | pos["HER2"], np.maximum(ratio["PanCK"], ratio["HER2"]), 0.0),
        np.where(pos["CD31"],                ratio["CD31"], 0.0),
        np.where(pos["CD20"] | pos["CD21"],  np.maximum(ratio["CD20"], ratio["CD21"]), 0.0),
        np.where(pos["CD8"],                 ratio["CD8"], 0.0),
        np.where(pos["CD4"] | pos["FOXP3"],  np.maximum(ratio["CD4"], ratio["FOXP3"]), 0.0),
        np.where(pos["CD68"] | pos["CD163"], np.maximum(ratio["CD68"], ratio["CD163"]), 0.0),
        np.where(pos["CD11c"],               ratio["CD11c"], 0.0),
        np.where(pos["aSMA"],                ratio["aSMA"], 0.0),
    ])
    comp_score = np.nan_to_num(comp_score, nan=0.0, posinf=0.0, neginf=0.0)
    best_idx = np.argmax(comp_score, axis=0)
    best_val = np.max(comp_score, axis=0)

    lineage = np.full(len(df), "Other_unassigned", dtype=object)

    # 1. Tumour epithelium (HER2+ vs PanCK+ HER2-)
    m_tum = (best_val > 0) & (best_idx == 0)
    lineage[m_tum & pos["HER2"]] = "HER2_pos_tumor"
    lineage[m_tum & (~pos["HER2"])] = "PanCK_HER2neg_tumor"

    # 2. Vascular endothelium
    lineage[(best_val > 0) & (best_idx == 1)] = "CD31_vascular"

    # 3. B cells (CD21+ follicular vs CD20+ B)
    m_b = (best_val > 0) & (best_idx == 2)
    lineage[m_b & pos["CD21"]] = "CD21_follicular_B"
    lineage[m_b & (~pos["CD21"])] = "CD20_B"

    # 4. CD8+ T cells (exhausted = PD-1+ or TIM-3+ vs non-exhausted)
    m_cd8 = (best_val > 0) & (best_idx == 3)
    lineage[m_cd8 & exh_flag] = "CD8_exhausted"
    lineage[m_cd8 & (~exh_flag)] = "CD8_non_exhausted"

    # 5. CD4+ T cells (FOXP3+ Treg vs helper CD4+ T)
    m_cd4 = (best_val > 0) & (best_idx == 4)
    lineage[m_cd4 & pos["FOXP3"]] = "FOXP3_Treg"
    lineage[m_cd4 & (~pos["FOXP3"])] = "CD4_T"

    # 6. Macrophages (CD163+ vs CD163-)
    m_mac = (best_val > 0) & (best_idx == 5)
    lineage[m_mac & pos["CD163"]] = "CD163_pos_Mac"
    lineage[m_mac & (~pos["CD163"])] = "CD163_neg_Mac"

    # 7. Dendritic cells and aSMA+ stromal/mural cells
    lineage[(best_val > 0) & (best_idx == 6)] = "CD11c_DC"
    lineage[(best_val > 0) & (best_idx == 7)] = "aSMA_stromal_mural"

    df_out = df[["slide_id", "cell_id", "x_um", "y_um", "tissue_area_mm2"]].copy()
    df_out["lineage"] = lineage
    df_out["Ki67_pos"] = pos["Ki67"].astype(np.int8)
    df_out["PDL1_pos"] = pos["PDL1"].astype(np.int8) if complete_18plex else np.nan
    df_out["CD45RO_pos"] = pos["CD45RO"].astype(np.int8)
    df_out["HLADR_pos"] = pos["HLADR"].astype(np.int8)

    gated_dens = {}
    for lg in LINEAGES_13:
        if (not complete_18plex) and (lg == "aSMA_stromal_mural"):
            gated_dens[lg] = np.nan
        else:
            gated_dens[lg] = float(np.sum(lineage == lg)) / area

    # Per-lineage mean marker intensity summary (for Supp. Fig. 7b heatmap audit)
    lin_means = {}
    for lg in LINEAGES_13:
        m_lg = (lineage == lg)
        if np.any(m_lg):
            lin_means[lg] = {mk: float(np.nanmean(df.loc[m_lg, mk])) if mk in df.columns else np.nan
                             for mk in ALL_18_MARKERS}

    return df_out, raw_conflict_rate, raw_dens, gated_dens, lin_means


# ==============================================================================
# 3. Batch gating across all 93 QC-passed slides & 86-slide rank preservation
# ==============================================================================
meta_df = pd.read_csv(SLIDE_META)
thr_df = pd.read_csv(THRESH_CSV).set_index("slide_id")

raw_rows, gated_rows, conflict_rows = [], [], []
intensity_accum = {lg: [] for lg in LINEAGES_13}
total_cells_all = 0

for _, row in meta_df.iterrows():
    sid = str(row["slide_id"])
    complete_18 = bool(row["complete_18plex"])
    df_in = pd.read_parquet(os.path.join(CELL_IN_DIR, f"{sid}_cells_18plex.parquet"))

    df_gated, c_rate, r_dens, g_dens, lin_means = gate_single_slide(df_in, thr_df.loc[sid], complete_18)
    df_gated.to_parquet(os.path.join(OUT_DIR, f"{sid}_gated.parquet"), index=False)

    total_cells_all += len(df_gated)
    conflict_rows.append({
        "slide_id": sid, "complete_18plex": complete_18, "n_cells": len(df_gated),
        "raw_conflict_rate": c_rate, "gated_conflict_rate": 0.0,
    })
    r_dens["slide_id"] = sid
    r_dens["complete_18plex"] = complete_18
    g_dens["slide_id"] = sid
    g_dens["complete_18plex"] = complete_18
    raw_rows.append(r_dens)
    gated_rows.append(g_dens)

    if complete_18:
        for lg, vals in lin_means.items():
            intensity_accum[lg].append(vals)

df_raw = pd.DataFrame(raw_rows)
df_gated_d = pd.DataFrame(gated_rows)
df_conf = pd.DataFrame(conflict_rows)

# Restrict density rank-preservation Spearman correlation to the 86 complete 18-plex slides (Methods)
df_raw_86 = df_raw[df_raw["complete_18plex"]].copy()
df_gat_86 = df_gated_d[df_gated_d["complete_18plex"]].copy()
rank_rows = []
for lg in LINEAGES_13:
    ok = df_raw_86[lg].notna() & df_gat_86[lg].notna()
    rho, pval = spearmanr(df_raw_86.loc[ok, lg], df_gat_86.loc[ok, lg])
    rank_rows.append({"lineage": lg, "n_complete_slides": int(ok.sum()), "spearman_rho": rho, "p_value": pval})
df_rank = pd.DataFrame(rank_rows)

# Aggregate 13 lineages x 18 markers mean intensity matrix (Supp. Fig. 7b)
mat_13x18 = pd.DataFrame(
    {lg: pd.DataFrame(intensity_accum[lg]).mean(axis=0) for lg in LINEAGES_13 if intensity_accum[lg]}
).T
mat_13x18.to_csv(os.path.join(OUT_DIR, "lineage13_x_marker18_mean_intensity.csv"))

df_gated_d.to_csv(os.path.join(OUT_DIR, "slide_13lineage_densities_93slides.csv"), index=False)
df_conf.to_csv(os.path.join(OUT_DIR, "hierarchical_gating_conflict_audit.csv"), index=False)
df_rank.to_csv(os.path.join(OUT_DIR, "hierarchical_gating_rank_preservation_86slides.csv"), index=False)

print(f"Completed mutually exclusive hierarchical gating across {total_cells_all:,} cells.")
print(f"Cross-lineage conflict rate: {df_conf['raw_conflict_rate'].mean() * 100:.1f}% -> 0.0%")
print(f"Median slide-level density rank preservation (86 complete slides): Spearman rho = {df_rank['spearman_rho'].median():.3f}")
