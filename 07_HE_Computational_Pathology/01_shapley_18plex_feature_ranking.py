#!/usr/bin/env python3
# ==============================================================================
# 01_shapley_18plex_feature_ranking.py
# Post-hoc exact exhaustive 2^14 = 16,384 coalition Shapley attribution across
# 14 canonical 18-plex spatial proteomics metrics and bulk-abundance comparators
# from Fig. 6, bridging prognostic importance to routine H&E recoverability.
#
# Leakage-free design:
#   - The 12 virtual-CN spatial targets distilled into routine H&E in Script 02
#     (FIG6_TOP12) are prespecified exclusively from discovery-cohort spatial
#     proteomics (Module 06) and NEVER depend on this script or on temporal
#     validation outcomes.
#   - By default, this script computes strictly discovery-only Shapley values
#     (zero validation-cohort exposure) and optionally reports descriptive
#     full-cohort attribution across the quality-filtered baseline cohort (n = 50)
#     for Supplementary Fig. 9a-b interpretability bridging.
# Manuscript mapping: Supplementary Fig. 9a-b
# ==============================================================================

import math
import os
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines.utils import concordance_index

# ==============================================================================
# 1. Paths and exact 14 canonical 18-plex features (matches Source Data S9a_b)
# ==============================================================================
FEAT_CSV = "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
OUT_DIR  = "results/07_HE_Pathology/01_shapley_ranking"
os.makedirs(OUT_DIR, exist_ok=True)

# Exact 14 canonical Fig. 6 spatial metrics and prespecified biological signs
# (+1 = favourable / higher in CR or DFS; -1 = unfavourable / immunosuppressive)
FEATURES_14 = [
    ("Vasc_CD20TLS_vs_M1_log2",           +1),
    ("Tile_HER2_Vasc_CoLoc_frac",         +1),
    ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1),
    ("Vasc_Near50um_M1_Frac",             -1),
    ("CN_VascImm_vs_M1_log2",             +1),
    ("CN1_HER2_Near100um_CN3_M1_Frac",    -1),
    ("CN9_Bcell_vs_CN3_M1_log2",          +1),
    ("CN5_Vasc_vs_CN4_SMA_log2",          +1),
    ("CN1_HER2_Near100um_CN5_Vasc_Frac",  +1),
    ("Tile_CN5_Vasc_rich_frac",           +1),
    ("CD8_Near50um_Vasc_Frac",            +1),
    ("HER2_frac_of_TotalTum",             +1),  # Bulk lineage comparator 1
    ("share_SMA_CAF",                     -1),  # Bulk lineage comparator 2
    ("CD8_Infilt_TotTum_Frac",            +1),  # Bulk lineage comparator 3
]

N_FEAT = len(FEATURES_14)
assert N_FEAT == 14

# ==============================================================================
# 2. Discovery-anchored standardisation & fixed complete-case evaluation masks
# ==============================================================================
df = pd.read_csv(FEAT_CSV)
disc_mask = (df["cohort"] == "Discovery").to_numpy()

Z = np.zeros((len(df), N_FEAT), dtype=np.float64)
for j, (col, sign) in enumerate(FEATURES_14):
    vals = df[col].to_numpy(dtype=np.float64)
    mu = float(np.nanmean(vals[disc_mask]))
    sd = float(np.nanstd(vals[disc_mask], ddof=1)) + 1e-8
    Z[:, j] = sign * (vals - mu) / sd

# Enforce FIXED complete-case patient masks across all 2^14 coalitions so every
# subset evaluates the identical cohort (strictly preserving Shapley additivity).
# Primary attribution is restricted STRICTLY to the discovery cohort (disc_mask)
# with zero temporal validation exposure.
all_14_complete = np.all(~np.isnan(Z), axis=1)
dfs_mask = disc_mask & all_14_complete & df["dfs_months"].notna().to_numpy() & df["dfs_event"].notna().to_numpy()

if "her2_ihc" in df.columns:
    ihc2_raw = (df["her2_ihc"].astype(str) == "2+").to_numpy()
else:
    ihc2_raw = (df["her2_ihc_ord"].to_numpy(dtype=float) == 2.0)

ihc2_disc_mask = disc_mask & ihc2_raw & all_14_complete & df["is_CR"].notna().to_numpy()
cr_disc_mask   = disc_mask & all_14_complete & df["is_CR"].notna().to_numpy()

dfs_t = df.loc[dfs_mask, "dfs_months"].to_numpy(dtype=np.float64)
dfs_e = df.loc[dfs_mask, "dfs_event"].to_numpy(dtype=int)
y_cr_disc = df.loc[cr_disc_mask, "is_CR"].to_numpy(dtype=int)
y_2p_disc = df.loc[ihc2_disc_mask, "is_CR"].to_numpy(dtype=int)

Z_dfs = Z[dfs_mask]
Z_cr_disc = Z[cr_disc_mask]
Z_2p_disc = Z[ihc2_disc_mask]

print(f"Strict discovery-only complete-case masks: DFS n = {len(dfs_t)}, CR n = {len(y_cr_disc)}, HER2 IHC 2+ CR n = {len(y_2p_disc)}")

# ==============================================================================
# 3. Exhaustive evaluation of all 2^14 = 16,384 feature subsets (Discovery-only)
# ==============================================================================
n_subsets = 1 << N_FEAT
val_cidx = np.full(n_subsets, 0.5, dtype=np.float64)
val_cr   = np.full(n_subsets, 0.5, dtype=np.float64)
val_2p   = np.full(n_subsets, 0.5, dtype=np.float64)

print(f"Evaluating all {n_subsets:,} equal-weighted spatial coalitions (discovery-only)...")
for mask in range(1, n_subsets):
    cols = [j for j in range(N_FEAT) if (mask >> j) & 1]
    val_cidx[mask] = concordance_index(dfs_t, Z_dfs[:, cols].mean(axis=1), dfs_e)
    val_cr[mask]   = roc_auc_score(y_cr_disc, Z_cr_disc[:, cols].mean(axis=1))
    val_2p[mask]   = roc_auc_score(y_2p_disc, Z_2p_disc[:, cols].mean(axis=1))

val_joint = 0.50 * (val_cidx - 0.5) + 0.25 * (val_cr - 0.5) + 0.25 * (val_2p - 0.5)

# ==============================================================================
# 4. Exact Shapley decomposition & additivity verification
# ==============================================================================
fact = [math.factorial(k) for k in range(N_FEAT + 1)]
shap_cidx = np.zeros(N_FEAT, dtype=np.float64)
shap_cr   = np.zeros(N_FEAT, dtype=np.float64)
shap_2p   = np.zeros(N_FEAT, dtype=np.float64)
shap_joint = np.zeros(N_FEAT, dtype=np.float64)

for j in range(N_FEAT):
    bit = 1 << j
    for mask in range(n_subsets):
        if mask & bit:
            continue
        k = bin(mask).count("1")
        w = (fact[k] * fact[N_FEAT - k - 1]) / fact[N_FEAT]
        m_with = mask | bit
        shap_cidx[j]  += w * (val_cidx[m_with] - val_cidx[mask])
        shap_cr[j]    += w * (val_cr[m_with]   - val_cr[mask])
        shap_2p[j]    += w * (val_2p[m_with]   - val_2p[mask])
        shap_joint[j] += w * (val_joint[m_with] - val_joint[mask])

# Verify Shapley efficiency axiom: sum(phi_j) == v(full) - v(empty)
assert abs(shap_joint.sum() - (val_joint[-1] - val_joint[0])) < 1e-10, "Shapley additivity check failed!"

res_df = pd.DataFrame({
    "feature": [f[0] for f in FEATURES_14],
    "direction": [f[1] for f in FEATURES_14],
    "shapley_disc_dCidx": shap_cidx,
    "shapley_disc_dCR": shap_cr,
    "shapley_disc_d2pCR": shap_2p,
    "shapley_disc_joint": shap_joint,
}).sort_values("shapley_disc_joint", ascending=False).reset_index(drop=True)

res_df["rank"] = np.arange(1, N_FEAT + 1)

res_df.to_csv(os.path.join(OUT_DIR, "exact_shapley_14features_discovery_2to14.csv"), index=False)
print("\n=== Post-hoc exact 2^14 Shapley attribution (strictly discovery-only) ===")
print(res_df[["rank", "feature", "direction", "shapley_disc_dCidx", "shapley_disc_dCR", "shapley_disc_d2pCR", "shapley_disc_joint"]])
