#!/usr/bin/env python3
# ==============================================================================
# 03_local_vessel_niches_and_cn_clustering.py
# 18-plex mIHC microvascular anatomy, Methods Equation 2 (50-um permutation
# co-enrichment), single-vessel lymphoid vs aSMA niches (PD-L1+ in cells mm^-2),
# full-cohort incremental 40-um MiniBatchKMeans CN1-CN10 clustering with
# deterministic biological centroid relabelling, 81 (r, K) parameter grid,
# true held-out 44-fold LOPO ARI, de novo validation cosine similarity, and
# baseline / paired pre-vs-post CN shifts.
# Manuscript mapping: Fig. 6b-d; Supp. Fig. 2h; Supp. Fig. 7c-d; Supp. Fig. 8a-b,d-e
# ==============================================================================

import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon, mannwhitneyu
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.pairwise import cosine_similarity

# ==============================================================================
# 1. Paths, parameters, and biological CN1-CN10 centroid anchors
# ==============================================================================
GATED_DIR  = "results/06_mIHC/03_gated_13lineages"
SLIDE_META = "data/mIHC_18plex/qc_passed_93slides.csv"
OUT_DIR    = "results/06_mIHC/04_vessel_niches_and_CN10"

os.makedirs(OUT_DIR, exist_ok=True)

LINEAGES_13 = [
    "HER2_pos_tumor", "PanCK_HER2neg_tumor", "CD31_vascular", "aSMA_stromal_mural",
    "CD20_B", "CD21_follicular_B", "CD4_T", "FOXP3_Treg",
    "CD8_non_exhausted", "CD8_exhausted", "CD163_pos_Mac", "CD163_neg_Mac", "CD11c_DC",
]
LIN_TO_IDX = {lg: i for i, lg in enumerate(LINEAGES_13)}

RADIUS_CN_UM   = 40.0
K_CLUSTERS     = 10
VESSEL_RING_UM = 50.0
RING_AREA_MM2  = np.pi * ((VESSEL_RING_UM / 1000.0) ** 2)   # Area of 50-um circle in mm^2
N_PERM_COEN    = 50
BATCH_SIZE_KM  = 100000
SEED           = 42

# Exact biological CN1-CN10 centroid anchors matching Source Data S8b_CN10_Centroids
CN_BIOLOGICAL_ANCHORS = {
    "CN1":  {"HER2_pos_tumor": 1.0},
    "CN2":  {"CD4_T": 0.72, "FOXP3_Treg": 0.28},
    "CN3":  {"CD163_neg_Mac": 1.0},
    "CN4":  {"aSMA_stromal_mural": 1.0},
    "CN5":  {"CD31_vascular": 1.0},
    "CN6":  {"CD8_non_exhausted": 1.0},
    "CN7":  {"PanCK_HER2neg_tumor": 1.0},
    "CN8":  {"CD11c_DC": 1.0},
    "CN9":  {"CD20_B": 0.90, "CD21_follicular_B": 0.10},
    "CN10": {"CD8_exhausted": 1.0},
}


def relabel_cn_biologically(centers: np.ndarray):
    """Map arbitrary KMeans cluster IDs (0..9) deterministically to canonical CN1-CN10."""
    anchor_mat = np.zeros((K_CLUSTERS, len(LINEAGES_13)), dtype=np.float64)
    for k in range(K_CLUSTERS):
        for lg, w in CN_BIOLOGICAL_ANCHORS[f"CN{k + 1}"].items():
            anchor_mat[k, LIN_TO_IDX[lg]] = w
    sim = cosine_similarity(centers, anchor_mat)
    raw_idx, canon_idx = linear_sum_assignment(-sim)
    # raw_to_canon[raw_cluster_0based] -> canonical_CN_1based (1..10)
    raw_to_canon = np.zeros(K_CLUSTERS, dtype=np.int8)
    for r_i, c_i in zip(raw_idx, canon_idx):
        raw_to_canon[r_i] = c_i + 1
    ordered_centers = np.zeros_like(centers)
    for r_i, c_i in zip(raw_idx, canon_idx):
        ordered_centers[c_i] = centers[r_i]
    return raw_to_canon, ordered_centers


# ==============================================================================
# 2. Spatial neighbourhood composition & Methods Eq. 2 (50-um permutation Z)
# ==============================================================================
def compute_radius_composition(df_slide: pd.DataFrame, radius_um: float) -> np.ndarray:
    """Compute per-cell 13-lineage composition vector within radius_um via cKDTree."""
    coords = df_slide[["x_um", "y_um"]].to_numpy(dtype=np.float32)
    lin_idx = df_slide["lineage"].map(LIN_TO_IDX).fillna(-1).to_numpy(dtype=np.int32)
    n_cells = len(df_slide)
    comp = np.zeros((n_cells, len(LINEAGES_13)), dtype=np.float32)

    tree = cKDTree(coords)
    chunk = 50000
    for start in range(0, n_cells, chunk):
        end = min(start + chunk, n_cells)
        nbrs_list = tree.query_ball_point(coords[start:end], r=radius_um)
        for i, nbrs in enumerate(nbrs_list):
            lbls = lin_idx[nbrs]
            lbls = lbls[lbls >= 0]
            if len(lbls) > 0:
                cnt = np.bincount(lbls, minlength=len(LINEAGES_13))
                comp[start + i] = cnt / float(cnt.sum())
    return comp


def compute_coenrichment_eq2(
    coords: np.ndarray,
    lin_arr: np.ndarray,
    source_lineage: str,
    target_lineages: list,
    radius_um: float = 50.0,
    n_perm: int = N_PERM_COEN,
    rng: np.random.Generator = None,
) -> dict:
    """
    Methods Equation 2: 50-um heterotypic spatial co-enrichment log2(O/E).
    Excludes each source cell itself (j != i), averages target-lineage fractions
    per source cell across all source cells with >=1 neighbour, and computes
    log2((Obs + eps) / (E[Obs^(b)] + eps)) across within-slide label permutations.
    """
    src_mask = lin_arr == source_lineage
    if np.sum(src_mask) < 20:
        return {tg: np.nan for tg in target_lineages}
    if rng is None:
        rng = np.random.default_rng(SEED)

    tree = cKDTree(coords)
    src_idx = np.where(src_mask)[0]
    if len(src_idx) > 15000:
        src_idx = rng.choice(src_idx, size=15000, replace=False)
    raw_nbrs = tree.query_ball_point(coords[src_idx], r=radius_um)

    # Exclude self (j != i) and retain per-cell neighbour index slices for exact per-source averaging
    clean_nbrs = []
    for s_i, nb in zip(src_idx, raw_nbrs):
        nb_arr = np.asarray(nb, dtype=np.int32)
        nb_arr = nb_arr[nb_arr != s_i]
        if len(nb_arr) > 0:
            clean_nbrs.append(nb_arr)
    if not clean_nbrs:
        return {tg: np.nan for tg in target_lineages}

    lengths = np.array([len(a) for a in clean_nbrs], dtype=np.float64)
    offsets = np.cumsum(lengths, dtype=np.int64)[:-1]
    flat_idx = np.concatenate(clean_nbrs)
    starts = np.concatenate(([0], offsets))

    def _mean_per_source(label_vec: np.ndarray) -> dict:
        out = {}
        flat_lbls = label_vec[flat_idx]
        for tg in target_lineages:
            hits = (flat_lbls == tg).astype(np.float64)
            per_src_counts = np.add.reduceat(hits, starts)
            out[tg] = float(np.mean(per_src_counts / lengths))
        return out

    obs_frac = _mean_per_source(lin_arr)
    perm_accum = {tg: 0.0 for tg in target_lineages}
    for _ in range(n_perm):
        p_frac = _mean_per_source(rng.permutation(lin_arr))
        for tg in target_lineages:
            perm_accum[tg] += p_frac[tg]

    eps = 1e-6
    return {
        tg: float(np.log2((obs_frac[tg] + eps) / (perm_accum[tg] / float(n_perm) + eps)))
        for tg in target_lineages
    }


# ==============================================================================
# 3. Microvascular anatomy, Eq. 2 niches & single-vessel PD-L1+ density (cells mm^-2)
# ==============================================================================
meta_df = pd.read_csv(SLIDE_META)
rng_global = np.random.default_rng(SEED)

slide_vessel_rows = []
single_vessel_rows = []
perivasc_enrich_rows = []
exh_cd8_niche_rows = []
tumor_50um_eq2_rows = []

for _, row in meta_df.iterrows():
    sid = str(row["slide_id"])
    pid = str(row["patient_id"])
    coh = str(row["cohort"])
    tp = str(row["timepoint"])
    comp18 = bool(row["complete_18plex"])
    df = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))

    lin_arr = df["lineage"].to_numpy()
    all_xy = df[["x_um", "y_um"]].to_numpy(dtype=np.float32)
    m_her2 = lin_arr == "HER2_pos_tumor"
    m_neg = lin_arr == "PanCK_HER2neg_tumor"
    m_ves = lin_arr == "CD31_vascular"

    ves_xy = all_xy[m_ves]
    if len(ves_xy) < 10:
        continue

    tree_ves = cKDTree(ves_xy)
    dist_ves, _ = tree_ves.query(all_xy, k=1)

    m_peri = dist_ves <= VESSEL_RING_UM
    n_b_peri = int(np.sum(m_peri & (lin_arr == "CD20_B")))
    n_mac_peri = int(np.sum(m_peri & (lin_arr == "CD163_neg_Mac")))
    n_cd8_peri = int(np.sum(m_peri & ((lin_arr == "CD8_non_exhausted") | (lin_arr == "CD8_exhausted"))))
    n_peri_tot = max(int(np.sum(m_peri)), 1)
    n_tum_tot = max(int(np.sum(m_her2 | m_neg)), 1)

    # CD8+ T-cell infiltration fraction within 50 um of tumour cells
    tum_xy = all_xy[m_her2 | m_neg]
    cd8_mask = (lin_arr == "CD8_non_exhausted") | (lin_arr == "CD8_exhausted")
    if len(tum_xy) >= 10 and np.sum(cd8_mask) >= 10:
        d_cd8_tum, _ = cKDTree(tum_xy).query(all_xy[cd8_mask], k=1)
        cd8_infilt_frac = float(np.mean(d_cd8_tum <= 50.0))
    else:
        cd8_infilt_frac = np.nan

    # 100-um tile-level HER2-vessel colocalisation fraction
    gx = (all_xy[:, 0] // 100.0).astype(np.int32)
    gy = (all_xy[:, 1] // 100.0).astype(np.int32)
    tile_df = pd.DataFrame({"gx": gx, "gy": gy, "her2": m_her2, "ves": m_ves})
    tile_agg = tile_df.groupby(["gx", "gy"])[["her2", "ves"]].any()
    her2_vasc_coloc = float(np.mean(tile_agg["her2"] & tile_agg["ves"])) if len(tile_agg) else np.nan

    slide_vessel_rows.append({
        "slide_id": sid, "patient_id": pid, "cohort": coh,
        "timepoint": tp, "outcome": row["outcome"], "her2_ihc": row["her2_ihc"],
        "n_her2_pos": int(m_her2.sum()), "n_her2_neg": int(m_neg.sum()),
        "ki67_her2_pos": float(df.loc[m_her2, "Ki67_pos"].mean()) if m_her2.sum() >= 20 else np.nan,
        "ki67_her2_neg": float(df.loc[m_neg, "Ki67_pos"].mean()) if m_neg.sum() >= 20 else np.nan,
        "dist_ves_her2_pos": float(np.median(dist_ves[m_her2])) if m_her2.sum() >= 20 else np.nan,
        "dist_ves_her2_neg": float(np.median(dist_ves[m_neg])) if m_neg.sum() >= 20 else np.nan,
        "Vasc_CD20TLS_vs_M1_log2": float(np.log2((n_b_peri + 1.0) / (n_mac_peri + 1.0))),
        "Vasc_Near50um_M1_Frac": float(n_mac_peri / n_peri_tot),
        "CD8_Near50um_Vasc_Frac": float(n_cd8_peri / max(int(np.sum(cd8_mask)), 1)),
        "Tile_HER2_Vasc_CoLoc_frac": her2_vasc_coloc,
        "HER2_frac_of_TotalTum": float(np.sum(m_her2) / n_tum_tot),
        "share_SMA_CAF": float(np.mean(lin_arr == "aSMA_stromal_mural")) if comp18 else np.nan,
        "CD8_Infilt_TotTum_Frac": cd8_infilt_frac,
        "global_vessel_frac": float(m_ves.mean()),
    })

    if coh == "Discovery" and tp == "Pre":
        enrich = {"slide_id": sid, "patient_id": pid}
        for lg in LINEAGES_13:
            enrich[f"peri_{lg}"] = float(np.mean(lin_arr[m_peri] == lg))
            enrich[f"all_{lg}"] = float(np.mean(lin_arr == lg))
        perivasc_enrich_rows.append(enrich)

        # Methods Eq. 2: Exhausted CD8+ T-cell 50-um log2(O/E) across ALL 12 partner lineages (Supp. Fig. 2h)
        partners_12 = [lg for lg in LINEAGES_13 if lg != "CD8_exhausted"]
        log2oe_exh = compute_coenrichment_eq2(
            all_xy, lin_arr, "CD8_exhausted", partners_12,
            radius_um=50.0, n_perm=N_PERM_COEN, rng=rng_global,
        )
        if not comp18:
            log2oe_exh["aSMA_stromal_mural"] = np.nan
        log2oe_exh.update({"slide_id": sid, "patient_id": pid, "outcome": row["outcome"]})
        exh_cd8_niche_rows.append(log2oe_exh)

        # Methods Eq. 2: HER2+ vs PanCK+HER2- 50-um tumour microenvironment log2(O/E) (Supp. Fig. 7c)
        z_h = compute_coenrichment_eq2(all_xy, lin_arr, "HER2_pos_tumor", LINEAGES_13, 50.0, N_PERM_COEN, rng_global)
        z_p = compute_coenrichment_eq2(all_xy, lin_arr, "PanCK_HER2neg_tumor", LINEAGES_13, 50.0, N_PERM_COEN, rng_global)
        for lg in LINEAGES_13:
            tumor_50um_eq2_rows.append({
                "slide_id": sid, "patient_id": pid, "target_lineage": lg,
                "log2OE_around_HER2pos": z_h[lg], "log2OE_around_PanCK_HER2neg": z_p[lg],
            })

    # Single-vessel lymphoid vs aSMA niches with PD-L1+ expressed as density (cells mm^-2)
    if comp18 and len(ves_xy) >= 20:
        tree_all = cKDTree(all_xy)
        nbrs_v = tree_all.query_ball_point(ves_xy, r=VESSEL_RING_UM)
        pdl1_arr = np.nan_to_num(df["PDL1_pos"].to_numpy(dtype=np.float32), nan=0.0)
        v_rows = []
        for nb in nbrs_v:
            if len(nb) < 5:
                continue
            ls = lin_arr[nb]
            v_rows.append({
                "b": float(np.mean(ls == "CD20_B")),
                "sma": float(np.mean(ls == "aSMA_stromal_mural")),
                "cd8": float(np.mean((ls == "CD8_non_exhausted") | (ls == "CD8_exhausted"))),
                "mac": float(np.mean((ls == "CD163_pos_Mac") | (ls == "CD163_neg_Mac"))),
                "pdl1_cells_mm2": float(np.sum(pdl1_arr[nb] > 0)) / RING_AREA_MM2,
            })
        vdf = pd.DataFrame(v_rows)
        if len(vdf) >= 10:
            med_sma = vdf["sma"].median()
            lymph_v = vdf[(vdf["b"] > 0) & (vdf["sma"] <= med_sma)]
            sma_v = vdf[(vdf["b"] == 0) & (vdf["sma"] > med_sma)]
            if len(lymph_v) >= 5 and len(sma_v) >= 5:
                single_vessel_rows.append({
                    "slide_id": sid, "patient_id": pid, "cohort": coh, "timepoint": tp,
                    "cd8_lymph_vessel": lymph_v["cd8"].mean(),
                    "cd8_sma_vessel": sma_v["cd8"].mean(),
                    "mac_lymph_vessel": lymph_v["mac"].mean(),
                    "mac_sma_vessel": sma_v["mac"].mean(),
                    "pdl1_cells_mm2_lymph_vessel": lymph_v["pdl1_cells_mm2"].mean(),
                    "pdl1_cells_mm2_sma_vessel": sma_v["pdl1_cells_mm2"].mean(),
                })

df_ves_stat = pd.DataFrame(slide_vessel_rows)
df_ves_stat.to_csv(os.path.join(OUT_DIR, "slide_vessel_distance_and_ki67_93slides.csv"), index=False)
pd.DataFrame(perivasc_enrich_rows).to_csv(os.path.join(OUT_DIR, "discovery_baseline_perivasc_enrichment_39slides.csv"), index=False)
pd.DataFrame(single_vessel_rows).to_csv(os.path.join(OUT_DIR, "single_vessel_lymphoid_vs_aSMA_niches.csv"), index=False)
pd.DataFrame(exh_cd8_niche_rows).to_csv(os.path.join(OUT_DIR, "suppFig2h_exhausted_CD8_50um_coenrichment.csv"), index=False)
pd.DataFrame(tumor_50um_eq2_rows).to_csv(os.path.join(OUT_DIR, "suppFig7c_HER2_vs_PanCK_50um_coenrichment.csv"), index=False)

disc_pre = df_ves_stat[(df_ves_stat["cohort"] == "Discovery") & (df_ves_stat["timepoint"] == "Pre")].dropna(
    subset=["ki67_her2_pos", "ki67_her2_neg"]
)
print(f"=== Discovery within-tumour paired tests (n = {len(disc_pre)}) ===")
print("  Ki-67 (HER2+ vs PanCK+HER2-) Wilcoxon P =",
      wilcoxon(disc_pre["ki67_her2_pos"], disc_pre["ki67_her2_neg"]).pvalue)
print("  Nearest vessel distance (HER2+ vs PanCK+HER2-) Wilcoxon P =",
      wilcoxon(disc_pre["dist_ves_her2_pos"], disc_pre["dist_ves_her2_neg"]).pvalue)

# ==============================================================================
# 4. Full-cohort incremental 40-um MiniBatchKMeans (K = 10) + biological CN1-CN10
# ==============================================================================
print("\nRunning full-cohort incremental MiniBatchKMeans CN1-CN10 clustering (44 discovery patients)...")
comp_cache_dir = os.path.join(OUT_DIR, "radius40_compositions")
cn_assign_dir = os.path.join(OUT_DIR, "slide_cn_assignments")
os.makedirs(comp_cache_dir, exist_ok=True)
os.makedirs(cn_assign_dir, exist_ok=True)

disc_slides = meta_df[meta_df["cohort"] == "Discovery"]["slide_id"].tolist()
for sid in meta_df["slide_id"].tolist():
    comp_fp = os.path.join(comp_cache_dir, f"{sid}_comp40.npy")
    if not os.path.exists(comp_fp):
        df = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))
        np.save(comp_fp, compute_radius_composition(df, RADIUS_CN_UM))

# Incremental partial_fit across ALL cells of all 70 discovery slides (3 epochs)
kmeans_cn = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM, random_state=SEED, n_init="auto")
for epoch in range(3):
    order = rng_global.permutation(disc_slides)
    for sid in order:
        comp = np.load(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"))
        for start in range(0, len(comp), BATCH_SIZE_KM):
            kmeans_cn.partial_fit(comp[start:start + BATCH_SIZE_KM])

# Deterministic biological relabelling of KMeans centroids -> canonical CN1..CN10
raw_to_canon, ordered_centers = relabel_cn_biologically(kmeans_cn.cluster_centers_)
centroids_df = pd.DataFrame(ordered_centers, index=[f"CN{k}" for k in range(1, K_CLUSTERS + 1)], columns=LINEAGES_13)
centroids_df.to_csv(os.path.join(OUT_DIR, "CN10_centroids_13lineages.csv"))

cn_share_rows = []
for _, row in meta_df.iterrows():
    sid = str(row["slide_id"])
    comp = np.load(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"))
    cn_labels = raw_to_canon[kmeans_cn.predict(comp)]
    np.save(os.path.join(cn_assign_dir, f"{sid}_CN10.npy"), cn_labels)

    shares = {f"CN{k}": float(np.mean(cn_labels == k)) for k in range(1, K_CLUSTERS + 1)}
    # On the 7 early discovery slides lacking aSMA, mask CN4 (aSMA_Stromal-Dom) as NaN rather than 0
    if not bool(row["complete_18plex"]):
        shares["CN4"] = np.nan
    shares.update({
        "slide_id": sid, "patient_id": row["patient_id"], "complete_18plex": bool(row["complete_18plex"]),
        "cohort": row["cohort"], "timepoint": row["timepoint"], "outcome": row["outcome"],
    })
    cn_share_rows.append(shares)

df_cn_shares = pd.DataFrame(cn_share_rows)
df_cn_shares.to_csv(os.path.join(OUT_DIR, "slide_CN10_shares_93slides.csv"), index=False)

# ==============================================================================
# 5. CN robustness: 81 (r, K) grid, true held-out 44-fold LOPO ARI & validation cosine
# ==============================================================================
# Build patient-tagged evaluation sample from discovery slides using single global RNG
eval_chunks, pt_tags = [], []
for sid in disc_slides:
    comp = np.load(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"))
    take = min(len(comp), 20000)
    idx_sub = rng_global.choice(len(comp), size=take, replace=False)
    eval_chunks.append(comp[idx_sub])
    pid = meta_df.loc[meta_df["slide_id"] == sid, "patient_id"].iloc[0]
    pt_tags.append(np.repeat(pid, take))
X_disc_eval = np.vstack(eval_chunks)
pt_tags = np.concatenate(pt_tags)
ref_labels = raw_to_canon[kmeans_cn.predict(X_disc_eval)]

# 5A. True held-out 44-fold LOPO ARI (evaluated strictly on the held-out patient's cells!)
disc_pts = sorted(meta_df[meta_df["cohort"] == "Discovery"]["patient_id"].unique())
lopo_rows = []
for hold_pt in disc_pts:
    tr_mask = pt_tags != hold_pt
    ho_mask = pt_tags == hold_pt
    km_sub = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM, random_state=SEED, n_init=5)
    km_sub.fit(X_disc_eval[tr_mask])
    ari_ho = adjusted_rand_score(ref_labels[ho_mask], km_sub.predict(X_disc_eval[ho_mask]))
    lopo_rows.append({"holdout_patient": hold_pt, "n_holdout_cells": int(ho_mask.sum()), "heldout_lopo_ARI": ari_ho})
df_lopo = pd.DataFrame(lopo_rows)
df_lopo.to_csv(os.path.join(OUT_DIR, "CN10_44fold_heldout_LOPO_ARI.csv"), index=False)
print(f"44-fold held-out patient LOPO median ARI = {df_lopo['heldout_lopo_ARI'].median():.3f}")

# 5B. Exact 81-parameter (r, K) stability grid matching S8d_81_rK_Stability_Grid
grid_rows = []
r_grid = [20, 30, 40, 50, 60, 75, 100, 125, 150]
k_grid = [5, 6, 7, 8, 9, 10, 11, 12, 13]
base_disc_slides = meta_df[(meta_df["cohort"] == "Discovery") & (meta_df["timepoint"] == "Pre")]["slide_id"].tolist()[:10]
for r_um in r_grid:
    r_chunks = []
    for sid in base_disc_slides:
        df_s = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))
        c_r = compute_radius_composition(df_s, float(r_um))
        take = min(len(c_r), 10000)
        r_chunks.append(c_r[rng_global.choice(len(c_r), size=take, replace=False)])
    X_r = np.vstack(r_chunks)
    for k_val in k_grid:
        km_a = MiniBatchKMeans(n_clusters=k_val, batch_size=BATCH_SIZE_KM, random_state=SEED, n_init=5).fit(X_r)
        km_b = MiniBatchKMeans(n_clusters=k_val, batch_size=BATCH_SIZE_KM, random_state=SEED + 1, n_init=5).fit(X_r)
        grid_rows.append({
            "radius_um": r_um, "K": k_val,
            "seed_stability_ARI": adjusted_rand_score(km_a.labels_, km_b.labels_),
            "inertia": float(km_a.inertia_),
        })
pd.DataFrame(grid_rows).to_csv(os.path.join(OUT_DIR, "CN_81_rK_stability_grid.csv"), index=False)

# 5C. Independent validation de novo K=10 cosine similarity (Hungarian matched)
val_slides = meta_df[meta_df["cohort"] == "Validation"]["slide_id"].tolist()
val_chunks = []
for sid in val_slides:
    comp = np.load(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"))
    take = min(len(comp), 20000)
    val_chunks.append(comp[rng_global.choice(len(comp), size=take, replace=False)])
km_val = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM, random_state=SEED, n_init=10).fit(np.vstack(val_chunks))

sim_mat = cosine_similarity(ordered_centers, km_val.cluster_centers_)
r_ind, c_ind = linear_sum_assignment(-sim_mat)
val_cos_sims = sim_mat[r_ind, c_ind]
pd.DataFrame({"discovery_CN": [f"CN{i + 1}" for i in r_ind], "val_matched_cosine": val_cos_sims}).to_csv(
    os.path.join(OUT_DIR, "CN10_validation_denovo_cosine.csv"), index=False
)
print(f"Independent validation de novo cosine similarity range: {val_cos_sims.min():.2f} - {val_cos_sims.max():.2f}")

# ==============================================================================
# 6. Baseline CN1-CN10 CR vs non-CR (n = 39) & paired Pre vs Post shifts (n = 25)
# ==============================================================================
base_disc = df_cn_shares[(df_cn_shares["cohort"] == "Discovery") & (df_cn_shares["timepoint"] == "Pre")]
base_tests = []
for k in range(1, K_CLUSTERS + 1):
    col = f"CN{k}"
    x_cr = base_disc.loc[base_disc["outcome"] == "CR", col].to_numpy()
    x_ncr = base_disc.loc[base_disc["outcome"] == "non-CR", col].to_numpy()
    base_tests.append({
        "CN": col, "median_CR": float(np.median(x_cr)), "median_nonCR": float(np.median(x_ncr)),
        "p_mwu": float(mannwhitneyu(x_cr, x_ncr, alternative="two-sided").pvalue),
    })
pd.DataFrame(base_tests).to_csv(os.path.join(OUT_DIR, "CN10_baseline_CR_vs_nonCR_39slides.csv"), index=False)

pair_rows = []
disc_df = df_cn_shares[df_cn_shares["cohort"] == "Discovery"]
for out_grp in ["CR", "non-CR"]:
    sub = disc_df[disc_df["outcome"] == out_grp]
    pre_m = sub[sub["timepoint"] == "Pre"].groupby("patient_id")[[f"CN{k}" for k in range(1, 11)]].mean()
    post_m = sub[sub["timepoint"] == "Post"].groupby("patient_id")[[f"CN{k}" for k in range(1, 11)]].mean()
    common = sorted(pre_m.index.intersection(post_m.index))
    for k in range(1, K_CLUSTERS + 1):
        col = f"CN{k}"
        pv = float(wilcoxon(post_m.loc[common, col], pre_m.loc[common, col]).pvalue)
        pair_rows.append({
            "outcome": out_grp, "n_pairs": len(common), "CN": col,
            "pre_median": float(np.median(pre_m.loc[common, col])),
            "post_median": float(np.median(post_m.loc[common, col])),
            "p_paired_wilcoxon": pv,
        })
pd.DataFrame(pair_rows).to_csv(os.path.join(OUT_DIR, "CN10_paired_pre_vs_post_25pairs.csv"), index=False)
print("Completed microvascular anatomy, Eq. 2 co-enrichment and CN1-CN10 clustering.")
