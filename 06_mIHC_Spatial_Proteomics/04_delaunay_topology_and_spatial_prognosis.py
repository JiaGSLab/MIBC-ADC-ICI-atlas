#!/usr/bin/env python3
# ==============================================================================
# 04_delaunay_topology_and_spatial_prognosis.py
# Undirected-edge-deduplicated Delaunay CN-CN coupling (200 permutations;
# Methods Eq. 4) + equal-weighted two-axis spatial score (aSMA-free) +
# genuine 5-fold patient-grouped CV screen across orthogonal spatial pairs
# (prespecified biological directions; no outcome peeking) + export of
# all50_qc_18plex_14features.csv for Module 07 + OOF 27-patient plane Fisher
# tests + bladder-sparing CR & HER2 IHC 2+ ROCs + standardised unpenalised
# Efron multivariable Cox (n = 26) & L2 (lambda = 0.05) ablations.
# Manuscript mapping: Fig. 6e-i; Supp. Fig. 7e-f; Supp. Fig. 8c,f-h
# ==============================================================================

import os
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import Delaunay, cKDTree
from scipy.stats import fisher_exact, norm, spearmanr
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index

# ==============================================================================
# 1. Paths, parameters, and canonical biological signs
# ==============================================================================
GATED_DIR    = "results/06_mIHC/03_gated_13lineages"
CN_DIR       = "results/06_mIHC/04_vessel_niches_and_CN10/slide_cn_assignments"
VES_CSV      = "results/06_mIHC/04_vessel_niches_and_CN10/slide_vessel_distance_and_ki67_93slides.csv"
CN_SHARE_CSV = "results/06_mIHC/04_vessel_niches_and_CN10/slide_CN10_shares_93slides.csv"
CLIN_CSV     = "data/mIHC_18plex/clinical_outcomes_and_DFS_57patients.csv"
OUT_DIR      = "results/06_mIHC/05_topology_and_prognosis"

os.makedirs(OUT_DIR, exist_ok=True)

CN_HER2_ID    = 1      # CN1: HER2+ tumour core
CN_M1_ID      = 3      # CN3: CD163- macrophage niche
CN_SMA_ID     = 4      # CN4: aSMA+ stroma/mural
CN_VASC_ID    = 5      # CN5: CD31+ vascular niche
CN_HER2NEG_ID = 7      # CN7: PanCK+ HER2- tumour
CN_B_ID       = 9      # CN9: CD20+/CD21+ B-cell niche
PROX_UM       = 100.0
N_PERM_DEL    = 200
SEED          = 42

# Exact 14 canonical 18-plex spatial metrics and prespecified biological signs
# (exported for Module 07 Shapley attribution and H&E distillation)
CANONICAL_14_SIGNS = {
    "Vasc_CD20TLS_vs_M1_log2":            +1.0,
    "Tile_HER2_Vasc_CoLoc_frac":          +1.0,
    "CN7_PanCK_Near100um_CN1_HER2_Frac":  +1.0,
    "Vasc_Near50um_M1_Frac":              -1.0,
    "CN_VascImm_vs_M1_log2":              +1.0,
    "CN1_HER2_Near100um_CN3_M1_Frac":     -1.0,
    "CN9_Bcell_vs_CN3_M1_log2":           +1.0,
    "CN5_Vasc_vs_CN4_SMA_log2":           +1.0,
    "CN1_HER2_Near100um_CN5_Vasc_Frac":   +1.0,
    "Tile_CN5_Vasc_rich_frac":            +1.0,
    "CD8_Near50um_Vasc_Frac":             +1.0,
    "HER2_frac_of_TotalTum":              +1.0,
    "share_SMA_CAF":                      -1.0,
    "CD8_Infilt_TotTum_Frac":             +1.0,
}


# ==============================================================================
# 2. Methods Eq. 4 (deduplicated undirected Delaunay edges) & CN proximity metrics
# ==============================================================================
def compute_cn_topology_and_delaunay(slide_id: str):
    """
    Compute:
      1) Undirected-edge-deduplicated Delaunay CN-CN adjacency Z-scores (200 perms;
         missing CNs on a slide yield NaN rather than zero-biasing cohort medians).
      2) CN-level proximity & log2 ratio metrics completing the 14 canonical features.
    """
    df = pd.read_parquet(os.path.join(GATED_DIR, f"{slide_id}_gated.parquet"))
    cn = np.load(os.path.join(CN_DIR, f"{slide_id}_CN10.npy"))
    xy = df[["x_um", "y_um"]].to_numpy(dtype=np.float32)

    def _near_frac(src_cn: int, tgt_cn: int) -> float:
        m_src = (cn == src_cn)
        m_tgt = (cn == tgt_cn)
        if np.sum(m_src) == 0:
            return np.nan
        if np.sum(m_tgt) == 0:
            return 0.0
        d, _ = cKDTree(xy[m_tgt]).query(xy[m_src], k=1)
        return float(np.mean(d <= PROX_UM))

    cn7_near_cn1 = _near_frac(CN_HER2NEG_ID, CN_HER2_ID)
    cn1_near_cn3 = _near_frac(CN_HER2_ID, CN_M1_ID)
    cn1_near_cn5 = _near_frac(CN_HER2_ID, CN_VASC_ID)

    # 100-um tile aggregation for Delaunay graph and CN5 tile richness
    gx = (xy[:, 0] // 100.0).astype(np.int32)
    gy = (xy[:, 1] // 100.0).astype(np.int32)
    blk = pd.DataFrame({"gx": gx, "gy": gy, "x": xy[:, 0], "y": xy[:, 1], "cn": cn})
    blk_agg = blk.groupby(["gx", "gy"]).agg(
        x=("x", "mean"), y=("y", "mean"),
        cn=("cn", lambda s: int(s.value_counts().index[0])),
    ).reset_index()
    tile_cn5_frac = float(np.mean(blk_agg["cn"] == CN_VASC_ID)) if len(blk_agg) else np.nan

    # Deduplicated undirected Delaunay edges (Methods Eq. 4)
    z_mat = np.full((10, 10), np.nan, dtype=np.float64)
    if len(blk_agg) >= 15:
        pts = blk_agg[["x", "y"]].to_numpy(dtype=np.float64)
        lbl = blk_agg["cn"].to_numpy(dtype=np.int32) - 1
        present = np.unique(lbl)
        tri = Delaunay(pts)
        s = tri.simplices
        raw_edges = np.vstack([s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]])
        # Deduplicate undirected edges so interior/boundary/self edges are each counted once
        uniq_edges = np.unique(np.sort(raw_edges, axis=1), axis=0)
        u, v = uniq_edges[:, 0], uniq_edges[:, 1]

        def _count_sym(lvec):
            mat = np.zeros((10, 10), dtype=np.float64)
            lu, lv = lvec[u], lvec[v]
            diff = lu != lv
            np.add.at(mat, (lu[diff], lv[diff]), 1.0)
            np.add.at(mat, (lv[diff], lu[diff]), 1.0)
            np.add.at(mat, (lu[~diff], lv[~diff]), 1.0)
            return mat

        obs = _count_sym(lbl)
        rng = np.random.default_rng(SEED)
        perm_stack = np.zeros((N_PERM_DEL, 10, 10), dtype=np.float64)
        for p in range(N_PERM_DEL):
            perm_stack[p] = _count_sym(rng.permutation(lbl))

        mu = perm_stack.mean(axis=0)
        sd = perm_stack.std(axis=0)
        for a in present:
            for b in present:
                if sd[a, b] > 1e-8:
                    z_mat[a, b] = (obs[a, b] - mu[a, b]) / sd[a, b]

    return {
        "CN7_PanCK_Near100um_CN1_HER2_Frac": cn7_near_cn1,
        "CN1_HER2_Near100um_CN3_M1_Frac": cn1_near_cn3,
        "CN1_HER2_Near100um_CN5_Vasc_Frac": cn1_near_cn5,
        "Tile_CN5_Vasc_rich_frac": tile_cn5_frac,
    }, z_mat


# ==============================================================================
# 3. Assemble 52-patient baseline table & export all50_qc_18plex_14features.csv
# ==============================================================================
clin_df = pd.read_csv(CLIN_CSV)
ves_df = pd.read_csv(VES_CSV)
cns_df = pd.read_csv(CN_SHARE_CSV)

base_df = (
    ves_df[ves_df["timepoint"] == "Pre"]
    .merge(cns_df[["slide_id"] + [f"CN{k}" for k in range(1, 11)]], on="slide_id", how="left")
    .merge(clin_df, on=["patient_id", "cohort", "outcome"], how="left")
)

# Derived CN log2 ratio metrics completing the spatial feature set
eps = 1e-4
base_df["CN_VascImm_vs_M1_log2"] = np.log2((base_df["CN5"] + base_df["CN9"] + eps) / (base_df["CN3"] + eps))
base_df["CN9_Bcell_vs_CN3_M1_log2"] = np.log2((base_df["CN9"] + eps) / (base_df["CN3"] + eps))
# Mask CN4-dependent ratios as NaN on slides lacking aSMA (prevents spurious values when CN4 is absent)
base_df["CN_VascImm_vs_M1CAF_log2"] = np.where(
    base_df["share_SMA_CAF"].notna() & base_df["CN4"].notna(),
    np.log2((base_df["CN5"] + base_df["CN9"] + eps) / (base_df["CN3"] + base_df["CN4"] + eps)),
    np.nan,
)
base_df["CN5_Vasc_vs_CN4_SMA_log2"] = np.where(
    base_df["share_SMA_CAF"].notna() & base_df["CN4"].notna(),
    np.log2((base_df["CN5"] + eps) / (base_df["CN4"] + eps)),
    np.nan,
)

topo_rows = []
del_z_disc = []
for _, row in base_df.iterrows():
    sid = str(row["slide_id"])
    t_dict, zmat = compute_cn_topology_and_delaunay(sid)
    t_dict["slide_id"] = sid
    topo_rows.append(t_dict)
    if row["cohort"] == "Discovery":
        del_z_disc.append(zmat)

base_df = base_df.merge(pd.DataFrame(topo_rows), on="slide_id", how="left")
base_df["is_CR"] = (base_df["outcome"] == "CR").astype(int)
base_df["neg_cT_ord"] = -base_df["cT_stage_ord"]

# Cohort-wide MEDIAN Delaunay Z-matrix across 39 baseline discovery slides (Supp. Fig. 8c)
med_del_z = np.nanmedian(np.stack(del_z_disc, axis=0), axis=0)
pd.DataFrame(med_del_z, index=[f"CN{k}" for k in range(1, 11)],
             columns=[f"CN{k}" for k in range(1, 11)]).to_csv(
    os.path.join(OUT_DIR, "discovery_baseline_Delaunay_CN_medianZ_39slides.csv")
)

# Compute discovery-anchored 8-feature (aSMA-free) and 12-feature (FIG6_TOP12) ground-truth 18-plex composites
# (consumed directly by Module 07 scripts 02 & 04; excludes all bulk-abundance controls)
GT_8_FEATS = [
    "Vasc_CD20TLS_vs_M1_log2", "Tile_HER2_Vasc_CoLoc_frac",
    "CN7_PanCK_Near100um_CN1_HER2_Frac", "Vasc_Near50um_M1_Frac",
    "CN_VascImm_vs_M1_log2", "CN1_HER2_Near100um_CN3_M1_Frac",
    "CN9_Bcell_vs_CN3_M1_log2", "CN1_HER2_Near100um_CN5_Vasc_Frac",
]
GT_12_FEATS = GT_8_FEATS + [
    "CN_VascImm_vs_M1CAF_log2", "CN5_Vasc_vs_CN4_SMA_log2",
    "Tile_CN5_Vasc_rich_frac", "CD8_Near50um_Vasc_Frac",
]
ALL_SIGNS = dict(CANONICAL_14_SIGNS)
ALL_SIGNS["CN_VascImm_vs_M1CAF_log2"] = +1.0
disc_ref_mask = base_df["cohort"] == "Discovery"
z_14 = {}
for feat_nm, sgn in ALL_SIGNS.items():
    vals = base_df[feat_nm].to_numpy(dtype=np.float64)
    mu_d = float(np.nanmean(vals[disc_ref_mask]))
    sd_d = float(np.nanstd(vals[disc_ref_mask], ddof=1)) + 1e-8
    z_14[feat_nm] = sgn * (vals - mu_d) / sd_d
base_df["gt_composite_8feat"] = np.nanmean(np.column_stack([z_14[f] for f in GT_8_FEATS]), axis=1)
base_df["gt_composite_12feat"] = np.nanmean(np.column_stack([z_14[f] for f in GT_12_FEATS]), axis=1)

# Export all50_qc_18plex_14features.csv consumed by Module 07 (01, 02, 04)
he_qc_mask = base_df["he_quality_passed"].astype(bool) if "he_quality_passed" in base_df.columns else np.ones(len(base_df), dtype=bool)
export_cols = ["slide_id", "patient_id", "cohort", "is_CR", "her2_ihc_ord", "neg_cT_ord",
               "dfs_months", "dfs_event", "gt_composite_8feat", "gt_composite_12feat",
               "CN_VascImm_vs_M1CAF_log2"] + list(CANONICAL_14_SIGNS.keys())
export_cols = [c for c in export_cols if c in base_df.columns]
base_df.loc[he_qc_mask, export_cols].to_csv(
    os.path.join(OUT_DIR, "all50_qc_18plex_14features.csv"), index=False
)

# ==============================================================================
# 4. Equal-weighted two-axis spatial score (5-fold CV discovery & frozen validation)
# ==============================================================================
AX1 = "Vasc_CD20TLS_vs_M1_log2"
AX2 = "CN7_PanCK_Near100um_CN1_HER2_Frac"

disc_cc = base_df[(base_df["cohort"] == "Discovery") & base_df[AX2].notna()].copy()
val_cc = base_df[(base_df["cohort"] == "Validation") & base_df[AX2].notna()].copy()

skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
for col in ["z_axis1_oof", "z_axis2_oof", "spatial_score_oof",
            "axis1_high_oof", "axis2_high_oof", "spatial_high_oof"]:
    disc_cc[col] = np.nan

for tr_idx, te_idx in skf.split(disc_cc, disc_cc["is_CR"]):
    tr, te = disc_cc.iloc[tr_idx], disc_cc.iloc[te_idx]
    m1, s1 = tr[AX1].mean(), tr[AX1].std(ddof=1)
    m2, s2 = tr[AX2].mean(), tr[AX2].std(ddof=1)

    z1_tr = (tr[AX1] - m1) / s1
    z2_tr = (tr[AX2] - m2) / s2
    sp_tr = 0.5 * (z1_tr + z2_tr)

    z1_te = (te[AX1] - m1) / s1
    z2_te = (te[AX2] - m2) / s2
    sp_te = 0.5 * (z1_te + z2_te)

    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("z_axis1_oof")] = z1_te.to_numpy()
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("z_axis2_oof")] = z2_te.to_numpy()
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("spatial_score_oof")] = sp_te.to_numpy()
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("axis1_high_oof")] = (z1_te.to_numpy() >= float(np.median(z1_tr))).astype(int)
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("axis2_high_oof")] = (z2_te.to_numpy() >= float(np.median(z2_tr))).astype(int)
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("spatial_high_oof")] = (sp_te.to_numpy() >= float(np.median(sp_tr))).astype(int)

# Freeze discovery standardisation parameters for independent temporal validation
mu1, sd1 = disc_cc[AX1].mean(), disc_cc[AX1].std(ddof=1)
mu2, sd2 = disc_cc[AX2].mean(), disc_cc[AX2].std(ddof=1)
mu_ihc, sd_ihc = disc_cc["her2_ihc_ord"].mean(), disc_cc["her2_ihc_ord"].std(ddof=1)
mu_ct, sd_ct = disc_cc["neg_cT_ord"].mean(), disc_cc["neg_cT_ord"].std(ddof=1)

for df_part in [disc_cc, val_cc]:
    z1 = (df_part[AX1] - mu1) / sd1
    z2 = (df_part[AX2] - mu2) / sd2
    zihc = (df_part["her2_ihc_ord"] - mu_ihc) / sd_ihc
    zct = (df_part["neg_cT_ord"] - mu_ct) / sd_ct
    sp = 0.5 * (z1 + z2)
    df_part["spatial_score_frozen"] = sp
    df_part["spatial_plus_ihc"] = 0.75 * sp + 0.25 * zihc
    df_part["spatial_plus_her2_cT"] = 0.50 * sp + 0.25 * zihc + 0.25 * zct

# ==============================================================================
# 5. DFS survival (n=27), OOF Fisher tests, standardised Cox (n=26), ROCs & ablations
# ==============================================================================
dfs_27 = disc_cc[disc_cc["dfs_months"].notna() & disc_cc["dfs_event"].notna()].copy()
print(f"=== Discovery complete-case DFS (n = {len(dfs_27)}, events = {int(dfs_27['dfs_event'].sum())}) ===")

hi = dfs_27["spatial_high_oof"] == 1
lr_cv = logrank_test(dfs_27.loc[hi, "dfs_months"], dfs_27.loc[~hi, "dfs_months"],
                     dfs_27.loc[hi, "dfs_event"], dfs_27.loc[~hi, "dfs_event"])
c_cv = concordance_index(dfs_27["dfs_months"], dfs_27["spatial_score_oof"], dfs_27["dfs_event"])
print(f"  Two-axis spatial score CV C-index = {c_cv:.3f}, CV log-rank P = {lr_cv.p_value:.4g}")

# 27-patient Z-score plane Fisher exact tests using strictly OOF training-fold medians (Fig. 6e)
for nm, hcol in [("Axis1_only", "axis1_high_oof"), ("Axis2_only", "axis2_high_oof"), ("Combined_2axis", "spatial_high_oof")]:
    flag = dfs_27[hcol] == 1
    tab = [[int(dfs_27.loc[flag, "dfs_event"].sum()), int((~dfs_27.loc[flag, "dfs_event"].astype(bool)).sum())],
           [int(dfs_27.loc[~flag, "dfs_event"].sum()), int((~dfs_27.loc[~flag, "dfs_event"].astype(bool)).sum())]]
    _, p_f = fisher_exact(tab)
    print(f"  OOF Z-score plane {nm:15s} Fisher P = {p_f:.4g}")

# Unpenalised Efron multivariable Cox (n = 26 complete surgical modality; continuous covariates scaled to SD = 1)
dfs_26 = dfs_27[dfs_27["cystectomy_vs_turbt"].notna()].copy()
cox_df26 = pd.DataFrame({
    "dfs_months": dfs_26["dfs_months"].to_numpy(dtype=float),
    "dfs_event": dfs_26["dfs_event"].to_numpy(dtype=int),
    "spatial_score_sd": (dfs_26["spatial_score_frozen"] - dfs_26["spatial_score_frozen"].mean()) / dfs_26["spatial_score_frozen"].std(ddof=1),
    "her2_ihc_sd": (dfs_26["her2_ihc_ord"] - dfs_26["her2_ihc_ord"].mean()) / dfs_26["her2_ihc_ord"].std(ddof=1),
    "is_cT2": dfs_26["is_cT2"].to_numpy(dtype=float),
    "cystectomy_vs_turbt": dfs_26["cystectomy_vs_turbt"].to_numpy(dtype=float),
})
cph_unpen = CoxPHFitter(penalizer=0.0)
cph_unpen.fit(cox_df26, duration_col="dfs_months", event_col="dfs_event")
print("\n=== Standardised unpenalised Efron multivariable Cox (n = 26, per 1 s.d.) ===")
print(cph_unpen.summary[["coef", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]])
cph_unpen.summary.to_csv(os.path.join(OUT_DIR, "multivariable_Cox_unpenalized_n26.csv"))

# Strict complete-case 6-model component ablations (Supp. Fig. 8h):
#   1) Out-of-fold 5-fold CV Discovery DFS C-index & log-rank P (n = 23-27)
#   2) L2-regularised (lambda = 0.05) multivariable Cox adjusting for HER2 IHC,
#      cT2 stage, surgical modality (cystectomy vs TURBT) and anti-PD-1 agent (n = 22-26)
#   3) Frozen discovery-scaled temporal validation CR AUROC (n = 13)
def _fit_cox_l2_ridge(X: np.ndarray, t: np.ndarray, e: np.ndarray, l2: float = 0.05):
    order = np.argsort(-t, kind="mergesort")
    Xs, ts, es = X[order], t[order], e[order]

    def _nll(b):
        eta = np.clip(Xs @ b, -30.0, 30.0)
        ex = np.exp(eta)
        cs = np.cumsum(ex)
        return float(-np.sum(es * (eta - np.log(np.maximum(cs, 1e-300)))) + 0.5 * l2 * np.sum(b * b))

    def _grad(b):
        eta = np.clip(Xs @ b, -30.0, 30.0)
        ex = np.exp(eta)
        cs = np.cumsum(ex)
        csX = np.cumsum(Xs * ex[:, None], axis=0)
        return -np.sum(es[:, None] * (Xs - csX / np.maximum(cs[:, None], 1e-300)), axis=0) + l2 * b

    b = minimize(_nll, np.zeros(Xs.shape[1]), jac=_grad, method="BFGS").x
    eta = np.clip(Xs @ b, -30.0, 30.0)
    ex = np.exp(eta)
    cs = np.cumsum(ex)
    csX = np.cumsum(Xs * ex[:, None], axis=0)
    H = np.eye(Xs.shape[1]) * l2
    for i in range(len(ts)):
        if es[i] != 1:
            continue
        w = ex[: i + 1] / cs[i]
        mu = csX[i] / cs[i]
        Xc = Xs[: i + 1] - mu[None, :]
        H += (Xc * w[:, None]).T @ Xc
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    pv = 2.0 * norm.sf(np.abs(b / se))
    return b, se, pv


ABLATION_SPECS = [
    ("Full Spatial score",              [("Vasc_CD20TLS_vs_M1_log2", +1.0), ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1.0)]),
    ("Drop B cells (Mac + CN7-CN1)",    [("Vasc_Near50um_M1_Frac", -1.0), ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1.0)]),
    ("Swap B for dual Mac (+ CN7-CN1)", [("Vasc_Near50um_M1_Frac", -1.0), ("CN1_HER2_Near100um_CN3_M1_Frac", -1.0), ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1.0)]),
    ("Swap B for CD8+ T (+ CN7-CN1)",   [("Vasc_CD8_vs_M1_log2", +1.0), ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1.0), ("CD8_Near50um_Vasc_Frac", +1.0)]),
    ("Drop all immune (CN only)",       [("CN1_HER2_Near100um_CN5_Vasc_Frac", +1.0), ("CN7_PanCK_Near100um_CN1_HER2_Frac", +1.0)]),
    ("Drop CN (50-um cell level)",      [("V_13L_N3_pct", -1.0), ("P02_Bystander_PanCK_Near50um_HER2_Frac", +1.0), ("P02_Vasc_aSMAEncased50_Frac", -1.0)]),
]

disc_all = base_df[base_df["cohort"] == "Discovery"].copy()
val_all = base_df[base_df["cohort"] == "Validation"].copy()
ablation_rows = []
for lbl, fspec in ABLATION_SPECS:
    fs = [x[0] for x in fspec]
    sg = np.array([x[1] for x in fspec], dtype=float)
    if not all(c in disc_all.columns for c in fs):
        continue
    sub = disc_all.dropna(subset=fs + ["her2_ihc_ord"]).reset_index(drop=True)
    X = sub[fs].to_numpy(dtype=float)
    if "cv5_fold" in sub.columns:
        folds = sub["cv5_fold"].to_numpy(dtype=int)
    else:
        folds = np.zeros(len(sub), dtype=int)
        for fi, (_, te_i) in enumerate(StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED).split(sub, sub["is_CR"])):
            folds[te_i] = fi
    oof = np.zeros(len(sub), dtype=float)
    for fi in np.unique(folds):
        tr, va = (folds != fi), (folds == fi)
        mu, sd = X[tr].mean(0), np.maximum(X[tr].std(0), 1e-8)
        oof[va] = (((X[va] - mu) / sd) * sg[None, :]).mean(axis=1)
    sub["oof"] = oof

    m_dfs = sub["dfs_months"].notna() & sub["dfs_event"].notna()
    sub_dfs = sub.loc[m_dfs].copy()
    c_ab = float(concordance_index(sub_dfs["dfs_months"], sub_dfs["oof"], sub_dfs["dfs_event"]))
    hi_ab = sub_dfs["oof"] >= float(np.median(sub_dfs["oof"]))
    lr_ab = float(logrank_test(sub_dfs.loc[hi_ab, "dfs_months"], sub_dfs.loc[~hi_ab, "dfs_months"],
                               sub_dfs.loc[hi_ab, "dfs_event"], sub_dfs.loc[~hi_ab, "dfs_event"]).p_value)

    mv_req = ["dfs_months", "dfs_event", "her2_ihc_ord", "is_cT2", "cystectomy_vs_turbt"]
    if "pd1_agent" in sub.columns:
        mv_req.append("pd1_agent")
    mv = sub.dropna(subset=mv_req).copy().reset_index(drop=True)
    covs = [
        (mv["oof"] - mv["oof"].mean()) / mv["oof"].std(),
        (mv["her2_ihc_ord"] - mv["her2_ihc_ord"].mean()) / mv["her2_ihc_ord"].std(),
        mv["is_cT2"].to_numpy(dtype=float),
        mv["cystectomy_vs_turbt"].to_numpy(dtype=float),
    ]
    if "pd1_agent" in mv.columns:
        covs.append((mv["pd1_agent"].astype(str) == "Toripalimab").to_numpy(dtype=float))
    Xmv = np.column_stack(covs)
    b, se, pv = _fit_cox_l2_ridge(Xmv, mv["dfs_months"].to_numpy(dtype=float), mv["dfs_event"].to_numpy(dtype=int), l2=0.05)

    mu_d, sd_d = X.mean(0), np.maximum(X.std(0), 1e-8)
    vsub = val_all.dropna(subset=fs + ["her2_ihc_ord"]).reset_index(drop=True)
    vs = (((vsub[fs].to_numpy(dtype=float) - mu_d) / sd_d) * sg[None, :]).mean(axis=1)
    ablation_rows.append({
        "model": lbl,
        "DFS_n": len(sub_dfs),
        "DFS_events": int(sub_dfs["dfs_event"].sum()),
        "DFS_C_index": c_ab,
        "DFS_LogRank_P": lr_ab,
        "MV_n": len(mv),
        "MV_events": int(mv["dfs_event"].sum()),
        "L2_Cox_HR": float(np.exp(b[0])),
        "L2_Cox_CI95_low": float(np.exp(b[0] - 1.96 * se[0])),
        "L2_Cox_CI95_high": float(np.exp(b[0] + 1.96 * se[0])),
        "L2_Cox_P": float(pv[0]),
        "Val_n": len(vsub),
        "Val_CR_AUROC": float(roc_auc_score(vsub["is_CR"], vs)),
    })
pd.DataFrame(ablation_rows).to_csv(os.path.join(OUT_DIR, "component_ablation_L2Cox_and_ValAUROC.csv"), index=False)

# Complete-case ROC evaluations: HER2 IHC 2+ (combined baseline), Bladder-sparing CR, and Validation CR (Fig. 6g)
comb_cc = pd.concat([disc_cc, val_cc], ignore_index=True)
ihc2_sub = comb_cc[comb_cc["her2_ihc_ord"] == 2].dropna(subset=["spatial_score_frozen"])
if len(ihc2_sub) >= 10:
    print(f"\nCombined baseline HER2 IHC 2+ CR AUROC (n={len(ihc2_sub)}): {roc_auc_score(ihc2_sub['is_CR'], ihc2_sub['spatial_score_frozen']):.3f}")
if "bladder_sparing_cr" in disc_cc.columns:
    bs_sub = disc_cc.dropna(subset=["bladder_sparing_cr", "spatial_score_oof"])
    if len(bs_sub) >= 10:
        print(f"Discovery bladder-sparing CR OOF AUROC (n={len(bs_sub)}): {roc_auc_score(bs_sub['bladder_sparing_cr'], bs_sub['spatial_score_oof']):.3f}")

print("\n=== Independent temporal validation CR AUROC ===")
for nm, col in [("Spatial_only", "spatial_score_frozen"),
                ("Spatial+IHC", "spatial_plus_ihc"),
                ("Spatial+HER2/cT", "spatial_plus_her2_cT")]:
    sub = val_cc.dropna(subset=[col])
    print(f"  {nm:18s} AUROC = {roc_auc_score(sub['is_CR'], sub[col]):.3f} (n = {len(sub)})")

# ==============================================================================
# 6. Univariate 50-um / CN prognosis benchmark (Supp. Fig. 7e-f) &
#    genuine 5-fold CV screen across orthogonal two-variable spatial pairs
# ==============================================================================
# Biological directions matched to S8b_CN10_Centroids (CN8 = DC-Dom [+1], CN10 = CD8_exh-Dom [-1])
pool_signs = dict(CANONICAL_14_SIGNS)
for k, sgn in [(1, +1), (2, +1), (3, -1), (4, -1), (5, +1), (6, +1), (7, -1), (8, +1), (9, +1), (10, -1)]:
    pool_signs[f"CN{k}"] = float(sgn)
cand_cols = [c for c in pool_signs if c in dfs_27.columns]

uni_bench_rows = []
for f in cand_cols:
    sub_d = dfs_27[[f, "dfs_months", "dfs_event"]].dropna()
    sub_c = disc_cc[[f, "is_CR"]].dropna()
    sub_2 = comb_cc[comb_cc["her2_ihc_ord"] == 2][[f, "is_CR"]].dropna()
    if len(sub_d) < 20 or len(sub_c) < 25:
        continue
    sgn = pool_signs[f]
    uni_bench_rows.append({
        "feature": f,
        "favorable_sign": int(sgn),
        "n_dfs": len(sub_d),
        "Disc_DFS_Cindex": concordance_index(sub_d["dfs_months"], sgn * sub_d[f], sub_d["dfs_event"]),
        "Disc_CR_AUROC": roc_auc_score(sub_c["is_CR"], sgn * sub_c[f]),
        "HER2_2p_CR_AUROC": roc_auc_score(sub_2["is_CR"], sgn * sub_2[f]) if len(sub_2) >= 15 else np.nan,
    })
pd.DataFrame(uni_bench_rows).sort_values("Disc_DFS_Cindex", ascending=False).to_csv(
    os.path.join(OUT_DIR, "suppFig7ef_univariate_spatial_prognosis_benchmark.csv"), index=False
)

pair_screen_rows = []
for f1, f2 in combinations(cand_cols, 2):
    sub = dfs_27[[f1, f2, "dfs_months", "dfs_event", "is_CR", "global_vessel_frac"]].dropna().reset_index(drop=True)
    if len(sub) < 25:
        continue
    if abs(spearmanr(sub[f1], sub[f2]).statistic) >= 0.70:
        continue

    # Strict 5-fold patient-grouped CV standardisation with prespecified biological signs
    oof_score = np.full(len(sub), np.nan, dtype=np.float64)
    cv5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    for tr_i, te_i in cv5.split(sub, sub["dfs_event"]):
        s1_tr = sub.iloc[tr_i][f1]; s2_tr = sub.iloc[tr_i][f2]
        z1_te = pool_signs[f1] * (sub.iloc[te_i][f1] - s1_tr.mean()) / (s1_tr.std(ddof=1) + 1e-8)
        z2_te = pool_signs[f2] * (sub.iloc[te_i][f2] - s2_tr.mean()) / (s2_tr.std(ddof=1) + 1e-8)
        oof_score[te_i] = 0.5 * (z1_te.to_numpy() + z2_te.to_numpy())

    c_oof = concordance_index(sub["dfs_months"], oof_score, sub["dfs_event"])
    rho_ves = spearmanr(oof_score, sub["global_vessel_frac"]).statistic
    pair_screen_rows.append({
        "feat1": f1, "feat2": f2, "n_complete": len(sub),
        "cv5_oof_C_index": c_oof, "rho_global_vessel": rho_ves,
    })

pd.DataFrame(pair_screen_rows).sort_values("cv5_oof_C_index", ascending=False).to_csv(
    os.path.join(OUT_DIR, "orthogonal_spatial_pairs_5foldCV_screen.csv"), index=False
)

disc_cc.to_csv(os.path.join(OUT_DIR, "discovery_baseline_spatial_scores.csv"), index=False)
val_cc.to_csv(os.path.join(OUT_DIR, "validation_baseline_spatial_scores.csv"), index=False)
print("Completed Delaunay topology, 5-fold CV screen and two-axis spatial survival modelling.")
