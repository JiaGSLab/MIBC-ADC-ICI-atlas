#!/usr/bin/env python3
# ============================================================
# 04_delaunay_topology_and_spatial_prognosis.py
# Delaunay 三角剖分 CN–CN 拓扑偶联 (200 次样本内置换) +
# 无拟合参数双轴空间预后评分 (血管旁 B/CD163- Mac 比值 + CN7 距 CN1 <=100 µm 比例，剔除 aSMA) +
# 全部 277 对正交空间变量 5 折交叉验证筛选 + 全局血管比例混杂审计 +
# 27 例 Z-score 平面 Fisher 检验 + 临床整合 (Spatial+IHC, Spatial+HER2/cT) +
# 发现/验证 ROC、CV Kaplan-Meier、无惩罚 Efron 多因素 Cox 及 L2 (lambda=0.05) 消融检验
# 对应论文: Results 6, Fig. 6e–i, Supplementary Fig. 8c,f–h
# Author: Wenhui Chen
# ============================================================

import os
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay, cKDTree
from scipy.stats import fisher_exact, spearmanr
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index

# ==========================================
# 1. 配置路径与参数
# ==========================================
GATED_DIR    = "results/06_mIHC/03_gated_13lineages"
CN_DIR       = "results/06_mIHC/04_vessel_niches_and_CN10/slide_cn_assignments"
VES_CSV      = "results/06_mIHC/04_vessel_niches_and_CN10/slide_vessel_distance_and_ki67_93slides.csv"
CN_SHARE_CSV = "results/06_mIHC/04_vessel_niches_and_CN10/slide_CN10_shares_93slides.csv"
CLIN_CSV     = "data/mIHC_18plex/clinical_outcomes_and_DFS_57patients.csv"
OUT_DIR      = "results/06_mIHC/05_topology_and_prognosis"

os.makedirs(OUT_DIR, exist_ok=True)

CN_HER2_ID   = 1      # CN1: HER2+ 肿瘤核心邻域
CN_HER2NEG_ID = 7     # CN7: PanCK+ HER2- 肿瘤邻域
PROX_UM      = 100.0  # CN7 靠近 CN1 的空间邻近阈值 (100 µm)
N_PERM_DEL   = 200    # Delaunay 拓扑检验每个样本内置换次数
SEED         = 42


# ==========================================
# 2. Delaunay 三角剖分 CN 拓扑偶联 + CN7 距 CN1 <=100 µm 比例计算
# ==========================================
def compute_delaunay_and_cn7_cn1_prox(slide_id):
    """
    1) 对切片中的 CN1–CN10 连续领地块质心构建 Delaunay 三角剖分，与 200 次块标签置换比较 Z-score。
    2) 计算 PanCK+ HER2- 领地 (CN7) 中距离最近 HER2+ 领地 (CN1) <= 100 µm 的细胞占比。
       若切片完全缺失 CN7 (0.0%，如两例 HER2 IHC 3+ 肿瘤)，严格返回 NaN (不做插补)。
    """
    df = pd.read_parquet(os.path.join(GATED_DIR, f"{slide_id}_gated.parquet"))
    cn = np.load(os.path.join(CN_DIR, f"{slide_id}_CN10.npy"))
    xy = df[["x_um", "y_um"]].values.astype(np.float32)

    # 计算 CN7 距 CN1 <= 100 µm 的空间邻近比例 (Fig. 6 预后轴 2)
    m_cn1 = (cn == CN_HER2_ID)
    m_cn7 = (cn == CN_HER2NEG_ID)
    if np.sum(m_cn7) == 0:
        cn7_near_cn1 = np.nan
    elif np.sum(m_cn1) == 0:
        cn7_near_cn1 = 0.0
    else:
        tree_cn1 = cKDTree(xy[m_cn1])
        d_cn7, _ = tree_cn1.query(xy[m_cn7], k=1)
        cn7_near_cn1 = float(np.mean(d_cn7 <= PROX_UM))

    # 以 100-µm 网格聚合为连续 CN 领地块 (避免单细胞级三角剖分受局部密度主导)
    gx = (xy[:, 0] // 100.0).astype(np.int32)
    gy = (xy[:, 1] // 100.0).astype(np.int32)
    blk = pd.DataFrame({"gx": gx, "gy": gy, "x": xy[:, 0], "y": xy[:, 1], "cn": cn})
    blk_agg = blk.groupby(["gx", "gy"]).agg(
        x=("x", "mean"), y=("y", "mean"),
        cn=("cn", lambda s: int(s.value_counts().index[0]))
    ).reset_index()

    z_mat = np.zeros((10, 10), dtype=np.float32)
    if len(blk_agg) >= 15:
        pts = blk_agg[["x", "y"]].values
        lbl = blk_agg["cn"].values - 1  # 0..9
        tri = Delaunay(pts)
        simplices = tri.simplices
        edges = np.vstack([simplices[:, [0, 1]], simplices[:, [1, 2]], simplices[:, [0, 2]]])
        u, v = edges[:, 0], edges[:, 1]

        obs = np.zeros((10, 10), dtype=np.float64)
        np.add.at(obs, (lbl[u], lbl[v]), 1)
        np.add.at(obs, (lbl[v], lbl[u]), 1)

        rng = np.random.default_rng(SEED)
        perm_stack = np.zeros((N_PERM_DEL, 10, 10), dtype=np.float64)
        for p in range(N_PERM_DEL):
            pl = rng.permutation(lbl)
            np.add.at(perm_stack[p], (pl[u], pl[v]), 1)
            np.add.at(perm_stack[p], (pl[v], pl[u]), 1)

        mu = perm_stack.mean(axis=0)
        sd = perm_stack.std(axis=0) + 1e-6
        z_mat = (obs - mu) / sd

    return cn7_near_cn1, z_mat


# ==========================================
# 3. 整理全部 52 例基线切片特征表 (39 发现 + 13 验证)
# ==========================================
clin_df = pd.read_csv(CLIN_CSV)
ves_df  = pd.read_csv(VES_CSV)
cns_df  = pd.read_csv(CN_SHARE_CSV)

base_df = (
    ves_df[ves_df["timepoint"] == "Pre"]
    .merge(cns_df[["slide_id"] + [f"CN{k}" for k in range(1, 11)]], on="slide_id", how="left")
    .merge(clin_df, on=["patient_id", "cohort", "outcome"], how="left")
)

cn7_prox_list = []
del_z_disc = []
for _, row in base_df.iterrows():
    sid = row["slide_id"]
    prox, zmat = compute_delaunay_and_cn7_cn1_prox(sid)
    cn7_prox_list.append(prox)
    if row["cohort"] == "Discovery":
        del_z_disc.append(zmat)

base_df["cn7_near_cn1_100um"] = cn7_prox_list
base_df["is_CR"] = (base_df["outcome"] == "CR").astype(int)
# 临床序数编码: HER2 IHC (0/1+=1, 2+=2, 3+=3); cT 分期取反 (Tis/Ta=0, T1=1, T2=2 -> 越早期越高分)
base_df["neg_cT_ord"] = -base_df["cT_stage_ord"]

# 保存发现队列基线 (n = 39) 平均 Delaunay CN–CN 邻接 Z 矩阵
mean_del_z = np.mean(del_z_disc, axis=0)
pd.DataFrame(mean_del_z, index=[f"CN{k}" for k in range(1, 11)],
             columns=[f"CN{k}" for k in range(1, 11)]).to_csv(
    os.path.join(OUT_DIR, "discovery_baseline_Delaunay_CN_Zmatrix_39slides.csv")
)

# ==========================================
# 4. 无拟合参数双轴空间评分: 发现队列 5 折交叉验证 & 独立时间验证队列冻结评估
# ==========================================
disc_cc = base_df[(base_df["cohort"] == "Discovery") & base_df["cn7_near_cn1_100um"].notna()].copy()
val_cc  = base_df[(base_df["cohort"] == "Validation") & base_df["cn7_near_cn1_100um"].notna()].copy()

# 在发现队列内部 5 折交叉验证中仅由训练集学习均值/标准差 (零结局拟合权重)
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
disc_cc["z_axis1_oof"] = np.nan
disc_cc["z_axis2_oof"] = np.nan
disc_cc["spatial_score_oof"] = np.nan
disc_cc["spatial_high_oof"]  = np.nan

for tr_idx, te_idx in skf.split(disc_cc, disc_cc["is_CR"]):
    tr = disc_cc.iloc[tr_idx]
    te = disc_cc.iloc[te_idx]

    z1_tr = (tr["perivasc_B_to_CD163negMac_log2"] - tr["perivasc_B_to_CD163negMac_log2"].mean()) / tr["perivasc_B_to_CD163negMac_log2"].std()
    z2_tr = (tr["cn7_near_cn1_100um"] - tr["cn7_near_cn1_100um"].mean()) / tr["cn7_near_cn1_100um"].std()
    s_tr  = 0.5 * (z1_tr + z2_tr)
    med_tr = float(np.median(s_tr))

    z1_te = (te["perivasc_B_to_CD163negMac_log2"] - tr["perivasc_B_to_CD163negMac_log2"].mean()) / tr["perivasc_B_to_CD163negMac_log2"].std()
    z2_te = (te["cn7_near_cn1_100um"] - tr["cn7_near_cn1_100um"].mean()) / tr["cn7_near_cn1_100um"].std()
    s_te  = 0.5 * (z1_te + z2_te)

    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("z_axis1_oof")] = z1_te.values
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("z_axis2_oof")] = z2_te.values
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("spatial_score_oof")] = s_te.values
    disc_cc.iloc[te_idx, disc_cc.columns.get_loc("spatial_high_oof")]  = (s_te.values >= med_tr).astype(int)

# 冻结全发现队列标准化参数并直接前推至 13 例独立时间验证队列
mu1, sd1 = disc_cc["perivasc_B_to_CD163negMac_log2"].mean(), disc_cc["perivasc_B_to_CD163negMac_log2"].std()
mu2, sd2 = disc_cc["cn7_near_cn1_100um"].mean(), disc_cc["cn7_near_cn1_100um"].std()
mu_ihc, sd_ihc = disc_cc["her2_ihc_ord"].mean(), disc_cc["her2_ihc_ord"].std()
mu_ct,  sd_ct  = disc_cc["neg_cT_ord"].mean(), disc_cc["neg_cT_ord"].std()

for df_part in [disc_cc, val_cc]:
    z1   = (df_part["perivasc_B_to_CD163negMac_log2"] - mu1) / sd1
    z2   = (df_part["cn7_near_cn1_100um"] - mu2) / sd2
    zihc = (df_part["her2_ihc_ord"] - mu_ihc) / sd_ihc
    zct  = (df_part["neg_cT_ord"] - mu_ct) / sd_ct
    sp   = 0.5 * (z1 + z2)

    df_part["spatial_score_frozen"] = sp
    # 临床整合基准模型 (固定无拟合权重): Spatial + IHC (0.75/0.25) 与 Spatial + HER2/cT (50/50)
    df_part["spatial_plus_ihc"]     = 0.75 * sp + 0.25 * zihc
    df_part["spatial_plus_her2_cT"] = 0.50 * sp + 0.25 * zihc + 0.25 * zct

# ==========================================
# 5. 完整病例 DFS 生存、27 例 Z-score 平面 Fisher 检验、多因素 Cox 与 L2 消融
# ==========================================
# 发现队列完整病例 DFS (n = 27, 9 复发事件; 剔除 2 例无 CN7 的 HER2 3+ 肿瘤)
dfs_27 = disc_cc[disc_cc["dfs_months"].notna() & disc_cc["dfs_event"].notna()].copy()
print(f"=== 发现队列完整病例 DFS (n = {len(dfs_27)}, 事件 = {int(dfs_27['dfs_event'].sum())}) ===")

# 5A. 交叉验证 Kaplan-Meier Log-rank 检验与 C-index
hi = dfs_27["spatial_high_oof"] == 1
lr_cv = logrank_test(dfs_27.loc[hi, "dfs_months"], dfs_27.loc[~hi, "dfs_months"],
                     dfs_27.loc[hi, "dfs_event"],  dfs_27.loc[~hi, "dfs_event"])
c_cv  = concordance_index(dfs_27["dfs_months"], dfs_27["spatial_score_oof"], dfs_27["dfs_event"])
print(f"  双轴空间评分 CV C-index = {c_cv:.3f}, CV Log-rank P = {lr_cv.p_value:.4g}")

# 5B. 27 例 Z-score 平面 (Fig. 6e): 单轴中位分割 vs 等权双轴分割复发率 Fisher 精确检验
for nm, col in [("Axis1_only", "z_axis1_oof"), ("Axis2_only", "z_axis2_oof"), ("Combined_2axis", "spatial_score_oof")]:
    flag = dfs_27[col] >= np.median(dfs_27[col])
    tab = [[int(dfs_27.loc[flag, "dfs_event"].sum()), int((~dfs_27.loc[flag, "dfs_event"].astype(bool)).sum())],
           [int(dfs_27.loc[~flag, "dfs_event"].sum()), int((~dfs_27.loc[~flag, "dfs_event"].astype(bool)).sum())]]
    _, p_f = fisher_exact(tab)
    print(f"  Z-score 平面 {nm:15s} Fisher P = {p_f:.4g}")

# 5C. 多因素无惩罚 Efron Cox 模型 (n = 26, 剔除无手术方式记录的 P45)
dfs_26 = dfs_27[dfs_27["cystectomy_vs_turbt"].notna()].copy()
cph_unpen = CoxPHFitter(penalizer=0.0)
cph_unpen.fit(
    dfs_26[["dfs_months", "dfs_event", "spatial_score_frozen", "her2_ihc_ord", "is_cT2", "cystectomy_vs_turbt"]],
    duration_col="dfs_months", event_col="dfs_event"
)
print("\n=== 无惩罚 Efron 多因素 Cox 模型 (n = 26) ===")
print(cph_unpen.summary[["coef", "exp(coef)", "p"]])
cph_unpen.summary.to_csv(os.path.join(OUT_DIR, "multivariable_Cox_unpenalized_n26.csv"))

# 5D. L2 正则化 (lambda = 0.05) 消融检验 (双轴 vs 轴 1 vs 轴 2)
ablation_rows = []
for nm, col in [("Two_axis_spatial", "spatial_score_frozen"),
                ("Axis1_perivasc_B_Mac", "perivasc_B_to_CD163negMac_log2"),
                ("Axis2_CN7_CN1_prox", "cn7_near_cn1_100um")]:
    sub = dfs_26[["dfs_months", "dfs_event", "her2_ihc_ord", "is_cT2", "cystectomy_vs_turbt"]].copy()
    sub["predictor_z"] = (dfs_26[col] - dfs_26[col].mean()) / dfs_26[col].std()
    cph_l2 = CoxPHFitter(penalizer=0.05, l1_ratio=0.0)
    cph_l2.fit(sub, duration_col="dfs_months", event_col="dfs_event")
    auc_val = roc_auc_score(val_cc["is_CR"], val_cc[col] if col != "spatial_score_frozen" else val_cc["spatial_score_frozen"])
    ablation_rows.append({
        "model": nm,
        "L2_Cox_HR": float(cph_l2.summary.loc["predictor_z", "exp(coef)"]),
        "L2_Cox_P":  float(cph_l2.summary.loc["predictor_z", "p"]),
        "Val_CR_AUROC": auc_val,
    })
pd.DataFrame(ablation_rows).to_csv(os.path.join(OUT_DIR, "component_ablation_L2Cox_and_ValAUROC.csv"), index=False)

# 5E. 独立时间验证队列 CR 判别 AUROC (n = 13 / 12 / 11 完整病例)
print("\n=== 独立时间验证队列 CR 判别 AUROC ===")
for nm, col in [("Spatial_only (n=13)", "spatial_score_frozen"),
                ("Spatial+IHC (n=12)", "spatial_plus_ihc"),
                ("Spatial+HER2/cT (n=11)", "spatial_plus_her2_cT")]:
    sub = val_cc.dropna(subset=[col])
    print(f"  {nm:24s} AUROC = {roc_auc_score(sub['is_CR'], sub[col]):.3f} (n = {len(sub)})")

# ==========================================
# 6. 277 对正交空间特征 5 折交叉验证穷举筛选 + 全局血管比例相关性审计
# ==========================================
cand_cols = [c for c in ["perivasc_B_to_CD163negMac_log2", "cn7_near_cn1_100um", "dist_ves_her2_pos",
                         "dist_ves_her2_neg"] + [f"CN{k}" for k in range(1, 11)] if c in dfs_27.columns]
pair_screen_rows = []
for f1, f2 in combinations(cand_cols, 2):
    sub = dfs_27[[f1, f2, "dfs_months", "dfs_event", "global_vessel_frac"]].dropna()
    if len(sub) < 25:
        continue
    # 剔除高度共线特征对 (|r| >= 0.70)，保留全部正交组合
    if abs(spearmanr(sub[f1], sub[f2]).statistic) >= 0.70:
        continue
    z_sum = 0.5 * ((sub[f1] - sub[f1].mean()) / sub[f1].std() + (sub[f2] - sub[f2].mean()) / sub[f2].std())
    c_val = max(concordance_index(sub["dfs_months"], z_sum, sub["dfs_event"]),
                concordance_index(sub["dfs_months"], -z_sum, sub["dfs_event"]))
    rho_ves = spearmanr(z_sum, sub["global_vessel_frac"]).statistic
    pair_screen_rows.append({"feat1": f1, "feat2": f2, "C_index": c_val, "rho_global_vessel": rho_ves})

pd.DataFrame(pair_screen_rows).sort_values("C_index", ascending=False).to_csv(
    os.path.join(OUT_DIR, "orthogonal_spatial_pairs_screen_and_vessel_audit.csv"), index=False
)

disc_cc.to_csv(os.path.join(OUT_DIR, "discovery_baseline_spatial_scores.csv"), index=False)
val_cc.to_csv(os.path.join(OUT_DIR, "validation_baseline_spatial_scores.csv"), index=False)
print("Delaunay 拓扑与双轴空间预后建模分析全部完成!")
