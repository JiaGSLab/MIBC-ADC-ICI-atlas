#!/usr/bin/env python3
# ============================================================
# 01_shapley_18plex_feature_ranking.py
# 18-plex 空间蛋白组特征的精确穷举 Shapley 重要性归因 (2^14 = 16,384 个子集)
# 等权标准化联合评分 (零自由参数)，综合发现队列 DFS ΔC-index 与合并 HER2 IHC 2+ CR ΔAUROC (n = 50 质控切片)
# 自动锁定排名前 12 的空间靶点，供后续常规 H&E 虚拟邻域分支蒸馏使用
# 对应论文: Results 7, Supplementary Fig. 9a
# Author: Wenhui Chen
# ============================================================

import os
import math
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines.utils import concordance_index

# ==========================================
# 1. 配置路径与 14 个候选 18-plex 空间指标 (含预设方向: +1 提示获益, -1 提示不良)
# ==========================================
FEAT_CSV = "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
OUT_DIR  = "results/07_HE_Pathology/01_shapley_ranking"
os.makedirs(OUT_DIR, exist_ok=True)

# 14 个来自 Fig. 6 的空间蛋白组指标: CN1–CN9 拓扑特征、血管旁免疫平衡、HER2-血管共定位、巨噬耗竭 + 3 个全切片谱系对照
FEATURES_14 = [
    ("perivasc_B_to_CD163negMac_log2", +1),
    ("cn7_near_cn1_100um",             +1),
    ("CN1_share",                      +1),
    ("CN2_share",                      +1),
    ("CN3_share",                      +1),
    ("CN4_aSMA_share",                 -1),
    ("CN5_share",                      +1),
    ("CN6_share",                      -1),
    ("CN7_share",                      -1),
    ("CN8_share",                      +1),
    ("CN9_share",                      +1),
    ("bulk_CD20_B_frac",               +1),  # 全切片谱系对照 1
    ("bulk_CD8_T_frac",                +1),  # 全切片谱系对照 2
    ("bulk_CD163_Mac_frac",            -1),  # 全切片谱系对照 3
]

N_FEAT = len(FEATURES_14)
assert N_FEAT == 14


# ==========================================
# 2. 标准化 14 维矩阵 (仅用发现队列均值/标准差，避免验证信息泄漏)
# ==========================================
df = pd.read_csv(FEAT_CSV)  # n = 50 质控通过基线切片 (38 发现 + 12 验证; 27 例 HER2 IHC 2+)
disc_mask = (df["cohort"] == "Discovery").values
dfs_mask  = (disc_mask) & df["dfs_months"].notna().values & df["dfs_event"].notna().values
ihc2_mask = (df["her2_ihc"] == "2+").values

Z = np.zeros((len(df), N_FEAT), dtype=np.float64)
for j, (col, sign) in enumerate(FEATURES_14):
    vals = df[col].values.astype(np.float64)
    mu = np.nanmean(vals[disc_mask])
    sd = np.nanstd(vals[disc_mask]) + 1e-8
    Z[:, j] = sign * (vals - mu) / sd

dfs_t = df.loc[dfs_mask, "dfs_months"].values
dfs_e = df.loc[dfs_mask, "dfs_event"].values
y_2p  = (df.loc[ihc2_mask, "outcome"] == "CR").astype(int).values


# ==========================================
# 3. 穷举评估全部 2^14 = 16,384 个特征子集的 DFS C-index 与 HER2 2+ CR AUROC
# ==========================================
n_subsets = 1 << N_FEAT  # 16,384
val_cidx  = np.full(n_subsets, 0.5, dtype=np.float64)
val_auroc = np.full(n_subsets, 0.5, dtype=np.float64)

print(f"开始穷举评估全部 {n_subsets:,} 个子集 (无拟合参数等权标准化合成)...")
for mask in range(1, n_subsets):
    cols = [j for j in range(N_FEAT) if (mask >> j) & 1]
    score = np.nanmean(Z[:, cols], axis=1)

    # 发现队列 DFS C-index (完整病例，无插补)
    s_dfs = score[dfs_mask]
    ok_d  = ~np.isnan(s_dfs)
    if ok_d.sum() >= 20:
        val_cidx[mask] = concordance_index(dfs_t[ok_d], s_dfs[ok_d], dfs_e[ok_d])

    # 合并队列 HER2 IHC 2+ 患者 CR 判别 AUROC
    s_2p = score[ihc2_mask]
    ok_2 = ~np.isnan(s_2p)
    if ok_2.sum() >= 15 and len(np.unique(y_2p[ok_2])) == 2:
        val_auroc[mask] = roc_auc_score(y_2p[ok_2], s_2p[ok_2])

# 联合价值函数 = 0.5 * (ΔC-index + ΔAUROC)
val_joint = 0.5 * ((val_cidx - 0.5) + (val_auroc - 0.5))


# ==========================================
# 4. 精确计算每个特征的 Shapley 值并选出 Top 12 空间蒸馏靶点
# ==========================================
fact = [math.factorial(k) for k in range(N_FEAT + 1)]
shap_cidx  = np.zeros(N_FEAT, dtype=np.float64)
shap_auroc = np.zeros(N_FEAT, dtype=np.float64)
shap_joint = np.zeros(N_FEAT, dtype=np.float64)

for j in range(N_FEAT):
    bit = 1 << j
    for mask in range(n_subsets):
        if mask & bit:
            continue
        k = bin(mask).count("1")
        w = (fact[k] * fact[N_FEAT - k - 1]) / fact[N_FEAT]
        m_with = mask | bit
        shap_cidx[j]  += w * (val_cidx[m_with]  - val_cidx[mask])
        shap_auroc[j] += w * (val_auroc[m_with] - val_auroc[mask])
        shap_joint[j] += w * (val_joint[m_with] - val_joint[mask])

res_df = pd.DataFrame({
    "feature":        [f[0] for f in FEATURES_14],
    "direction":      [f[1] for f in FEATURES_14],
    "shapley_dCidx":  shap_cidx,
    "shapley_dAUROC": shap_auroc,
    "shapley_joint":  shap_joint,
}).sort_values("shapley_joint", ascending=False).reset_index(drop=True)

res_df["rank"] = np.arange(1, N_FEAT + 1)
res_df["selected_top12_for_HE"] = res_df["rank"] <= 12

res_df.to_csv(os.path.join(OUT_DIR, "exact_shapley_14features_2to14.csv"), index=False)
print("\n=== 精确 Shapley 重要性排名 (Top 12 将作为 H&E 虚拟邻域蒸馏靶点) ===")
print(res_df[["rank", "feature", "shapley_dCidx", "shapley_dAUROC", "shapley_joint", "selected_top12_for_HE"]])
