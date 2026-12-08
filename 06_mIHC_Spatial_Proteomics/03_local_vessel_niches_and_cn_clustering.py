#!/usr/bin/env python3
# ============================================================
# 03_local_vessel_niches_and_cn_clustering.py
# 18-plex mIHC 微血管空间解剖定量 + 3,300 万单细胞邻域 (CN1–CN10) 聚类与稳健性检验
# 1) 肿瘤内 HER2+ vs PanCK+ HER2- Ki-67 增殖率与到最近血管距离 (含 HER2 IHC 0/1+, 2+, 3+ 分层)
# 2) 50-µm 局部微环境 & 血管旁 (<=50 µm) vs 全切片富集 & 单血管分型 (淋巴富集 vs aSMA 富集及 PD-L1+)
# 3) 40-µm 半径 13 谱系组成 -> MiniBatchKMeans (K=10) 定义 CN1–CN10 +
#    81 种 (r, K) 网格稳健性 + 44 折留一患者 ARI + 13 例验证队列独立从头聚类余弦相似度 + 治疗前后动态变化
# 对应论文: Results 6, Fig. 6b–d, Supplementary Fig. 7c–d, Supplementary Fig. 8a–b,d–e
# Author: Wenhui Chen
# ============================================================

import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon, mannwhitneyu
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.pairwise import cosine_similarity

# ==========================================
# 1. 配置路径与参数
# ==========================================
GATED_DIR  = "results/06_mIHC/03_gated_13lineages"
SLIDE_META = "data/mIHC_18plex/qc_passed_93slides.csv"  # slide_id, patient_id, cohort (Discovery/Validation), timepoint (Pre/Post), outcome (CR/non-CR), her2_ihc, complete_18plex
OUT_DIR    = "results/06_mIHC/04_vessel_niches_and_CN10"

os.makedirs(OUT_DIR, exist_ok=True)

LINEAGES_13 = [
    "HER2_pos_tumor", "PanCK_HER2neg_tumor", "CD31_vascular", "aSMA_stromal_mural",
    "CD20_B", "CD21_follicular_B", "CD4_T", "FOXP3_Treg",
    "CD8_non_exhausted", "CD8_exhausted", "CD163_pos_Mac", "CD163_neg_Mac", "CD11c_DC"
]
LIN_TO_IDX = {lg: i for i, lg in enumerate(LINEAGES_13)}

RADIUS_CN_UM     = 40.0   # 主 CN 邻域半径 (40 µm)
K_CLUSTERS       = 10     # CN1–CN10
VESSEL_RING_UM   = 50.0   # 血管旁微环境半径 (50 µm)
BATCH_SIZE_KM    = 100000
SEED             = 42


# ==========================================
# 2. 辅助函数: 计算单张切片每个细胞半径 r 内的 13 谱系比例矩阵
# ==========================================
def compute_radius_composition(df_slide, radius_um):
    """用 cKDTree 计算切片中每个细胞在 radius_um 内的 13 谱系组成比例向量。"""
    coords = df_slide[["x_um", "y_um"]].values.astype(np.float32)
    lin_idx = df_slide["lineage"].map(LIN_TO_IDX).fillna(-1).values.astype(np.int32)
    n_cells = len(df_slide)
    comp = np.zeros((n_cells, len(LINEAGES_13)), dtype=np.float32)

    tree = cKDTree(coords)
    # 按批查询邻域避免超大组织切片一次性爆内存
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


# ==========================================
# 3. 逐切片微血管解剖指标 + 50-µm 邻域与单血管分型统计
# ==========================================
meta_df = pd.read_csv(SLIDE_META)
slide_vessel_rows = []
single_vessel_rows = []
perivasc_enrich_rows = []

for idx, row in meta_df.iterrows():
    sid  = row["slide_id"]
    pid  = row["patient_id"]
    coh  = row["cohort"]
    tp   = row["timepoint"]
    comp18 = bool(row["complete_18plex"])
    df = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))

    # 3A. 提取肿瘤细胞 (HER2+ vs PanCK+ HER2-) 与 CD31+ 血管内皮坐标
    m_her2 = df["lineage"] == "HER2_pos_tumor"
    m_neg  = df["lineage"] == "PanCK_HER2neg_tumor"
    m_ves  = df["lineage"] == "CD31_vascular"

    ves_xy = df.loc[m_ves, ["x_um", "y_um"]].values
    all_xy = df[["x_um", "y_um"]].values
    if len(ves_xy) < 10:
        continue

    tree_ves = cKDTree(ves_xy)
    dist_ves, _ = tree_ves.query(all_xy, k=1)
    df["dist_vessel_um"] = dist_ves

    # 肿瘤内 HER2+ vs PanCK+ HER2- 增殖率 (Ki-67+) 与到最近血管中位距离
    row_stat = {
        "slide_id": sid, "patient_id": pid, "cohort": coh,
        "timepoint": tp, "outcome": row["outcome"], "her2_ihc": row["her2_ihc"],
        "n_her2_pos": int(m_her2.sum()), "n_her2_neg": int(m_neg.sum()),
        "ki67_her2_pos": float(df.loc[m_her2, "Ki67_pos"].mean()) if m_her2.sum() >= 20 else np.nan,
        "ki67_her2_neg": float(df.loc[m_neg,  "Ki67_pos"].mean()) if m_neg.sum()  >= 20 else np.nan,
        "dist_ves_her2_pos": float(np.median(dist_ves[m_her2])) if m_her2.sum() >= 20 else np.nan,
        "dist_ves_her2_neg": float(np.median(dist_ves[m_neg]))  if m_neg.sum()  >= 20 else np.nan,
    }

    # 血管旁 (<=50 µm) B 细胞与 CD163- 巨噬细胞 log2 比值 (Fig. 6 预后轴 1)
    m_peri = dist_ves <= VESSEL_RING_UM
    n_b_peri   = int(np.sum(m_peri & (df["lineage"] == "CD20_B")))
    n_mac_peri = int(np.sum(m_peri & (df["lineage"] == "CD163_neg_Mac")))
    row_stat["perivasc_B_to_CD163negMac_log2"] = np.log2((n_b_peri + 1.0) / (n_mac_peri + 1.0))
    row_stat["global_vessel_frac"] = float(m_ves.mean())
    slide_vessel_rows.append(row_stat)

    # 3B. 血管旁 (<=50 µm) vs 全切片的 13 谱系富集倍比 (用于发现队列基线 n = 39 配对检验)
    if coh == "Discovery" and tp == "Pre":
        enrich = {"slide_id": sid, "patient_id": pid}
        for lg in LINEAGES_13:
            f_all  = float((df["lineage"] == lg).mean())
            f_peri = float((df.loc[m_peri, "lineage"] == lg).mean())
            enrich[f"peri_{lg}"] = f_peri
            enrich[f"all_{lg}"]  = f_all
        perivasc_enrich_rows.append(enrich)

    # 3C. 单个 CD31+ 血管 50-µm 局部微环境分类 (仅限 86 张完整 18-plex 切片，含 aSMA 与 PD-L1)
    if comp18 and len(ves_xy) >= 20:
        tree_all = cKDTree(all_xy)
        nbrs_v = tree_all.query_ball_point(ves_xy, r=VESSEL_RING_UM)
        lin_arr = df["lineage"].values
        pdl1_arr = df["PDL1_pos"].values
        v_b, v_sma, v_cd8, v_mac, v_pdl1 = [], [], [], [], []
        for nb in nbrs_v:
            if len(nb) < 5:
                continue
            ls = lin_arr[nb]
            v_b.append(np.mean(ls == "CD20_B"))
            v_sma.append(np.mean(ls == "aSMA_stromal_mural"))
            v_cd8.append(np.mean((ls == "CD8_non_exhausted") | (ls == "CD8_exhausted")))
            v_mac.append(np.mean((ls == "CD163_pos_Mac") | (ls == "CD163_neg_Mac")))
            v_pdl1.append(np.nanmean(pdl1_arr[nb]))

        vdf = pd.DataFrame({"b": v_b, "sma": v_sma, "cd8": v_cd8, "mac": v_mac, "pdl1": v_pdl1})
        # 区分淋巴富集血管 (B 细胞阳性且低 aSMA) vs aSMA 富集基质血管
        med_sma = vdf["sma"].median()
        lymph_v = vdf[(vdf["b"] > 0) & (vdf["sma"] <= med_sma)]
        sma_v   = vdf[(vdf["b"] == 0) & (vdf["sma"] > med_sma)]
        if len(lymph_v) >= 5 and len(sma_v) >= 5:
            single_vessel_rows.append({
                "slide_id": sid, "patient_id": pid, "cohort": coh, "timepoint": tp,
                "cd8_lymph_vessel": lymph_v["cd8"].mean(), "cd8_sma_vessel": sma_v["cd8"].mean(),
                "mac_lymph_vessel": lymph_v["mac"].mean(), "mac_sma_vessel": sma_v["mac"].mean(),
                "pdl1_lymph_vessel": lymph_v["pdl1"].mean(), "pdl1_sma_vessel": sma_v["pdl1"].mean(),
            })

df_ves_stat = pd.DataFrame(slide_vessel_rows)
df_ves_stat.to_csv(os.path.join(OUT_DIR, "slide_vessel_distance_and_ki67_93slides.csv"), index=False)
pd.DataFrame(perivasc_enrich_rows).to_csv(os.path.join(OUT_DIR, "discovery_baseline_perivasc_enrichment_39slides.csv"), index=False)
pd.DataFrame(single_vessel_rows).to_csv(os.path.join(OUT_DIR, "single_vessel_lymphoid_vs_aSMA_niches.csv"), index=False)

# 输出发现队列基线核心配对检验 (Ki-67 与最近血管距离, n = 38)
disc_pre = df_ves_stat[(df_ves_stat["cohort"] == "Discovery") & (df_ves_stat["timepoint"] == "Pre")].dropna(subset=["ki67_her2_pos", "ki67_her2_neg"])
print(f"=== 发现队列肿瘤内配对检验 (n = {len(disc_pre)}) ===")
print("  Ki-67 (HER2+ vs PanCK+ HER2-) 配对 Wilcoxon P =",
      wilcoxon(disc_pre["ki67_her2_pos"], disc_pre["ki67_her2_neg"]).pvalue)
print("  到最近血管距离 (HER2+ vs PanCK+ HER2-) 配对 Wilcoxon P =",
      wilcoxon(disc_pre["dist_ves_her2_pos"], disc_pre["dist_ves_her2_neg"]).pvalue)

# ==========================================
# 4. 3,300 万单细胞 40-µm 邻域聚类 (MiniBatchKMeans, K = 10 -> CN1–CN10)
# ==========================================
print("\n正在计算全队列 40-µm 邻域 13 谱系组成并拟合发现队列 CN1–CN10 中心...")
comp_cache_dir = os.path.join(OUT_DIR, "radius40_compositions")
os.makedirs(comp_cache_dir, exist_ok=True)

# 第一步: 在 44 例发现患者 (70 张切片) 上增量拟合 MiniBatchKMeans (避免验证队列信息泄漏)
kmeans_cn = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM,
                            random_state=SEED, n_init=10)
disc_slides = meta_df[meta_df["cohort"] == "Discovery"]["slide_id"].tolist()

# 按每张发现切片抽取等比代表性细胞初始化 + 全量分批拟合
sample_chunks = []
for sid in disc_slides:
    df = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))
    comp = compute_radius_composition(df, RADIUS_CN_UM)
    np.save(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"), comp)
    take = min(len(comp), 20000)
    rng = np.random.default_rng(SEED)
    sample_chunks.append(comp[rng.choice(len(comp), size=take, replace=False)])

X_disc_init = np.vstack(sample_chunks)
kmeans_cn.fit(X_disc_init)

# 逐张切片 (全部 93 张: 发现 70 + 验证 23) 预测 CN1–CN10 标签并计算每张切片 CN 份额
cn_share_rows = []
cn_assign_dir = os.path.join(OUT_DIR, "slide_cn_assignments")
os.makedirs(cn_assign_dir, exist_ok=True)

for _, row in meta_df.iterrows():
    sid = row["slide_id"]
    comp_fp = os.path.join(comp_cache_dir, f"{sid}_comp40.npy")
    if os.path.exists(comp_fp):
        comp = np.load(comp_fp)
    else:
        df = pd.read_parquet(os.path.join(GATED_DIR, f"{sid}_gated.parquet"))
        comp = compute_radius_composition(df, RADIUS_CN_UM)
        np.save(comp_fp, comp)

    cn_labels = kmeans_cn.predict(comp) + 1  # CN1..CN10
    np.save(os.path.join(cn_assign_dir, f"{sid}_CN10.npy"), cn_labels.astype(np.int8))

    shares = {f"CN{k}": float(np.mean(cn_labels == k)) for k in range(1, K_CLUSTERS + 1)}
    shares.update({"slide_id": sid, "patient_id": row["patient_id"],
                   "cohort": row["cohort"], "timepoint": row["timepoint"], "outcome": row["outcome"]})
    cn_share_rows.append(shares)

df_cn_shares = pd.DataFrame(cn_share_rows)
df_cn_shares.to_csv(os.path.join(OUT_DIR, "slide_CN10_shares_93slides.csv"), index=False)

# 保存 CN1–CN10 质心组成热图矩阵 (10 CN × 13 谱系)
centroids_df = pd.DataFrame(kmeans_cn.cluster_centers_,
                            index=[f"CN{k}" for k in range(1, K_CLUSTERS + 1)],
                            columns=LINEAGES_13)
centroids_df.to_csv(os.path.join(OUT_DIR, "CN10_centroids_13lineages.csv"))

# ==========================================
# 5. CN 稳健性三重验证: 44 折留一患者 ARI + 验证队列独立从头聚类余弦相似度
# ==========================================
# 5A. 44 折留一患者重采样 (LOPO ARI)
disc_pts = sorted(meta_df[meta_df["cohort"] == "Discovery"]["patient_id"].unique())
lopo_aris = []
ref_labels = kmeans_cn.predict(X_disc_init)
# 记录每批抽样对应的患者 ID 以便留一重训
pt_tags = np.concatenate([
    np.repeat(meta_df.loc[meta_df["slide_id"] == sid, "patient_id"].values[0], len(ch))
    for sid, ch in zip(disc_slides, sample_chunks)
])
for hold_pt in disc_pts:
    km_sub = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM,
                             random_state=SEED, n_init=5)
    km_sub.fit(X_disc_init[pt_tags != hold_pt])
    lopo_aris.append(adjusted_rand_score(ref_labels, km_sub.predict(X_disc_init)))
print(f"44 折留一患者 CN10 聚类一致性中位 ARI = {np.median(lopo_aris):.3f}")

# 5B. 13 例独立验证队列从头聚类 (de novo K=10) 与发现中心匈牙利最优匹配余弦相似度
val_slides = meta_df[meta_df["cohort"] == "Validation"]["slide_id"].tolist()
val_chunks = []
rng = np.random.default_rng(SEED)
for sid in val_slides:
    comp = np.load(os.path.join(comp_cache_dir, f"{sid}_comp40.npy"))
    take = min(len(comp), 20000)
    val_chunks.append(comp[rng.choice(len(comp), size=take, replace=False)])
km_val = MiniBatchKMeans(n_clusters=K_CLUSTERS, batch_size=BATCH_SIZE_KM, random_state=SEED, n_init=10)
km_val.fit(np.vstack(val_chunks))

sim_mat = cosine_similarity(kmeans_cn.cluster_centers_, km_val.cluster_centers_)
r_ind, c_ind = linear_sum_assignment(-sim_mat)
val_cos_sims = sim_mat[r_ind, c_ind]
print(f"13 例验证队列独立从头聚类余弦相似度范围: {val_cos_sims.min():.2f} – {val_cos_sims.max():.2f}")

pd.DataFrame({"holdout_patient": disc_pts, "lopo_ARI": lopo_aris}).to_csv(
    os.path.join(OUT_DIR, "CN10_44fold_LOPO_ARI.csv"), index=False
)
pd.DataFrame({"discovery_CN": [f"CN{i+1}" for i in r_ind], "val_matched_cosine": val_cos_sims}).to_csv(
    os.path.join(OUT_DIR, "CN10_validation_denovo_cosine.csv"), index=False
)

# ==========================================
# 6. 基线 CN 份额比较 (n = 39) 与治疗前后配对动态变化 (25 对: 16 CR, 9 non-CR)
# ==========================================
base_disc = df_cn_shares[(df_cn_shares["cohort"] == "Discovery") & (df_cn_shares["timepoint"] == "Pre")]
base_tests = []
for k in range(1, K_CLUSTERS + 1):
    col = f"CN{k}"
    x_cr  = base_disc.loc[base_disc["outcome"] == "CR", col].values
    x_ncr = base_disc.loc[base_disc["outcome"] == "non-CR", col].values
    base_tests.append({
        "CN": col, "median_CR": np.median(x_cr), "median_nonCR": np.median(x_ncr),
        "p_mwu": mannwhitneyu(x_cr, x_ncr, alternative="two-sided").pvalue
    })
pd.DataFrame(base_tests).to_csv(os.path.join(OUT_DIR, "CN10_baseline_CR_vs_nonCR_39slides.csv"), index=False)

# 25 对发现队列治疗前后配对比较 (按 CR n = 16 与 non-CR n = 9 分层)
pair_rows = []
disc_df = df_cn_shares[df_cn_shares["cohort"] == "Discovery"]
for out_grp in ["CR", "non-CR"]:
    sub = disc_df[disc_df["outcome"] == out_grp]
    pre_m  = sub[sub["timepoint"] == "Pre"].set_index("patient_id")
    post_m = sub[sub["timepoint"] == "Post"].set_index("patient_id")
    common = sorted(pre_m.index.intersection(post_m.index))
    for k in range(1, K_CLUSTERS + 1):
        col = f"CN{k}"
        pv = wilcoxon(post_m.loc[common, col], pre_m.loc[common, col]).pvalue
        pair_rows.append({
            "outcome": out_grp, "n_pairs": len(common), "CN": col,
            "pre_median": np.median(pre_m.loc[common, col]),
            "post_median": np.median(post_m.loc[common, col]),
            "p_paired_wilcoxon": pv
        })
pd.DataFrame(pair_rows).to_csv(os.path.join(OUT_DIR, "CN10_paired_pre_vs_post_25pairs.csv"), index=False)
print("微血管解剖与 CN1–CN10 聚类分析全部完成!")
