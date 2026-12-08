#!/usr/bin/env Rscript

# ============================================================
# 04_eval_he_survival_tcga_and_posttx.R
# 常规 H&E 模型最终无插补完整病例评估 (全部采用固定等权合成，零结局拟合参数):
#   1) H&E-only 模型 = 50% 虚拟邻域分支 + 50% 单细胞浸润分支 (3 指标等权)
#   2) Clinical-H&E 模型 = 四等分权重 (虚拟邻域 + 单细胞浸润 + 序数 HER2 IHC + 取反序数 cT 分期)
# 检验内容:
#   - 18-plex 金标准一致性 (n = 47) 与 aSMA 独立性审计
#   - 三重队列敏感性 (QC 通过 n = 50/47; 全部基线 n = 52/49; 单扫描仪 n = 46/43)
#   - 1,000 次分层 Bootstrap CI + 10,000 次精确置换检验 + 12 个月 IPCW timeROC AUC
#   - 2^4 = 16 精确 Shapley 组件分解 (虚拟 CN + 3 个单细胞指标)
#   - R survival::coxph (Efron ties) + LRT + cox.zph 比例风险检验
#   - 外部 24 中心 TCGA-BLCA 零样本泛化验证 (n = 78/79; 校正 III-IV 期、年龄、性别)
#   - 本院治疗后纵向重塑追踪 (n = 32 已注释切片; n = 27 唯一配对患者)
# 对应论文: Results 7, Fig. 7b–i, Supplementary Fig. 9b–e
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  library(pROC)
  library(dplyr)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
vcn_csv   <- "results/07_HE_Pathology/02_uni2h_virtual_cn/all_slides_virtual_cn_scores.csv"
sc_csv    <- "results/07_HE_Pathology/03_cellvit_singlecell/all_slides_cellvit_3metrics.csv"
clin_csv  <- "data/HE_WSI/hospital_baseline_clinical_52slides.csv"
gt18_csv  <- "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
tcga_csv  <- "data/Public_Cohorts/TCGA_BLCA_WSI_79slides_clinical.csv"
post_csv  <- "data/HE_WSI/hospital_posttx_34slides_metadata.csv"
out_dir   <- "results/07_HE_Pathology/04_final_evaluation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_boot <- 1000
n_perm <- 10000

# -----------------------------
# 1. 合并双分支输出并在发现队列冻结标准化参数 (严格完整病例，不做插补)
# -----------------------------
vcn_df  <- read.csv(vcn_csv,  stringsAsFactors = FALSE)
sc_df   <- read.csv(sc_csv,   stringsAsFactors = FALSE)
clin_df <- read.csv(clin_csv, stringsAsFactors = FALSE)

base_df <- clin_df %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-split), by = "slide_id") %>%
  mutate(
    is_CR      = as.integer(outcome == "CR"),
    neg_cT_ord = -cT_stage_ord
  )

# 用发现队列 (QC 通过，无条纹伪影) 计算单细胞 3 指标与临床序数变量的均值/标准差
disc_ref <- base_df %>% filter(cohort == "Discovery", qc_pass == 1)

z_by_ref <- function(x, ref_vec) {
  (x - mean(ref_vec, na.rm = TRUE)) / sd(ref_vec, na.rm = TRUE)
}

build_he_models <- function(df_in, ref_df) {
  df_in %>%
    mutate(
      z_vcn   = z_by_ref(virtual_cn_score,        ref_df$virtual_cn_score),
      z_core  = z_by_ref(core_lymph_proximity,    ref_df$core_lymph_proximity),
      z_noex  = z_by_ref(non_excluded_tumor_frac, ref_df$non_excluded_tumor_frac),
      z_clust = z_by_ref(dense_lymph_cluster_frac, ref_df$dense_lymph_cluster_frac),
      # 单细胞分支 = 3 个指标等权平均
      singlecell_branch = (z_core + z_noex + z_clust) / 3,
      # H&E-only 模型 = 50% 虚拟邻域 + 50% 单细胞浸润
      HE_only_score = 0.50 * z_vcn + 0.50 * singlecell_branch,
      # Clinical-H&E 模型 = 四等分权重 (虚拟邻域 + 单细胞 + HER2 IHC + 取反 cT 分期)
      z_her2 = if ("her2_ihc_ord" %in% names(df_in)) z_by_ref(her2_ihc_ord, ref_df$her2_ihc_ord) else NA_real_,
      z_ct   = if ("neg_cT_ord"   %in% names(df_in)) z_by_ref(neg_cT_ord,   ref_df$neg_cT_ord)   else NA_real_,
      Clinical_HE_score = 0.25 * z_vcn + 0.25 * singlecell_branch + 0.25 * z_her2 + 0.25 * z_ct,
      Clinical_only     = 0.50 * z_her2 + 0.50 * z_ct
    )
}

base_eval <- build_he_models(base_df, disc_ref)

# -----------------------------
# 2. 18-plex 金标准一致性 (n = 47 完整 18-plex 质控切片) 与 aSMA 独立性审计
# -----------------------------
gt18 <- read.csv(gt18_csv, stringsAsFactors = FALSE)
gt_m <- base_eval %>%
  filter(qc_pass == 1, complete_18plex == 1) %>%
  inner_join(gt18 %>% select(slide_id, gt_composite_8feat, gt_composite_12feat, CN4_aSMA_share),
             by = "slide_id")

cat(sprintf("=== H&E vs 18-plex 金标准一致性 (n = %d) ===\n", nrow(gt_m)))
c8  <- cor.test(gt_m$HE_only_score, gt_m$gt_composite_8feat,  method = "spearman", exact = FALSE)
c12 <- cor.test(gt_m$HE_only_score, gt_m$gt_composite_12feat, method = "spearman", exact = FALSE)
csma <- cor.test(gt_m$HE_only_score, gt_m$CN4_aSMA_share,     method = "spearman", exact = FALSE)
cat(sprintf("  8-feature composite  rho = %.3f, P = %.4g\n", c8$estimate,   c8$p.value))
cat(sprintf("  12-feature composite rho = %.3f, P = %.4g\n", c12$estimate,  c12$p.value))
cat(sprintf("  aSMA share audit     rho = %.3f, P = %.4g\n", csma$estimate, csma$p.value))

# -----------------------------
# 3. 分层 Bootstrap 95% CI + 10,000 次精确置换检验 + 12 个月 IPCW timeROC
# -----------------------------
eval_auroc_boot_perm <- function(y, score, label) {
  ok <- complete.cases(y, score)
  y <- y[ok]; score <- score[ok]
  auc_obs <- as.numeric(pROC::auc(y, score, direction = "<", quiet = TRUE))

  # 1,000 次分层 bootstrap
  idx1 <- which(y == 1); idx0 <- which(y == 0)
  boot_vals <- replicate(n_boot, {
    b_idx <- c(sample(idx1, length(idx1), TRUE), sample(idx0, length(idx0), TRUE))
    as.numeric(pROC::auc(y[b_idx], score[b_idx], direction = "<", quiet = TRUE))
  })
  # 10,000 次精确置换 P 值
  perm_vals <- replicate(n_perm, {
    as.numeric(pROC::auc(sample(y), score, direction = "<", quiet = TRUE))
  })
  p_perm <- (sum(abs(perm_vals - 0.5) >= abs(auc_obs - 0.5)) + 1) / (n_perm + 1)

  data.frame(
    analysis = label, n = length(y), n_CR = sum(y == 1),
    AUROC = auc_obs,
    ci_low = unname(quantile(boot_vals, 0.025)),
    ci_high = unname(quantile(boot_vals, 0.975)),
    p_perm = p_perm, stringsAsFactors = FALSE
  )
}

# 三重敏感性队列评估: QC 通过 (n=50/47), 全部基线 (n=52/49), 单一现代扫描仪 (n=46/43)
sens_sets <- list(
  QC_filtered    = base_eval %>% filter(qc_pass == 1),
  All_baseline   = base_eval,
  Single_scanner = base_eval %>% filter(single_scanner == 1)
)
auc_rows <- list()
for (sn in names(sens_sets)) {
  sub <- sens_sets[[sn]]
  auc_rows[[paste0(sn, "_HE_all")]]     <- eval_auroc_boot_perm(sub$is_CR, sub$HE_only_score,     paste0(sn, " | H&E-only (All)"))
  auc_rows[[paste0(sn, "_ClinHE_all")]] <- eval_auroc_boot_perm(sub$is_CR, sub$Clinical_HE_score, paste0(sn, " | Clinical-H&E (All)"))
  sub2p <- sub %>% filter(her2_ihc == "2+")
  auc_rows[[paste0(sn, "_HE_2p")]]      <- eval_auroc_boot_perm(sub2p$is_CR, sub2p$HE_only_score,     paste0(sn, " | H&E-only (HER2 2+)"))
  auc_rows[[paste0(sn, "_ClinHE_2p")]]  <- eval_auroc_boot_perm(sub2p$is_CR, sub2p$Clinical_HE_score, paste0(sn, " | Clinical-H&E (HER2 2+)"))
}
auc_summary <- do.call(rbind, auc_rows)
write.csv(auc_summary, file.path(out_dir, "hospital_HE_CR_AUROC_sensitivity.csv"), row.names = FALSE)
print(auc_summary)

# 发现队列 DFS 生存分析 (n = 29, 10 事件): Efron Cox, LRT, Schoenfeld 检验与 12 个月 IPCW AUC
dfs29 <- base_eval %>% filter(cohort == "Discovery", !is.na(dfs_months), !is.na(dfs_event))
cox_he   <- coxph(Surv(dfs_months, dfs_event) ~ HE_only_score, data = dfs29, ties = "efron")
cox_clin <- coxph(Surv(dfs_months, dfs_event) ~ her2_ihc_ord + is_cT2, data = dfs29, ties = "efron")
cox_both <- coxph(Surv(dfs_months, dfs_event) ~ HE_only_score + her2_ihc_ord + is_cT2, data = dfs29, ties = "efron")
lrt_add  <- anova(cox_clin, cox_both, test = "LRT")
zph_chk  <- cox.zph(cox_both)

cat("\n=== 发现队列 DFS (n = 29, 10 事件) Efron Cox & LRT 增量检验 ===\n")
print(summary(cox_he)$coefficients)
print(summary(cox_both)$coefficients)
print(lrt_add)
print(zph_chk)

# 12 个月 IPCW 时间依赖 ROC AUC (复发风险取 -HE_only_score)
troc12 <- timeROC(T = dfs29$dfs_months, delta = dfs29$dfs_event,
                  marker = -dfs29$HE_only_score, cause = 1, times = 12, iid = TRUE)
cat(sprintf("12-month IPCW time-dependent AUC (H&E-only) = %.3f (SE = %.3f)\n",
            troc12$AUC[2], troc12$inference$vect_sd_1[2]))

# -----------------------------
# 4. 精确 2^4 = 16 Shapley 组件分解 (4 个 H&E-only 组件: 虚拟 CN + 3 单细胞指标)
# -----------------------------
comp4 <- c("z_vcn", "z_core", "z_noex", "z_clust")
qc50  <- sens_sets$QC_filtered
sub_cidx <- numeric(16)
sub_auc  <- numeric(16)
for (m in 1:15) {
  use <- comp4[as.logical(intToBits(m)[1:4])]
  s_d <- rowMeans(dfs29[, use, drop = FALSE])
  sub_cidx[m + 1] <- concordance(Surv(dfs29$dfs_months, dfs29$dfs_event) ~ s_d)$concordance
  s_a <- rowMeans(qc50[, use, drop = FALSE])
  sub_auc[m + 1]  <- as.numeric(pROC::auc(qc50$is_CR, s_a, direction = "<", quiet = TRUE))
}
sub_cidx[1] <- 0.5; sub_auc[1] <- 0.5

shap4 <- data.frame(component = comp4, shap_dCidx = 0, shap_dAUROC = 0)
for (j in 1:4) {
  bit <- 2^(j - 1)
  for (m in 0:15) {
    if (bitwAnd(m, bit) != 0) next
    k <- sum(as.integer(intToBits(m)[1:4]))
    w <- factorial(k) * factorial(4 - k - 1) / factorial(4)
    shap4$shap_dCidx[j]  <- shap4$shap_dCidx[j]  + w * (sub_cidx[m + bit + 1] - sub_cidx[m + 1])
    shap4$shap_dAUROC[j] <- shap4$shap_dAUROC[j] + w * (sub_auc[m + bit + 1]  - sub_auc[m + 1])
  }
}
write.csv(shap4, file.path(out_dir, "exact_shapley_4HE_components_2to4.csv"), row.names = FALSE)

# -----------------------------
# 5. 外部 24 中心 TCGA-BLCA 零样本泛化验证 (n = 78 复合评分; n = 79 虚拟 CN)
# -----------------------------
tcga_clin <- read.csv(tcga_csv, stringsAsFactors = FALSE)
tcga_eval <- tcga_clin %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-split), by = "slide_id") %>%
  build_he_models(disc_ref)

cat("\n=== 外部 TCGA-BLCA 零样本验证 (多因素 Cox 校正 Stage III-IV, 年龄, 性别) ===\n")
tcga_rows <- list()
for (ep in list(c("DFS", "dfs_months", "dfs_event"),
                c("PFS", "pfs_months", "pfs_event"),
                c("OS",  "os_months",  "os_event"))) {
  for (mod in c("HE_only_score", "z_vcn")) {
    sub <- tcga_eval %>% filter(!is.na(.data[[ep[2]]]), !is.na(.data[[ep[3]]]), !is.na(.data[[mod]]))
    f_uni <- as.formula(paste0("Surv(", ep[2], ", ", ep[3], ") ~ ", mod))
    f_mv  <- as.formula(paste0("Surv(", ep[2], ", ", ep[3], ") ~ ", mod, " + stage_III_IV + age + sex"))
    c_u <- summary(coxph(f_uni, data = sub, ties = "efron"))$coefficients[mod, ]
    c_m <- summary(coxph(f_mv,  data = sub, ties = "efron"))$coefficients[mod, ]
    tcga_rows[[paste0(ep[1], "_", mod)]] <- data.frame(
      endpoint = ep[1], model = mod, n = nrow(sub), events = sum(sub[[ep[3]]]),
      uni_HR = exp(c_u["coef"]), uni_P = c_u["Pr(>|z|)"],
      mv_HR  = exp(c_m["coef"]), mv_P  = c_m["Pr(>|z|)"]
    )
  }
}
tcga_summary <- do.call(rbind, tcga_rows)
write.csv(tcga_summary, file.path(out_dir, "TCGA_BLCA_zeroshot_survival_79slides.csv"), row.names = FALSE)
print(tcga_summary)

# -----------------------------
# 6. 治疗后纵向重塑监测 (n = 32 已注释切片; n = 27 唯一配对患者: 17 CR vs 10 non-CR)
# -----------------------------
post_meta <- read.csv(post_csv, stringsAsFactors = FALSE) %>%
  filter(annotated == 1)  # 剔除 P47 两张未注释重复片，保留 n = 32 (20 CR, 12 non-CR)

post_eval <- post_meta %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-split), by = "slide_id") %>%
  build_he_models(disc_ref)

# 横断面治疗后区分 CR vs non-CR (Mann-Whitney U)
cat("\n=== 治疗后横断面虚拟 CN1 (HER2+ 肿瘤领地) 清除监测 (n = 32) ===\n")
cat("  Post-tx vCN1 (CR vs non-CR) Mann-Whitney P =",
    wilcox.test(vCN1 ~ outcome, data = post_eval)$p.value, "\n")

# 唯一配对治疗前-治疗后变化 (n = 27: 17 CR, 10 non-CR)
pair_df <- base_eval %>%
  select(patient_id, outcome, pre_vCN1 = vCN1, pre_HE = HE_only_score, pre_clust = dense_lymph_cluster_frac) %>%
  inner_join(
    post_eval %>% group_by(patient_id) %>% slice(1) %>% ungroup() %>%
      select(patient_id, post_vCN1 = vCN1, post_HE = HE_only_score, post_clust = dense_lymph_cluster_frac),
    by = "patient_id"
  ) %>%
  mutate(delta_vCN1 = post_vCN1 - pre_vCN1, delta_HE = post_HE - pre_HE)

for (og in c("CR", "non-CR")) {
  sub <- pair_df %>% filter(outcome == og)
  cat(sprintf("  配对 %s (n = %d): vCN1 治疗前后配对 Wilcoxon P = %.4g, 中位变化 = %.4f\n",
              og, nrow(sub), wilcox.test(sub$post_vCN1, sub$pre_vCN1, paired = TRUE)$p.value, median(sub$delta_vCN1)))
}
cat("  组间 Delta vCN1 (CR vs non-CR) Mann-Whitney P =",
    wilcox.test(delta_vCN1 ~ outcome, data = pair_df)$p.value, "\n")

write.csv(pair_df, file.path(out_dir, "hospital_paired_posttx_remodeling_27pts.csv"), row.names = FALSE)
cat("常规 H&E 模型完整病例评估、TCGA 零样本验证及治疗后重塑分析全部完成!\n")
