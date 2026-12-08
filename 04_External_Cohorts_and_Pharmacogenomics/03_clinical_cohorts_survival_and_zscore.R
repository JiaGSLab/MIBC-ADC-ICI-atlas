#!/usr/bin/env Rscript

# ============================================================
# 03_clinical_cohorts_survival_and_zscore.R
# 9 个外部临床队列的治疗特异性验证 (免疫治疗 / 仅手术 / 铂类化疗 / 抗 HER2 临床试验)
# 将各队列 IGF1R 轴方向性检验统计量统一转换为双侧标准 Z 值 (正值表示耐药，|Z| = 1.96 对应 alpha = 0.05)
# 对应论文: Results 5, Fig. 4d–h, Supplementary Fig. 5e–g
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
coh_dir    <- "data/Public_Cohorts/Nine_Clinical_Cohorts"
output_dir <- "results/04_External_Cohorts/clinical_specificity"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 统一函数: 由双侧 P 值与耐药方向 (+1 耐药 / -1 敏感) 计算标准 Z 值
p_to_signed_z <- function(p_val, direction_resist) {
  p_clip <- pmax(pmin(p_val, 1 - 1e-15), 1e-300)
  sign(direction_resist) * qnorm(1 - p_clip / 2)
}

z_rows <- list()

# -----------------------------
# 1. IMvigor210 抗 PD-L1 尿路上皮癌队列 (n = 348 OS; n = 298 ORR 多因素校正)
# -----------------------------
imv <- read.csv(file.path(coh_dir, "IMvigor210_clinical_and_scores.csv"), stringsAsFactors = FALSE)
imv$IGF1R_z <- as.numeric(scale(imv$IGF1R))
imv$plast_z <- as.numeric(scale(imv$plasticity))

# 总生存 Cox 模型 (n = 348)
cox_imv_os <- coxph(Surv(os_months, os_event) ~ IGF1R_z, data = imv)
s_imv_os   <- summary(cox_imv_os)$coefficients["IGF1R_z", ]
z_rows[["IMvigor210_OS"]] <- data.frame(
  cohort = "IMvigor210 (anti-PD-L1 OS)", class = "ICI", n = nrow(imv),
  effect = sprintf("HR=%.2f", exp(s_imv_os["coef"])),
  p_value = s_imv_os["Pr(>|z|)"], z_resist = s_imv_os["z"]
)

# 客观缓解渐进多因素 Logistic 回归 (n = 298, 逐步校正 PD-L1 IC, ECOG, Pan-F-TBRS, 免疫表型, TMB)
imv_orr <- imv %>% filter(!is.na(non_responder))
step_formulas <- list(
  Unadjusted   = non_responder ~ IGF1R_z,
  Adj_PDL1     = non_responder ~ IGF1R_z + pdl1_ic,
  Adj_ECOG     = non_responder ~ IGF1R_z + pdl1_ic + ecog,
  Adj_PanFTBRS = non_responder ~ IGF1R_z + pdl1_ic + ecog + pan_f_tbrs,
  Adj_Pheno    = non_responder ~ IGF1R_z + pdl1_ic + ecog + pan_f_tbrs + immune_phenotype,
  Adj_Full_TMB = non_responder ~ IGF1R_z + pdl1_ic + ecog + pan_f_tbrs + immune_phenotype + log_tmb
)
imv_mv_list <- lapply(names(step_formulas), function(nm) {
  fit <- glm(step_formulas[[nm]], data = imv_orr, family = binomial())
  co  <- summary(fit)$coefficients["IGF1R_z", ]
  data.frame(model = nm, n = nobs(fit), OR_per_SD = exp(co["Estimate"]),
             z = co["z value"], p_value = co["Pr(>|z|)"])
})
imv_mv_df <- do.call(rbind, imv_mv_list)
write.csv(imv_mv_df, file.path(output_dir, "IMvigor210_progressive_multivariable_OR.csv"), row.names = FALSE)

z_rows[["IMvigor210_ORR"]] <- data.frame(
  cohort = "IMvigor210 (anti-PD-L1 non-response)", class = "ICI", n = nrow(imv_orr),
  effect = sprintf("OR=%.2f", imv_mv_df$OR_per_SD[1]),
  p_value = imv_mv_df$p_value[1], z_resist = imv_mv_df$z[1]
)

# -----------------------------
# 2. GSE176307 抗 PD-1/PD-L1 尿路上皮癌验证队列 (n = 89)
# -----------------------------
g176 <- read.csv(file.path(coh_dir, "GSE176307_clinical_and_scores.csv"), stringsAsFactors = FALSE)
g176$IGF1R_z <- as.numeric(scale(g176$IGF1R))
cox_g176 <- coxph(Surv(os_months, os_event) ~ IGF1R_z, data = g176)
s_g176   <- summary(cox_g176)$coefficients["IGF1R_z", ]
z_rows[["GSE176307_ICI"]] <- data.frame(
  cohort = "GSE176307 (anti-PD-1/PD-L1 OS)", class = "ICI", n = nrow(g176),
  effect = sprintf("HR=%.2f", exp(s_g176["coef"])),
  p_value = s_g176["Pr(>|z|)"], z_resist = s_g176["z"]
)

# -----------------------------
# 3. TCGA-BLCA 仅手术 vs 铂类化疗交互模型 (n = 194 KM; n = 295 交互 Cox)
# -----------------------------
tcga <- read.csv(file.path(coh_dir, "TCGA_BLCA_surgery_vs_platinum.csv"), stringsAsFactors = FALSE)
tcga_surg <- tcga %>% filter(treatment == "Surgery_only")  # n = 194

# 仅手术队列基线 IGF1R 无预后意义 (KM / Cox)
cox_surg <- coxph(Surv(os_months, os_event) ~ scale(IGF1R), data = tcga_surg)
s_surg   <- summary(cox_surg)$coefficients[1, ]
z_rows[["TCGA_Surgery"]] <- data.frame(
  cohort = "TCGA-BLCA (Surgery alone OS)", class = "Untreated", n = nrow(tcga_surg),
  effect = sprintf("HR=%.2f", exp(s_surg["coef"])),
  p_value = s_surg["Pr(>|z|)"], z_resist = s_surg["z"]
)

# 铂类化疗 vs 仅手术交互 Cox 模型 (n = 193 正随访手术 + n = 102 铂类 = n = 295)
tcga_int <- tcga %>%
  filter(os_months > 0, treatment %in% c("Surgery_only", "Platinum")) %>%
  mutate(
    is_platinum = as.numeric(treatment == "Platinum"),
    plast_z     = as.numeric(scale(plasticity))
  )
cox_int <- coxph(Surv(os_months, os_event) ~ plast_z * is_platinum, data = tcga_int)
cat("\n=== TCGA-BLCA (n =", nrow(tcga_int), ") 可塑性 × 铂类化疗 Cox 交互检验 ===\n")
print(summary(cox_int)$coefficients)

# -----------------------------
# 4. GSE70691 新辅助 ddMVAC 铂类化疗队列 (n = 49)
# -----------------------------
g706 <- read.csv(file.path(coh_dir, "GSE70691_ddMVAC_49.csv"), stringsAsFactors = FALSE)
cox_ddmvac <- coxph(Surv(os_months, os_event) ~ scale(plasticity), data = g706)
s_ddmvac   <- summary(cox_ddmvac)$coefficients[1, ]
z_rows[["GSE70691_ddMVAC"]] <- data.frame(
  cohort = "GSE70691 (Neoadjuvant ddMVAC OS)", class = "Platinum", n = nrow(g706),
  effect = sprintf("HR=%.2f", exp(s_ddmvac["coef"])),
  p_value = s_ddmvac["Pr(>|z|)"], z_resist = s_ddmvac["z"]
)

# -----------------------------
# 5. I-SPY2 抗 HER2 临床试验 (GSE181574: n = 52 T-DM1+P; n = 96 全部 HER2+ 臂)
# -----------------------------
ispy <- read.csv(file.path(coh_dir, "GSE181574_ISPY2_HER2pos.csv"), stringsAsFactors = FALSE)
ispy$IGF1R_z <- as.numeric(scale(ispy$IGF1R))
ispy$ERBB2_z <- as.numeric(scale(ispy$ERBB2))

# 校正 ER/PR 与 ERBB2 的每 SD 残留病变 Logistic 回归
fit_tdm1 <- glm(residual_disease ~ IGF1R_z + hr_status + ERBB2_z,
                data = ispy %>% filter(arm == "TDM1_Pertuzumab"), family = binomial())
fit_all  <- glm(residual_disease ~ IGF1R_z + hr_status + ERBB2_z,
                data = ispy, family = binomial())
c_tdm1   <- summary(fit_tdm1)$coefficients["IGF1R_z", ]
c_all    <- summary(fit_all)$coefficients["IGF1R_z", ]

z_rows[["ISPY2_TDM1"]] <- data.frame(
  cohort = "I-SPY2 GSE181574 (T-DM1 + P residual disease)", class = "Anti-HER2", n = nobs(fit_tdm1),
  effect = sprintf("aOR=%.2f", exp(c_tdm1["Estimate"])),
  p_value = c_tdm1["Pr(>|z|)"], z_resist = c_tdm1["z value"]
)
z_rows[["ISPY2_AllHER2"]] <- data.frame(
  cohort = "I-SPY2 GSE181574 (All HER2+ arms residual disease)", class = "Anti-HER2", n = nobs(fit_all),
  effect = sprintf("aOR=%.2f", exp(c_all["Estimate"])),
  p_value = c_all["Pr(>|z|)"], z_resist = c_all["z value"]
)

# -----------------------------
# 6. transNOAH 随机 III 期 (GSE50948, n = 114)、配对治疗前后 (GSE243375 n = 43; GSE114082 n = 17) 及辅助曲妥珠单抗 RFS (GSE55348, n = 53)
# -----------------------------
noah <- read.csv(file.path(coh_dir, "GSE50948_transNOAH_114.csv"), stringsAsFactors = FALSE)
noah$IGF1R_z <- as.numeric(scale(noah$IGF1R))
fit_noah_h <- glm(residual_disease ~ IGF1R_z, data = noah %>% filter(arm == "Chemo_Trastuzumab"), family = binomial())
c_noah_h   <- summary(fit_noah_h)$coefficients["IGF1R_z", ]
z_rows[["transNOAH_HER2"]] <- data.frame(
  cohort = "transNOAH GSE50948 (Chemo + Trastuzumab)", class = "Anti-HER2", n = nobs(fit_noah_h),
  effect = sprintf("OR=%.2f", exp(c_noah_h["Estimate"])),
  p_value = c_noah_h["Pr(>|z|)"], z_resist = c_noah_h["z value"]
)

# NCT02326974 / GSE243375 (n = 43 对 T-DM1 治疗前后配对活检 IGF1R 上调)
g243 <- read.csv(file.path(coh_dir, "GSE243375_TDM1_43pairs.csv"), stringsAsFactors = FALSE)
wt_243 <- wilcox.test(g243$IGF1R_post, g243$IGF1R_pre, paired = TRUE)
z_rows[["GSE243375_TDM1_paired"]] <- data.frame(
  cohort = "NCT02326974 GSE243375 (Paired T-DM1 induction)", class = "Anti-HER2", n = nrow(g243),
  effect = sprintf("Delta=%.2f", median(g243$IGF1R_post - g243$IGF1R_pre)),
  p_value = wt_243$p.value,
  z_resist = p_to_signed_z(wt_243$p.value, median(g243$IGF1R_post - g243$IGF1R_pre))
)

# GSE114082 (n = 17 对曲妥珠单抗单药术前配对活检)
g114 <- read.csv(file.path(coh_dir, "GSE114082_trastuzumab_17pairs.csv"), stringsAsFactors = FALSE)
wt_114 <- wilcox.test(g114$IGF1R_post, g114$IGF1R_pre, paired = TRUE)
z_rows[["GSE114082_paired"]] <- data.frame(
  cohort = "GSE114082 (Paired preoperative trastuzumab)", class = "Anti-HER2", n = nrow(g114),
  effect = sprintf("Delta=%.2f", median(g114$IGF1R_post - g114$IGF1R_pre)),
  p_value = wt_114$p.value,
  z_resist = p_to_signed_z(wt_114$p.value, median(g114$IGF1R_post - g114$IGF1R_pre))
)

# GSE55348 (n = 53 辅助曲妥珠单抗 RFS)
g553 <- read.csv(file.path(coh_dir, "GSE55348_trastuzumab_RFS_53.csv"), stringsAsFactors = FALSE)
cox_553 <- coxph(Surv(rfs_months, rfs_event) ~ scale(IGF1R), data = g553)
s_553   <- summary(cox_553)$coefficients[1, ]
z_rows[["GSE55348_RFS"]] <- data.frame(
  cohort = "GSE55348 (Adjuvant trastuzumab RFS)", class = "Anti-HER2", n = nrow(g553),
  effect = sprintf("HR=%.2f", exp(s_553["coef"])),
  p_value = s_553["Pr(>|z|)"], z_resist = s_553["z"]
)

# -----------------------------
# 7. 汇总 9 队列标准化 Z 值森林图数据表
# -----------------------------
z_summary <- do.call(rbind, z_rows)
z_summary$sig_alpha05 <- abs(z_summary$z_resist) >= 1.96
write.csv(z_summary, file.path(output_dir, "nine_external_cohorts_Zscore_summary.csv"), row.names = FALSE)
cat("\n=== 9 个外部临床队列统一方向性 Z 值汇总 ===\n")
print(z_summary)
cat("外部临床队列治疗特异性分析全部完成!\n")
