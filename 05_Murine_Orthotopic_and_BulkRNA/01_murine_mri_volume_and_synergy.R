#!/usr/bin/env Rscript

# ============================================================
# 01_murine_mri_volume_and_synergy.R
# MB49-hHER2OE 免疫健全小鼠原位膀胱癌 3.0-T MRI 肿瘤体积定量与协同效应检验
# 1) 遗传学 Igf1r 敲低队列 (n = 20, 每组 5 只): 基线校正 Day 21 log-ANCOVA + 4 组计划对比 (Holm 校正)
# 2) 药理学 Linsitinib 联合队列 (n = 21: PBS 6, Linsitinib 5, HER2-ADC 5, 联合 5):
#    线性混合效应模型 (lme4) + 逐鼠线性生长斜率 (6 组 Holm 校正 Welch t) + 乘性协同 log-ANCOVA 交互项
# 对应论文: Results 5, Fig. 5a–f, Supplementary Fig. 6a–d
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(dplyr)
  library(tidyr)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
gen_csv    <- "data/Murine_Orthotopic/genetic_Igf1rKD_MRI_volumes.csv"    # mouse_id, genotype (WT/Igf1r_KD), treatment (PBS/HER2_ADC), vol_d14, vol_d21
pharm_csv  <- "data/Murine_Orthotopic/pharmacologic_Linsitinib_MRI_volumes.csv"  # mouse_id, arm, day (14/17/21), volume_mm3
output_dir <- "results/05_Murine_Orthotopic/mri_statistics"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 1. 遗传学队列 (n = 20): 基线校正 Day 21 log-ANCOVA 与 4 个计划对比
# -----------------------------
gen_df <- read.csv(gen_csv, stringsAsFactors = FALSE) %>%
  mutate(
    genotype  = factor(genotype,  levels = c("WT", "Igf1r_KD")),
    treatment = factor(treatment, levels = c("PBS", "HER2_ADC")),
    arm       = factor(paste0(genotype, "_", treatment),
                       levels = c("WT_PBS", "Igf1r_KD_PBS", "WT_HER2_ADC", "Igf1r_KD_HER2_ADC")),
    log_d14   = log(vol_d14),
    log_d21   = log(vol_d21)
  )

# 基线校正 log-ANCOVA 模型 (检验基因型 × HER2-ADC 协同交互项)
fit_gen <- lm(log_d21 ~ genotype * treatment + log_d14, data = gen_df)
cat("=== 遗传学队列 (n = 20) Day 21 log-ANCOVA 模型 ===\n")
print(summary(fit_gen)$coefficients)

# 4 个预设计划两两对比 + Holm 校正
emm_gen <- emmeans(fit_gen, ~ genotype * treatment)
planned_gen <- list(
  "Igf1r_KD_PBS vs WT_PBS"              = c(-1,  1,  0,  0),
  "WT_HER2_ADC vs WT_PBS"               = c(-1,  0,  1,  0),
  "Igf1r_KD_HER2_ADC vs WT_HER2_ADC"    = c( 0,  0, -1,  1),
  "Igf1r_KD_HER2_ADC vs Igf1r_KD_PBS"   = c( 0, -1,  0,  1)
)
con_gen <- as.data.frame(contrast(emm_gen, method = planned_gen, adjust = "holm"))
con_gen$ratio_vol <- exp(con_gen$estimate)
print(con_gen)
write.csv(con_gen, file.path(output_dir, "genetic_cohort_logANCOVA_4contrasts_Holm.csv"), row.names = FALSE)

# -----------------------------
# 2. 药理学队列 (n = 21): 纵向混合效应模型 + 逐鼠斜率 + Day 21 乘性协同交互检验
# -----------------------------
ph_long <- read.csv(pharm_csv, stringsAsFactors = FALSE) %>%
  mutate(
    arm     = factor(arm, levels = c("PBS", "Linsitinib", "HER2_ADC", "Combination")),
    day_rel = day - 14,
    has_lin = as.numeric(arm %in% c("Linsitinib", "Combination")),
    has_adc = as.numeric(arm %in% c("HER2_ADC", "Combination"))
  )

# 2A. 纵向线性混合效应模型 (Day 14 / 17 / 21，随机截距控制小鼠个体差异)
fit_lmm <- lmer(volume_mm3 ~ arm * day_rel + (1 | mouse_id), data = ph_long)
cat("\n=== 药理学队列 (n = 21) 纵向线性混合效应模型 ===\n")
print(summary(fit_lmm)$coefficients)

# 2B. 逐鼠线性生长斜率 (mm3/day) 及全部 6 组 Holm 校正 Welch t 检验
slope_df <- ph_long %>%
  group_by(mouse_id, arm) %>%
  summarise(
    slope_mm3_per_day = coef(lm(volume_mm3 ~ day_rel))[2],
    vol_d14           = volume_mm3[day == 14],
    vol_d21           = volume_mm3[day == 21],
    has_lin           = first(has_lin),
    has_adc           = first(has_adc),
    .groups           = "drop"
  )

arms <- levels(slope_df$arm)
pair_idx <- combn(arms, 2, simplify = FALSE)
welch_list <- lapply(pair_idx, function(pr) {
  x <- slope_df$slope_mm3_per_day[slope_df$arm == pr[1]]
  y <- slope_df$slope_mm3_per_day[slope_df$arm == pr[2]]
  tt <- t.test(y, x, var.equal = FALSE)
  data.frame(
    group1 = pr[1], group2 = pr[2],
    mean1  = mean(x), mean2 = mean(y),
    diff   = mean(y) - mean(x),
    t_stat = unname(tt$statistic),
    p_raw  = tt$p.value,
    stringsAsFactors = FALSE
  )
})
welch_df <- do.call(rbind, welch_list)
welch_df$p_holm <- p.adjust(welch_df$p_raw, method = "holm")
cat("\n=== 逐鼠肿瘤生长斜率 6 组 Welch t 检验 (Holm 校正) ===\n")
print(welch_df)
write.csv(welch_df, file.path(output_dir, "pharmacologic_slope_6contrasts_Welch_Holm.csv"), row.names = FALSE)

# 2C. Day 21 乘性药物协同效应检验 (log-ANCOVA 交互项 has_lin:has_adc)
fit_syn <- lm(log(vol_d21) ~ has_lin * has_adc + log(vol_d14), data = slope_df)
syn_tab <- as.data.frame(summary(fit_syn)$coefficients)
syn_tab$term <- rownames(syn_tab)
cat("\n=== 药理学队列 Day 21 乘性药物协同 (log-ANCOVA 交互项) ===\n")
print(syn_tab)

write.csv(slope_df, file.path(output_dir, "pharmacologic_per_mouse_slopes_and_volumes.csv"), row.names = FALSE)
write.csv(syn_tab,  file.path(output_dir, "pharmacologic_day21_synergy_logANCOVA.csv"), row.names = FALSE)
cat("小鼠原位模型 MRI 体积与协同统计分析完成!\n")
