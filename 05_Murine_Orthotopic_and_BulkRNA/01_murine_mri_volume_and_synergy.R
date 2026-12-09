#!/usr/bin/env Rscript

# ==============================================================================
# 01_murine_mri_volume_and_synergy.R
# Immunocompetent orthotopic MB49-hHER2OE bladder tumour 3.0-T MRI volumetry
# and therapeutic synergy analyses:
#   1) Genetic Igf1r knockdown cohort (n = 20, 5/arm): baseline-adjusted Day 21
#      log-ANCOVA with exact 4 planned Holm-adjusted pairwise contrasts +
#      multiplicative interaction term and 95% CIs
#   2) Pharmacological linsitinib combination cohort (n = 21): linear mixed-
#      effects model (lme4 + emtrends slope contrasts), per-mouse growth slopes
#      (6 Holm-adjusted Welch t-tests + 95% CIs), and Day 21 multiplicative
#      log-ANCOVA synergy interaction
# Manuscript mapping: Fig. 5a-g
# ==============================================================================

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(dplyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
gen_csv    <- "data/Murine_Orthotopic/genetic_Igf1rKD_MRI_volumes.csv"
pharm_csv  <- "data/Murine_Orthotopic/pharmacologic_Linsitinib_MRI_volumes.csv"
output_dir <- "results/05_Murine_Orthotopic/mri_statistics"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Genetic Igf1r-KD cohort (n = 20): Day 21 baseline-adjusted log-ANCOVA
# ------------------------------------------------------------------------------
gen_df <- read.csv(gen_csv, stringsAsFactors = FALSE) %>%
  mutate(
    genotype  = factor(genotype,  levels = c("WT", "Igf1r_KD")),
    treatment = factor(treatment, levels = c("PBS", "HER2_ADC")),
    log_d14   = log(vol_d14),
    log_d21   = log(vol_d21)
  )

fit_gen <- lm(log_d21 ~ genotype * treatment + log_d14, data = gen_df)
cat("=== Genetic Igf1r-KD cohort (n = 20): Day 21 log-ANCOVA ===\n")
print(summary(fit_gen)$coefficients)

# Exact 4 planned pairwise contrasts matching Fig. 5d & Source Data Fig5d_Mouse_Igf1rKD_ANCOVA
# emmeans cell order for ~ genotype * treatment:
#   1: WT PBS, 2: Igf1r_KD PBS, 3: WT HER2_ADC, 4: Igf1r_KD HER2_ADC
emm_gen <- emmeans(fit_gen, ~ genotype * treatment)
planned_gen <- list(
  "WT_HER2-ADC vs WT_PBS"             = c(-1,  0,  1,  0),
  "Igf1rKD_HER2-ADC vs WT_HER2-ADC"   = c( 0,  0, -1,  1),
  "Igf1rKD_HER2-ADC vs Igf1rKD_PBS"   = c( 0, -1,  0,  1),
  "Igf1rKD_HER2-ADC vs WT_PBS"        = c(-1,  0,  0,  1)
)
con_obj <- contrast(emm_gen, method = planned_gen, adjust = "holm")
con_ci  <- as.data.frame(confint(contrast(emm_gen, method = planned_gen, adjust = "none")))
con_gen <- as.data.frame(con_obj) %>%
  mutate(
    ratio_vol     = exp(estimate),
    ci95_low      = exp(con_ci$lower.CL),
    ci95_high     = exp(con_ci$upper.CL),
    pct_change    = (exp(estimate) - 1) * 100,
    p_raw         = as.data.frame(contrast(emm_gen, method = planned_gen, adjust = "none"))$p.value,
    p_holm_4tests = p.value
  )
print(con_gen[, c("contrast", "pct_change", "ratio_vol", "ci95_low", "ci95_high", "p_raw", "p_holm_4tests")])
write.csv(con_gen, file.path(output_dir, "genetic_cohort_logANCOVA_4contrasts_Holm.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Pharmacological linsitinib cohort (n = 21): LMM + emtrends + slopes + synergy
# ------------------------------------------------------------------------------
ph_long <- read.csv(pharm_csv, stringsAsFactors = FALSE) %>%
  mutate(
    arm     = factor(arm, levels = c("PBS", "Linsitinib", "HER2_ADC", "Combination")),
    day_rel = day - 14,
    has_lin = as.numeric(arm %in% c("Linsitinib", "Combination")),
    has_adc = as.numeric(arm %in% c("HER2_ADC", "Combination"))
  )

# 2A. Longitudinal linear mixed-effects model with random mouse intercept + emtrends slope contrasts
fit_lmm <- lmer(volume_mm3 ~ arm * day_rel + (1 | mouse_id), data = ph_long)
cat("\n=== Pharmacological cohort (n = 21): Longitudinal LMM ===\n")
print(summary(fit_lmm)$coefficients)

emt_slopes <- emtrends(fit_lmm, pairwise ~ arm, var = "day_rel", adjust = "holm")
lmm_slope_contrasts <- as.data.frame(emt_slopes$contrasts)
write.csv(lmm_slope_contrasts,
          file.path(output_dir, "pharmacologic_LMM_emtrends_slope_contrasts.csv"), row.names = FALSE)

# 2B. Per-mouse linear growth slopes (mm3/day) and all 6 pairwise Holm-adjusted Welch t-tests + 95% CIs
slope_df <- ph_long %>%
  group_by(mouse_id, arm) %>%
  summarise(
    slope_mm3_per_day = unname(coef(lm(volume_mm3 ~ day_rel))[2]),
    vol_d14           = volume_mm3[day == 14],
    vol_d21           = volume_mm3[day == 21],
    pct_change_d14_21 = 100 * (vol_d21 - vol_d14) / vol_d14,
    has_lin           = first(has_lin),
    has_adc           = first(has_adc),
    .groups           = "drop"
  )

arms <- levels(slope_df$arm)
pair_idx <- combn(arms, 2, simplify = FALSE)
welch_df <- do.call(rbind, lapply(pair_idx, function(pr) {
  x  <- slope_df$slope_mm3_per_day[slope_df$arm == pr[1]]
  y  <- slope_df$slope_mm3_per_day[slope_df$arm == pr[2]]
  tt <- t.test(y, x, var.equal = FALSE)
  data.frame(
    group1    = pr[1],
    group2    = pr[2],
    mean1     = mean(x),
    mean2     = mean(y),
    diff      = mean(y) - mean(x),
    ci95_low  = tt$conf.int[1],
    ci95_high = tt$conf.int[2],
    t_stat    = unname(tt$statistic),
    df        = unname(tt$parameter),
    p_raw     = tt$p.value,
    stringsAsFactors = FALSE
  )
}))
welch_df$p_holm <- p.adjust(welch_df$p_raw, method = "holm")
cat("\n=== Per-mouse growth slopes: 6 pairwise Holm-adjusted Welch t-tests ===\n")
print(welch_df)
write.csv(welch_df, file.path(output_dir, "pharmacologic_slope_6contrasts_Welch_Holm.csv"), row.names = FALSE)

# 2C. Day 21 multiplicative synergy interaction (log-ANCOVA has_lin:has_adc) with 95% CI
fit_syn <- lm(log(vol_d21) ~ has_lin * has_adc + log(vol_d14), data = slope_df)
syn_ci  <- confint(fit_syn)
syn_tab <- as.data.frame(summary(fit_syn)$coefficients) %>%
  mutate(
    term      = rownames(.),
    ratio     = exp(Estimate),
    ci95_low  = exp(syn_ci[, 1]),
    ci95_high = exp(syn_ci[, 2])
  )
cat("\n=== Day 21 multiplicative synergy log-ANCOVA ===\n")
print(syn_tab)

write.csv(slope_df, file.path(output_dir, "pharmacologic_per_mouse_slopes_and_volumes.csv"), row.names = FALSE)
write.csv(syn_tab,  file.path(output_dir, "pharmacologic_day21_synergy_logANCOVA.csv"), row.names = FALSE)
cat("Completed murine orthotopic MRI volumetry and synergy analyses.\n")
