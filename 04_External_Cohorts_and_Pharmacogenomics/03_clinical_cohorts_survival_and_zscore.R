#!/usr/bin/env Rscript

# ==============================================================================
# 03_clinical_cohorts_survival_and_zscore.R
# Survival, treatment-interaction, and response analyses across nine external
# clinical cohorts.
# Figures: Fig. 4a-i; Supplementary Fig. 6a-e,g
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Input paths and helper functions
# ------------------------------------------------------------------------------
coh_dir    <- "data/Public_Cohorts/Nine_Clinical_Cohorts"   # Clinical and expression tables for the 9 external cohorts
output_dir <- "results/04_External_Cohorts/clinical_specificity"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

p_to_signed_z <- function(p_val, direction_resist) {
  p_clip <- pmax(pmin(p_val, 1 - 1e-15), 1e-300)
  sign(direction_resist) * qnorm(1 - p_clip / 2)
}

cox_row_ci <- function(fit, term_name) {
  co <- summary(fit)$coefficients[term_name, ]
  ci <- summary(fit)$conf.int[term_name, ]
  list(hr = unname(ci["exp(coef)"]), lo = unname(ci["lower .95"]), hi = unname(ci["upper .95"]),
       z = unname(co["z"]), p = unname(co["Pr(>|z|)"]))
}

glm_row_ci <- function(fit, term_name) {
  co <- summary(fit)$coefficients[term_name, ]
  est <- unname(co["Estimate"]); se <- unname(co["Std. Error"])
  list(or = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
       z = unname(co["z value"]), p = unname(co["Pr(>|z|)"]))
}

km_logrank_p <- function(time, event, score_vec) {
  grp <- ifelse(score_vec >= median(score_vec, na.rm = TRUE), "High", "Low")
  sd  <- survdiff(Surv(time, event) ~ grp)
  pchisq(sd$chisq, df = 1, lower.tail = FALSE)
}

z9_rows <- list()

# ------------------------------------------------------------------------------
# 1. IMvigor210 cohort (Fig. 4a,i; Supp. Fig. 6a,d)
# ------------------------------------------------------------------------------
imv <- read.csv(file.path(coh_dir, "IMvigor210_clinical_and_scores.csv"), stringsAsFactors = FALSE)
imv$IGF1R_z <- as.numeric(scale(imv$IGF1R))
imv$plast_z <- as.numeric(scale(imv$plasticity))

cox_imv_os <- coxph(Surv(os_months, os_event) ~ IGF1R_z, data = imv)
r_imv      <- cox_row_ci(cox_imv_os, "IGF1R_z")
p_imv_km   <- km_logrank_p(imv$os_months, imv$os_event, imv$IGF1R)
cat(sprintf("IMvigor210 OS (n=%d): HR=%.2f (95%% CI %.2f-%.2f), P=%.4g, KM log-rank P=%.4g\n",
            nrow(imv), r_imv$hr, r_imv$lo, r_imv$hi, r_imv$p, p_imv_km))

z9_rows[["IMvigor210"]] <- data.frame(
  cohort = "IMvigor210", modality = "Anti-PD-1/L1", n = nrow(imv),
  endpoint = "Overall survival per s.d. IGF1R (Cox)",
  effect = sprintf("HR=%.2f (%.2f-%.2f)", r_imv$hr, r_imv$lo, r_imv$hi),
  p_value = r_imv$p, z_resist = r_imv$z, stringsAsFactors = FALSE
)

# Supp. Fig. 6d
imv_orr <- imv %>% filter(!is.na(non_responder)) %>%
  mutate(responder = 1L - as.integer(non_responder), IGF1R_z = as.numeric(scale(IGF1R)))
step_formulas <- list(
  Unadjusted    = responder ~ IGF1R_z,
  Adj_PDL1_ECOG = responder ~ IGF1R_z + pdl1_ic + ecog,
  Adj_PanFTBRS  = responder ~ IGF1R_z + pdl1_ic + ecog + pan_f_tbrs,
  Adj_Pheno_TMB = responder ~ IGF1R_z + pdl1_ic + ecog + pan_f_tbrs + immune_phenotype + log_tmb
)
imv_mv_df <- do.call(rbind, lapply(names(step_formulas), function(nm) {
  fit <- glm(step_formulas[[nm]], data = imv_orr, family = binomial())
  rr  <- glm_row_ci(fit, "IGF1R_z")
  data.frame(model = nm, n = nobs(fit), OR = rr$or, CI95_low = rr$lo, CI95_high = rr$hi,
             z = rr$z, p_value = rr$p, stringsAsFactors = FALSE)
}))
write.csv(imv_mv_df, file.path(output_dir, "IMvigor210_progressive_multivariable_OR.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. GSE176307 cohort (Fig. 4i; Supp. Fig. 6e)
# ------------------------------------------------------------------------------
g176 <- read.csv(file.path(coh_dir, "GSE176307_clinical_and_scores.csv"), stringsAsFactors = FALSE) %>%
  filter(!is.na(non_responder), !is.na(IGF1R)) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  mutate(IGF1R_z = as.numeric(scale(IGF1R)))

fit_g176 <- glm(non_responder ~ IGF1R_z, data = g176, family = binomial())
r_g176   <- glm_row_ci(fit_g176, "IGF1R_z")
p_g176_mwu <- wilcox.test(g176$IGF1R[g176$non_responder == 1],
                          g176$IGF1R[g176$non_responder == 0])$p.value
cat(sprintf("GSE176307 deduplicated (n=%d): non-response OR=%.2f (%.2f-%.2f), Wald P=%.4g, MWU P=%.4g\n",
            nrow(g176), r_g176$or, r_g176$lo, r_g176$hi, r_g176$p, p_g176_mwu))

z9_rows[["GSE176307"]] <- data.frame(
  cohort = "GSE176307", modality = "Anti-PD-1/L1", n = nrow(g176),
  endpoint = "Non-response per s.d. IGF1R (Logistic; deduplicated n=88)",
  effect = sprintf("OR=%.2f (%.2f-%.2f)", r_g176$or, r_g176$lo, r_g176$hi),
  p_value = r_g176$p, z_resist = r_g176$z, stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 3. TCGA-BLCA surgery and platinum cohorts (Fig. 4b,d,i; Supp. Fig. 6b)
# ------------------------------------------------------------------------------
tcga <- read.csv(file.path(coh_dir, "TCGA_BLCA_surgery_vs_platinum.csv"), stringsAsFactors = FALSE)
if ("gdc_agents" %in% colnames(tcga)) {
  tcga <- tcga %>%
    mutate(
      gdc_platinum_chemo = grepl("cisplatin|carboplatin|oxaliplatin|platin",
                                 ifelse(is.na(gdc_agents), "", gdc_agents),
                                 ignore.case = TRUE),
      treatment = case_when(
        treatment == "Surgery_only" ~ "Surgery_only",
        gdc_platinum_chemo          ~ "Platinum",
        TRUE                        ~ "Other_non_platinum"
      )
    )
}

tcga_surg_km  <- tcga %>% filter(treatment == "Surgery_only", !is.na(IGF1R))
tcga_surg_cox <- tcga_surg_km %>% filter(os_months > 0) %>% mutate(IGF1R_z = as.numeric(scale(IGF1R)))

p_tcga_km <- km_logrank_p(tcga_surg_km$os_months, tcga_surg_km$os_event, tcga_surg_km$IGF1R)
cox_surg  <- coxph(Surv(os_months, os_event) ~ IGF1R_z, data = tcga_surg_cox)
r_surg    <- cox_row_ci(cox_surg, "IGF1R_z")

z9_rows[["TCGA_surgery"]] <- data.frame(
  cohort = "TCGA surgery", modality = "Surgery only", n = nrow(tcga_surg_cox),
  endpoint = "Overall survival per s.d. IGF1R (Cox; positive follow-up n=193)",
  effect = sprintf("HR=%.2f (%.2f-%.2f)", r_surg$hr, r_surg$lo, r_surg$hi),
  p_value = r_surg$p, z_resist = r_surg$z, stringsAsFactors = FALSE
)

tcga_int <- tcga %>%
  filter(os_months > 0, treatment %in% c("Surgery_only", "Platinum")) %>%
  mutate(
    is_platinum = as.numeric(treatment == "Platinum"),
    IGF1R_z     = as.numeric(scale(IGF1R)),
    plast_z     = as.numeric(scale(plasticity)),
    ERBB2_z     = as.numeric(scale(ERBB2))
  )

cat(sprintf("TCGA-BLCA interaction cohort: n = %d (Surgery only = %d; Platinum = %d)\n",
            nrow(tcga_int), sum(tcga_int$is_platinum == 0), sum(tcga_int$is_platinum == 1)))

int_models <- list(
  IGF1R_x_Platinum      = coxph(Surv(os_months, os_event) ~ IGF1R_z * is_platinum, data = tcga_int),
  Plasticity_x_Platinum = coxph(Surv(os_months, os_event) ~ plast_z * is_platinum, data = tcga_int),
  ERBB2_x_Platinum      = coxph(Surv(os_months, os_event) ~ ERBB2_z * is_platinum, data = tcga_int)
)
int_df <- do.call(rbind, lapply(names(int_models), function(nm) {
  sm <- summary(int_models[[nm]])$coefficients
  it <- nrow(sm)
  ci <- summary(int_models[[nm]])$conf.int[it, ]
  data.frame(interaction = nm, n = nrow(tcga_int), HR = unname(ci["exp(coef)"]),
             CI95_low = unname(ci["lower .95"]), CI95_high = unname(ci["upper .95"]),
             z = unname(sm[it, "z"]), p_value = unname(sm[it, "Pr(>|z|)"]),
             stringsAsFactors = FALSE)
}))
write.csv(int_df, file.path(output_dir, "TCGA_BLCA_platinum_interactions_288.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. GSE70691 MVAC platinum cohort (Fig. 4c,i; Supp. Fig. 6c)
# ------------------------------------------------------------------------------
g706 <- read.csv(file.path(coh_dir, "GSE70691_MVAC_49.csv"), stringsAsFactors = FALSE) %>%
  mutate(IGF1R_z = as.numeric(scale(IGF1R)), plast_z = as.numeric(scale(plasticity)))

r_706_igf   <- cox_row_ci(coxph(Surv(os_months, os_event) ~ IGF1R_z, data = g706), "IGF1R_z")
r_706_plast <- cox_row_ci(coxph(Surv(os_months, os_event) ~ plast_z, data = g706), "plast_z")
p_706_km    <- km_logrank_p(g706$os_months, g706$os_event, g706$IGF1R)
cat(sprintf("GSE70691 perioperative MVAC (n=%d): IGF1R HR=%.2f (P=%.4g, KM P=%.4g); Plasticity HR=%.2f (P=%.4g)\n",
            nrow(g706), r_706_igf$hr, r_706_igf$p, p_706_km, r_706_plast$hr, r_706_plast$p))

z9_rows[["GSE70691"]] <- data.frame(
  cohort = "GSE70691", modality = "Platinum", n = nrow(g706),
  endpoint = "Overall survival per s.d. IGF1R (Cox; perioperative MVAC: 22 NAC + 27 Adj)",
  effect = sprintf("HR=%.2f (%.2f-%.2f)", r_706_igf$hr, r_706_igf$lo, r_706_igf$hi),
  p_value = r_706_igf$p, z_resist = r_706_igf$z, stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 5. I-SPY2 anti-HER2 cohort (GSE181574; Fig. 4e,i)
# ------------------------------------------------------------------------------
ispy <- read.csv(file.path(coh_dir, "GSE181574_ISPY2_HER2pos.csv"), stringsAsFactors = FALSE)

eval_ispy_subset <- function(sub_df, arm_label) {
  sub_df <- sub_df %>%
    mutate(
      IGF1R_z = as.numeric(scale(IGF1R)),
      ERBB2_z = as.numeric(scale(ERBB2)),
      INSR_z  = if ("INSR" %in% colnames(sub_df)) as.numeric(scale(INSR)) else NA_real_,
      plast_z = if ("plasticity" %in% colnames(sub_df)) as.numeric(scale(plasticity)) else NA_real_
    )
  out_rows <- list()
  for (pred in c("IGF1R_z", "INSR_z", "plast_z")) {
    if (all(is.na(sub_df[[pred]]))) next
    f_un  <- glm(as.formula(paste("residual_disease ~", pred)), data = sub_df, family = binomial())
    f_adj <- glm(as.formula(paste("residual_disease ~", pred, "+ hr_status + ERBB2_z")), data = sub_df, family = binomial())
    ru <- glm_row_ci(f_un, pred)
    ra <- glm_row_ci(f_adj, pred)
    out_rows[[pred]] <- data.frame(
      arm = arm_label, predictor = pred, n = nobs(f_adj),
      OR_unadj = ru$or, p_unadj = ru$p,
      aOR = ra$or, aOR_low = ra$lo, aOR_high = ra$hi, z_adj = ra$z, p_adj = ra$p,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out_rows)
}

ispy_tdm1 <- eval_ispy_subset(ispy %>% filter(arm %in% c("TDM1_Pertuzumab", "T-DM1/P")), "T-DM1/P (n=52)")
ispy_all  <- eval_ispy_subset(ispy, "All HER2+ arms (n=127)")
ispy_tab  <- bind_rows(ispy_tdm1, ispy_all)
write.csv(ispy_tab, file.path(output_dir, "ISPY2_GSE181574_all_models.csv"), row.names = FALSE)

r_ispy <- ispy_all %>% filter(predictor == "IGF1R_z")
cat(sprintf("I-SPY2 all HER2+ (n=%d, +ER/PR, ERBB2): aOR=%.2f (%.2f-%.2f), Z=%.3f, P=%.4g\n",
            r_ispy$n, r_ispy$aOR, r_ispy$aOR_low, r_ispy$aOR_high, r_ispy$z_adj, r_ispy$p_adj))
z9_rows[["ISPY2"]] <- data.frame(
  cohort = "I-SPY2", modality = "Anti-HER2", n = r_ispy$n,
  endpoint = "Residual disease per s.d. IGF1R (all HER2+ arms; +ER/PR, ERBB2)",
  effect = sprintf("aOR=%.2f (%.2f-%.2f)", r_ispy$aOR, r_ispy$aOR_low, r_ispy$aOR_high),
  p_value = r_ispy$p_adj, z_resist = r_ispy$z_adj, stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 6. transNOAH, NCT02326974, GSE114082, and GSE55348 cohorts (Fig. 4f-i; Supp. Fig. 6g)
# ------------------------------------------------------------------------------
noah <- read.csv(file.path(coh_dir, "GSE50948_transNOAH_114.csv"), stringsAsFactors = FALSE)
noah_h <- noah %>% filter(arm == "Chemo_Trastuzumab") %>% mutate(IGF1R_z = as.numeric(scale(IGF1R)))
noah_c <- noah %>% filter(arm == "Chemo_Alone")       %>% mutate(IGF1R_z = as.numeric(scale(IGF1R)))

p_noah_h <- wilcox.test(noah_h$IGF1R[noah_h$residual_disease == 1],
                        noah_h$IGF1R[noah_h$residual_disease == 0])$p.value
d_noah_h <- median(noah_h$IGF1R[noah_h$residual_disease == 1]) - median(noah_h$IGF1R[noah_h$residual_disease == 0])
p_noah_c <- wilcox.test(noah_c$IGF1R[noah_c$residual_disease == 1],
                        noah_c$IGF1R[noah_c$residual_disease == 0])$p.value
cat(sprintf("transNOAH MWU (RD vs pCR): Chemo+Trastuzumab (n=%d) P=%.4g; Chemo alone (n=%d) P=%.4g\n",
            nrow(noah_h), p_noah_h, nrow(noah_c), p_noah_c))

z9_rows[["transNOAH"]] <- data.frame(
  cohort = "transNOAH", modality = "Anti-HER2", n = nrow(noah_h),
  endpoint = "Residual disease vs pCR baseline IGF1R (MWU)",
  effect = sprintf("Delta_med=%.2f", d_noah_h),
  p_value = p_noah_h, z_resist = p_to_signed_z(p_noah_h, d_noah_h), stringsAsFactors = FALSE
)

# NCT02326974 / GSE243375 (Fig. 4g,i)
g243 <- read.csv(file.path(coh_dir, "GSE243375_TDM1_43pairs.csv"), stringsAsFactors = FALSE)
wt_243 <- wilcox.test(g243$IGF1R_post, g243$IGF1R_pre, paired = TRUE)
d_243  <- median(g243$IGF1R_post - g243$IGF1R_pre)
if (all(c("plasticity_post", "plasticity_pre") %in% colnames(g243))) {
  cat(sprintf("GSE243375 paired plasticity shift P=%.4g\n",
              wilcox.test(g243$plasticity_post, g243$plasticity_pre, paired = TRUE)$p.value))
}
if (all(c("ERBB2_post", "ERBB2_pre") %in% colnames(g243))) {
  cat(sprintf("GSE243375 paired ERBB2 shift P=%.4g\n",
              wilcox.test(g243$ERBB2_post, g243$ERBB2_pre, paired = TRUE)$p.value))
}
z9_rows[["NCT02326974"]] <- data.frame(
  cohort = "NCT02326974", modality = "Anti-HER2", n = nrow(g243),
  endpoint = "Paired Post vs Pre IGF1R shift (Wilcoxon)",
  effect = sprintf("Delta=%.2f", d_243),
  p_value = wt_243$p.value, z_resist = p_to_signed_z(wt_243$p.value, d_243), stringsAsFactors = FALSE
)

# GSE114082 (Fig. 4h-i)
g114 <- read.csv(file.path(coh_dir, "GSE114082_trastuzumab_17pairs.csv"), stringsAsFactors = FALSE)
wt_114_igf1  <- wilcox.test(g114$IGF1_post, g114$IGF1_pre, paired = TRUE)
d_114_igf1   <- median(g114$IGF1_post - g114$IGF1_pre)
if (all(c("ERBB2_post", "ERBB2_pre") %in% colnames(g114))) {
  wt_114_erbb2 <- wilcox.test(g114$ERBB2_post, g114$ERBB2_pre, paired = TRUE)
  cat(sprintf("GSE114082 paired (n=%d): IGF1 Delta=+%.2f (P=%.4g); ERBB2 Delta=%.2f (P=%.4g)\n",
              nrow(g114), d_114_igf1, wt_114_igf1$p.value,
              median(g114$ERBB2_post - g114$ERBB2_pre), wt_114_erbb2$p.value))
}
if (all(c("IGF1R_post", "IGF1R_pre") %in% colnames(g114))) {
  wt_114_igf1r <- wilcox.test(g114$IGF1R_post, g114$IGF1R_pre, paired = TRUE)
  cat(sprintf("GSE114082 paired IGF1R receptor (n=%d): Delta=%.2f (P=%.3f, unchanged)\n",
              nrow(g114), median(g114$IGF1R_post - g114$IGF1R_pre), wt_114_igf1r$p.value))
}
z9_rows[["GSE114082"]] <- data.frame(
  cohort = "GSE114082 (IGF1)", modality = "Anti-HER2", n = nrow(g114),
  endpoint = "Paired Post vs Pre IGF1 ligand induction (Wilcoxon; IGF1R receptor P=0.85)",
  effect = sprintf("Delta=%.2f", d_114_igf1),
  p_value = wt_114_igf1$p.value, z_resist = p_to_signed_z(wt_114_igf1$p.value, d_114_igf1),
  stringsAsFactors = FALSE
)

# GSE55348 (Supp. Fig. 6g)
g553 <- read.csv(file.path(coh_dir, "GSE55348_trastuzumab_RFS_53.csv"), stringsAsFactors = FALSE) %>%
  mutate(IGF1R_z = as.numeric(scale(IGF1R)))
r_553 <- cox_row_ci(coxph(Surv(rfs_months, rfs_event) ~ IGF1R_z, data = g553), "IGF1R_z")
z9_rows[["GSE55348"]] <- data.frame(
  cohort = "GSE55348", modality = "Anti-HER2", n = nrow(g553),
  endpoint = "Relapse-free survival per s.d. IGF1R (Cox)",
  effect = sprintf("HR=%.2f (%.2f-%.2f)", r_553$hr, r_553$lo, r_553$hi),
  p_value = r_553$p, z_resist = r_553$z, stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 7. Nine-cohort Z-score summary (Fig. 4i)
# ------------------------------------------------------------------------------
z_summary <- do.call(rbind, z9_rows)
stopifnot(nrow(z_summary) == 9)
z_summary <- z_summary[order(-z_summary$z_resist), ]
z_summary$exceeds_Z_1.96 <- z_summary$z_resist > 1.96
write.csv(z_summary, file.path(output_dir, "nine_external_cohorts_Zscore_summary.csv"), row.names = FALSE)
cat("\n=== Nine-cohort directional Z-score summary (Fig. 4i) ===\n")
print(z_summary)
cat("Completed external clinical cohort specificity analyses.\n")
