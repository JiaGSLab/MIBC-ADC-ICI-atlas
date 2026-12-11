#!/usr/bin/env Rscript

# ==============================================================================
# 04_eval_he_survival_tcga_and_posttx.R
# Complete-case evaluation of routine H&E models (no imputation):
#   - Strict within-fold 10-fold CV standardisation inside the discovery cohort
#     (zero leakage from held-out discovery folds); frozen discovery parameters
#     applied verbatim to temporal validation, external TCGA-BLCA, and post-tx
#   - H&E-only model = 50% virtual CN + 50% single-cell branch (3 equal metrics)
#   - Clinical-H&E model = 25% virtual CN + 25% single-cell + 25% HER2 IHC + 25% (-cT)
#   - 18-plex concordance (n = 47) & aSMA independence audit
#   - Triple sensitivity cohorts (QC n=50/47; All n=52/49; Single scanner n=46/43)
#   - 1,000 stratified bootstraps, 10,000 permutations, 12-month IPCW timeROC, KM
#   - Weighted 2^4 = 16 Shapley decomposition (50/16.7/16.7/16.7 weights) across
#     all 4 endpoints (Discovery DFS, HER2 IHC 2+ CR, Validation CR, TCGA PFS)
#   - Standardised (per 1 s.d.) Efron Cox + LRT + cox.zph in Hospital DFS (n=29)
#     and external 24-centre TCGA-BLCA (n=45 DFS; n=78 composite / n=79 vCN PFS/OS)
#   - Deterministic paired post-treatment remodelling across 8 hallmarks (n=27)
# Manuscript mapping: Fig. 7b-i; Supplementary Fig. 9c-e
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  library(pROC)
  library(dplyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
vcn_csv  <- "results/07_HE_Pathology/02_uni2h_virtual_cn/all_slides_virtual_cn_scores.csv"
sc_csv   <- "results/07_HE_Pathology/03_cellvit_singlecell/all_slides_cellvit_3metrics.csv"
clin_csv <- "data/HE_WSI/hospital_baseline_clinical_52slides.csv"
gt18_csv <- "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
tcga_csv <- "data/Public_Cohorts/TCGA_BLCA_WSI_79slides_clinical.csv"
post_csv <- "data/HE_WSI/hospital_posttx_34slides_metadata.csv"
out_dir  <- "results/07_HE_Pathology/04_final_evaluation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_boot <- 1000
n_perm <- 10000

# ------------------------------------------------------------------------------
# 1. Strict within-fold 10-fold CV standardisation (Discovery) & frozen transfer
# ------------------------------------------------------------------------------
vcn_df  <- read.csv(vcn_csv,  stringsAsFactors = FALSE)
sc_df   <- read.csv(sc_csv,   stringsAsFactors = FALSE)
clin_df <- read.csv(clin_csv, stringsAsFactors = FALSE)

base_df <- clin_df %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-any_of("split")), by = "slide_id") %>%
  mutate(
    is_CR      = as.integer(outcome == "CR"),
    neg_cT_ord = -cT_stage_ord
  )

z_by_ref <- function(x, ref_vec) {
  (x - mean(ref_vec, na.rm = TRUE)) / sd(ref_vec, na.rm = TRUE)
}

score_with_ref <- function(df_in, ref_df) {
  out <- df_in %>%
    mutate(
      z_vcn   = z_by_ref(virtual_cn_score,         ref_df$virtual_cn_score),
      z_core  = z_by_ref(core_lymph_proximity,     ref_df$core_lymph_proximity),
      z_noex  = z_by_ref(non_excluded_tumor_frac,  ref_df$non_excluded_tumor_frac),
      z_clust = z_by_ref(dense_lymph_cluster_frac, ref_df$dense_lymph_cluster_frac),
      singlecell_branch = (z_core + z_noex + z_clust) / 3.0,
      HE_only_score     = 0.50 * z_vcn + 0.50 * singlecell_branch,
      z_her2 = if ("her2_ihc_ord" %in% names(df_in)) z_by_ref(her2_ihc_ord, ref_df$her2_ihc_ord) else NA_real_,
      z_ct   = if ("neg_cT_ord"   %in% names(df_in)) z_by_ref(neg_cT_ord,   ref_df$neg_cT_ord)   else NA_real_,
      Clinical_HE_score = 0.25 * z_vcn + 0.25 * singlecell_branch + 0.25 * z_her2 + 0.25 * z_ct,
      Clinical_only     = 0.50 * z_her2 + 0.50 * z_ct
    )
  return(out)
}

# Full QC-passed discovery reference (frozen ONLY for Validation, TCGA-BLCA, and Post-tx)
disc_ref_full <- base_df %>% filter(cohort == "Discovery", qc_pass == 1)

# Discovery slides receive strictly out-of-fold standardisation AND out-of-fold training medians
disc_df <- base_df %>% filter(cohort == "Discovery")
val_df  <- base_df %>% filter(cohort != "Discovery")

if ("cv10_fold" %in% colnames(disc_df) && length(unique(na.omit(disc_df$cv10_fold))) >= 2) {
  disc_oof_list <- lapply(sort(unique(na.omit(disc_df$cv10_fold))), function(f_id) {
    tr_ref   <- disc_df %>% filter(qc_pass == 1, cv10_fold != f_id)
    tr_score <- score_with_ref(tr_ref, tr_ref)
    tr_med   <- median(tr_score$HE_only_score, na.rm = TRUE)
    va_sub   <- score_with_ref(disc_df %>% filter(cv10_fold == f_id), tr_ref)
    va_sub$he_high_oof <- ifelse(va_sub$HE_only_score >= tr_med, "High", "Low")
    va_sub
  })
  disc_eval <- bind_rows(disc_oof_list)
} else {
  disc_eval <- score_with_ref(disc_df, disc_ref_full)
  disc_eval$he_high_oof <- ifelse(disc_eval$HE_only_score >= median(disc_eval$HE_only_score, na.rm = TRUE), "High", "Low")
}
val_eval  <- score_with_ref(val_df, disc_ref_full)
val_eval$he_high_oof <- NA_character_
base_eval <- bind_rows(disc_eval, val_eval)

# ------------------------------------------------------------------------------
# 2. 18-plex ground-truth concordance (n = 47 complete slides; Fig. 7b) & aSMA audit
# ------------------------------------------------------------------------------
gt18 <- read.csv(gt18_csv, stringsAsFactors = FALSE)
# Ensure gt_composite_8feat and gt_composite_12feat exist (exported by 06-04, with on-the-fly fallback)
if (!all(c("gt_composite_8feat", "gt_composite_12feat") %in% colnames(gt18))) {
  gt_signs <- c(
    Vasc_CD20TLS_vs_M1_log2 = 1, Tile_HER2_Vasc_CoLoc_frac = 1,
    CN7_PanCK_Near100um_CN1_HER2_Frac = 1, Vasc_Near50um_M1_Frac = -1,
    CN_VascImm_vs_M1_log2 = 1, CN1_HER2_Near100um_CN3_M1_Frac = -1,
    CN9_Bcell_vs_CN3_M1_log2 = 1, CN1_HER2_Near100um_CN5_Vasc_Frac = 1,
    CN_VascImm_vs_M1CAF_log2 = 1, CN5_Vasc_vs_CN4_SMA_log2 = 1,
    Tile_CN5_Vasc_rich_frac = 1, CD8_Near50um_Vasc_Frac = 1
  )
  disc_m <- gt18$cohort == "Discovery"
  z_mat <- sapply(names(gt_signs), function(fn) {
    v <- as.numeric(gt18[[fn]])
    gt_signs[fn] * (v - mean(v[disc_m], na.rm = TRUE)) / sd(v[disc_m], na.rm = TRUE)
  })
  gt18$gt_composite_8feat  <- rowMeans(z_mat[, 1:8,  drop = FALSE], na.rm = TRUE)
  gt18$gt_composite_12feat <- rowMeans(z_mat[, 1:12, drop = FALSE], na.rm = TRUE)
}

gt_m <- base_eval %>%
  filter(qc_pass == 1, complete_18plex == 1) %>%
  inner_join(gt18 %>% select(slide_id, gt_composite_8feat, gt_composite_12feat, share_SMA_CAF),
             by = "slide_id")

cat(sprintf("=== H&E-only vs 18-plex ground-truth concordance (n = %d) ===\n", nrow(gt_m)))
c8   <- suppressWarnings(cor.test(gt_m$HE_only_score, gt_m$gt_composite_8feat,  method = "spearman", exact = FALSE))
c12  <- suppressWarnings(cor.test(gt_m$HE_only_score, gt_m$gt_composite_12feat, method = "spearman", exact = FALSE))
csma <- suppressWarnings(cor.test(gt_m$HE_only_score, gt_m$share_SMA_CAF,       method = "spearman", exact = FALSE))
cat(sprintf("  8-feature composite  rho = %.3f, P = %.4g\n", unname(c8$estimate),   c8$p.value))
cat(sprintf("  12-feature composite rho = %.3f, P = %.4g\n", unname(c12$estimate),  c12$p.value))
cat(sprintf("  aSMA CAF share audit rho = %.3f, P = %.4g\n", unname(csma$estimate), csma$p.value))

# ------------------------------------------------------------------------------
# 3. Stratified bootstrap 95% CIs, 10,000 permutations, KM & 12-month IPCW timeROC
# ------------------------------------------------------------------------------
eval_auroc_boot_perm <- function(y, score, label) {
  ok <- complete.cases(y, score)
  y <- y[ok]; score <- score[ok]
  auc_obs <- as.numeric(pROC::auc(y, score, direction = "<", quiet = TRUE))

  idx1 <- which(y == 1); idx0 <- which(y == 0)
  boot_vals <- replicate(n_boot, {
    b_idx <- c(sample(idx1, length(idx1), TRUE), sample(idx0, length(idx0), TRUE))
    as.numeric(pROC::auc(y[b_idx], score[b_idx], direction = "<", quiet = TRUE))
  })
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

# Discovery DFS survival (n = 29, 10 events): OOF training-fold medians for KM & SD = 1 scaling for Cox
dfs29 <- base_eval %>%
  filter(cohort == "Discovery", !is.na(dfs_months), !is.na(dfs_event)) %>%
  mutate(
    HE_only_sd = as.numeric(scale(HE_only_score)),
    z_vcn_sd   = as.numeric(scale(z_vcn)),
    her2_sd    = as.numeric(scale(her2_ihc_ord))
  )

km_lr_p  <- pchisq(survdiff(Surv(dfs_months, dfs_event) ~ he_high_oof, data = dfs29)$chisq, df = 1, lower.tail = FALSE)
cox_he   <- coxph(Surv(dfs_months, dfs_event) ~ HE_only_sd, data = dfs29, ties = "efron")
cox_clin <- coxph(Surv(dfs_months, dfs_event) ~ her2_sd + is_cT2, data = dfs29, ties = "efron")
cox_both <- coxph(Surv(dfs_months, dfs_event) ~ HE_only_sd + her2_sd + is_cT2, data = dfs29, ties = "efron")
lrt_add  <- anova(cox_clin, cox_both, test = "LRT")
zph_chk  <- cox.zph(cox_both)

cat(sprintf("\n=== Discovery DFS (n = %d, events = %d) | KM log-rank P = %.4g ===\n",
            nrow(dfs29), sum(dfs29$dfs_event), km_lr_p))
print(summary(cox_he)$conf.int)
print(summary(cox_both)$conf.int)
print(lrt_add)
print(zph_chk)

troc12 <- timeROC(T = dfs29$dfs_months, delta = dfs29$dfs_event,
                  marker = -dfs29$HE_only_sd, cause = 1, times = 12, iid = TRUE)
cat(sprintf("12-month IPCW time-dependent AUC (H&E-only) = %.3f (SE = %.3f)\n",
            troc12$AUC[2], troc12$inference$vect_sd_1[2]))

# ------------------------------------------------------------------------------
# 4. External 24-centre TCGA-BLCA validation (n = 45 DFS; n = 78/79 PFS & OS)
#    All continuous scores standardised to SD = 1 prior to Efron Cox regression
# ------------------------------------------------------------------------------
tcga_clin <- read.csv(tcga_csv, stringsAsFactors = FALSE)
tcga_eval <- tcga_clin %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-any_of("split")), by = "slide_id") %>%
  score_with_ref(disc_ref_full)

cat("\n=== External 24-centre TCGA-BLCA validation (adjusted for Stage III-IV, age, sex) ===\n")
tcga_rows <- list()
for (ep in list(c("DFS", "dfs_months", "dfs_event"),
                c("PFS", "pfs_months", "pfs_event"),
                c("OS",  "os_months",  "os_event"))) {
  for (mod in c("HE_only_score", "z_vcn")) {
    sub <- tcga_eval %>%
      filter(!is.na(.data[[ep[2]]]), !is.na(.data[[ep[3]]]), !is.na(.data[[mod]])) %>%
      mutate(pred_sd = as.numeric(scale(.data[[mod]])))
    f_uni <- as.formula(paste0("Surv(", ep[2], ", ", ep[3], ") ~ pred_sd"))
    f_mv  <- as.formula(paste0("Surv(", ep[2], ", ", ep[3], ") ~ pred_sd + stage_III_IV + age + sex"))
    fit_u <- coxph(f_uni, data = sub, ties = "efron")
    fit_m <- coxph(f_mv,  data = sub, ties = "efron")
    cu <- summary(fit_u)$coefficients["pred_sd", ]
    cm <- summary(fit_m)$coefficients["pred_sd", ]
    ci_m <- summary(fit_m)$conf.int["pred_sd", ]
    tcga_rows[[paste0(ep[1], "_", mod)]] <- data.frame(
      endpoint = ep[1], model = mod, n = nrow(sub), events = sum(sub[[ep[3]]]),
      uni_HR = exp(cu["coef"]), uni_P = cu["Pr(>|z|)"],
      mv_HR = unname(ci_m["exp(coef)"]),
      mv_CI95_low = unname(ci_m["lower .95"]),
      mv_CI95_high = unname(ci_m["upper .95"]),
      mv_P = cm["Pr(>|z|)"],
      stringsAsFactors = FALSE
    )
  }
}
tcga_summary <- do.call(rbind, tcga_rows)
write.csv(tcga_summary, file.path(out_dir, "TCGA_BLCA_external_survival_79slides.csv"), row.names = FALSE)
print(tcga_summary)

# ------------------------------------------------------------------------------
# 5. Exact weighted 2^4 = 16 Shapley attribution (50 / 16.7 / 16.7 / 16.7 weights)
#    Evaluated across all 4 Supp. Fig. 9c endpoints:
#    Discovery DFS (n=29), HER2 2+ CR (n=27), Validation CR (n=12), TCGA PFS (n=78)
# ------------------------------------------------------------------------------
comp4   <- c("z_vcn", "z_core", "z_noex", "z_clust")
wts4    <- c(0.50, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0)
names(wts4) <- comp4

dfs29_cc  <- dfs29 %>% filter(complete.cases(across(all_of(comp4))))
qc50      <- sens_sets$QC_filtered %>% filter(complete.cases(across(all_of(comp4))))
qc_ihc2   <- qc50 %>% filter(her2_ihc == "2+")
qc_val    <- qc50 %>% filter(cohort != "Discovery")
tcga_pfs  <- tcga_eval %>% filter(!is.na(pfs_months), !is.na(pfs_event), complete.cases(across(all_of(comp4))))

coalition_score <- function(df_sub, use_cols) {
  w <- wts4[use_cols]
  w <- w / sum(w)
  as.numeric(as.matrix(df_sub[, use_cols, drop = FALSE]) %*% w)
}

v_dfs  <- rep(0.5, 16)
v_ihc2 <- rep(0.5, 16)
v_val  <- rep(0.5, 16)
v_tcga <- rep(0.5, 16)

for (m in 1:15) {
  use <- comp4[as.logical(intToBits(m)[1:4])]
  v_dfs[m + 1]  <- concordance(Surv(dfs29_cc$dfs_months, dfs29_cc$dfs_event) ~ coalition_score(dfs29_cc, use))$concordance
  v_ihc2[m + 1] <- as.numeric(pROC::auc(qc_ihc2$is_CR, coalition_score(qc_ihc2, use), direction = "<", quiet = TRUE))
  v_val[m + 1]  <- as.numeric(pROC::auc(qc_val$is_CR,  coalition_score(qc_val, use),  direction = "<", quiet = TRUE))
  v_tcga[m + 1] <- concordance(Surv(tcga_pfs$pfs_months, tcga_pfs$pfs_event) ~ coalition_score(tcga_pfs, use))$concordance
}

shap4 <- data.frame(
  component = comp4, model_weight = unname(wts4),
  shap_Disc_DFS_dCidx = 0, shap_HER2_2p_dAUROC = 0,
  shap_Val_CR_dAUROC = 0,  shap_TCGA_PFS_dCidx = 0,
  stringsAsFactors = FALSE
)
for (j in 1:4) {
  bit <- 2^(j - 1)
  for (m in 0:15) {
    if (bitwAnd(m, bit) != 0) next
    k <- sum(as.integer(intToBits(m)[1:4]))
    w <- factorial(k) * factorial(4 - k - 1) / factorial(4)
    shap4$shap_Disc_DFS_dCidx[j] <- shap4$shap_Disc_DFS_dCidx[j] + w * (v_dfs[m + bit + 1]  - v_dfs[m + 1])
    shap4$shap_HER2_2p_dAUROC[j] <- shap4$shap_HER2_2p_dAUROC[j] + w * (v_ihc2[m + bit + 1] - v_ihc2[m + 1])
    shap4$shap_Val_CR_dAUROC[j]  <- shap4$shap_Val_CR_dAUROC[j]  + w * (v_val[m + bit + 1]  - v_val[m + 1])
    shap4$shap_TCGA_PFS_dCidx[j] <- shap4$shap_TCGA_PFS_dCidx[j] + w * (v_tcga[m + bit + 1] - v_tcga[m + 1])
  }
}
write.csv(shap4, file.path(out_dir, "exact_weighted_shapley_4HE_components_4endpoints.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Post-treatment longitudinal remodelling across the exact 8 Supp. Fig. 9e
#    hallmarks (plus vCN5 vascular niche), with baseline-SD standardised deltas
#    (n = 27 unique paired patients aggregated deterministically by patient mean)
# ------------------------------------------------------------------------------
hallmark_cols <- c(
  "N_neo_frac", "vCN1", "log2_LP_to_Neo", "virtual_cn_score",
  "vCN9", "non_excluded_tumor_frac", "dense_lymph_cluster_frac", "vCN4",
  "vCN5"
)

post_meta <- read.csv(post_csv, stringsAsFactors = FALSE) %>%
  filter(annotated == 1)

post_eval <- post_meta %>%
  left_join(vcn_df, by = "slide_id") %>%
  left_join(sc_df %>% select(-any_of("split")), by = "slide_id") %>%
  score_with_ref(disc_ref_full)

avail_hm <- intersect(hallmark_cols, intersect(colnames(base_eval), colnames(post_eval)))

pre_pt <- base_eval %>%
  group_by(patient_id, outcome) %>%
  summarise(across(all_of(avail_hm), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

post_pt <- post_eval %>%
  group_by(patient_id) %>%
  summarise(across(all_of(avail_hm), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

pair_df <- inner_join(pre_pt, post_pt, by = "patient_id", suffix = c("_Pre", "_Post"))

remodel_rows <- lapply(avail_hm, function(hm) {
  c_pre  <- paste0(hm, "_Pre")
  c_post <- paste0(hm, "_Post")
  sd_pre <- sd(pair_df[[c_pre]], na.rm = TRUE)
  d_raw  <- pair_df[[c_post]] - pair_df[[c_pre]]
  d_sd   <- d_raw / ifelse(is.finite(sd_pre) && sd_pre > 1e-12, sd_pre, NA_real_)
  cr_m   <- pair_df$outcome == "CR"
  nr_m   <- pair_df$outcome == "non-CR"

  p_cr <- tryCatch(wilcox.test(pair_df[[c_post]][cr_m], pair_df[[c_pre]][cr_m], paired = TRUE)$p.value, error = function(e) NA_real_)
  p_nr <- tryCatch(wilcox.test(pair_df[[c_post]][nr_m], pair_df[[c_pre]][nr_m], paired = TRUE)$p.value, error = function(e) NA_real_)
  p_bt <- tryCatch(wilcox.test(d_raw[cr_m], d_raw[nr_m])$p.value, error = function(e) NA_real_)

  data.frame(
    hallmark           = hm,
    baseline_SD        = sd_pre,
    CR_med_Pre         = median(pair_df[[c_pre]][cr_m], na.rm = TRUE),
    CR_med_Post        = median(pair_df[[c_post]][cr_m], na.rm = TRUE),
    CR_med_Delta       = median(d_raw[cr_m], na.rm = TRUE),
    CR_med_Delta_SD    = median(d_sd[cr_m], na.rm = TRUE),
    CR_paired_P        = p_cr,
    nonCR_med_Pre      = median(pair_df[[c_pre]][nr_m], na.rm = TRUE),
    nonCR_med_Post     = median(pair_df[[c_post]][nr_m], na.rm = TRUE),
    nonCR_med_Delta    = median(d_raw[nr_m], na.rm = TRUE),
    nonCR_med_Delta_SD = median(d_sd[nr_m], na.rm = TRUE),
    nonCR_paired_P     = p_nr,
    delta_CR_vs_nonCR_P = p_bt,
    stringsAsFactors   = FALSE
  )
})
remodel_summary <- do.call(rbind, remodel_rows)
write.csv(pair_df,         file.path(out_dir, "hospital_paired_posttx_patient_level_27pts.csv"), row.names = FALSE)
write.csv(remodel_summary, file.path(out_dir, "hospital_paired_posttx_remodeling_8hallmarks.csv"), row.names = FALSE)

cat("\n=== Paired post-treatment remodelling summary (n =", nrow(pair_df), "patients) ===\n")
print(remodel_summary)
cat("Completed routine H&E complete-case evaluation, external TCGA-BLCA validation and post-treatment remodelling.\n")
