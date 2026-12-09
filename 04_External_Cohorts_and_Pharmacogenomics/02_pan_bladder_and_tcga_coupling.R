#!/usr/bin/env Rscript

# ==============================================================================
# 02_pan_bladder_and_tcga_coupling.R
# Cross-cohort transcriptional coupling of plasticity/MP4/MP9 with ERBB2, IGF1R,
# PAPPA, and MMP2 across 5 independent bladder cancer cohorts (n = 1,447, with
# GSE176307 deduplicated by unique patient to n = 89) and 11 TCGA epithelial
# cancers (n = 4,935, including LUSC n = 484) with raw + ESTIMATE purity-adjusted
# Spearman correlations (and 95% bootstrap CIs), plus external bladder snRNA-seq
# replication (GSE169379: n = 25 malignant; n = 17 paired niche log2FC).
# Manuscript mapping: Fig. 3h; Supplementary Fig. 3h-i; Supplementary Fig. 5b,h
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(ppcor)
  library(dplyr)
  library(tidyr)
  library(qs2)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
blca5_dir   <- "data/Public_Cohorts/Five_Bladder_Cohorts"
tcga11_dir  <- "data/Public_Cohorts/TCGA_11_Epithelial_Cancers"
gse169_fp   <- "data/Public_Cohorts/GSE169379_snRNAseq/GSE169379_annotated.qs"
mp_genes_fp <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
output_dir  <- "results/04_External_Cohorts/pan_bladder_tcga_and_snRNA"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_boot          <- 2000
bladder_cohorts <- c("TCGA-BLCA", "IMvigor210", "GSE32894", "GSE87304", "GSE176307")

# Exact 11 TCGA epithelial cancers matching Source Data S3i_PanTCGA_11Cancers (n = 4,935)
tcga11_cohorts <- c(
  "BLCA", "BRCA", "STAD", "ESCA", "LUAD", "LUSC",
  "COAD", "UCEC", "CESC", "OV",   "HNSC"
)

mp_df      <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_key_col <- if ("MP_id" %in% colnames(mp_df)) "MP_id" else "mp_name"
mp_list    <- split(mp_df$gene, mp_df[[mp_key_col]])

# ------------------------------------------------------------------------------
# 1. Helper: bulk MP4/MP9/plasticity raw & purity-adjusted Spearman + 95% CIs
# ------------------------------------------------------------------------------
boot_spearman_ci <- function(x, y, n_boot = 2000) {
  br <- replicate(n_boot, {
    idx <- sample.int(length(x), replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  })
  quantile(br, probs = c(0.025, 0.975), na.rm = TRUE)
}

eval_bulk_cohort <- function(expr_mat, purity_vec, cohort_name, n_boot = 2000) {
  g4    <- intersect(mp_list$MP4, rownames(expr_mat))
  g9    <- intersect(mp_list$MP9, rownames(expr_mat))
  mp4   <- colMeans(t(scale(t(expr_mat[g4, , drop = FALSE]))), na.rm = TRUE)
  mp9   <- colMeans(t(scale(t(expr_mat[g9, , drop = FALSE]))), na.rm = TRUE)
  plast <- mp4 - mp9

  pairs_to_test <- list(
    list(name = "Plasticity_vs_ERBB2", x = plast, y = as.numeric(expr_mat["ERBB2", ])),
    list(name = "MP9_vs_ERBB2",        x = mp9,   y = as.numeric(expr_mat["ERBB2", ])),
    list(name = "MP4_vs_IGF1R",        x = mp4,   y = as.numeric(expr_mat["IGF1R", ])),
    list(name = "MP4_vs_PAPPA",        x = mp4,   y = if ("PAPPA" %in% rownames(expr_mat)) as.numeric(expr_mat["PAPPA", ]) else NA),
    list(name = "MP4_vs_MMP2",         x = mp4,   y = if ("MMP2"  %in% rownames(expr_mat)) as.numeric(expr_mat["MMP2",  ]) else NA)
  )

  rows <- list()
  for (pr in pairs_to_test) {
    if (all(is.na(pr$y))) next

    # Unadjusted Spearman computed on all samples with non-missing x and y (no purity drop)
    ok_raw <- complete.cases(pr$x, pr$y)
    ct     <- suppressWarnings(cor.test(pr$x[ok_raw], pr$y[ok_raw], method = "spearman", exact = FALSE))
    ci_raw <- boot_spearman_ci(pr$x[ok_raw], pr$y[ok_raw], n_boot = n_boot)

    # ESTIMATE tumour-purity-adjusted Spearman partial correlation
    ok_pur <- complete.cases(pr$x, pr$y, purity_vec)
    if (sum(ok_pur) >= 10) {
      pc <- ppcor::pcor.test(pr$x[ok_pur], pr$y[ok_pur], purity_vec[ok_pur], method = "spearman")
      rho_pur <- pc$estimate
      p_pur   <- pc$p.value
    } else {
      rho_pur <- NA_real_
      p_pur   <- NA_real_
    }

    rows[[pr$name]] <- data.frame(
      cohort      = cohort_name,
      pair        = pr$name,
      n_raw       = sum(ok_raw),
      rho_raw     = unname(ct$estimate),
      ci95_low    = unname(ci_raw[1]),
      ci95_high   = unname(ci_raw[2]),
      p_raw       = ct$p.value,
      n_purity    = sum(ok_pur),
      rho_purity  = rho_pur,
      p_purity    = p_pur,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

# ------------------------------------------------------------------------------
# 2. Five independent bladder cancer bulk cohorts (n = 1,447; GSE176307
#    deduplicated to n = 89 unique patients with RNA-seq)
# ------------------------------------------------------------------------------
blca5_res <- lapply(bladder_cohorts, function(coh) {
  obj      <- readRDS(file.path(blca5_dir, paste0(coh, "_expr_and_ESTIMATE.rds")))
  expr_mat <- obj$expr_log2
  pur_vec  <- obj$estimate_purity
  if (coh == "GSE176307") {
    pt_ids   <- if (!is.null(obj$patient_id)) obj$patient_id else colnames(expr_mat)
    keep     <- !duplicated(pt_ids)
    expr_mat <- expr_mat[, keep, drop = FALSE]
    if (!is.null(pur_vec)) pur_vec <- pur_vec[keep]
  }
  eval_bulk_cohort(expr_mat, pur_vec, coh, n_boot = n_boot)
})
blca5_df <- do.call(rbind, blca5_res)
write.csv(blca5_df, file.path(output_dir, "five_bladder_cohorts_coupling_1447.csv"), row.names = FALSE)
cat("=== Five bladder cancer cohorts (n = 1,447) ===\n")
print(blca5_df %>% filter(pair %in% c("Plasticity_vs_ERBB2", "MP9_vs_ERBB2", "MP4_vs_IGF1R")))

# ------------------------------------------------------------------------------
# 3. Eleven TCGA epithelial cancers (n = 4,935; includes LUSC n = 484)
# ------------------------------------------------------------------------------
tcga11_res <- lapply(tcga11_cohorts, function(ct) {
  obj <- readRDS(file.path(tcga11_dir, paste0("TCGA_", ct, "_expr_and_ESTIMATE.rds")))
  eval_bulk_cohort(obj$expr_log2, obj$estimate_purity, paste0("TCGA-", ct), n_boot = n_boot)
})
tcga11_df <- do.call(rbind, tcga11_res)
write.csv(tcga11_df, file.path(output_dir, "tcga_11_epithelial_cancers_4935.csv"), row.names = FALSE)
cat("\n=== Eleven TCGA epithelial cancers (n = 4,935): Plasticity vs ERBB2 ===\n")
print(tcga11_df %>% filter(pair == "Plasticity_vs_ERBB2"))

# ------------------------------------------------------------------------------
# 4. External bladder cancer snRNA-seq replication (GSE169379)
#    4A. Malignant MP4-IGF1R patient-level coupling (n = 25)
#    4B. Paired stromal/myeloid vs endothelial log2 fold enrichment (n = 17)
# ------------------------------------------------------------------------------
if (file.exists(gse169_fp)) {
  cat("\nRunning external bladder cancer snRNA-seq replication (GSE169379)...\n")
  gse <- qs_read(gse169_fp)
  lin_col <- if ("compartment" %in% colnames(gse@meta.data)) "compartment" else "major_lineage"
  gse$lin_use <- as.character(gse@meta.data[[lin_col]])

  # 4A. Malignant nuclei (n = 25 patients)
  gse_mal <- subset(gse, subset = lin_use == "Malignant")
  gse_mal <- AddModuleScore_UCell(gse_mal, features = mp_list[c("MP4", "MP9")], name = "")
  ex_mal  <- GetAssayData(gse_mal, layer = "data")
  gse_mal$IGF1R_expr <- as.numeric(ex_mal["IGF1R", ])
  gse_mal$ERBB2_expr <- as.numeric(ex_mal["ERBB2", ])

  pt_mal <- gse_mal@meta.data %>%
    group_by(patient_id) %>%
    summarise(
      n_cells = n(),
      MP4     = mean(MP4),
      MP9     = mean(MP9),
      plast   = mean(MP4 - MP9),
      IGF1R   = mean(IGF1R_expr),
      ERBB2   = mean(ERBB2_expr),
      .groups = "drop"
    ) %>%
    filter(n_cells >= 20)

  ct_igf <- suppressWarnings(cor.test(pt_mal$MP4, pt_mal$IGF1R, method = "spearman", exact = FALSE))
  ci_igf <- boot_spearman_ci(pt_mal$MP4, pt_mal$IGF1R, n_boot = n_boot)
  cat(sprintf("GSE169379 malignant (n = %d): MP4 vs IGF1R rho = %.3f (95%% CI %.3f-%.3f), P = %.4g\n",
              nrow(pt_mal), unname(ct_igf$estimate), ci_igf[1], ci_igf[2], ct_igf$p.value))
  write.csv(pt_mal, file.path(output_dir, "GSE169379_malignant_MP4_IGF1R_25pts.csv"), row.names = FALSE)

  # 4B. Paired tumour-level pseudobulk CPM & log2 fold enrichment over Endothelial (n = 17; Supp. Fig. 5h)
  cnt_all <- GetAssayData(gse, layer = "counts")
  lib_sz  <- Matrix::colSums(cnt_all)
  cpm_g   <- function(g) if (g %in% rownames(cnt_all)) as.numeric(cnt_all[g, ]) / pmax(lib_sz, 1) * 1e6 else rep(0, ncol(cnt_all))

  meta_l <- gse@meta.data %>%
    mutate(
      IGF1_cpm  = cpm_g("IGF1"),
      PAPPA_cpm = cpm_g("PAPPA"),
      MMP2_cpm  = cpm_g("MMP2")
    ) %>%
    filter(lin_use %in% c("Myeloid", "Fibroblast", "Endothelial")) %>%
    group_by(patient_id, lin_use) %>%
    summarise(
      n_cells   = n(),
      IGF1_cpm  = mean(IGF1_cpm),
      PAPPA_cpm = mean(PAPPA_cpm),
      MMP2_cpm  = mean(MMP2_cpm),
      .groups   = "drop"
    ) %>%
    filter(n_cells >= 10)

  pts_3 <- meta_l %>% group_by(patient_id) %>% filter(n() == 3) %>% pull(patient_id) %>% unique()
  paired_niche <- meta_l %>% filter(patient_id %in% pts_3)

  w_igf1  <- pivot_wider(paired_niche %>% select(patient_id, lin_use, IGF1_cpm),  names_from = lin_use, values_from = IGF1_cpm)
  w_pappa <- pivot_wider(paired_niche %>% select(patient_id, lin_use, PAPPA_cpm), names_from = lin_use, values_from = PAPPA_cpm)
  w_mmp2  <- pivot_wider(paired_niche %>% select(patient_id, lin_use, MMP2_cpm),  names_from = lin_use, values_from = MMP2_cpm)

  niche_fc <- data.frame(
    patient_id             = w_igf1$patient_id,
    log2FC_Myeloid_IGF1    = log2((w_igf1$Myeloid     + 1) / (w_igf1$Endothelial  + 1)),
    log2FC_Fibro_PAPPA     = log2((w_pappa$Fibroblast + 1) / (w_pappa$Endothelial + 1)),
    log2FC_Fibro_MMP2      = log2((w_mmp2$Fibroblast  + 1) / (w_mmp2$Endothelial  + 1)),
    stringsAsFactors       = FALSE
  )

  cat(sprintf("GSE169379 paired niche (n = %d): Myeloid/Endo IGF1 median log2FC = %.2f, P = %.4g\n",
              nrow(niche_fc), median(niche_fc$log2FC_Myeloid_IGF1),
              wilcox.test(w_igf1$Myeloid, w_igf1$Endothelial, paired = TRUE)$p.value))
  cat(sprintf("GSE169379 paired niche (n = %d): Fibro/Endo PAPPA median log2FC = %.2f, P = %.4g\n",
              nrow(niche_fc), median(niche_fc$log2FC_Fibro_PAPPA),
              wilcox.test(w_pappa$Fibroblast, w_pappa$Endothelial, paired = TRUE)$p.value))
  cat(sprintf("GSE169379 paired niche (n = %d): Fibro/Endo MMP2 median log2FC = %.2f, P = %.4g\n",
              nrow(niche_fc), median(niche_fc$log2FC_Fibro_MMP2),
              wilcox.test(w_mmp2$Fibroblast, w_mmp2$Endothelial, paired = TRUE)$p.value))

  write.csv(paired_niche, file.path(output_dir, "GSE169379_stromal_niche_17pts_cpm.csv"), row.names = FALSE)
  write.csv(niche_fc,     file.path(output_dir, "GSE169379_stromal_niche_17pts_log2FC.csv"), row.names = FALSE)
}

cat("Completed pan-bladder, Pan-TCGA and GSE169379 snRNA-seq coupling analyses.\n")
