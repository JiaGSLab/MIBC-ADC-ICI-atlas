#!/usr/bin/env Rscript

# ==============================================================================
# 04_plasticity_deg_and_rtk_screen.R
# Within-patient high- vs low-plasticity paired edgeR v4 QL differential
# expression (unbiased discovery of IGF1R; n = 24), patient-level IGF1R vs MP4
# correlation (Fig. 3f), IGF1 compartment cellular source summary (Fig. 3h),
# exact 23 expressed human RTK clinical screen (Supp. Fig. 5a), canonical ADC
# escape genes with 95% CIs (Supp. Fig. 3e), and malignant MP vs non-epithelial
# TME orthogonality (Supp. Fig. 3g).
# Manuscript mapping: Fig. 3d-f,h; Supplementary Fig. 3e,g; Supplementary Fig. 5a
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(qs2)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
mal_fp     <- "results/01_scRNAseq/malignant_plasticity/malignant_with_MP10_plasticity.qs"
seu_fp     <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
output_dir <- "results/01_scRNAseq/igf1r_and_rtk_screen"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Global median plasticity threshold (MP4 - MP9 = -0.400) retaining >= 20 cells/side in all 24 patients
plasticity_cutoff <- -0.400
min_cells_side    <- 20

# Exact 23 expressed human receptor tyrosine kinases (>=10% detection; matches S5a_23_Expressed_RTKs)
expressed_rtks <- c(
  "DDR1", "EGFR", "EPHA1", "EPHA2", "EPHA4", "EPHB3", "EPHB4", "EPHB6",
  "ERBB2", "ERBB3", "FGFR2", "FGFR3", "IGF1R", "INSR", "KIT", "LMTK2",
  "MERTK", "MET", "MST1R", "PTK7", "RYK", "STYK1", "TYRO3"
)
stopifnot(length(unique(expressed_rtks)) == 23)

# Canonical ADC bypass/escape genes (alternative targets, lysosomal cleavage, efflux pumps)
adc_escape_genes <- c("IGF1R", "INSR", "ERBB2", "NECTIN4", "TACSTD2", "CTSB", "ABCB1", "ABCG2")

# Helper to add Wald-style 95% CI on log2FC from edgeR glmQLFTest table
add_edger_ci95 <- function(tab) {
  z_val <- sqrt(pmax(tab$F, 0))
  se    <- ifelse(z_val > 1e-8, abs(tab$logFC) / z_val, NA_real_)
  tab$SE_logFC  <- se
  tab$CI95_low  <- tab$logFC - 1.96 * se
  tab$CI95_high <- tab$logFC + 1.96 * se
  return(tab)
}

# ------------------------------------------------------------------------------
# 1. Within-patient high- vs low-plasticity paired edgeR v4 QL (n = 24 tumours)
# ------------------------------------------------------------------------------
mal     <- qs_read(mal_fp)
mal_pre <- subset(mal, subset = timepoint == "Pre")

mal_pre$plast_state <- ifelse(mal_pre$plasticity >= plasticity_cutoff, "High", "Low")
cnt_mat <- GetAssayData(mal_pre, assay = "RNA", layer = "counts")

# Retain genes detected in >=1% of malignant nuclei in >=50% of baseline tumours (12,214 genes)
pts <- sort(unique(mal_pre$patient_id))
det_frac <- sapply(pts, function(p) {
  idx <- which(mal_pre$patient_id == p)
  rowMeans(cnt_mat[, idx, drop = FALSE] > 0) >= 0.01
})
keep_genes <- rowMeans(det_frac) >= 0.50
cnt_use    <- cnt_mat[keep_genes, , drop = FALSE]
cat("Genes entering within-patient paired edgeR:", nrow(cnt_use), "\n")

# Construct 24 patients x (Low / High) = 48 pseudobulk profiles
pb_list <- list()
meta_pb <- list()
for (p in pts) {
  for (st in c("Low", "High")) {
    idx <- which(mal_pre$patient_id == p & mal_pre$plast_state == st)
    stopifnot(length(idx) >= min_cells_side)
    key <- paste0(p, "_", st)
    pb_list[[key]] <- Matrix::rowSums(cnt_use[, idx, drop = FALSE])
    meta_pb[[key]] <- data.frame(sample = key, patient_id = p, state = st, stringsAsFactors = FALSE)
  }
}

pb_mat  <- do.call(cbind, pb_list)
pb_meta <- do.call(rbind, meta_pb)
pb_meta$patient_id <- factor(pb_meta$patient_id)
pb_meta$state      <- factor(pb_meta$state, levels = c("Low", "High"))

y <- DGEList(counts = pb_mat)
y <- calcNormFactors(y)
design <- model.matrix(~ patient_id + state, data = pb_meta)
y   <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "stateHigh")

deg_paired      <- add_edger_ci95(topTags(qlf, n = Inf)$table)
deg_paired$gene <- rownames(deg_paired)
write.csv(deg_paired, file.path(output_dir, "within_patient_High_vs_Low_plasticity_edgeR_all.csv"),
          row.names = FALSE)

cat("Within-patient paired edgeR key RTK results:\n")
print(deg_paired[deg_paired$gene %in% c("IGF1R", "ERBB2", "ERBB3", "INSR"),
                 c("gene", "logFC", "CI95_low", "CI95_high", "PValue", "FDR")])

# Paired patient-level log2(CPM + 1) IGF1R test (Fig. 3e)
log_cpm <- cpm(y, log = TRUE, prior.count = 1)
igf1r_pair <- data.frame(
  patient_id = pts,
  Low  = as.numeric(log_cpm["IGF1R", paste0(pts, "_Low")]),
  High = as.numeric(log_cpm["IGF1R", paste0(pts, "_High")]),
  stringsAsFactors = FALSE
)
cat(sprintf("IGF1R High vs Low plasticity median log2(CPM+1): %.2f -> %.2f (%d/%d elevated), paired Wilcoxon P = %.4g\n",
            median(igf1r_pair$Low), median(igf1r_pair$High),
            sum(igf1r_pair$High > igf1r_pair$Low), nrow(igf1r_pair),
            wilcox.test(igf1r_pair$High, igf1r_pair$Low, paired = TRUE)$p.value))
write.csv(igf1r_pair, file.path(output_dir, "within_patient_IGF1R_paired_logCPM.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Baseline clinical non-CR vs CR pseudobulk screen (23 RTKs + ADC escape + Fig. 3f)
# ------------------------------------------------------------------------------
pb_pt_mat <- sapply(pts, function(p) {
  idx <- which(mal_pre$patient_id == p)
  Matrix::rowSums(cnt_use[, idx, drop = FALSE])
})
pt_outcome <- mal_pre@meta.data %>%
  distinct(patient_id, outcome) %>%
  arrange(match(patient_id, pts))

y_clin <- DGEList(counts = pb_pt_mat)
y_clin <- calcNormFactors(y_clin)
des_clin <- model.matrix(~ factor(pt_outcome$outcome, levels = c("CR", "non-CR")))
y_clin   <- estimateDisp(y_clin, des_clin)
fit_clin <- glmQLFit(y_clin, des_clin)
qlf_clin <- glmQLFTest(fit_clin, coef = 2)

deg_clin      <- add_edger_ci95(topTags(qlf_clin, n = Inf)$table)
deg_clin$gene <- rownames(deg_clin)

# Family-wise BH-FDR across the exact 23 expressed human RTKs (Supp. Fig. 5a)
rtk_res <- deg_clin %>%
  filter(gene %in% expressed_rtks) %>%
  mutate(FDR_rtk_family = p.adjust(PValue, method = "BH")) %>%
  arrange(PValue)
write.csv(rtk_res, file.path(output_dir, "clinical_nonCR_vs_CR_23RTK_screen.csv"), row.names = FALSE)

# Canonical ADC escape / bypass genes with 95% CIs (Supp. Fig. 3e)
adc_res <- deg_clin %>% filter(gene %in% adc_escape_genes)
write.csv(adc_res, file.path(output_dir, "clinical_nonCR_vs_CR_ADC_escape_genes_CI95.csv"), row.names = FALSE)

# Fig. 3f: Patient-level correlation of malignant IGF1R log2(CPM+1) against MP1-MP10 & plasticity
pt_log_cpm <- cpm(y_clin, log = TRUE, prior.count = 1)
mp_pre <- mal_pre@meta.data %>%
  group_by(patient_id, outcome) %>%
  summarise(across(all_of(c(paste0("MP", 1:10), "plasticity")), mean, na.rm = TRUE), .groups = "drop") %>%
  mutate(IGF1R_logCPM = as.numeric(pt_log_cpm["IGF1R", patient_id]))

igf1r_mp_cor <- do.call(rbind, lapply(c(paste0("MP", 1:10), "plasticity"), function(mp) {
  ct <- suppressWarnings(cor.test(mp_pre$IGF1R_logCPM, mp_pre[[mp]], method = "spearman"))
  data.frame(program = mp, spearman_rho = unname(ct$estimate), p_val = ct$p.value,
             stringsAsFactors = FALSE)
}))
igf1r_mp_cor$fdr <- p.adjust(igf1r_mp_cor$p_val, method = "BH")
write.csv(mp_pre,       file.path(output_dir, "baseline24_IGF1R_vs_MP10_patients.csv"), row.names = FALSE)
write.csv(igf1r_mp_cor, file.path(output_dir, "baseline24_IGF1R_vs_MP10_Spearman.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. IGF1 cellular source across 8 compartments (Fig. 3h) & TME orthogonality (Supp. Fig. 3g)
# ------------------------------------------------------------------------------
seu     <- qs_read(seu_fp)
seu_pre <- subset(seu, subset = timepoint == "Pre")

if ("IGF1" %in% rownames(seu_pre)) {
  igf1_cnt <- as.numeric(GetAssayData(seu_pre, assay = "RNA", layer = "counts")["IGF1", ])
  igf1_dat <- as.numeric(GetAssayData(seu_pre, assay = "RNA", layer = "data")["IGF1", ])
  igf1_comp <- data.frame(
    patient_id  = seu_pre$patient_id,
    compartment = seu_pre$compartment,
    igf1_pos    = igf1_cnt > 0,
    igf1_expr   = igf1_dat,
    stringsAsFactors = FALSE
  ) %>%
    group_by(patient_id, compartment) %>%
    summarise(
      n_cells       = n(),
      pct_igf1_pos  = 100 * mean(igf1_pos),
      mean_lognorm  = mean(igf1_expr),
      .groups = "drop"
    )
  write.csv(igf1_comp, file.path(output_dir, "fig3h_IGF1_cellular_source_8compartments.csv"), row.names = FALSE)
}

# Non-epithelial TME subtype denominator (Pct_of_NonEpithelial_TME; matches Supp. Fig. 3g)
tme_pre <- seu_pre@meta.data %>%
  filter(!compartment %in% c("Malignant", "Epithelial")) %>%
  count(patient_id, subcluster, name = "n") %>%
  group_by(patient_id) %>%
  mutate(pct_non_epi_tme = 100 * n / sum(n)) %>%
  ungroup() %>%
  select(patient_id, subcluster, pct_non_epi_tme) %>%
  pivot_wider(names_from = subcluster, values_from = pct_non_epi_tme, values_fill = 0)

merged_ortho <- inner_join(mp_pre, tme_pre, by = "patient_id")
mp_cols  <- c(paste0("MP", 1:10), "plasticity")
tme_cols <- setdiff(colnames(tme_pre), "patient_id")

ortho_rows <- lapply(mp_cols, function(mp) {
  p_vec   <- numeric(length(tme_cols))
  rho_vec <- numeric(length(tme_cols))
  for (i in seq_along(tme_cols)) {
    ct <- suppressWarnings(cor.test(merged_ortho[[mp]], merged_ortho[[tme_cols[i]]], method = "spearman"))
    rho_vec[i] <- unname(ct$estimate)
    p_vec[i]   <- ct$p.value
  }
  data.frame(
    program      = mp,
    tme_subtype  = tme_cols,
    spearman_rho = rho_vec,
    p_val        = p_vec,
    q_val        = p.adjust(p_vec, method = "BH"),
    stringsAsFactors = FALSE
  )
})
ortho_df <- do.call(rbind, ortho_rows)
write.csv(ortho_df, file.path(output_dir, "malignant_MP_vs_NonEpithelial_TME_orthogonality.csv"),
          row.names = FALSE)
cat("Completed IGF1R target discovery, 23-RTK screen, IGF1 source summary and TME orthogonality.\n")
