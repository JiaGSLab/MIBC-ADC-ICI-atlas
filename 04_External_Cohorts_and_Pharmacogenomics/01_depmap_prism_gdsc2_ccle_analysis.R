#!/usr/bin/env Rscript

# ==============================================================================
# 01_depmap_prism_gdsc2_ccle_analysis.R
# Stroma-free pharmacogenomic validation across human cancer cell lines:
#   - DepMap bladder expression (n = 37) & CRISPR Chronos dependency (n = 34)
#   - PRISM linsitinib viability (bladder n = 24; 4 stratified epithelial lineages n = 95)
#   - GDSC2 IGF1R-3801 (n = 86) & cisplatin (n = 92; bladder n = 16) ln(IC50)
#   - Epithelial CCLE RPPA HER2 (n = 624; bladder n = 24), IRS1 (n = 563) &
#     pAKT Thr308 (n = 117) / Ser473 (n = 563) against plasticity / MP4
# Manuscript mapping: Fig. 2g-h; Fig. 3g; Supplementary Fig. 6f
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
data_dir    <- "data/Public_Cohorts/DepMap_CCLE_PRISM_GDSC2"
mp_genes_fp <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
output_dir  <- "results/04_External_Cohorts/pharmacogenomics"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_boot <- 2000

# Exact 4 stratified epithelial lineages (excludes Lung adenocarcinoma/SCLC & Skin melanoma)
stratified_lineages <- c(
  "Bladder/Urinary Tract",
  "Head and Neck",
  "Esophagus/Stomach",
  "Cervix"
)

# Exact 17 epithelial lineages (Fig. 2h RPPA HER2, n = 624)
epithelial_17_lineages <- c(
  "Lung", "Esophagus/Stomach", "Bowel", "Skin", "Breast",
  "Ovary/Fallopian Tube", "Pancreas", "Head and Neck", "Uterus",
  "Bladder/Urinary Tract", "Kidney", "Liver", "Thyroid",
  "Pleura", "Prostate", "Biliary Tract", "Ampulla of Vater"
)

# Exact 15 carcinoma lineages (excludes Skin, Pleura, Ampulla of Vater; Fig. 3g RPPA IRS1 & pAKT S473, n = 563)
carcinoma_15_lineages <- setdiff(epithelial_17_lineages, c("Skin", "Pleura", "Ampulla of Vater"))

# ------------------------------------------------------------------------------
# 1. Helper functions: bulk MP scoring and Spearman correlation with 95% CI
# ------------------------------------------------------------------------------
score_mp_bulk <- function(expr_mat, genes) {
  g_use <- intersect(genes, rownames(expr_mat))
  z_mat <- t(scale(t(expr_mat[g_use, , drop = FALSE])))
  colMeans(z_mat, na.rm = TRUE)
}

spearman_with_ci <- function(x, y, label = "", n_boot = 2000) {
  ok <- complete.cases(x, y)
  x  <- x[ok]; y <- y[ok]
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  boot_r <- replicate(n_boot, {
    idx <- sample.int(length(x), replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  })
  ci <- quantile(boot_r, probs = c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    analysis = label,
    n        = length(x),
    rho      = unname(ct$estimate),
    ci_low   = unname(ci[1]),
    ci_high  = unname(ci[2]),
    p_value  = ct$p.value,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 2. Load DepMap expression and metadata; compute MP4, MP9, and plasticity
# ------------------------------------------------------------------------------
mp_df      <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_key_col <- if ("MP_id" %in% colnames(mp_df)) "MP_id" else "mp_name"
mp_list    <- split(mp_df$gene, mp_df[[mp_key_col]])

meta_ccle <- read.csv(file.path(data_dir, "Model.csv"), stringsAsFactors = FALSE)
expr_df   <- read.csv(file.path(data_dir, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"),
                      row.names = 1, check.names = FALSE)
colnames(expr_df) <- sub(" \\(.*$", "", colnames(expr_df))
expr_mat <- t(as.matrix(expr_df))

cell_df <- data.frame(
  ModelID = colnames(expr_mat),
  MP4     = score_mp_bulk(expr_mat, mp_list$MP4),
  MP9     = score_mp_bulk(expr_mat, mp_list$MP9),
  ERBB2   = as.numeric(expr_mat["ERBB2", ]),
  IGF1R   = as.numeric(expr_mat["IGF1R", ]),
  stringsAsFactors = FALSE
) %>%
  mutate(plasticity = MP4 - MP9) %>%
  left_join(meta_ccle %>% select(ModelID, OncotreeLineage, OncotreePrimaryDisease,
                                 any_of("is_Epithelial")), by = "ModelID")

if (!"is_Epithelial" %in% colnames(cell_df)) {
  cell_df$is_Epithelial <- cell_df$OncotreeLineage %in% epithelial_17_lineages
}

bladder_df <- cell_df %>% filter(OncotreeLineage == "Bladder/Urinary Tract")
strat_df   <- cell_df %>% filter(OncotreeLineage %in% stratified_lineages)
ep_df      <- cell_df %>% filter(as.logical(is_Epithelial))
carc_df    <- cell_df %>% filter(OncotreeLineage %in% carcinoma_15_lineages)

res_list <- list()

# 2A. DepMap bladder cancer cell lines stroma-free transcriptional coupling (n = 37)
res_list[["depmap_blca_plast_ERBB2"]] <- spearman_with_ci(
  bladder_df$plasticity, bladder_df$ERBB2,
  "DepMap Bladder: Plasticity vs ERBB2 mRNA", n_boot
)
res_list[["depmap_blca_MP4_IGF1R"]] <- spearman_with_ci(
  bladder_df$MP4, bladder_df$IGF1R,
  "DepMap Bladder: MP4 vs IGF1R mRNA", n_boot
)

# ------------------------------------------------------------------------------
# 3. DepMap CRISPR Chronos knockout dependency (bladder n = 34)
# ------------------------------------------------------------------------------
crispr_df <- read.csv(file.path(data_dir, "CRISPRGeneEffect.csv"),
                      row.names = 1, check.names = FALSE)
colnames(crispr_df) <- sub(" \\(.*$", "", colnames(crispr_df))

bl_cr <- bladder_df %>%
  filter(ModelID %in% rownames(crispr_df)) %>%
  mutate(
    Chronos_ERBB2 = crispr_df[ModelID, "ERBB2"],
    Chronos_IGF1R = crispr_df[ModelID, "IGF1R"]
  )

res_list[["crispr_blca_ERBB2"]] <- spearman_with_ci(
  bl_cr$plasticity, bl_cr$Chronos_ERBB2,
  "DepMap CRISPR Bladder: Plasticity vs ERBB2 Chronos", n_boot
)
res_list[["crispr_blca_IGF1R"]] <- spearman_with_ci(
  bl_cr$MP4, bl_cr$Chronos_IGF1R,
  "DepMap CRISPR Bladder: MP4 vs IGF1R Chronos", n_boot
)

# ------------------------------------------------------------------------------
# 4. PRISM linsitinib and GDSC2 IGF1R-3801 / cisplatin drug sensitivity
# ------------------------------------------------------------------------------
prism_df <- read.csv(file.path(data_dir, "PRISM_linsitinib_viability.csv"), stringsAsFactors = FALSE)
bl_pr    <- inner_join(bladder_df, prism_df, by = "ModelID")
st_pr    <- inner_join(strat_df,   prism_df, by = "ModelID")

res_list[["prism_blca_linsitinib"]] <- spearman_with_ci(
  bl_pr$MP4, bl_pr$linsitinib_log2fc,
  "PRISM Bladder: MP4 vs Linsitinib viability", n_boot
)
res_list[["prism_strat_linsitinib"]] <- spearman_with_ci(
  st_pr$MP4, st_pr$linsitinib_log2fc,
  "PRISM Stratified Epithelial (4 lineages): MP4 vs Linsitinib viability", n_boot
)

gdsc_df <- read.csv(file.path(data_dir, "GDSC2_IGF1R3801_Cisplatin_lnIC50.csv"), stringsAsFactors = FALSE)
st_igf  <- inner_join(strat_df,   gdsc_df %>% filter(drug == "IGF1R_3801"), by = "ModelID")
st_cis  <- inner_join(strat_df,   gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")
bl_cis  <- inner_join(bladder_df, gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")

res_list[["gdsc2_igf1r3801"]] <- spearman_with_ci(
  st_igf$MP4, st_igf$ln_IC50,
  "GDSC2 Stratified Epithelial (4 lineages): MP4 vs IGF1R-3801 ln(IC50)", n_boot
)
res_list[["gdsc2_cisplatin_strat"]] <- spearman_with_ci(
  st_cis$plasticity, st_cis$ln_IC50,
  "GDSC2 Stratified Epithelial (4 lineages): Plasticity vs Cisplatin ln(IC50)", n_boot
)
res_list[["gdsc2_cisplatin_blca"]] <- spearman_with_ci(
  bl_cis$plasticity, bl_cis$ln_IC50,
  "GDSC2 Bladder: Plasticity vs Cisplatin ln(IC50)", n_boot
)

# ------------------------------------------------------------------------------
# 5. Epithelial CCLE RPPA protein / phosphoprotein validation (Fig. 2h, Fig. 3g)
#    Uses Plasticity (MP4 - MP9) across exact cohort denominators:
#      - 17 epithelial lineages (n = 624) for HER2 protein (Fig. 2h)
#      - 15 carcinoma lineages (n = 563) for IRS1 & pAKT Ser473 (Fig. 3g)
#      - 4 stratified epithelial lineages (n = 117) for pAKT Thr308 (Fig. 3g)
# ------------------------------------------------------------------------------
rppa_df   <- read.csv(file.path(data_dir, "CCLE_RPPA_20180123.csv"),
                      row.names = 1, check.names = FALSE)
ep_rppa   <- ep_df      %>% filter(ModelID %in% rownames(rppa_df))
carc_rppa <- carc_df    %>% filter(ModelID %in% rownames(rppa_df))
st_rppa   <- strat_df   %>% filter(ModelID %in% rownames(rppa_df))
bl_rppa   <- bladder_df %>% filter(ModelID %in% rownames(rppa_df))

res_list[["rppa_ep_HER2"]] <- spearman_with_ci(
  ep_rppa$plasticity, rppa_df[ep_rppa$ModelID, "HER2"],
  "CCLE RPPA Pan-Epithelial (17 lineages, n=624): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_blca_HER2"]] <- spearman_with_ci(
  bl_rppa$plasticity, rppa_df[bl_rppa$ModelID, "HER2"],
  "CCLE RPPA Bladder (n=24): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_carc_Plasticity_IRS1"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "IRS1"],
  "CCLE RPPA Carcinoma (15 lineages, n=563): Plasticity vs IRS1 protein", n_boot
)
res_list[["rppa_strat_Plasticity_pAKT_T308"]] <- spearman_with_ci(
  st_rppa$plasticity, rppa_df[st_rppa$ModelID, "Akt_pT308"],
  "CCLE RPPA Stratified Epithelial (4 lineages, n=117): Plasticity vs pAKT Thr308", n_boot
)
res_list[["rppa_carc_Plasticity_pAKT_S473"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "Akt_pS473"],
  "CCLE RPPA Carcinoma (15 lineages, n=563): Plasticity vs pAKT Ser473", n_boot
)

summary_all <- do.call(rbind, res_list)
write.csv(summary_all, file.path(output_dir, "pharmacogenomics_spearman_summary.csv"), row.names = FALSE)
print(summary_all)
cat("Completed DepMap, PRISM, GDSC2 and epithelial CCLE RPPA analyses.\n")
