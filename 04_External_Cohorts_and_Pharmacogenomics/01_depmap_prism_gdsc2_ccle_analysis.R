#!/usr/bin/env Rscript

# ==============================================================================
# 01_depmap_prism_gdsc2_ccle_analysis.R
# Stroma-free pharmacogenomic validation across human cancer cell lines:
#   - DepMap bladder expression (n = 37) & CRISPR Chronos dependency (n = 34)
#   - PRISM linsitinib viability in bladder cancer cell lines (n = 24 vs MP4)
#   - Histology-pure urothelial & squamous GDSC2 IGF1R-3801 (n = 58 vs MP4) &
#     cisplatin (n = 62 vs plasticity; bladder n = 16) ln(IC50)
#   - Unified 16-lineage true carcinoma CCLE RPPA (n = 565; bladder n = 24):
#     HER2, IRS1, pAKT Thr308 & pAKT Ser473 against plasticity (MP4 - MP9)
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

# Unified 16 true carcinoma/epithelial lineages (excludes Skin melanoma & Pleura
# mesothelioma, includes Cervix; n = 565 with CCLE RPPA across HER2, IRS1,
# pAKT Thr308 and pAKT Ser473)
carcinoma_16_lineages <- c(
  "Bladder/Urinary Tract",
  "Head and Neck",
  "Esophagus/Stomach",
  "Cervix",
  "Breast",
  "Lung",
  "Bowel",
  "Ovary/Fallopian Tube",
  "Uterus",
  "Prostate",
  "Pancreas",
  "Kidney",
  "Liver",
  "Biliary Tract",
  "Thyroid",
  "Ampulla of Vater"
)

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
  left_join(meta_ccle %>% select(ModelID, OncotreeLineage, OncotreePrimaryDisease),
            by = "ModelID") %>%
  mutate(
    is_Epithelial = OncotreeLineage %in% carcinoma_16_lineages,
    is_Urothelial_Squamous = OncotreeLineage == "Bladder/Urinary Tract" |
      grepl("Squamous", OncotreePrimaryDisease, ignore.case = TRUE)
  )

bladder_df   <- cell_df %>% filter(OncotreeLineage == "Bladder/Urinary Tract")
uro_squam_df <- cell_df %>% filter(is_Urothelial_Squamous)
carc_df      <- cell_df %>% filter(is_Epithelial)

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
# 4. PRISM linsitinib (bladder only, n = 24) and histology-pure urothelial /
#    squamous GDSC2 IGF1R-3801 (n = 58) & cisplatin (n = 62; bladder n = 16)
# ------------------------------------------------------------------------------
prism_df <- read.csv(file.path(data_dir, "PRISM_linsitinib_viability.csv"), stringsAsFactors = FALSE)
bl_pr    <- inner_join(bladder_df, prism_df, by = "ModelID")

res_list[["prism_blca_linsitinib"]] <- spearman_with_ci(
  bl_pr$MP4, bl_pr$linsitinib_log2fc,
  "PRISM Bladder (n=24): MP4 vs Linsitinib viability", n_boot
)

gdsc_df <- read.csv(file.path(data_dir, "GDSC2_IGF1R3801_Cisplatin_lnIC50.csv"), stringsAsFactors = FALSE)
us_igf  <- inner_join(uro_squam_df, gdsc_df %>% filter(drug == "IGF1R_3801"), by = "ModelID")
us_cis  <- inner_join(uro_squam_df, gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")
bl_cis  <- inner_join(bladder_df,   gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")

res_list[["gdsc2_igf1r3801"]] <- spearman_with_ci(
  us_igf$MP4, us_igf$ln_IC50,
  "GDSC2 Urothelial/Squamous (n=58): MP4 vs IGF1R-3801 ln(IC50)", n_boot
)
res_list[["gdsc2_cisplatin_uro_squam"]] <- spearman_with_ci(
  us_cis$plasticity, us_cis$ln_IC50,
  "GDSC2 Urothelial/Squamous (n=62): Plasticity vs Cisplatin ln(IC50)", n_boot
)
res_list[["gdsc2_cisplatin_blca"]] <- spearman_with_ci(
  bl_cis$plasticity, bl_cis$ln_IC50,
  "GDSC2 Bladder (n=16): Plasticity vs Cisplatin ln(IC50)", n_boot
)

# ------------------------------------------------------------------------------
# 5. Unified 16-lineage carcinoma CCLE RPPA protein / phosphoprotein validation
#    (Fig. 2h, Fig. 3g): all 4 proteins (HER2, IRS1, Akt_pT308, Akt_pS473)
#    evaluated against Plasticity (MP4 - MP9) in the same n = 565 denominator
# ------------------------------------------------------------------------------
rppa_df   <- read.csv(file.path(data_dir, "CCLE_RPPA_20180123.csv"),
                      row.names = 1, check.names = FALSE)
carc_rppa <- carc_df    %>% filter(ModelID %in% rownames(rppa_df))
bl_rppa   <- bladder_df %>% filter(ModelID %in% rownames(rppa_df))

res_list[["rppa_carc_HER2"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "HER2"],
  "CCLE RPPA Carcinoma (16 lineages, n=565): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_blca_HER2"]] <- spearman_with_ci(
  bl_rppa$plasticity, rppa_df[bl_rppa$ModelID, "HER2"],
  "CCLE RPPA Bladder (n=24): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_carc_Plasticity_IRS1"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "IRS1"],
  "CCLE RPPA Carcinoma (16 lineages, n=565): Plasticity vs IRS1 protein", n_boot
)
res_list[["rppa_carc_Plasticity_pAKT_T308"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "Akt_pT308"],
  "CCLE RPPA Carcinoma (16 lineages, n=565): Plasticity vs pAKT Thr308", n_boot
)
res_list[["rppa_carc_Plasticity_pAKT_S473"]] <- spearman_with_ci(
  carc_rppa$plasticity, rppa_df[carc_rppa$ModelID, "Akt_pS473"],
  "CCLE RPPA Carcinoma (16 lineages, n=565): Plasticity vs pAKT Ser473", n_boot
)

summary_all <- do.call(rbind, res_list)
write.csv(summary_all, file.path(output_dir, "pharmacogenomics_spearman_summary.csv"), row.names = FALSE)
print(summary_all)
cat("Completed DepMap, PRISM, GDSC2 and unified 16-lineage carcinoma CCLE RPPA analyses.\n")
