#!/usr/bin/env Rscript

# ============================================================
# 01_depmap_prism_gdsc2_ccle_analysis.R
# 无基质细胞系药理基因组学验证:
# DepMap 膀胱癌表达 (n = 37) 与 CRISPR Chronos 依赖性 (n = 34) +
# PRISM Linsitinib 敏感性 (膀胱癌 n = 24; 复层上皮 n = 95) +
# GDSC2 IGF1R-3801 (n = 86) 与顺铂 (n = 92; 膀胱癌 n = 16) IC50 +
# CCLE RPPA HER2 (n = 624, 膀胱癌 n = 24), IRS1 (n = 563) 与 pAKT Thr308/Ser473
# 对应论文: Results 3–4, Fig. 2i, Fig. 4a–c, Supplementary Fig. 5c–d
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
data_dir    <- "data/Public_Cohorts/DepMap_CCLE_PRISM_GDSC2"
mp_genes_fp <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
output_dir  <- "results/04_External_Cohorts/pharmacogenomics"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_boot <- 2000

# 复层上皮癌系谱集合 (用于验证基底可塑性–ERBB2/IGF1R 偶联的谱系特异性)
stratified_lineages <- c(
  "Bladder/Urinary Tract", "Head and Neck", "Esophagus/Stomach",
  "Cervix", "Lung", "Skin"
)

# -----------------------------
# 1. 辅助函数: 基因集均值打分 & 带 95% Bootstrap CI 的 Spearman 检验
# -----------------------------
score_mp_bulk <- function(expr_mat, genes) {
  g_use <- intersect(genes, rownames(expr_mat))
  z_mat <- t(scale(t(expr_mat[g_use, , drop = FALSE])))
  colMeans(z_mat, na.rm = TRUE)
}

spearman_with_ci <- function(x, y, label = "", n_boot = 2000) {
  ok <- complete.cases(x, y)
  x  <- x[ok]; y <- y[ok]
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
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

# -----------------------------
# 2. 载入 DepMap 表达矩阵与样本元数据，计算各细胞系 MP4 / MP9 / 可塑性
# -----------------------------
mp_df   <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_list <- split(mp_df$gene, mp_df$mp_name)

meta_ccle <- read.csv(file.path(data_dir, "Model.csv"), stringsAsFactors = FALSE)
expr_df   <- read.csv(file.path(data_dir, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"),
                      row.names = 1, check.names = FALSE)
# 统一行名为基因符号、列名为 ModelID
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
  left_join(meta_ccle %>% select(ModelID, OncotreeLineage, OncotreePrimaryDisease), by = "ModelID")

bladder_df <- cell_df %>% filter(OncotreeLineage == "Bladder/Urinary Tract")
strat_df   <- cell_df %>% filter(OncotreeLineage %in% stratified_lineages)

res_list <- list()

# 2A. DepMap 膀胱癌细胞系无基质转录偶联 (n = 37)
res_list[["depmap_blca_plast_ERBB2"]] <- spearman_with_ci(
  bladder_df$plasticity, bladder_df$ERBB2, "DepMap Bladder (n=37): Plasticity vs ERBB2 mRNA", n_boot
)
res_list[["depmap_blca_MP4_IGF1R"]] <- spearman_with_ci(
  bladder_df$MP4, bladder_df$IGF1R, "DepMap Bladder (n=37): MP4 vs IGF1R mRNA", n_boot
)

# -----------------------------
# 3. DepMap CRISPR Chronos 敲除依赖性 (膀胱癌 n = 34)
# -----------------------------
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
  bl_cr$plasticity, bl_cr$Chronos_ERBB2, "DepMap CRISPR Bladder (n=34): Plasticity vs ERBB2 Chronos", n_boot
)
res_list[["crispr_blca_IGF1R"]] <- spearman_with_ci(
  bl_cr$MP4, bl_cr$Chronos_IGF1R, "DepMap CRISPR Bladder (n=34): MP4 vs IGF1R Chronos", n_boot
)

# -----------------------------
# 4. PRISM Linsitinib 与 GDSC2 IGF1R-3801 / 顺铂药敏检验
# -----------------------------
prism_df <- read.csv(file.path(data_dir, "PRISM_linsitinib_viability.csv"), stringsAsFactors = FALSE)
bl_pr    <- inner_join(bladder_df, prism_df, by = "ModelID")
st_pr    <- inner_join(strat_df,   prism_df, by = "ModelID")

res_list[["prism_blca_linsitinib"]] <- spearman_with_ci(
  bl_pr$MP4, bl_pr$linsitinib_log2fc, "PRISM Bladder (n=24): MP4 vs Linsitinib viability", n_boot
)
res_list[["prism_strat_linsitinib"]] <- spearman_with_ci(
  st_pr$MP4, st_pr$linsitinib_log2fc, "PRISM Stratified Epithelial (n=95): MP4 vs Linsitinib viability", n_boot
)

gdsc_df  <- read.csv(file.path(data_dir, "GDSC2_IGF1R3801_Cisplatin_lnIC50.csv"), stringsAsFactors = FALSE)
st_igf   <- inner_join(strat_df,   gdsc_df %>% filter(drug == "IGF1R_3801"), by = "ModelID")
st_cis   <- inner_join(strat_df,   gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")
bl_cis   <- inner_join(bladder_df, gdsc_df %>% filter(drug == "Cisplatin"),  by = "ModelID")

res_list[["gdsc2_igf1r3801"]] <- spearman_with_ci(
  st_igf$MP4, st_igf$ln_IC50, "GDSC2 Stratified Epithelial (n=86): MP4 vs IGF1R-3801 lnIC50", n_boot
)
res_list[["gdsc2_cisplatin_strat"]] <- spearman_with_ci(
  st_cis$plasticity, st_cis$ln_IC50, "GDSC2 Stratified Epithelial (n=92): Plasticity vs Cisplatin lnIC50", n_boot
)
res_list[["gdsc2_cisplatin_blca"]] <- spearman_with_ci(
  bl_cis$plasticity, bl_cis$ln_IC50, "GDSC2 Bladder (n=16): Plasticity vs Cisplatin lnIC50", n_boot
)

# -----------------------------
# 5. CCLE RPPA 蛋白磷酸化验证 (HER2 / IRS1 / pAKT Thr308 / pAKT Ser473)
# -----------------------------
rppa_df <- read.csv(file.path(data_dir, "CCLE_RPPA_20180123.csv"),
                    row.names = 1, check.names = FALSE)
ep_rppa <- cell_df %>% filter(ModelID %in% rownames(rppa_df))
bl_rppa <- bladder_df %>% filter(ModelID %in% rownames(rppa_df))

res_list[["rppa_pan_HER2"]] <- spearman_with_ci(
  ep_rppa$plasticity, rppa_df[ep_rppa$ModelID, "HER2"],
  "CCLE RPPA Pan-Epithelial (n=624): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_blca_HER2"]] <- spearman_with_ci(
  bl_rppa$plasticity, rppa_df[bl_rppa$ModelID, "HER2"],
  "CCLE RPPA Bladder (n=24): Plasticity vs HER2 protein", n_boot
)
res_list[["rppa_IRS1"]] <- spearman_with_ci(
  ep_rppa$IGF1R, rppa_df[ep_rppa$ModelID, "IRS1"],
  "CCLE RPPA (n=563): IGF1R vs IRS1 protein", n_boot
)
res_list[["rppa_pAKT_T308"]] <- spearman_with_ci(
  ep_rppa$IGF1R, rppa_df[ep_rppa$ModelID, "Akt_pT308"],
  "CCLE RPPA (n=117): IGF1R vs pAKT Thr308", n_boot
)
res_list[["rppa_pAKT_S473"]] <- spearman_with_ci(
  ep_rppa$IGF1R, rppa_df[ep_rppa$ModelID, "Akt_pS473"],
  "CCLE RPPA (n=563): IGF1R vs pAKT Ser473", n_boot
)

# 汇总输出全部细胞系验证表
summary_all <- do.call(rbind, res_list)
write.csv(summary_all, file.path(output_dir, "pharmacogenomics_spearman_summary.csv"), row.names = FALSE)
print(summary_all)
cat("DepMap / PRISM / GDSC2 / CCLE RPPA 验证分析完成!\n")
