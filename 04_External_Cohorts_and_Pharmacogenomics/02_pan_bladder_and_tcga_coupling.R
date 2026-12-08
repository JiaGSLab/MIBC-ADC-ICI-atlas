#!/usr/bin/env Rscript

# ============================================================
# 02_pan_bladder_and_tcga_coupling.R
# 跨队列可塑性–ERBB2 与 MP4–IGF1R/PAPPA/MMP2 偶联验证:
# 5 个独立膀胱癌转录组队列 (n = 1,448) + 10 个 TCGA 上皮癌 (n = 4,451) +
# ESTIMATE 肿瘤纯度偏相关校正 + 外部膀胱癌 snRNA-seq (GSE169379, n = 25 / n = 17)
# 对应论文: Results 3–4, Fig. 2j, Fig. 3f, Supplementary Fig. 3h–i, Supplementary Fig. 4c
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(ppcor)
  library(dplyr)
  library(qs2)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
blca5_dir   <- "data/Public_Cohorts/Five_Bladder_Cohorts"      # TCGA-BLCA, IMvigor210, GSE32894, GSE87304, GSE176307
tcga10_dir  <- "data/Public_Cohorts/TCGA_10_Epithelial_Cancers"
gse169_fp   <- "data/Public_Cohorts/GSE169379_snRNAseq/GSE169379_annotated.qs"
mp_genes_fp <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
output_dir  <- "results/04_External_Cohorts/pan_bladder_tcga_and_snRNA"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

bladder_cohorts <- c("TCGA-BLCA", "IMvigor210", "GSE32894", "GSE87304", "GSE176307")
tcga10_cohorts  <- c("BLCA", "HNSC", "CESC", "LUSC", "ESCA",
                     "BRCA", "LUAD", "PRAD", "STAD", "COAD")

mp_df   <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_list <- split(mp_df$gene, mp_df$mp_name)

# -----------------------------
# 1. 辅助函数: 计算批量队列 MP4/MP9 可塑性及未校正/ESTIMATE 纯度偏相关
# -----------------------------
eval_bulk_cohort <- function(expr_mat, purity_vec, cohort_name) {
  g4 <- intersect(mp_list$MP4, rownames(expr_mat))
  g9 <- intersect(mp_list$MP9, rownames(expr_mat))
  mp4 <- colMeans(t(scale(t(expr_mat[g4, , drop = FALSE]))), na.rm = TRUE)
  mp9 <- colMeans(t(scale(t(expr_mat[g9, , drop = FALSE]))), na.rm = TRUE)
  plast <- mp4 - mp9

  pairs_to_test <- list(
    list(name = "Plasticity_vs_ERBB2", x = plast, y = as.numeric(expr_mat["ERBB2", ])),
    list(name = "MP4_vs_IGF1R",        x = mp4,   y = as.numeric(expr_mat["IGF1R", ])),
    list(name = "MP4_vs_PAPPA",        x = mp4,   y = if ("PAPPA" %in% rownames(expr_mat)) as.numeric(expr_mat["PAPPA", ]) else NA),
    list(name = "MP4_vs_MMP2",         x = mp4,   y = if ("MMP2"  %in% rownames(expr_mat)) as.numeric(expr_mat["MMP2",  ]) else NA)
  )

  rows <- list()
  for (pr in pairs_to_test) {
    if (all(is.na(pr$y))) next
    ok <- complete.cases(pr$x, pr$y, purity_vec)
    ct <- cor.test(pr$x[ok], pr$y[ok], method = "spearman", exact = FALSE)
    # 使用 ppcor::pcor.test 控制 ESTIMATE 肿瘤纯度，排除基质混杂效应
    pc <- ppcor::pcor.test(pr$x[ok], pr$y[ok], purity_vec[ok], method = "spearman")
    rows[[pr$name]] <- data.frame(
      cohort      = cohort_name,
      pair        = pr$name,
      n           = sum(ok),
      rho_raw     = unname(ct$estimate),
      p_raw       = ct$p.value,
      rho_purity  = pc$estimate,
      p_purity    = pc$p.value,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

# -----------------------------
# 2. 五大膀胱癌独立队列偶联验证 (共 n = 1,448)
# -----------------------------
blca5_res <- list()
for (coh in bladder_cohorts) {
  obj <- readRDS(file.path(blca5_dir, paste0(coh, "_expr_and_ESTIMATE.rds")))
  blca5_res[[coh]] <- eval_bulk_cohort(obj$expr_log2, obj$estimate_purity, coh)
}
blca5_df <- do.call(rbind, blca5_res)
write.csv(blca5_df, file.path(output_dir, "five_bladder_cohorts_coupling_1448.csv"), row.names = FALSE)
cat("=== 五大膀胱癌队列 (n = 1,448) 偶联验证 ===\n")
print(blca5_df %>% filter(pair %in% c("Plasticity_vs_ERBB2", "MP4_vs_IGF1R")))

# -----------------------------
# 3. 十个 TCGA 上皮癌谱系特异性比较 (共 n = 4,451)
# -----------------------------
tcga10_res <- list()
for (ct in tcga10_cohorts) {
  obj <- readRDS(file.path(tcga10_dir, paste0("TCGA_", ct, "_expr_and_ESTIMATE.rds")))
  tcga10_res[[ct]] <- eval_bulk_cohort(obj$expr_log2, obj$estimate_purity, paste0("TCGA-", ct))
}
tcga10_df <- do.call(rbind, tcga10_res)
write.csv(tcga10_df, file.path(output_dir, "tcga_10_epithelial_cancers_4451.csv"), row.names = FALSE)
cat("\n=== 十个 TCGA 上皮癌 (n = 4,451) Plasticity vs ERBB2 (含纯度校正) ===\n")
print(tcga10_df %>% filter(pair == "Plasticity_vs_ERBB2"))

# -----------------------------
# 4. 外部膀胱癌 snRNA-seq 验证 (GSE169379: 恶性细胞 MP4–IGF1R n = 25; 微环境配体蛋白酶配对 n = 17)
# -----------------------------
if (file.exists(gse169_fp)) {
  cat("\n正在运行外部膀胱癌 snRNA-seq (GSE169379) 复制验证...\n")
  gse <- qs_read(gse169_fp)

  # 4A. 恶性核内 MP4–IGF1R 患者级关联 (n = 25)
  gse_mal <- subset(gse, subset = major_lineage == "Malignant")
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

  ct_igf <- cor.test(pt_mal$MP4, pt_mal$IGF1R, method = "spearman", exact = FALSE)
  cat(sprintf("GSE169379 恶性细胞 (n = %d): MP4 vs IGF1R Spearman rho = %.3f, P = %.4g\n",
              nrow(pt_mal), ct_igf$estimate, ct_igf$p.value))
  write.csv(pt_mal, file.path(output_dir, "GSE169379_malignant_MP4_IGF1R_25pts.csv"), row.names = FALSE)

  # 4B. 同一肿瘤内髓系 IGF1、成纤维细胞 PAPPA/MMP2 与内皮对照的配对比较 (n = 17 肿瘤)
  ex_all <- GetAssayData(gse, layer = "data")
  meta_l <- gse@meta.data %>%
    mutate(
      IGF1  = as.numeric(ex_all["IGF1", ]),
      PAPPA = as.numeric(ex_all["PAPPA", ]),
      MMP2  = as.numeric(ex_all["MMP2", ])
    ) %>%
    filter(major_lineage %in% c("Myeloid", "Fibroblast", "Endothelial")) %>%
    group_by(patient_id, major_lineage) %>%
    summarise(
      n_cells = n(),
      IGF1    = mean(IGF1),
      PAPPA   = mean(PAPPA),
      MMP2    = mean(MMP2),
      .groups = "drop"
    ) %>%
    filter(n_cells >= 10)

  # 筛选同时具有髓系、成纤维和内皮细胞的 17 例配对肿瘤
  pts_3 <- meta_l %>% group_by(patient_id) %>% filter(n() == 3) %>% pull(patient_id) %>% unique()
  paired_niche <- meta_l %>% filter(patient_id %in% pts_3)

  wide_igf1  <- tidyr::pivot_wider(paired_niche %>% select(patient_id, major_lineage, IGF1),
                                   names_from = major_lineage, values_from = IGF1)
  wide_pappa <- tidyr::pivot_wider(paired_niche %>% select(patient_id, major_lineage, PAPPA),
                                   names_from = major_lineage, values_from = PAPPA)
  wide_mmp2  <- tidyr::pivot_wider(paired_niche %>% select(patient_id, major_lineage, MMP2),
                                   names_from = major_lineage, values_from = MMP2)

  cat(sprintf("GSE169379 配对微环境 (n = %d): Myeloid vs Endothelial IGF1 P = %.4g\n",
              nrow(wide_igf1), wilcox.test(wide_igf1$Myeloid, wide_igf1$Endothelial, paired = TRUE)$p.value))
  cat(sprintf("GSE169379 配对微环境 (n = %d): Fibroblast vs Endothelial PAPPA P = %.4g\n",
              nrow(wide_pappa), wilcox.test(wide_pappa$Fibroblast, wide_pappa$Endothelial, paired = TRUE)$p.value))
  cat(sprintf("GSE169379 配对微环境 (n = %d): Fibroblast vs Endothelial MMP2 P = %.4g\n",
              nrow(wide_mmp2), wilcox.test(wide_mmp2$Fibroblast, wide_mmp2$Endothelial, paired = TRUE)$p.value))

  write.csv(paired_niche, file.path(output_dir, "GSE169379_stromal_niche_17pts.csv"), row.names = FALSE)
}

cat("跨膀胱癌、泛癌及外部 snRNA-seq 验证全部完成!\n")
