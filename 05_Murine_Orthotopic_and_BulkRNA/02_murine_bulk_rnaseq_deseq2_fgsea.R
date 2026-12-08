#!/usr/bin/env Rscript

# ============================================================
# 02_murine_bulk_rnaseq_deseq2_fgsea.R
# 小鼠原位膀胱癌终点批量 RNA-seq 差异表达、免疫微环境评分与 Hallmark 通路富集
# 直接沿用作者 RNAseq_mouse.R 的 DESeq2 + fgsea 分析范式，严格区分两个测序批次:
#   Run 1: PBS (n = 4) vs Combination (n = 4)
#   Run 2: HER2-ADC (n = 4) vs Linsitinib (n = 4)
# 对应论文: Results 5, Fig. 5g–j, Supplementary Fig. 6e
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(msigdbr)
  library(dplyr)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
counts_fp  <- "data/Murine_Orthotopic/bulk_RNAseq/featureCounts_GRCm39_16samples.tsv"
meta_fp    <- "data/Murine_Orthotopic/bulk_RNAseq/sample_metadata_16samples.csv" # sample_id, group, seq_run
output_dir <- "results/05_Murine_Orthotopic/bulk_rnaseq"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 论文报告的两个核心免疫功能模块 (小鼠基因符号)
cytotoxic_t_genes <- c("Cd3d", "Cd3e", "Cd8a", "Cd8b1")
m2_mac_genes      <- c("Arg1", "Mrc1", "Cd163", "Tgfb1")

# -----------------------------
# 1. 读取 featureCounts 矩阵与样本信息，保留稳健表达基因 (14,807 基因)
# -----------------------------
raw_df   <- read.delim(counts_fp, check.names = FALSE, stringsAsFactors = FALSE)
gene_sym <- raw_df$gene_symbol
cnt_mat  <- as.matrix(raw_df[, -1])
rownames(cnt_mat) <- gene_sym

meta_df <- read.csv(meta_fp, stringsAsFactors = FALSE)
rownames(meta_df) <- meta_df$sample_id
cnt_mat <- cnt_mat[, meta_df$sample_id, drop = FALSE]

# 过滤低表达噪声基因 (至少在 3 个样本中 count >= 10)
keep_g  <- rowSums(cnt_mat >= 10) >= 3
cnt_mat <- cnt_mat[keep_g, , drop = FALSE]
cat("保留有效表达小鼠基因数:", nrow(cnt_mat), "\n")

# -----------------------------
# 2. 同批次内 DESeq2 差异表达 (严格避免跨 Run 批次混杂)
# -----------------------------
run_within_batch_deseq2 <- function(counts, meta, grp_case, grp_ctrl) {
  sub_m <- meta %>% filter(group %in% c(grp_ctrl, grp_case))
  sub_m$group <- factor(sub_m$group, levels = c(grp_ctrl, grp_case))
  dds <- DESeqDataSetFromMatrix(countData = round(counts[, sub_m$sample_id]),
                                colData   = sub_m,
                                design    = ~ group)
  dds <- DESeq(dds)
  res <- as.data.frame(results(dds, contrast = c("group", grp_case, grp_ctrl)))
  res$gene <- rownames(res)
  res <- res %>% arrange(padj, pvalue)
  return(res)
}

# Run 1 批内火山图: Combination vs PBS
deg_combo_pbs <- run_within_batch_deseq2(cnt_mat, meta_df, "Combination", "PBS")
write.csv(deg_combo_pbs, file.path(output_dir, "DESeq2_withinRun1_Combination_vs_PBS.csv"), row.names = FALSE)

# Run 2 批内火山图: Linsitinib vs HER2-ADC
deg_lin_adc <- run_within_batch_deseq2(cnt_mat, meta_df, "Linsitinib", "HER2_ADC")
write.csv(deg_lin_adc, file.path(output_dir, "DESeq2_withinRun2_Linsitinib_vs_HER2ADC.csv"), row.names = FALSE)

cat(sprintf("Run 1 (Combo vs PBS) |log2FC|>1 & FDR<0.05 基因数: %d\n",
            sum(!is.na(deg_combo_pbs$padj) & deg_combo_pbs$padj < 0.05 & abs(deg_combo_pbs$log2FoldChange) > 1)))
cat(sprintf("Run 2 (Linsitinib vs HER2-ADC) |log2FC|>1 & FDR<0.05 基因数: %d\n",
            sum(!is.na(deg_lin_adc$padj) & deg_lin_adc$padj < 0.05 & abs(deg_lin_adc$log2FoldChange) > 1)))

# -----------------------------
# 3. DESeq2 方差稳定变换 (VST) 计算细胞毒性 T 与 M2 巨噬细胞模块评分
# -----------------------------
dds_all <- DESeqDataSetFromMatrix(countData = round(cnt_mat),
                                  colData   = meta_df,
                                  design    = ~ group)
vst_mat <- assay(vst(dds_all, blind = FALSE))

calc_mod_score <- function(mat, genes) {
  g_use <- intersect(genes, rownames(mat))
  z_sub <- t(scale(t(mat[g_use, , drop = FALSE])))
  colMeans(z_sub, na.rm = TRUE)
}

mod_df <- meta_df %>%
  mutate(
    cytotoxic_T_score = calc_mod_score(vst_mat, cytotoxic_t_genes)[sample_id],
    m2_mac_score      = calc_mod_score(vst_mat, m2_mac_genes)[sample_id]
  )
write.csv(mod_df, file.path(output_dir, "murine_VST_immune_module_scores_16samples.csv"), row.names = FALSE)

# 论文报告的双侧统计检验:
# 1) Combination vs PBS: 精确 Mann-Whitney U 检验 (两独立小样本批内对比)
# 2) Combination / Linsitinib vs HER2-ADC: 双侧 Welch t 检验
cat("\n=== 小鼠免疫模块统计检验 ===\n")
for (sc in c("cytotoxic_T_score", "m2_mac_score")) {
  p_cp <- wilcox.test(mod_df[[sc]][mod_df$group == "Combination"],
                      mod_df[[sc]][mod_df$group == "PBS"], exact = TRUE)$p.value
  p_ca <- t.test(mod_df[[sc]][mod_df$group == "Combination"],
                 mod_df[[sc]][mod_df$group == "HER2_ADC"], var.equal = FALSE)$p.value
  p_la <- t.test(mod_df[[sc]][mod_df$group == "Linsitinib"],
                 mod_df[[sc]][mod_df$group == "HER2_ADC"], var.equal = FALSE)$p.value
  cat(sprintf("  %-18s | Combo vs PBS (MWU) P=%.4g | Combo vs ADC (Welch) P=%.4g | Lin vs ADC (Welch) P=%.4g\n",
              sc, p_cp, p_ca, p_la))
}

# -----------------------------
# 4. Pre-ranked MSigDB Hallmark 通路富集 (fgsea, 10,000 次置换)
# -----------------------------
hallmark_df   <- msigdbr(species = "Mus musculus", category = "H")
hallmark_list <- split(hallmark_df$gene_symbol, hallmark_df$gs_name)

run_hallmark_fgsea <- function(deg_df, label) {
  ranks <- deg_df %>%
    filter(!is.na(stat)) %>%
    arrange(desc(stat))
  stat_vec <- ranks$stat
  names(stat_vec) <- ranks$gene

  fg <- fgsea(pathways = hallmark_list, stats = stat_vec, nPermSimple = 10000) %>%
    as.data.frame() %>%
    mutate(
      contrast    = label,
      leadingEdge = sapply(leadingEdge, paste, collapse = ";")
    ) %>%
    arrange(padj, desc(abs(NES)))
  return(fg)
}

# 对照组统一为 HER2-ADC (对比 Linsitinib vs HER2-ADC 以及 Combination vs HER2-ADC)
deg_combo_adc <- run_within_batch_deseq2(cnt_mat, meta_df, "Combination", "HER2_ADC")

fg_lin_adc   <- run_hallmark_fgsea(deg_lin_adc,   "Linsitinib_vs_HER2ADC")
fg_combo_adc <- run_hallmark_fgsea(deg_combo_adc, "Combination_vs_HER2ADC")

write.csv(fg_lin_adc,   file.path(output_dir, "fgsea_Hallmark_Linsitinib_vs_HER2ADC.csv"), row.names = FALSE)
write.csv(fg_combo_adc, file.path(output_dir, "fgsea_Hallmark_Combination_vs_HER2ADC.csv"), row.names = FALSE)

key_paths <- c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
               "HALLMARK_TGF_BETA_SIGNALING",
               "HALLMARK_INTERFERON_GAMMA_RESPONSE",
               "HALLMARK_INTERFERON_ALPHA_RESPONSE",
               "HALLMARK_ALLOGRAFT_REJECTION")
cat("\n=== Combination vs HER2-ADC 关键 Hallmark 通路富集 ===\n")
print(fg_combo_adc %>% filter(pathway %in% key_paths) %>% select(pathway, NES, pval, padj))
cat("小鼠批量 RNA-seq 差异表达与通路富集完成!\n")
