#!/usr/bin/env Rscript

# ==============================================================================
# 02_murine_bulk_rnaseq_deseq2_fgsea.R
# Murine orthotopic tumour bulk RNA-seq differential expression (DESeq2),
# immune module scoring, and MSigDB Hallmark pathway enrichment (fgsea).
# Figures: Fig. 5h-k
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(msigdbr)
  library(dplyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Input paths and parameters
# ------------------------------------------------------------------------------
counts_fp  <- "data/Murine_Orthotopic/bulk_RNAseq/featureCounts_GRCm39_16samples.tsv"   # featureCounts gene count matrix
meta_fp    <- "data/Murine_Orthotopic/bulk_RNAseq/sample_metadata_16samples.csv"        # Sample metadata (sample_id, group, seq_run)
output_dir <- "results/05_Murine_Orthotopic/bulk_rnaseq"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cytotoxic_t_genes <- c("Cd3d", "Cd3e", "Cd8a", "Cd8b1")
m2_mac_genes      <- c("Arg1", "Mrc1", "Cd163", "Tgfb1")

# ------------------------------------------------------------------------------
# 1. Load count matrix and filter expressed genes
# ------------------------------------------------------------------------------
raw_df   <- read.delim(counts_fp, check.names = FALSE, stringsAsFactors = FALSE)
gene_sym <- raw_df$gene_symbol
cnt_mat  <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cnt_mat) <- gene_sym

meta_df <- read.csv(meta_fp, stringsAsFactors = FALSE)
rownames(meta_df) <- meta_df$sample_id
cnt_mat <- cnt_mat[, meta_df$sample_id, drop = FALSE]

keep_g  <- rowSums(cnt_mat >= 10) >= 3
cnt_mat <- cnt_mat[keep_g, , drop = FALSE]
cat("Retained robustly expressed murine genes:", nrow(cnt_mat), "\n")

# ------------------------------------------------------------------------------
# 2. DESeq2 differential expression analysis (Fig. 5h-i)
# ------------------------------------------------------------------------------
run_deseq2_pair <- function(counts, meta, grp_case, grp_ctrl, require_same_run = TRUE) {
  sub_m <- meta[meta$group %in% c(grp_ctrl, grp_case), , drop = FALSE]
  rownames(sub_m) <- sub_m$sample_id
  if (require_same_run && "seq_run" %in% colnames(sub_m)) {
    stopifnot(length(unique(sub_m$seq_run)) == 1L)
  }
  sub_m$group <- factor(sub_m$group, levels = c(grp_ctrl, grp_case))

  dds <- DESeqDataSetFromMatrix(
    countData = round(counts[, sub_m$sample_id, drop = FALSE]),
    colData   = sub_m,
    design    = ~ group
  )
  dds <- DESeq(dds)
  res <- as.data.frame(results(dds, contrast = c("group", grp_case, grp_ctrl)))
  res$gene <- rownames(res)
  res[order(res$padj, res$pvalue), ]
}

deg_combo_pbs <- run_deseq2_pair(cnt_mat, meta_df, "Combination", "PBS",      require_same_run = TRUE)
deg_lin_adc   <- run_deseq2_pair(cnt_mat, meta_df, "Linsitinib",  "HER2_ADC", require_same_run = TRUE)

write.csv(deg_combo_pbs, file.path(output_dir, "DESeq2_withinRun1_Combination_vs_PBS.csv"),     row.names = FALSE)
write.csv(deg_lin_adc,   file.path(output_dir, "DESeq2_withinRun2_Linsitinib_vs_HER2ADC.csv"), row.names = FALSE)

cat(sprintf("Run 1 (Combination vs PBS) |log2FC|>1 & FDR<0.05 genes: %d\n",
            sum(!is.na(deg_combo_pbs$padj) & deg_combo_pbs$padj < 0.05 & abs(deg_combo_pbs$log2FoldChange) > 1)))
cat(sprintf("Run 2 (Linsitinib vs HER2-ADC) |log2FC|>1 & FDR<0.05 genes: %d\n",
            sum(!is.na(deg_lin_adc$padj) & deg_lin_adc$padj < 0.05 & abs(deg_lin_adc$log2FoldChange) > 1)))

# ------------------------------------------------------------------------------
# 3. VST immune module scoring (Fig. 5j)
# ------------------------------------------------------------------------------
dds_all <- DESeqDataSetFromMatrix(
  countData = round(cnt_mat),
  colData   = meta_df,
  design    = ~ group
)
vst_mat <- assay(vst(dds_all, blind = FALSE))

calc_vst_mean <- function(mat, genes) {
  g_use <- intersect(genes, rownames(mat))
  colMeans(mat[g_use, , drop = FALSE], na.rm = TRUE)
}

mod_df <- meta_df
mod_df$cytotoxic_T_vst <- calc_vst_mean(vst_mat, cytotoxic_t_genes)[mod_df$sample_id]
mod_df$m2_mac_vst      <- calc_vst_mean(vst_mat, m2_mac_genes)[mod_df$sample_id]
write.csv(mod_df, file.path(output_dir, "murine_VST_immune_module_scores_16samples.csv"), row.names = FALSE)

cat("\n=== Murine VST immune module tests ===\n")
for (sc in c("cytotoxic_T_vst", "m2_mac_vst")) {
  p_cp <- wilcox.test(mod_df[[sc]][mod_df$group == "Combination"],
                      mod_df[[sc]][mod_df$group == "PBS"], exact = TRUE)$p.value
  p_ca <- t.test(mod_df[[sc]][mod_df$group == "Combination"],
                 mod_df[[sc]][mod_df$group == "HER2_ADC"], var.equal = FALSE)$p.value
  p_la <- t.test(mod_df[[sc]][mod_df$group == "Linsitinib"],
                 mod_df[[sc]][mod_df$group == "HER2_ADC"], var.equal = FALSE)$p.value
  cat(sprintf("  %-16s | Combo vs PBS (exact MWU) P=%.4g | Combo vs ADC (Welch) P=%.4g | Lin vs ADC (Welch) P=%.4g\n",
              sc, p_cp, p_ca, p_la))
}

# ------------------------------------------------------------------------------
# 4. Pre-ranked MSigDB Hallmark GSEA (Fig. 5k)
# ------------------------------------------------------------------------------
hallmark_df <- tryCatch(
  msigdbr(species = "Mus musculus", collection = "H"),
  error = function(e) msigdbr(species = "Mus musculus", category = "H")
)
hallmark_list <- split(hallmark_df$gene_symbol, hallmark_df$gs_name)

run_hallmark_fgsea <- function(deg_df, label) {
  ranks <- deg_df[!is.na(deg_df$stat), c("gene", "stat"), drop = FALSE]
  ranks <- ranks[order(-ranks$stat), ]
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

fg_lin_adc   <- run_hallmark_fgsea(deg_lin_adc, "Linsitinib_vs_HER2ADC_withinRun2")

deg_combo_adc_xrun <- run_deseq2_pair(cnt_mat, meta_df, "Combination", "HER2_ADC", require_same_run = FALSE)
fg_combo_adc       <- run_hallmark_fgsea(deg_combo_adc_xrun, "Combination_vs_HER2ADC_crossRun")

fg_all <- bind_rows(fg_combo_adc, fg_lin_adc)
write.csv(fg_all, file.path(output_dir, "fgsea_Hallmark_Fig5k_contrasts.csv"), row.names = FALSE)

key_paths <- c(
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_ALLOGRAFT_REJECTION"
)
cat("\n=== Hallmark GSEA key pathways ===\n")
print(fg_all %>% filter(pathway %in% key_paths) %>% select(contrast, pathway, NES, pval, padj))
cat("Completed murine orthotopic bulk RNA-seq DESeq2 and Hallmark GSEA analyses.\n")
