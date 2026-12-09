#!/usr/bin/env Rscript

# ==============================================================================
# 02_murine_bulk_rnaseq_deseq2_fgsea.R
# Endpoint orthotopic murine bladder tumour bulk RNA-seq (n = 16; 4/arm across
# two sequencing runs):
#   - Within-batch DESeq2 v1.46.0 DEG volcanoes:
#       Run 1: Combination (n = 4) vs PBS (n = 4)         (Fig. 5h)
#       Run 2: Linsitinib (n = 4) vs HER2-ADC (n = 4)     (Fig. 5i)
#   - Unscaled mean VST cytotoxic T-cell and M2 macrophage module scores (Fig. 5j)
#   - Pre-ranked fgsea (10,000 permutations) MSigDB Hallmark pathways (Fig. 5k)
# Manuscript mapping: Fig. 5h-k
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(msigdbr)
  library(dplyr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
counts_fp  <- "data/Murine_Orthotopic/bulk_RNAseq/featureCounts_GRCm39_16samples.tsv"
meta_fp    <- "data/Murine_Orthotopic/bulk_RNAseq/sample_metadata_16samples.csv"  # sample_id, group, seq_run
output_dir <- "results/05_Murine_Orthotopic/bulk_rnaseq"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cytotoxic_t_genes <- c("Cd3d", "Cd3e", "Cd8a", "Cd8b1")
m2_mac_genes      <- c("Arg1", "Mrc1", "Cd163", "Tgfb1")

# ------------------------------------------------------------------------------
# 1. Load featureCounts matrix and sample metadata (retaining expressed genes)
# ------------------------------------------------------------------------------
raw_df   <- read.delim(counts_fp, check.names = FALSE, stringsAsFactors = FALSE)
gene_sym <- raw_df$gene_symbol
cnt_mat  <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cnt_mat) <- gene_sym

meta_df <- read.csv(meta_fp, stringsAsFactors = FALSE)
rownames(meta_df) <- meta_df$sample_id
cnt_mat <- cnt_mat[, meta_df$sample_id, drop = FALSE]

# Retain robustly expressed murine genes (count >= 10 in >= 3 tumours; 14,807 genes)
keep_g  <- rowSums(cnt_mat >= 10) >= 3
cnt_mat <- cnt_mat[keep_g, , drop = FALSE]
cat("Retained robustly expressed murine genes:", nrow(cnt_mat), "\n")

# ------------------------------------------------------------------------------
# 2. Within-batch DESeq2 DEG analysis (preserves colData rownames; enforces single run)
# ------------------------------------------------------------------------------
run_deseq2_pair <- function(counts, meta, grp_case, grp_ctrl, require_same_run = TRUE) {
  # Use base subsetting and restore rownames explicitly (dplyr::filter drops rownames)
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

# Primary within-batch volcano contrasts (zero run confounding)
deg_combo_pbs <- run_deseq2_pair(cnt_mat, meta_df, "Combination", "PBS",      require_same_run = TRUE)
deg_lin_adc   <- run_deseq2_pair(cnt_mat, meta_df, "Linsitinib",  "HER2_ADC", require_same_run = TRUE)

write.csv(deg_combo_pbs, file.path(output_dir, "DESeq2_withinRun1_Combination_vs_PBS.csv"),     row.names = FALSE)
write.csv(deg_lin_adc,   file.path(output_dir, "DESeq2_withinRun2_Linsitinib_vs_HER2ADC.csv"), row.names = FALSE)

cat(sprintf("Run 1 (Combination vs PBS) |log2FC|>1 & FDR<0.05 genes: %d\n",
            sum(!is.na(deg_combo_pbs$padj) & deg_combo_pbs$padj < 0.05 & abs(deg_combo_pbs$log2FoldChange) > 1)))
cat(sprintf("Run 2 (Linsitinib vs HER2-ADC) |log2FC|>1 & FDR<0.05 genes: %d\n",
            sum(!is.na(deg_lin_adc$padj) & deg_lin_adc$padj < 0.05 & abs(deg_lin_adc$log2FoldChange) > 1)))

# ------------------------------------------------------------------------------
# 3. Unscaled mean VST immune module scores (matches Fig. 5j Source Data scale)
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
# 4. Pre-ranked MSigDB Hallmark GSEA (fgsea, 10,000 permutations; Fig. 5k)
# ------------------------------------------------------------------------------
# Support msigdbr v25.1.1 (collection = "H") with fallback for older versions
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

# Within-run Hallmark GSEA
fg_combo_pbs <- run_hallmark_fgsea(deg_combo_pbs, "Combination_vs_PBS_withinRun1")
fg_lin_adc   <- run_hallmark_fgsea(deg_lin_adc,   "Linsitinib_vs_HER2ADC_withinRun2")

# Exploratory cross-run pathway-level ranking (Combination [Run 1] vs HER2-ADC [Run 2]);
# interpreted strictly alongside within-run contrasts (Combo vs PBS, Linsitinib vs HER2-ADC)
deg_combo_adc_xrun <- run_deseq2_pair(cnt_mat, meta_df, "Combination", "HER2_ADC", require_same_run = FALSE)
fg_combo_adc       <- run_hallmark_fgsea(deg_combo_adc_xrun, "Combination_vs_HER2ADC_crossRun_pathway")

fg_all <- bind_rows(fg_combo_pbs, fg_lin_adc, fg_combo_adc)
write.csv(fg_all, file.path(output_dir, "fgsea_Hallmark_all_contrasts.csv"), row.names = FALSE)

key_paths <- c(
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_ALLOGRAFT_REJECTION"
)
cat("\n=== Hallmark GSEA key pathways (within-run & cross-run summary) ===\n")
print(fg_all %>% filter(pathway %in% key_paths) %>% select(contrast, pathway, NES, pval, padj))
cat("Completed murine orthotopic bulk RNA-seq DESeq2 and Hallmark GSEA analyses.\n")
