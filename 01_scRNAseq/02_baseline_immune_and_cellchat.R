#!/usr/bin/env Rscript

# ==============================================================================
# 02_baseline_immune_and_cellchat.R
# Compartment/subtype R_o/e enrichment, strict patient-level baseline immune
# testing (exact Wilcoxon, Brunner-Munzel, within-lineage CLR-Welch; n = 24),
# 16 T/NK subclusters (ProjecTILs + UCell 20 functional modules including
# t07_T_MKI67), 33-biopsy subtype co-occurrence, and protein-only CellChat v2.2.0.
# Manuscript mapping: Fig. 1d,g; Supplementary Fig. 1g; Supplementary Fig. 2a-g
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(UCell)
  library(ProjecTILs)
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(coin)
  library(brunnermunzel)
  library(qs2)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
seu_fp          <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
tnk_markers_fp  <- "data/signatures/Table_S4_T_NK_20_functional_modules.csv"
projectils_ref  <- "data/reference/CD8T_human_ref_v1.rds"
output_dir      <- "results/01_scRNAseq/immune_and_cellchat"

min_cd8_cells_per_pt <- 10   # Yields n = 23 evaluable baseline patients for CD8+ module tests
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Tie-safe exact two-sided Wilcoxon rank-sum test (coin::wilcox_test)
exact_wilcox_p <- function(x_nr, x_cr) {
  vals <- c(x_nr, x_cr)
  grp  <- factor(c(rep("non-CR", length(x_nr)), rep("CR", length(x_cr))), levels = c("non-CR", "CR"))
  if (length(unique(vals[!is.na(vals)])) < 2) return(1.0)
  as.numeric(coin::pvalue(coin::wilcox_test(vals ~ grp, distribution = "exact")))
}

# ------------------------------------------------------------------------------
# 1. Load annotated object and compute 4-group R_o/e enrichment (descriptive)
# ------------------------------------------------------------------------------
seu  <- qs_read(seu_fp)
meta <- seu@meta.data
stopifnot(all(c("compartment", "subcluster", "patient_id", "sample_id", "timepoint", "outcome") %in% colnames(meta)))
meta$group_4 <- paste0(meta$timepoint, "_", meta$outcome)

calc_roe <- function(cluster_vec, group_vec) {
  tab <- table(cluster_vec, group_vec)
  chi <- suppressWarnings(chisq.test(tab))
  as.data.frame.matrix(tab / chi$expected)
}

roe_55 <- calc_roe(meta$subcluster, meta$group_4)
write.csv(roe_55, file.path(output_dir, "subtype55_RoE_4groups.csv"))

# ------------------------------------------------------------------------------
# 2. Strict patient-level baseline proportion testing (n = 24: 18 CR vs 6 non-CR)
#    Computes both whole-biopsy proportions and within-parent-lineage proportions
#    with mathematically valid CLR computed strictly inside each parent simplex.
# ------------------------------------------------------------------------------
run_block_tests <- function(wide_mat, feat_names, parent_label = "Whole_biopsy") {
  mat     <- as.matrix(wide_mat[, feat_names, drop = FALSE])
  log_mat <- log(mat + 1e-5)
  clr_mat <- log_mat - rowMeans(log_mat)

  res_list <- lapply(seq_along(feat_names), function(j) {
    fn   <- feat_names[j]
    x_cr <- mat[wide_mat$outcome == "CR", j]
    x_nr <- mat[wide_mat$outcome == "non-CR", j]
    c_cr <- clr_mat[wide_mat$outcome == "CR", j]
    c_nr <- clr_mat[wide_mat$outcome == "non-CR", j]

    p_wilcox <- exact_wilcox_p(x_nr, x_cr)
    p_bm     <- tryCatch(brunnermunzel.test(x_nr, x_cr)$p.value, error = function(e) NA_real_)
    p_clr    <- tryCatch(t.test(c_nr, c_cr, var.equal = FALSE)$p.value, error = function(e) NA_real_)

    data.frame(
      parent_lineage = parent_label,
      feature        = fn,
      median_CR      = median(x_cr, na.rm = TRUE),
      median_nonCR   = median(x_nr, na.rm = TRUE),
      diff_median    = median(x_nr, na.rm = TRUE) - median(x_cr, na.rm = TRUE),
      p_wilcox       = p_wilcox,
      p_brunner_mun  = p_bm,
      p_clr_welch    = p_clr,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, res_list)
}

test_patient_proportions <- function(meta_df, feature_col, parent_col = NULL) {
  base_df <- meta_df %>% filter(timepoint == "Pre")
  all_pts <- base_df %>% distinct(patient_id, outcome)

  if (is.null(parent_col)) {
    prop_df <- base_df %>%
      count(patient_id, outcome, feat = .data[[feature_col]], name = "n") %>%
      group_by(patient_id, outcome) %>%
      mutate(prop = n / sum(n)) %>%
      ungroup()
    wide_mat <- prop_df %>%
      select(patient_id, outcome, feat, prop) %>%
      pivot_wider(names_from = feat, values_from = prop, values_fill = 0)
    feat_names <- setdiff(colnames(wide_mat), c("patient_id", "outcome"))
    out <- run_block_tests(wide_mat, feat_names, parent_label = "Whole_biopsy")
  } else {
    # Compute within-lineage proportions and CLR separately inside each parent lineage
    parents <- sort(unique(base_df[[parent_col]]))
    out_blocks <- lapply(parents, function(par_val) {
      sub_p <- base_df[base_df[[parent_col]] == par_val, , drop = FALSE]
      prop_p <- sub_p %>%
        count(patient_id, outcome, feat = .data[[feature_col]], name = "n") %>%
        group_by(patient_id, outcome) %>%
        mutate(prop = n / sum(n)) %>%
        ungroup()
      wide_p <- all_pts %>%
        left_join(
          prop_p %>%
            select(patient_id, feat, prop) %>%
            pivot_wider(names_from = feat, values_from = prop, values_fill = 0),
          by = "patient_id"
        )
      feat_names <- setdiff(colnames(wide_p), c("patient_id", "outcome"))
      if (length(feat_names) < 2) return(NULL)
      for (fn in feat_names) wide_p[[fn]][is.na(wide_p[[fn]])] <- 0
      run_block_tests(wide_p, feat_names, parent_label = par_val)
    })
    out <- do.call(rbind, Filter(Negate(is.null), out_blocks))
  }

  out$fdr_wilcox <- p.adjust(out$p_wilcox, method = "BH")
  out$fdr_bm     <- p.adjust(out$p_brunner_mun, method = "BH")
  out$fdr_clr    <- p.adjust(out$p_clr_welch, method = "BH")
  out[order(out$p_wilcox), ]
}

res_major8        <- test_patient_proportions(meta, feature_col = "compartment", parent_col = NULL)
res_sub55_whole   <- test_patient_proportions(meta, feature_col = "subcluster",  parent_col = NULL)
res_sub55_lineage <- test_patient_proportions(meta, feature_col = "subcluster",  parent_col = "compartment")

write.csv(res_major8,        file.path(output_dir, "baseline_major8_patient_stats.csv"), row.names = FALSE)
write.csv(res_sub55_whole,   file.path(output_dir, "baseline_subtype55_wholebiopsy_stats.csv"), row.names = FALSE)
write.csv(res_sub55_lineage, file.path(output_dir, "baseline_subtype55_withinlineage_stats.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. T/NK compartment analysis (35,575 nuclei, 16 subclusters): ProjecTILs + UCell
# ------------------------------------------------------------------------------
tnk <- subset(seu, subset = compartment == "T_NK")
tnk <- NormalizeData(tnk)
tnk <- FindVariableFeatures(tnk, nfeatures = 2000)
tnk <- ScaleData(tnk, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
tnk <- RunPCA(tnk, npcs = 30, verbose = FALSE)
tnk <- RunHarmony(tnk, group.by.vars = "sample_id", dims.use = 1:30, verbose = FALSE)
tnk <- RunUMAP(tnk, reduction = "harmony", dims = 1:30)

# Include t01-t06 CD8+ subclusters AND cycling t07_T_MKI67
cd8_regex <- "^t0[1-6]_CD8|^t07_T_MKI67"

# 3.1 ProjecTILs reference projection validating t05_CD8_HAVCR2 terminal exhaustion
if (file.exists(projectils_ref)) {
  ref_atlas <- readRDS(projectils_ref)
  tnk_cd8   <- subset(tnk, subset = grepl(cd8_regex, subcluster))
  tnk_cd8   <- make.projection(tnk_cd8, ref = ref_atlas)
  tnk_cd8   <- cellstate.predict(ref = ref_atlas, query = tnk_cd8)
  write.csv(table(tnk_cd8$subcluster, tnk_cd8$functional.cluster),
            file.path(output_dir, "CD8_ProjecTILs_confusion_matrix.csv"))
}

# 3.2 UCell scoring across all 20 Table S4 functional signatures (sanitising column names)
sig_tbl  <- read.csv(tnk_markers_fp, stringsAsFactors = FALSE)
if (all(c("module", "gene") %in% colnames(sig_tbl))) {
  sig_list <- split(sig_tbl$gene, sig_tbl$module)
} else {
  # Support wide Table S4 format (Rank + 20 module columns)
  mod_cols <- setdiff(colnames(sig_tbl), "Rank")
  sig_list <- lapply(mod_cols, function(mc) {
    g <- trimws(as.character(sig_tbl[[mc]]))
    unique(g[nzchar(g) & !is.na(g)])
  })
  names(sig_list) <- mod_cols
}

orig_mod_names <- names(sig_list)
safe_mod_names <- make.names(orig_mod_names, unique = TRUE)
names(sig_list) <- safe_mod_names
mod_lookup <- setNames(orig_mod_names, safe_mod_names)

tnk <- AddModuleScore_UCell(tnk, features = sig_list, name = "")
# Verify exact UCell output columns present in metadata
present_mod_cols <- intersect(safe_mod_names, colnames(tnk@meta.data))
stopifnot(length(present_mod_cols) == length(safe_mod_names))

res_tnk16 <- test_patient_proportions(tnk@meta.data, feature_col = "subcluster")
write.csv(res_tnk16, file.path(output_dir, "baseline_TNK16_patient_stats.csv"), row.names = FALSE)

# Patient-level baseline CD8+ / cycling T functional scores (requiring >= min_cd8_cells_per_pt; n = 23)
cd8_base <- tnk@meta.data %>%
  filter(timepoint == "Pre", grepl(cd8_regex, subcluster)) %>%
  group_by(patient_id, outcome) %>%
  filter(n() >= min_cd8_cells_per_pt) %>%
  summarise(n_cells = n(), across(all_of(present_mod_cols), mean, na.rm = TRUE), .groups = "drop")

cd8_mod_stats <- do.call(rbind, lapply(present_mod_cols, function(m) {
  x_cr <- cd8_base[[m]][cd8_base$outcome == "CR"]
  x_nr <- cd8_base[[m]][cd8_base$outcome == "non-CR"]
  data.frame(
    module       = unname(mod_lookup[m]),
    n_CR         = length(x_cr),
    n_nonCR      = length(x_nr),
    median_CR    = median(x_cr, na.rm = TRUE),
    median_nonCR = median(x_nr, na.rm = TRUE),
    p_wilcox     = exact_wilcox_p(x_nr, x_cr),
    stringsAsFactors = FALSE
  )
}))
cd8_mod_stats$fdr <- p.adjust(cd8_mod_stats$p_wilcox, method = "BH")
write.csv(cd8_mod_stats, file.path(output_dir, "baseline_CD8_UCell_module_stats.csv"), row.names = FALSE)

# Per-subcluster patient-level functional module testing across all 16 T/NK subclusters (Supp. Fig. 2e)
subcluster_mod_rows <- list()
for (sc in sort(unique(tnk$subcluster))) {
  sc_base <- tnk@meta.data %>%
    filter(timepoint == "Pre", subcluster == sc) %>%
    group_by(patient_id, outcome) %>%
    filter(n() >= 5) %>%
    summarise(across(all_of(present_mod_cols), mean, na.rm = TRUE), .groups = "drop")
  if (sum(sc_base$outcome == "CR") < 3 || sum(sc_base$outcome == "non-CR") < 3) next
  for (m in present_mod_cols) {
    x_cr <- sc_base[[m]][sc_base$outcome == "CR"]
    x_nr <- sc_base[[m]][sc_base$outcome == "non-CR"]
    subcluster_mod_rows[[length(subcluster_mod_rows) + 1]] <- data.frame(
      subcluster   = sc,
      module       = unname(mod_lookup[m]),
      n_CR         = length(x_cr),
      n_nonCR      = length(x_nr),
      median_CR    = median(x_cr, na.rm = TRUE),
      median_nonCR = median(x_nr, na.rm = TRUE),
      p_wilcox     = exact_wilcox_p(x_nr, x_cr),
      stringsAsFactors = FALSE
    )
  }
}
if (length(subcluster_mod_rows) > 0) {
  subcluster_mod_df <- do.call(rbind, subcluster_mod_rows)
  subcluster_mod_df$fdr <- p.adjust(subcluster_mod_df$p_wilcox, method = "BH")
  write.csv(subcluster_mod_df, file.path(output_dir, "baseline_TNK16_per_subcluster_UCell_stats.csv"), row.names = FALSE)
}

# ------------------------------------------------------------------------------
# 4. 33-biopsy TME subtype co-occurrence network (within-parent Spearman rho)
# ------------------------------------------------------------------------------
tme_meta <- meta %>% filter(!compartment %in% c("Malignant", "Epithelial"))
tme_freq <- tme_meta %>%
  count(sample_id, compartment, subcluster, name = "n") %>%
  group_by(sample_id, compartment) %>%
  mutate(freq_within_lineage = n / sum(n)) %>%
  ungroup() %>%
  select(sample_id, subcluster, freq_within_lineage) %>%
  pivot_wider(names_from = subcluster, values_from = freq_within_lineage, values_fill = 0)

freq_mat   <- as.matrix(tme_freq[, -1, drop = FALSE])
target_col <- "t05_CD8_HAVCR2"
if (target_col %in% colnames(freq_mat)) {
  cooccur_df <- do.call(rbind, lapply(setdiff(colnames(freq_mat), target_col), function(partner) {
    ct <- suppressWarnings(cor.test(freq_mat[, target_col], freq_mat[, partner], method = "spearman"))
    data.frame(partner = partner, spearman_rho = unname(ct$estimate), p_val = ct$p.value,
               stringsAsFactors = FALSE)
  }))
  cooccur_df$fdr <- p.adjust(cooccur_df$p_val, method = "BH")
  cooccur_df     <- cooccur_df[order(-abs(cooccur_df$spearman_rho)), ]
  write.csv(cooccur_df, file.path(output_dir, "t05_CD8_HAVCR2_cooccurrence_33biopsies.csv"), row.names = FALSE)
}

# ------------------------------------------------------------------------------
# 5. Protein-only CellChat v2.2.0 signalling to t05_CD8_HAVCR2 (Pre non-CR vs CR)
# ------------------------------------------------------------------------------
run_cellchat_group <- function(obj_sub, group_label) {
  cc <- createCellChat(object = obj_sub, group.by = "subcluster", assay = "RNA")
  # Restrict CellChat v2.2.0 database strictly to the three protein-mediated categories (Methods)
  cc@DB <- subsetDB(CellChatDB.human, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"))
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  qs_save(cc, file.path(output_dir, paste0("cellchat_", group_label, ".qs")))
  return(cc)
}

seu_pre <- subset(seu, subset = timepoint == "Pre")
cc_cr   <- run_cellchat_group(subset(seu_pre, subset = outcome == "CR"),     "Pre_CR")
cc_nr   <- run_cellchat_group(subset(seu_pre, subset = outcome == "non-CR"), "Pre_nonCR")

# Extract all inferred ligand-receptor pairs (thresh = 1) to avoid artificial zeroing of delta_prob
df_cr <- subsetCommunication(cc_cr, targets.use = "t05_CD8_HAVCR2", thresh = 1) %>%
  select(source, target, interaction_name, pathway_name, prob_CR = prob, pval_CR = pval)
df_nr <- subsetCommunication(cc_nr, targets.use = "t05_CD8_HAVCR2", thresh = 1) %>%
  select(source, target, interaction_name, pathway_name, prob_nonCR = prob, pval_nonCR = pval)

cc_diff <- full_join(df_nr, df_cr, by = c("source", "target", "interaction_name", "pathway_name")) %>%
  mutate(
    prob_nonCR = replace_na(prob_nonCR, 0),
    prob_CR    = replace_na(prob_CR, 0),
    delta_prob = prob_nonCR - prob_CR,
    max_prob   = pmax(prob_nonCR, prob_CR)
  ) %>%
  filter(pval_nonCR < 0.05 | pval_CR < 0.05) %>%
  arrange(desc(delta_prob))

write.csv(cc_diff, file.path(output_dir, "cellchat_to_t05_CD8_HAVCR2_nonCR_vs_CR.csv"), row.names = FALSE)
cat("Completed baseline immune statistics, T/NK functional scoring and CellChat analysis.\n")
