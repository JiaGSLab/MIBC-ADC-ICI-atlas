#!/usr/bin/env Rscript

# ==============================================================================
# 01_qc_harmony_annotation.R
# FFPE single-nucleus fixed RNA-seq (10x Genomics Flex): ambient RNA removal
# (decontX), post-decontamination sample-specific MAD QC, sample-level Harmony
# integration, 8-compartment / 55-subcluster annotation, and CopyKAT malignancy
# classification.
# Manuscript mapping: Fig. 1a-g; Supplementary Fig. 1b-g
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(copykat)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
  library(future)
  library(future.apply)
  library(qs2)
})

# Support standalone decontX (Bioconductor >= 3.18 / R 4.5.2) with celda fallback
run_decontx <- function(counts_mat) {
  if (requireNamespace("decontX", quietly = TRUE)) {
    return(decontX::decontX(counts_mat))
  } else if (requireNamespace("celda", quietly = TRUE)) {
    return(celda::decontX(counts_mat))
  } else {
    stop("Neither 'decontX' nor 'celda' is installed.")
  }
}

options(future.globals.maxSize = 600 * 1024^3)
set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and analysis parameters
# ------------------------------------------------------------------------------
cellranger_dir  <- "data/scRNAseq/cellranger_outs"      # Cell Ranger v7.0.1 sample root
sample_meta_fp  <- "data/clinical/sample_info.csv"      # 33 FFPE libraries (29 patients: 24 Pre + 9 Post)
output_dir      <- "results/01_scRNAseq"
copykat_dir     <- file.path(output_dir, "copykat_output")
curated_map_fp  <- "data/annotations/curated_55_subcluster_map.csv"  # Optional curated cluster -> subcluster map

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(copykat_dir, showWarnings = FALSE, recursive = TRUE)

# Quality-control thresholds (aligned with Methods)
min_genes        <- 200
min_umis         <- 200
max_hb_pct       <- 1.0
max_mt_fallback  <- 10.0          # Upper cap if median/MAD of percent.mt is 0 in FFPE nuclei
complexity_range <- c(0.80, 1.00) # log10(nFeature_RNA) / log10(nCount_RNA)
mad_k            <- 3
n_pcs            <- 50
n_workers        <- 12
user_doublets    <- character(0)  # Optional manual override of doublet cluster IDs

# Canonical markers for major lineages (7 non-malignant/epithelial parent lineages)
canonical_markers <- list(
  Epithelial  = c("EPCAM", "KRT7", "KRT19", "ERBB2", "UPK2", "KRT5"),
  T_NK        = c("CD3D", "CD3E", "CD8A", "CD4", "NKG7"),
  B_Plasma    = c("MS4A1", "CD79A", "MZB1", "JCHAIN"),
  Myeloid     = c("LYZ", "CD68", "CD163", "CD1C", "CPA3"),
  Fibroblast  = c("DCN", "COL1A1", "LUM"),
  Mural       = c("ACTA2", "RGS5", "PDGFRB"),
  Endothelial = c("PECAM1", "VWF", "CDH5")
)

# ------------------------------------------------------------------------------
# 1. Per-sample loading, decontX ambient RNA removal, and MAD QC
# ------------------------------------------------------------------------------
sample_info <- read.csv(sample_meta_fp, stringsAsFactors = FALSE)
sample_info <- sample_info[sample_info$assay == "FFPE_Flex", , drop = FALSE]
cat("FFPE single-nucleus libraries loaded:", nrow(sample_info), "\n")

is_mad_outlier <- function(x, nmads = 3, both_sides = TRUE, zero_mad_upper_cap = NULL) {
  med <- median(x, na.rm = TRUE)
  dev <- mad(x, na.rm = TRUE)
  if (!is.finite(dev) || dev <= 0) {
    if (!both_sides && !is.null(zero_mad_upper_cap)) {
      # Guard against zero-MAD mitochondrial fractions in FFPE single nuclei
      upper_cut <- max(med + nmads * sd(x, na.rm = TRUE), zero_mad_upper_cap, na.rm = TRUE)
      return(x > upper_cut)
    }
    return(rep(FALSE, length(x)))
  }
  if (both_sides) {
    return(x < (med - nmads * dev) | x > (med + nmads * dev))
  }
  return(x > (med + nmads * dev))
}

seu_list <- list()
for (i in seq_len(nrow(sample_info))) {
  samp_id <- sample_info$sample_id[i]
  mat_dir <- file.path(cellranger_dir, samp_id, "filtered_feature_bc_matrix")
  counts  <- Read10X(data.dir = mat_dir)

  # Run decontX BEFORE applying the >200 genes / >200 UMIs filter (Methods)
  dc_res       <- run_decontx(counts)
  clean_counts <- round(dc_res$decontXcounts)

  obj <- CreateSeuratObject(counts = clean_counts, project = samp_id, min.cells = 0, min.features = 0)
  obj$sample_id  <- samp_id
  obj$patient_id <- sample_info$patient_id[i]
  obj$timepoint  <- sample_info$timepoint[i]   # Pre / Post
  obj$outcome    <- sample_info$outcome[i]     # CR / non-CR
  obj$decontx_contamination <- as.numeric(dc_res$contamination)

  # Apply post-decontamination gene/UMI minimums and guard log10(nCount_RNA) > 0
  pass_basic <- obj$nFeature_RNA > min_genes & obj$nCount_RNA > min_umis & obj$nCount_RNA > 1
  obj <- subset(obj, cells = colnames(obj)[pass_basic])

  # Compute mitochondrial, haemoglobin (exact globin gene symbols excluding HBEGF/HBS1L), and complexity
  obj[["percent.mt"]]  <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.hb"]]  <- PercentageFeatureSet(obj, pattern = "^(HBA1|HBA2|HBB|HBD|HBE1|HBG1|HBG2|HBM|HBQ1|HBZ)$")
  obj$log10_complexity <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)

  # Sample-specific MAD outlier filtering + fixed QC cutoffs
  bad_umi  <- is_mad_outlier(log10(obj$nCount_RNA), nmads = mad_k, both_sides = TRUE)
  bad_gene <- is_mad_outlier(log10(obj$nFeature_RNA), nmads = mad_k, both_sides = TRUE)
  bad_mt   <- is_mad_outlier(obj$percent.mt, nmads = mad_k, both_sides = FALSE,
                             zero_mad_upper_cap = max_mt_fallback)
  bad_hb   <- obj$percent.hb > max_hb_pct
  bad_comp <- !is.finite(obj$log10_complexity) |
    obj$log10_complexity < complexity_range[1] |
    obj$log10_complexity > complexity_range[2]

  keep <- !(bad_umi | bad_gene | bad_mt | bad_hb | bad_comp)
  obj  <- subset(obj, cells = colnames(obj)[keep])
  seu_list[[samp_id]] <- obj
  cat(sprintf("  [%02d/%02d] %s retained %d clean nuclei\n", i, nrow(sample_info), samp_id, ncol(obj)))
}

# Merge all 33 FFPE libraries
seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list))
seu <- JoinLayers(seu)
rm(seu_list); gc()

# ------------------------------------------------------------------------------
# 2. Normalisation, cell-cycle regression, PCA, and sample-level Harmony
# ------------------------------------------------------------------------------
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)

seu <- CellCycleScoring(
  seu,
  s.features   = cc.genes.updated.2019$s.genes,
  g2m.features = cc.genes.updated.2019$g2m.genes
)
seu <- ScaleData(seu, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
seu <- RunPCA(seu, npcs = n_pcs, verbose = FALSE)

# Integrate across samples (Methods: Harmony across samples)
seu <- RunHarmony(seu, group.by.vars = "sample_id", dims.use = 1:n_pcs, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:n_pcs)
seu <- FindClusters(seu, resolution = 0.8)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:n_pcs)

# ------------------------------------------------------------------------------
# 3. Endothelial-mural doublet removal and major-lineage / subcluster assignment
# ------------------------------------------------------------------------------
p_dot <- DotPlot(seu, features = unique(unlist(canonical_markers))) + RotatedAxis()
ggsave(file.path(output_dir, "qc_major_markers_dotplot.pdf"), p_dot, width = 14, height = 8)

# Score each cluster for canonical lineage markers to detect endothelial-mural doublets
# and assign deterministic major_lineage labels
avg_mat <- AverageExpression(seu, assays = "RNA", layer = "data", group.by = "seurat_clusters")$RNA
avg_log <- log1p(as.matrix(avg_mat))
# Seurat v5 prepends "g" to numeric group names in AverageExpression; strip it before matching cluster IDs
colnames(avg_log) <- sub("^g", "", colnames(avg_log))

lineage_scores <- sapply(names(canonical_markers), function(lin) {
  genes <- intersect(canonical_markers[[lin]], rownames(avg_log))
  if (length(genes) == 0) return(rep(0, ncol(avg_log)))
  colMeans(avg_log[genes, , drop = FALSE])
})
rownames(lineage_scores) <- colnames(avg_log)

# Identify clusters simultaneously expressing endothelial (PECAM1/VWF) and mural (RGS5/PDGFRB) markers
endo_hi  <- lineage_scores[, "Endothelial"] > quantile(lineage_scores[, "Endothelial"], 0.75)
mural_hi <- lineage_scores[, "Mural"]       > quantile(lineage_scores[, "Mural"], 0.75)
auto_doublets <- rownames(lineage_scores)[endo_hi & mural_hi]
doublet_clusters <- unique(c(user_doublets, auto_doublets))

if (length(doublet_clusters) > 0) {
  cat("Removing endothelial-mural doublet cluster(s):", paste(doublet_clusters, collapse = ", "), "\n")
  seu <- subset(seu, subset = !(as.character(seurat_clusters) %in% doublet_clusters))
}

# Assign major_lineage (7 parent lineages prior to CopyKAT split of Epithelial -> Malignant/Epithelial)
remaining_cl <- unique(as.character(seu$seurat_clusters))
cl_to_lineage <- setNames(
  colnames(lineage_scores)[max.col(lineage_scores[remaining_cl, , drop = FALSE], ties.method = "first")],
  remaining_cl
)
seu$major_lineage <- unname(cl_to_lineage[as.character(seu$seurat_clusters)])

# Re-cluster within each major lineage to derive fine-grained subclusters (55 total in atlas)
if (file.exists(curated_map_fp)) {
  cur_map <- read.csv(curated_map_fp, stringsAsFactors = FALSE)
  idx_m <- match(colnames(seu), cur_map$barcode)
  seu$subcluster <- ifelse(!is.na(idx_m), cur_map$subcluster[idx_m], seu$major_lineage)
} else {
  sub_vec <- setNames(rep(NA_character_, ncol(seu)), colnames(seu))
  lin_prefix <- c(Epithelial = "e", T_NK = "t", B_Plasma = "b", Myeloid = "m",
                  Fibroblast = "s", Mural = "s", Endothelial = "s")
  for (lin in unique(seu$major_lineage)) {
    sub_obj <- subset(seu, subset = major_lineage == lin)
    if (ncol(sub_obj) < 100) {
      sub_vec[colnames(sub_obj)] <- paste0(lin_prefix[lin], "01_", lin)
      next
    }
    sub_obj <- NormalizeData(sub_obj, verbose = FALSE)
    sub_obj <- FindVariableFeatures(sub_obj, nfeatures = 2000, verbose = FALSE)
    sub_obj <- ScaleData(sub_obj, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"), verbose = FALSE)
    np_use  <- min(30, ncol(sub_obj) - 1)
    sub_obj <- RunPCA(sub_obj, npcs = np_use, verbose = FALSE)
    if (length(unique(sub_obj$sample_id)) > 1) {
      sub_obj <- RunHarmony(sub_obj, group.by.vars = "sample_id", dims.use = 1:np_use, verbose = FALSE)
      red_use <- "harmony"
    } else {
      red_use <- "pca"
    }
    sub_obj <- FindNeighbors(sub_obj, reduction = red_use, dims = 1:np_use, verbose = FALSE)
    sub_obj <- FindClusters(sub_obj, resolution = 0.6, verbose = FALSE)
    sub_vec[colnames(sub_obj)] <- sprintf("%s%02d_%s", lin_prefix[lin],
                                          as.integer(as.character(sub_obj$seurat_clusters)) + 1L, lin)
  }
  seu$subcluster <- unname(sub_vec[colnames(seu)])
}

qs_save(seu, file.path(output_dir, "seu_integrated_clean.qs"))

# ------------------------------------------------------------------------------
# 4. Per-sample CopyKAT classification (aneuploid Malignant vs diploid Epithelial)
# ------------------------------------------------------------------------------
copykat_sample <- function(obj, samp) {
  rawmat <- GetAssayData(obj, assay = "RNA", layer = "counts")
  Idents(obj) <- "major_lineage"

  # Use non-epithelial nuclei (immune, stromal, endothelial) as diploid reference
  norm_cells <- ""
  if (length(unique(obj$major_lineage)) > 1) {
    norm_cells <- WhichCells(obj, idents = "Epithelial", invert = TRUE)
    if (length(norm_cells) < 50) norm_cells <- ""
  }

  res <- copykat(
    rawmat          = as.matrix(rawmat),
    id.type         = "S",
    cell.line       = "no",
    norm.cell.names = norm_cells,
    win.size        = 15,
    KS.cut          = 0.1,
    LOW.DR          = 0.02,
    UP.DR           = 0.1,
    sam.name        = samp,
    distance        = "spearman",
    n.cores         = 1
  )
  gc()
  return(res)
}

old_wd <- setwd(copykat_dir)
on.exit(setwd(old_wd), add = TRUE)
obj_list <- SplitObject(seu, split.by = "sample_id")
plan(multisession, workers = n_workers)

copykat_list <- future_lapply(
  names(obj_list),
  function(samp) {
    cat("Running CopyKAT for sample:", samp, "\n")
    copykat_sample(obj_list[[samp]], samp = samp)
  },
  future.seed = TRUE
)
plan(sequential)
setwd(old_wd)

# Merge per-sample aneuploid / diploid predictions back to the Seurat object safely
pred_files <- list.files(copykat_dir, pattern = "_copykat_prediction\\.txt$", full.names = TRUE)
pred_df    <- do.call(rbind, lapply(pred_files, read.table, header = TRUE, stringsAsFactors = FALSE))
pred_df    <- pred_df[!duplicated(pred_df$cell.names), , drop = FALSE]
rownames(pred_df) <- pred_df$cell.names

seu$copykat_pred <- pred_df[colnames(seu), "copykat.pred"]

# Guard NA CopyKAT calls so unclassified epithelial nuclei remain "Epithelial" (not NA)
is_aneuploid_epi <- seu$major_lineage == "Epithelial" &
  !is.na(seu$copykat_pred) &
  seu$copykat_pred == "aneuploid"

seu$compartment <- ifelse(is_aneuploid_epi, "Malignant", seu$major_lineage)

qs_save(seu, file.path(output_dir, "seu_final_annotated_368390.qs"))
cat("Completed QC, Harmony integration, lineage annotation and CopyKAT.\n")
cat("Final 8-compartment counts:\n")
print(table(seu$compartment, useNA = "ifany"))
