#!/usr/bin/env Rscript

# ==============================================================================
# 01_visiumhd_rctd_deconvolution.R
# Cell-type deconvolution of 11 pretreatment FFPE Visium HD biopsies (8-um bins)
# using spacexr RCTD v2.2.1 (doublet mode) with a matched 8-compartment
# single-nucleus FFPE reference stratified to <=10,000 nuclei per compartment.
# Manuscript mapping: Fig. 3a-c,h-j; Supplementary Fig. 4a-e
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(spacexr)
  library(jsonlite)
  library(Matrix)
  library(dplyr)
  library(qs2)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
seu_ref_fp      <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
visium_dir      <- "data/VisiumHD/spaceranger_v3_outputs"  # Each sample root contains binned_outputs/square_008um
visium_manifest <- "data/VisiumHD/visiumhd_samples.csv"     # Columns: sample_id, outcome (11 pretreatment biopsies)
output_dir      <- "results/03_VisiumHD_Spatial/rctd"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cap_per_compartment <- 10000
min_umi_bin         <- 10     # Sparse 8-um bin UMI threshold
umi_min_sigma       <- 100    # Reduced from default 300 for sparse 8-um Visium HD bins
n_cores             <- 8

# ------------------------------------------------------------------------------
# 1. Build stratified 8-compartment scRNA-seq RCTD Reference
# ------------------------------------------------------------------------------
cat("Loading annotated 8-compartment FFPE single-nucleus reference...\n")
seu_ref <- qs_read(seu_ref_fp)
stopifnot("compartment" %in% colnames(seu_ref@meta.data))

# Use the 8-compartment annotation (Malignant, Epithelial, T_NK, B_Plasma,
# Myeloid, Fibroblast, Mural, Endothelial) derived after CopyKAT classification
seu_ref$rctd_type <- as.character(seu_ref$compartment)
print(table(seu_ref$rctd_type))

keep_cells <- unlist(lapply(split(colnames(seu_ref), seu_ref$rctd_type), function(cells) {
  if (length(cells) > cap_per_compartment) sample(cells, cap_per_compartment) else cells
}), use.names = FALSE)

seu_sub    <- subset(seu_ref, cells = keep_cells)
ref_counts <- GetAssayData(seu_sub, assay = "RNA", layer = "counts")
ref_types  <- factor(seu_sub$rctd_type)
names(ref_types) <- colnames(seu_sub)
ref_nUMI   <- Matrix::colSums(ref_counts)

reference <- Reference(ref_counts, ref_types, ref_nUMI)
cat("Constructed RCTD reference with", length(ref_types), "nuclei across",
    nlevels(ref_types), "compartments.\n")
rm(seu_ref, seu_sub, ref_counts)
gc()

# ------------------------------------------------------------------------------
# 2. Per-sample Visium HD loading and RCTD deconvolution (doublet mode)
# ------------------------------------------------------------------------------
visium_samples <- read.csv(visium_manifest, stringsAsFactors = FALSE)
summary_list   <- list()

for (i in seq_len(nrow(visium_samples))) {
  sid     <- visium_samples$sample_id[i]
  out_grp <- visium_samples$outcome[i]
  cat(sprintf("\n[%d/%d] Processing Visium HD biopsy: %s (%s)\n",
              i, nrow(visium_samples), sid, out_grp))

  # In Seurat v5.3+, pass the Space Ranger sample ROOT directory when bin.size = 8
  # (Seurat automatically appends binned_outputs/square_008um)
  sample_root <- file.path(visium_dir, sid)
  bin_dir     <- file.path(sample_root, "binned_outputs", "square_008um")
  if (!dir.exists(bin_dir)) {
    warning("Directory not found; skipping: ", bin_dir)
    next
  }

  hd_obj <- Load10X_Spatial(data.dir = sample_root, bin.size = 8)
  counts <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "counts")
  coords <- GetTissueCoordinates(hd_obj)

  common_bc <- intersect(colnames(counts), rownames(coords))
  counts    <- counts[, common_bc, drop = FALSE]
  coords    <- coords[common_bc, c("x", "y"), drop = FALSE]
  nUMI      <- Matrix::colSums(counts)

  keep_bc <- names(nUMI)[nUMI >= min_umi_bin]
  counts  <- counts[, keep_bc, drop = FALSE]
  coords  <- coords[keep_bc, , drop = FALSE]
  nUMI    <- nUMI[keep_bc]
  cat("  Retained 8-um spatial bins (UMI >=", min_umi_bin, "):", length(keep_bc), "\n")

  # Convert pixel coordinates to physical micrometres (um)
  sf_fp <- file.path(bin_dir, "spatial", "scalefactors_json.json")
  sf    <- jsonlite::fromJSON(sf_fp)
  um_per_px <- as.numeric(sf$microns_per_pixel)
  coords_um <- data.frame(
    x = coords$x * um_per_px,
    y = coords$y * um_per_px,
    row.names = rownames(coords)
  )

  puck   <- SpatialRNA(coords_um, counts, nUMI)
  myRCTD <- create.RCTD(
    puck,
    reference,
    max_cores     = n_cores,
    UMI_min       = min_umi_bin,
    UMI_min_sigma = umi_min_sigma
  )
  myRCTD <- run.RCTD(myRCTD, doublet_mode = "doublet")

  res_df <- myRCTD@results$results_df
  res_df$barcode   <- rownames(res_df)
  res_df$x_um      <- coords_um[rownames(res_df), "x"]
  res_df$y_um      <- coords_um[rownames(res_df), "y"]
  res_df$nUMI      <- nUMI[rownames(res_df)]
  res_df$sample_id <- sid
  res_df$outcome   <- out_grp

  res_conf <- res_df %>% filter(spot_class != "reject")

  qs_save(myRCTD, file.path(output_dir, paste0(sid, "_RCTD_object.qs")))
  write.csv(res_conf, file.path(output_dir, paste0(sid, "_RCTD_confident_bins.csv")),
            row.names = FALSE)

  summary_list[[sid]] <- data.frame(
    sample_id        = sid,
    outcome          = out_grp,
    total_bins       = nrow(res_df),
    confident_bins   = nrow(res_conf),
    malignant_bins   = sum(res_conf$first_type == "Malignant"),
    epithelial_bins  = sum(res_conf$first_type %in% c("Malignant", "Epithelial")),
    endothelial_bins = sum(res_conf$first_type == "Endothelial"),
    stromal_bins     = sum(res_conf$first_type %in% c("Fibroblast", "Myeloid", "Mural")),
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file.path(output_dir, "visiumhd_rctd_summary_11samples.csv"),
          row.names = FALSE)
print(summary_df)
cat("Completed RCTD deconvolution across all Visium HD samples.\n")
