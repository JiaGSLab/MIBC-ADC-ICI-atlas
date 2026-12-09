#!/usr/bin/env Rscript

# ==============================================================================
# 02_perivascular_gradient_and_igf1_niche.R
# Visium HD perivascular spatial gradients (25-um concentric shells, 0-200 um),
# aneuploid tumour domain verification, 55-um spot Visium benchmark (GSE171351),
# exact 1:1 UMI-matched IGF1R+ vs control epithelial bins, perivascular stromal
# PAPPA/IGFBP7/MMP2/IGF1 enrichment, and Methods Equation 1 multivariable
# spatial regression with cross-patient Wilcoxon testing.
# Manuscript mapping: Fig. 3b-c,h-j; Supplementary Fig. 4c-f; Supplementary Fig. 5c,f,i-j
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(RANN)
  library(UCell)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(qs2)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
visium_dir      <- "data/VisiumHD/spaceranger_v3_outputs"
visium_manifest <- "data/VisiumHD/visiumhd_samples.csv"
rctd_dir        <- "results/03_VisiumHD_Spatial/rctd"
mp_genes_fp     <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
copykat_dir     <- "results/03_VisiumHD_Spatial/copykat_domains"   # Optional per-sample aneuploid barcode list
spot55_dir      <- "data/Public_Cohorts/GSE171351_Visium55um"      # n = 4 conventional 55-um Visium sections
output_dir      <- "results/03_VisiumHD_Spatial/perivascular_niche"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

visium_samples <- read.csv(visium_manifest, stringsAsFactors = FALSE)
samples_11     <- visium_samples$sample_id

shell_breaks <- seq(0, 200, by = 25)
shell_labels <- paste0(seq(0, 175, by = 25), "-", seq(25, 200, by = 25))

# Load MP1-MP10 consensus signatures exported by Module 01 script 03
mp_df      <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_key_col <- if ("MP_id" %in% colnames(mp_df)) "MP_id" else "mp_name"
mp_list    <- split(mp_df$gene, mp_df[[mp_key_col]])

# ------------------------------------------------------------------------------
# 1. Per-biopsy vessel distance, MP scoring, UMI matching & Eq. 1 regression
# ------------------------------------------------------------------------------
epi_shell_list   <- list()
epi_pair_list    <- list()
aneuploid_list   <- list()
igf1r_match_list <- list()
stroma_dist_list <- list()
pappa_epi_list   <- list()
spatial_reg_list <- list()

for (sid in samples_11) {
  cat("Analysing perivascular gradient and IGF1 niche for biopsy:", sid, "\n")

  bins_df     <- read.csv(file.path(rctd_dir, paste0(sid, "_RCTD_confident_bins.csv")),
                          stringsAsFactors = FALSE)
  sample_root <- file.path(visium_dir, sid)
  hd_obj      <- Load10X_Spatial(data.dir = sample_root, bin.size = 8)
  hd_obj      <- subset(hd_obj, cells = bins_df$barcode)
  hd_obj      <- NormalizeData(hd_obj, normalization.method = "LogNormalize",
                               scale.factor = 10000, verbose = FALSE)

  hd_obj <- AddModuleScore_UCell(hd_obj, features = mp_list, name = "", ncores = 4)
  expr   <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "data")
  counts <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "counts")

  key_genes <- c("ERBB2", "IGF1R", "IGF1", "PAPPA", "IGFBP7", "MMP2", "POSTN")
  for (g in key_genes) {
    bins_df[[paste0("expr_", g)]]  <- if (g %in% rownames(expr)) as.numeric(expr[g, bins_df$barcode]) else 0
    bins_df[[paste0("count_", g)]] <- if (g %in% rownames(counts)) as.numeric(counts[g, bins_df$barcode]) else 0
  }
  for (mp in names(mp_list)) {
    bins_df[[mp]] <- hd_obj@meta.data[bins_df$barcode, mp]
  }
  bins_df$plasticity <- bins_df$MP4 - bins_df$MP9
  bins_df$log10_umi  <- log10(bins_df$nUMI + 1)

  # 1A. Euclidean distance (um) to nearest Endothelial bin
  endo_idx <- which(bins_df$first_type == "Endothelial")
  if (length(endo_idx) < 10) next
  endo_xy  <- as.matrix(bins_df[endo_idx, c("x_um", "y_um")])
  all_xy   <- as.matrix(bins_df[, c("x_um", "y_um")])
  nn_endo  <- RANN::nn2(data = endo_xy, query = all_xy, k = 1)
  bins_df$dist_endo_um <- as.numeric(nn_endo$nn.dists[, 1])

  epi_df <- bins_df %>% filter(first_type %in% c("Malignant", "Epithelial"))

  # 25-um concentric shell profiles (0-200 um)
  epi_df$shell <- cut(epi_df$dist_endo_um, breaks = shell_breaks,
                      labels = shell_labels, include.lowest = TRUE)
  epi_shell_list[[sid]] <- epi_df %>%
    filter(!is.na(shell)) %>%
    group_by(shell) %>%
    summarise(
      sample_id  = sid,
      n_bins     = n(),
      mean_ERBB2 = mean(expr_ERBB2),
      mean_MP4   = mean(MP4),
      mean_MP9   = mean(MP9),
      mean_plast = mean(plasticity),
      .groups    = "drop"
    )

  # Paired perivascular (<=50 um) vs distal (100-200 um) epithelial summaries
  peri   <- epi_df %>% filter(dist_endo_um <= 50)
  distal <- epi_df %>% filter(dist_endo_um >= 100 & dist_endo_um <= 200)
  epi_pair_list[[sid]] <- data.frame(
    sample_id        = sid,
    ERBB2_perivasc   = mean(peri$expr_ERBB2),
    ERBB2_distal     = mean(distal$expr_ERBB2),
    ERBB2_wholeslide = mean(epi_df$expr_ERBB2),
    MP4_perivasc     = mean(peri$MP4),
    MP4_distal       = mean(distal$MP4),
    MP9_perivasc     = mean(peri$MP9),
    MP9_distal       = mean(distal$MP9),
    plast_perivasc   = mean(peri$plasticity),
    plast_distal     = mean(distal$plasticity),
    stringsAsFactors = FALSE
  )

  # 1B. Aneuploid malignant domain verification (uses CopyKAT barcodes if present, else RCTD Malignant)
  ck_fp <- file.path(copykat_dir, paste0(sid, "_aneuploid_barcodes.txt"))
  if (file.exists(ck_fp)) {
    aneu_bc  <- readLines(ck_fp)
    epi_aneu <- epi_df %>% filter(barcode %in% aneu_bc)
  } else {
    epi_aneu <- epi_df %>% filter(first_type == "Malignant")
  }
  peri_a <- epi_aneu %>% filter(dist_endo_um <= 50)
  dist_a <- epi_aneu %>% filter(dist_endo_um >= 100 & dist_endo_um <= 200)
  if (nrow(peri_a) >= 20 && nrow(dist_a) >= 20) {
    aneuploid_list[[sid]] <- data.frame(
      sample_id      = sid,
      ERBB2_perivasc = mean(peri_a$expr_ERBB2),
      ERBB2_distal   = mean(dist_a$expr_ERBB2),
      plast_perivasc = mean(peri_a$plasticity),
      plast_distal   = mean(dist_a$plasticity),
      stringsAsFactors = FALSE
    )
  }

  # 1C. Exact 1:1 UMI-matched IGF1R+ vs IGF1R- epithelial bins (records matched_pos & matched_neg!)
  pos_idx <- which(epi_df$count_IGF1R > 0)
  neg_idx <- which(epi_df$count_IGF1R == 0)
  if (length(pos_idx) >= 20 && length(neg_idx) >= 20) {
    matched_pos <- integer(0)
    matched_neg <- integer(0)
    avail_neg   <- neg_idx
    for (p_i in pos_idx) {
      if (length(avail_neg) == 0) break
      diffs <- abs(epi_df$log10_umi[avail_neg] - epi_df$log10_umi[p_i])
      best  <- which.min(diffs)
      if (diffs[best] <= 0.05) {
        matched_pos <- c(matched_pos, p_i)
        matched_neg <- c(matched_neg, avail_neg[best])
        avail_neg   <- avail_neg[-best]
      }
    }
    if (length(matched_pos) >= 20) {
      igf1r_match_list[[sid]] <- data.frame(
        sample_id      = sid,
        n_matched      = length(matched_pos),
        MP4_IGF1Rpos   = mean(epi_df$MP4[matched_pos]),
        MP4_control    = mean(epi_df$MP4[matched_neg]),
        ERBB2_IGF1Rpos = mean(epi_df$expr_ERBB2[matched_pos]),
        ERBB2_control  = mean(epi_df$expr_ERBB2[matched_neg]),
        stringsAsFactors = FALSE
      )
    }
  }

  # 1D. Perivascular proximity of stromal PAPPA / IGFBP7 / MMP2 / IGF1 (Fibroblast, Myeloid, Mural)
  stroma_df <- bins_df %>% filter(first_type %in% c("Fibroblast", "Myeloid", "Mural"))
  bg_dist   <- median(stroma_df$dist_endo_um)
  st_row    <- data.frame(sample_id = sid, bg_stroma_dist_um = bg_dist, stringsAsFactors = FALSE)
  for (g in c("PAPPA", "IGFBP7", "MMP2", "IGF1")) {
    sub_g <- stroma_df[stroma_df[[paste0("count_", g)]] > 0, , drop = FALSE]
    st_row[[paste0(g, "_dist_um")]] <- if (nrow(sub_g) >= 5) median(sub_g$dist_endo_um) else NA_real_
  }
  stroma_dist_list[[sid]] <- st_row

  # 1E. PAPPA+ proximity (0-50 vs 100-250 um) and Methods Equation 1 multivariable spatial regression:
  #     S_MP4,i = alpha_0 + alpha_1 * I(d_marker,i <= 50 um) + alpha_2 * d_endo,i + alpha_3 * log10(UMI_i)
  for (marker in c("PAPPA", "MMP2", "POSTN")) {
    mk_df <- stroma_df[stroma_df[[paste0("count_", marker)]] > 0, , drop = FALSE]
    if (nrow(mk_df) < 10) next
    d_mk <- as.numeric(RANN::nn2(
      as.matrix(mk_df[, c("x_um", "y_um")]),
      as.matrix(epi_df[, c("x_um", "y_um")]),
      k = 1
    )$nn.dists[, 1])
    epi_df[[paste0("dist_", marker)]] <- d_mk

    if (marker == "PAPPA") {
      near_p <- epi_df %>% filter(dist_PAPPA <= 50)
      far_p  <- epi_df %>% filter(dist_PAPPA >= 100 & dist_PAPPA <= 250)
      if (nrow(near_p) >= 20 && nrow(far_p) >= 20) {
        pappa_epi_list[[sid]] <- data.frame(
          sample_id    = sid,
          ERBB2_near50 = mean(near_p$expr_ERBB2),
          ERBB2_far250 = mean(far_p$expr_ERBB2),
          MP4_near50   = mean(near_p$MP4),
          MP4_far250   = mean(far_p$MP4),
          stringsAsFactors = FALSE
        )
      }
    }

    prox_ind <- as.numeric(d_mk <= 50.0)
    if (sum(prox_ind == 1) < 10 || sum(prox_ind == 0) < 10) next
    reg_df <- data.frame(
      mp4_z    = as.numeric(scale(epi_df$MP4)),
      prox_50  = prox_ind,
      endo_z   = as.numeric(scale(epi_df$dist_endo_um)),
      umi_z    = as.numeric(scale(epi_df$log10_umi))
    )
    fit <- lm(mp4_z ~ prox_50 + endo_z + umi_z, data = reg_df)
    co  <- summary(fit)$coefficients["prox_50", ]
    spatial_reg_list[[paste0(sid, "_", marker)]] <- data.frame(
      sample_id = sid,
      marker    = marker,
      alpha1_std = unname(co["Estimate"]),
      se         = unname(co["Std. Error"]),
      bin_p_val  = unname(co["Pr(>|t|)"]),
      stringsAsFactors = FALSE
    )
  }
}

# ------------------------------------------------------------------------------
# 2. Cross-patient Wilcoxon signed-rank tests (including Eq. 1 slope tests + BH-FDR)
# ------------------------------------------------------------------------------
epi_pair_df    <- do.call(rbind, epi_pair_list)
aneuploid_df   <- do.call(rbind, aneuploid_list)
igf1r_match_df <- do.call(rbind, igf1r_match_list)
stroma_dist_df <- do.call(rbind, stroma_dist_list)
pappa_epi_df   <- do.call(rbind, pappa_epi_list)
spatial_reg_df <- do.call(rbind, spatial_reg_list)

# Cross-patient Wilcoxon test on per-patient standardised Eq. 1 slopes alpha_1 (Methods)
spatial_reg_summary <- spatial_reg_df %>%
  group_by(marker) %>%
  summarise(
    n_patients    = n(),
    median_alpha1 = median(alpha1_std, na.rm = TRUE),
    mean_alpha1   = mean(alpha1_std, na.rm = TRUE),
    wilcox_p      = wilcox.test(alpha1_std, mu = 0)$p.value,
    .groups       = "drop"
  ) %>%
  mutate(wilcox_fdr = p.adjust(wilcox_p, method = "BH"))

cat("\n=== Visium HD perivascular (<=50 um) vs distal (100-200 um) paired Wilcoxon ===\n")
cat("ERBB2      P =", wilcox.test(epi_pair_df$ERBB2_perivasc, epi_pair_df$ERBB2_distal, paired = TRUE)$p.value, "\n")
cat("MP4        P =", wilcox.test(epi_pair_df$MP4_perivasc,   epi_pair_df$MP4_distal,   paired = TRUE)$p.value, "\n")
cat("MP9        P =", wilcox.test(epi_pair_df$MP9_perivasc,   epi_pair_df$MP9_distal,   paired = TRUE)$p.value, "\n")
cat("Plasticity P =", wilcox.test(epi_pair_df$plast_perivasc, epi_pair_df$plast_distal, paired = TRUE)$p.value, "\n")

cat("\n=== UMI-matched IGF1R+ vs control epithelial bins (n =", nrow(igf1r_match_df), ") ===\n")
cat("MP4   P =", wilcox.test(igf1r_match_df$MP4_IGF1Rpos,   igf1r_match_df$MP4_control,   paired = TRUE)$p.value, "\n")
cat("ERBB2 P =", wilcox.test(igf1r_match_df$ERBB2_IGF1Rpos, igf1r_match_df$ERBB2_control, paired = TRUE)$p.value, "\n")

cat("\n=== Perivascular stromal protease/ligand enrichment ===\n")
for (g in c("PAPPA", "IGFBP7", "MMP2", "IGF1")) {
  col_g <- paste0(g, "_dist_um")
  ok    <- !is.na(stroma_dist_df[[col_g]])
  pv    <- wilcox.test(stroma_dist_df[[col_g]][ok], stroma_dist_df$bg_stroma_dist_um[ok], paired = TRUE)$p.value
  cat(sprintf("  %-6s median %.1f vs background %.1f um, paired P = %.4g\n",
              g, median(stroma_dist_df[[col_g]][ok]), median(stroma_dist_df$bg_stroma_dist_um[ok]), pv))
}

cat("\n=== Cross-patient Methods Eq. 1 regression slopes (alpha_1) ===\n")
print(spatial_reg_summary)

# ------------------------------------------------------------------------------
# 3. Conventional 55-um Visium benchmark (GSE171351, n = 4) restricted to epithelial spots
# ------------------------------------------------------------------------------
if (dir.exists(spot55_dir)) {
  spot_dirs <- list.dirs(spot55_dir, recursive = FALSE, full.names = TRUE)
  spot_res  <- list()
  for (sd in spot_dirs) {
    sname <- basename(sd)
    sp    <- Load10X_Spatial(data.dir = sd)
    sp    <- NormalizeData(sp, verbose = FALSE)
    sp    <- AddModuleScore_UCell(sp, features = mp_list[c("MP4", "MP9")], name = "")
    ex    <- GetAssayData(sp, layer = "data")

    endo_genes <- intersect(c("PECAM1", "VWF", "CDH5"), rownames(ex))
    epi_genes  <- intersect(c("EPCAM", "KRT7", "KRT19", "KRT8"), rownames(ex))
    endo_score <- colMeans(ex[endo_genes, , drop = FALSE])
    epi_score  <- colMeans(ex[epi_genes, , drop = FALSE])

    coords  <- GetTissueCoordinates(sp)
    endo_xy <- as.matrix(coords[endo_score >= quantile(endo_score, 0.90), c("x", "y")])
    epi_mask <- epi_score > median(epi_score)
    epi_xy  <- as.matrix(coords[epi_mask, c("x", "y")])
    d_nn    <- as.numeric(RANN::nn2(endo_xy, epi_xy, k = 1)$nn.dists[, 1])

    erbb2_epi <- if ("ERBB2" %in% rownames(ex)) as.numeric(ex["ERBB2", epi_mask]) else rep(0, sum(epi_mask))
    plast_epi <- (sp$MP4 - sp$MP9)[epi_mask]
    q25 <- quantile(d_nn, 0.25); q75 <- quantile(d_nn, 0.75)

    spot_res[[sname]] <- data.frame(
      sample_id          = sname,
      n_epi_spots        = sum(epi_mask),
      cor_ERBB2_dist     = suppressWarnings(cor(erbb2_epi, d_nn, method = "spearman")),
      cor_plast_dist     = suppressWarnings(cor(plast_epi, d_nn, method = "spearman")),
      ERBB2_near_q25     = mean(erbb2_epi[d_nn <= q25]),
      ERBB2_far_q75      = mean(erbb2_epi[d_nn >= q75]),
      plast_near_q25     = mean(plast_epi[d_nn <= q25]),
      plast_far_q75      = mean(plast_epi[d_nn >= q75]),
      stringsAsFactors   = FALSE
    )
  }
  spot_df <- do.call(rbind, spot_res)
  if (nrow(spot_df) >= 3) {
    cat(sprintf("\n55-um GSE171351 epithelial paired Wilcoxon: ERBB2 P = %.4g, Plasticity P = %.4g\n",
                wilcox.test(spot_df$ERBB2_near_q25, spot_df$ERBB2_far_q75, paired = TRUE)$p.value,
                wilcox.test(spot_df$plast_near_q25, spot_df$plast_far_q75, paired = TRUE)$p.value))
  }
  write.csv(spot_df, file.path(output_dir, "GSE171351_55um_visium_epithelial_benchmark.csv"), row.names = FALSE)
}

write.csv(do.call(rbind, epi_shell_list), file.path(output_dir, "visiumhd_25um_shell_gradients.csv"), row.names = FALSE)
write.csv(epi_pair_df,         file.path(output_dir, "visiumhd_perivascular_vs_distal_paired.csv"), row.names = FALSE)
write.csv(aneuploid_df,        file.path(output_dir, "visiumhd_aneuploid_domain_paired.csv"), row.names = FALSE)
write.csv(igf1r_match_df,      file.path(output_dir, "visiumhd_IGF1Rpos_UMI_matched_paired.csv"), row.names = FALSE)
write.csv(stroma_dist_df,      file.path(output_dir, "visiumhd_stromal_IGF1_protease_distances.csv"), row.names = FALSE)
write.csv(pappa_epi_df,        file.path(output_dir, "visiumhd_PAPPA_proximity_epithelial_paired.csv"), row.names = FALSE)
write.csv(spatial_reg_df,      file.path(output_dir, "visiumhd_spatial_regression_eq1_per_patient.csv"), row.names = FALSE)
write.csv(spatial_reg_summary, file.path(output_dir, "visiumhd_spatial_regression_eq1_cohort_summary.csv"), row.names = FALSE)

cat("Completed Visium HD perivascular gradient and IGF1 niche spatial analyses.\n")
