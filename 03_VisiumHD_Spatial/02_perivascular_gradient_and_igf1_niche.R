#!/usr/bin/env Rscript

# ============================================================
# 02_perivascular_gradient_and_igf1_niche.R
# Visium HD 空间血管梯度分析 (25-µm 同心环 0–200 µm) +
# CopyKAT 非整倍体肿瘤域验证 + 55-µm Spot Visium (GSE171351) 空间分辨率对照 +
# UMI 匹配 IGF1R+ 上皮检验 + 血管旁基质 PAPPA/IGFBP7/MMP2/IGF1 微环境与空间回归
# 对应论文: Results 3–4, Fig. 2g–h, Fig. 3g–j, Supplementary Fig. 4a–b
# Author: Wenhui Chen
# ============================================================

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

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
visium_dir   <- "data/VisiumHD/spaceranger_v3_outputs"
rctd_dir     <- "results/03_VisiumHD_Spatial/rctd"
mp_genes_fp  <- "results/01_scRNAseq/malignant_plasticity/consensus_MP10_top30_genes.csv"
copykat_dir  <- "results/03_VisiumHD_Spatial/copykat_domains"     # 每例样本 CopyKAT 非整倍体 bin 注释
spot55_dir   <- "data/Public_Cohorts/GSE171351_Visium55um"        # n = 4 例传统 55-µm Visium 对照
output_dir   <- "results/03_VisiumHD_Spatial/perivascular_niche"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

samples_11 <- c("P11", "P14", "P15", "P18", "P21", "P23",
                "P07", "P08", "P10", "P13", "P19")

# 同心距离环边界 (每 25 µm 一环，覆盖 0–200 µm)
shell_breaks <- seq(0, 200, by = 25)
shell_labels <- paste0(seq(0, 175, by = 25), "-", seq(25, 200, by = 25))

# 载入 MP1–MP10 共识基因集 (每程序 30 基因，零 ERBB2 重叠)
mp_df   <- read.csv(mp_genes_fp, stringsAsFactors = FALSE)
mp_list <- split(mp_df$gene, mp_df$mp_name)

# -----------------------------
# 1. 逐样本计算到最近内皮 bin 的欧氏距离、MP 评分与基因表达
# -----------------------------
epi_shell_list   <- list()
epi_pair_list    <- list()
aneuploid_list   <- list()
igf1r_match_list <- list()
stroma_dist_list <- list()
pappa_epi_list   <- list()
spatial_reg_list <- list()

for (sid in samples_11) {
  cat("正在分析空间血管梯度与 IGF1 生态位:", sid, "\n")

  # 读取 RCTD 置信 bin 注释及表达矩阵
  bins_df <- read.csv(file.path(rctd_dir, paste0(sid, "_RCTD_confident_bins.csv")),
                      stringsAsFactors = FALSE)
  bin_dir <- file.path(visium_dir, sid, "binned_outputs", "square_008um")
  hd_obj  <- Load10X_Spatial(data.dir = bin_dir, bin.size = 8)
  hd_obj  <- subset(hd_obj, cells = bins_df$barcode)
  hd_obj  <- NormalizeData(hd_obj, normalization.method = "LogNormalize",
                           scale.factor = 10000, verbose = FALSE)

  # 用 UCell 对全部置信 bin 打分 MP1–MP10，并计算可塑性 (MP4 - MP9)
  hd_obj <- AddModuleScore_UCell(hd_obj, features = mp_list, name = "", ncores = 4)
  expr   <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "data")
  counts <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "counts")

  # 将关键基因表达和 MP 评分合并至 bin 表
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

  # 1A. 计算每个上皮/基质 bin 到最近内皮 (Endothelial) bin 的欧氏距离 (µm)
  endo_idx <- which(bins_df$first_type == "Endothelial")
  if (length(endo_idx) < 10) next
  endo_xy  <- as.matrix(bins_df[endo_idx, c("x_um", "y_um")])
  all_xy   <- as.matrix(bins_df[, c("x_um", "y_um")])
  nn_endo  <- RANN::nn2(data = endo_xy, query = all_xy, k = 1)
  bins_df$dist_endo_um <- as.numeric(nn_endo$nn.dists[, 1])

  # 筛选上皮/肿瘤 bin
  epi_df <- bins_df %>% filter(first_type %in% c("Malignant", "Epithelial"))

  # 按 25-µm 同心环统计均值曲线 (0–200 µm)
  epi_df$shell <- cut(epi_df$dist_endo_um, breaks = shell_breaks,
                      labels = shell_labels, include.lowest = TRUE)
  shell_stat <- epi_df %>%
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
  epi_shell_list[[sid]] <- shell_stat

  # 血管旁 (<=50 µm) vs 远端 (100–200 µm) 与全切片均值的患者级配对汇总
  peri   <- epi_df %>% filter(dist_endo_um <= 50)
  distal <- epi_df %>% filter(dist_endo_um >= 100 & dist_endo_um <= 200)
  epi_pair_list[[sid]] <- data.frame(
    sample_id          = sid,
    ERBB2_perivasc     = mean(peri$expr_ERBB2),
    ERBB2_distal       = mean(distal$expr_ERBB2),
    ERBB2_wholeslide   = mean(epi_df$expr_ERBB2),
    MP4_perivasc       = mean(peri$MP4),
    MP4_distal         = mean(distal$MP4),
    MP9_perivasc       = mean(peri$MP9),
    MP9_distal         = mean(distal$MP9),
    plast_perivasc     = mean(peri$plasticity),
    plast_distal       = mean(distal$plasticity)
  )

  # 1B. CopyKAT 非整倍体肿瘤域重复验证 (排除良性尿路上皮混杂)
  ck_fp <- file.path(copykat_dir, paste0(sid, "_aneuploid_barcodes.txt"))
  if (file.exists(ck_fp)) {
    aneu_bc   <- readLines(ck_fp)
    epi_aneu  <- epi_df %>% filter(barcode %in% aneu_bc)
    peri_a    <- epi_aneu %>% filter(dist_endo_um <= 50)
    dist_a    <- epi_aneu %>% filter(dist_endo_um >= 100 & dist_endo_um <= 200)
    if (nrow(peri_a) >= 20 && nrow(dist_a) >= 20) {
      aneuploid_list[[sid]] <- data.frame(
        sample_id      = sid,
        ERBB2_perivasc = mean(peri_a$expr_ERBB2),
        ERBB2_distal   = mean(dist_a$expr_ERBB2),
        plast_perivasc = mean(peri_a$plasticity),
        plast_distal   = mean(dist_a$plasticity)
      )
    }
  }

  # 1C. 深度匹配的 IGF1R+ vs IGF1R- 对照上皮 bin 比较 (1:1 UMI 匹配，共 10 例可评估样本)
  pos_idx <- which(epi_df$count_IGF1R > 0)
  neg_idx <- which(epi_df$count_IGF1R == 0)
  if (length(pos_idx) >= 20 && length(neg_idx) >= 20) {
    matched_neg <- integer(0)
    avail_neg   <- neg_idx
    for (p_i in pos_idx) {
      if (length(avail_neg) == 0) break
      diffs <- abs(epi_df$log10_umi[avail_neg] - epi_df$log10_umi[p_i])
      best  <- which.min(diffs)
      if (diffs[best] <= 0.05) {
        matched_neg <- c(matched_neg, avail_neg[best])
        avail_neg   <- avail_neg[-best]
      }
    }
    if (length(matched_neg) >= 20) {
      igf1r_match_list[[sid]] <- data.frame(
        sample_id      = sid,
        n_matched      = length(matched_neg),
        MP4_IGF1Rpos   = mean(epi_df$MP4[pos_idx[seq_along(matched_neg)]]),
        MP4_control    = mean(epi_df$MP4[matched_neg]),
        ERBB2_IGF1Rpos = mean(epi_df$expr_ERBB2[pos_idx[seq_along(matched_neg)]]),
        ERBB2_control  = mean(epi_df$expr_ERBB2[matched_neg])
      )
    }
  }

  # 1D. 基质 bin 中 PAPPA / IGFBP7 / MMP2 / IGF1 阳性亚群相对背景基质的血管临近性 (n = 11)
  stroma_df <- bins_df %>% filter(first_type %in% c("Fibroblast", "Myeloid", "Pericyte"))
  bg_dist   <- median(stroma_df$dist_endo_um)
  st_row    <- data.frame(sample_id = sid, bg_stroma_dist_um = bg_dist)
  for (g in c("PAPPA", "IGFBP7", "MMP2", "IGF1")) {
    sub_g <- stroma_df[stroma_df[[paste0("count_", g)]] > 0, ]
    st_row[[paste0(g, "_dist_um")]] <- if (nrow(sub_g) >= 5) median(sub_g$dist_endo_um) else NA
  }
  stroma_dist_list[[sid]] <- st_row

  # 1E. 距 PAPPA+ 基质 0–50 µm vs 100–250 µm 的上皮 ERBB2 与 MP4 比较，以及空间回归斜率
  for (marker in c("PAPPA", "MMP2", "POSTN")) {
    mk_df <- stroma_df[stroma_df[[paste0("count_", marker)]] > 0, ]
    if (nrow(mk_df) < 10) next
    d_mk  <- as.numeric(RANN::nn2(as.matrix(mk_df[, c("x_um", "y_um")]),
                                  as.matrix(epi_df[, c("x_um", "y_um")]), k = 1)$nn.dists[, 1])
    epi_df[[paste0("dist_", marker)]] <- d_mk

    # 仅针对 PAPPA+ 基质输出 0–50 µm vs 100–250 µm 配对统计
    if (marker == "PAPPA") {
      near_p <- epi_df %>% filter(dist_PAPPA <= 50)
      far_p  <- epi_df %>% filter(dist_PAPPA >= 100 & dist_PAPPA <= 250)
      if (nrow(near_p) >= 20 && nrow(far_p) >= 20) {
        pappa_epi_list[[sid]] <- data.frame(
          sample_id      = sid,
          ERBB2_near50   = mean(near_p$expr_ERBB2),
          ERBB2_far250   = mean(far_p$expr_ERBB2),
          MP4_near50     = mean(near_p$MP4),
          MP4_far250     = mean(far_p$MP4)
        )
      }
    }

    # 标准化多元空间回归: MP4 ~ (-dist_marker) + dist_endo_um + log10_umi (校正血管距离和测序深度)
    reg_df <- data.frame(
      mp4_z   = scale(epi_df$MP4)[, 1],
      prox_z  = scale(-d_mk)[, 1],                  # 正值表示越靠近该基质亚群
      endo_z  = scale(epi_df$dist_endo_um)[, 1],
      umi_z   = scale(epi_df$log10_umi)[, 1]
    )
    fit <- lm(mp4_z ~ prox_z + endo_z + umi_z, data = reg_df)
    co  <- summary(fit)$coefficients["prox_z", ]
    spatial_reg_list[[paste0(sid, "_", marker)]] <- data.frame(
      sample_id = sid,
      marker    = marker,
      beta_std  = co["Estimate"],
      se        = co["Std. Error"],
      p_value   = co["Pr(>|t|)"]
    )
  }
}

# -----------------------------
# 2. 跨患者配对 Wilcoxon 检验与空间回归 FDR 校正
# -----------------------------
epi_pair_df    <- do.call(rbind, epi_pair_list)
aneuploid_df   <- do.call(rbind, aneuploid_list)
igf1r_match_df <- do.call(rbind, igf1r_match_list)
stroma_dist_df <- do.call(rbind, stroma_dist_list)
pappa_epi_df   <- do.call(rbind, pappa_epi_list)
spatial_reg_df <- do.call(rbind, spatial_reg_list)
spatial_reg_df$fdr <- p.adjust(spatial_reg_df$p_value, method = "BH")

cat("\n=== Visium HD 全上皮血管旁 (<=50 µm) vs 远端 (100–200 µm) 配对检验 ===\n")
cat("ERBB2 P =", wilcox.test(epi_pair_df$ERBB2_perivasc, epi_pair_df$ERBB2_distal, paired = TRUE)$p.value, "\n")
cat("MP4   P =", wilcox.test(epi_pair_df$MP4_perivasc, epi_pair_df$MP4_distal, paired = TRUE)$p.value, "\n")
cat("MP9   P =", wilcox.test(epi_pair_df$MP9_perivasc, epi_pair_df$MP9_distal, paired = TRUE)$p.value, "\n")
cat("Plast P =", wilcox.test(epi_pair_df$plast_perivasc, epi_pair_df$plast_distal, paired = TRUE)$p.value, "\n")

cat("\n=== UMI 匹配 IGF1R+ vs 对照上皮 bin (n =", nrow(igf1r_match_df), ") ===\n")
cat("MP4   P =", wilcox.test(igf1r_match_df$MP4_IGF1Rpos, igf1r_match_df$MP4_control, paired = TRUE)$p.value, "\n")
cat("ERBB2 P =", wilcox.test(igf1r_match_df$ERBB2_IGF1Rpos, igf1r_match_df$ERBB2_control, paired = TRUE)$p.value, "\n")

cat("\n=== 血管旁基质富集 (PAPPA / IGFBP7 / MMP2 / IGF1 vs 背景基质) ===\n")
for (g in c("PAPPA", "IGFBP7", "MMP2", "IGF1")) {
  col_g <- paste0(g, "_dist_um")
  ok    <- !is.na(stroma_dist_df[[col_g]])
  pv    <- wilcox.test(stroma_dist_df[[col_g]][ok], stroma_dist_df$bg_stroma_dist_um[ok], paired = TRUE)$p.value
  cat(sprintf("  %-6s 中位距离 %.1f vs 背景 %.1f µm, 配对 P = %.4g\n",
              g, median(stroma_dist_df[[col_g]][ok]), median(stroma_dist_df$bg_stroma_dist_um[ok]), pv))
}

cat("\n=== 距 PAPPA+ 基质 0–50 µm vs 100–250 µm 上皮变化 ===\n")
cat("ERBB2 P =", wilcox.test(pappa_epi_df$ERBB2_near50, pappa_epi_df$ERBB2_far250, paired = TRUE)$p.value, "\n")
cat("MP4   P =", wilcox.test(pappa_epi_df$MP4_near50, pappa_epi_df$MP4_far250, paired = TRUE)$p.value, "\n")

# -----------------------------
# 3. 传统 55-µm Spot Visium (GSE171351, n = 4) 空间分辨率基准对照
# -----------------------------
if (dir.exists(spot55_dir)) {
  spot_dirs <- list.dirs(spot55_dir, recursive = FALSE, full.names = TRUE)
  spot_res  <- list()
  for (sd in spot_dirs) {
    sname <- basename(sd)
    sp    <- Load10X_Spatial(data.dir = sd)
    sp    <- NormalizeData(sp, verbose = FALSE)
    sp    <- AddModuleScore_UCell(sp, features = mp_list[c("MP4", "MP9")], name = "")
    ex    <- GetAssayData(sp, layer = "data")
    # 55-µm spot 无法解析微血管边缘，以 PECAM1/VWF 高分位 spot 近似评估
    endo_score <- colMeans(ex[intersect(c("PECAM1", "VWF", "CDH5"), rownames(ex)), , drop = FALSE])
    coords     <- GetTissueCoordinates(sp)
    endo_xy    <- as.matrix(coords[endo_score >= quantile(endo_score, 0.90), c("x", "y")])
    all_xy     <- as.matrix(coords[, c("x", "y")])
    d_nn       <- as.numeric(RANN::nn2(endo_xy, all_xy, k = 1)$nn.dists[, 1])
    spot_res[[sname]] <- data.frame(
      sample_id   = sname,
      cor_ERBB2_d = cor(as.numeric(ex["ERBB2", ]), d_nn, method = "spearman"),
      cor_plast_d = cor(sp$MP4 - sp$MP9, d_nn, method = "spearman")
    )
  }
  write.csv(do.call(rbind, spot_res),
            file.path(output_dir, "GSE171351_55um_visium_benchmark.csv"), row.names = FALSE)
}

# 保存全部结果表
write.csv(do.call(rbind, epi_shell_list), file.path(output_dir, "visiumhd_25um_shell_gradients.csv"), row.names = FALSE)
write.csv(epi_pair_df,    file.path(output_dir, "visiumhd_perivascular_vs_distal_paired.csv"), row.names = FALSE)
write.csv(aneuploid_df,   file.path(output_dir, "visiumhd_copykat_aneuploid_paired.csv"), row.names = FALSE)
write.csv(igf1r_match_df, file.path(output_dir, "visiumhd_IGF1Rpos_UMI_matched_paired.csv"), row.names = FALSE)
write.csv(stroma_dist_df, file.path(output_dir, "visiumhd_stromal_IGF1_protease_distances.csv"), row.names = FALSE)
write.csv(pappa_epi_df,   file.path(output_dir, "visiumhd_PAPPA_proximity_epithelial_paired.csv"), row.names = FALSE)
write.csv(spatial_reg_df, file.path(output_dir, "visiumhd_spatial_regression_MP4_slopes.csv"), row.names = FALSE)

cat("Visium HD 血管梯度与 IGF1 微环境空间分析全部完成!\n")
